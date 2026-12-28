"""Compact daily observation, joint NSE and trial checks. Never launches SWAT."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from .objectives import calculate_objective


def daily_mean(frame: pd.DataFrame, timestamp: str, value: str) -> pd.DataFrame:
    """Average available samples on local calendar days. Never interpolate gaps."""
    dates = pd.to_datetime(frame[timestamp].astype("string"), format="mixed", errors="raise")
    if frame.empty or dates.isna().any() or dates.duplicated().any():
        raise ValueError("expected unique, nonmissing timestamps")
    if dates.dt.tz is not None:
        raise ValueError("resolve timestamps to the intended local clock before aggregation")
    samples = pd.to_numeric(frame[value], errors="raise")
    if not np.isfinite(samples.dropna()).all() or not samples.notna().any():
        raise ValueError("expected finite observations")
    series = pd.Series(samples.to_numpy(dtype=float), index=pd.DatetimeIndex(dates))
    return series.resample("D").agg(["mean", "count"]).rename_axis("date").rename(
        columns={"mean": "value", "count": "n_samples"})


def limits(pairs: list[list[str]]) -> dict[str, float]:
    """Parse distinct, finite, inclusive NSE minima."""
    result = {name: float(number) for name, number in pairs}
    if not result or len(result) != len(pairs) or not all(math.isfinite(x) and x <= 1 for x in result.values()):
        raise ValueError("expected distinct targets with finite NSE thresholds <= 1")
    return result


def score_daily(frame: pd.DataFrame, start: str, end: str, targets: list[list[str]]) -> dict:
    """Check one already paired model realization, with separate masks per target."""
    dates = pd.DatetimeIndex(pd.to_datetime(frame["date"], format="%Y-%m-%d"))
    if frame.empty or not dates.equals(pd.date_range(start, end, freq="D")):
        raise ValueError("dates must cover exactly the requested daily window in order")
    thresholds = limits([[obs, limit] for obs, _, limit in targets])
    scores = {}
    for obs, sim, _ in targets:
        if obs == sim:
            raise ValueError("observation and simulation columns must differ")
        x = pd.to_numeric(frame[obs], errors="raise").to_numpy(dtype=float)
        y = pd.to_numeric(frame[sim], errors="raise").to_numpy(dtype=float)
        if np.isinf(x).any() or not np.isfinite(y).all():
            raise ValueError(f"{obs}: missing simulation or infinite data")
        mask = np.isfinite(x)
        nse = calculate_objective(x[mask], y[mask], "nse")
        if not math.isfinite(nse):
            raise ValueError(f"{obs}: undefined NSE")
        scores[obs] = {"days": int(mask.sum()), "nse": nse, "pass": nse >= thresholds[obs]}
    return {"passed": all(item["pass"] for item in scores.values()), "targets": scores}


def progress(paths: list[Path], thresholds: dict[str, float]) -> dict:
    """Summarize logged NSEs; report one joint row, never combine independent maxima."""
    total = invalid = passed = 0
    best = None
    for path in paths:
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        missing = {"trial", *thresholds} - set(frame.columns)
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for row in frame.to_dict("records"):
            total += 1
            try:
                scores = {name: float(row[name]) for name in thresholds}
            except ValueError:
                invalid += 1
                continue
            if (not row["trial"].strip() or not all(math.isfinite(x) and x <= 1 for x in scores.values())
                    or row.get("status", "ok").strip().lower() not in {"ok", "success", "completed"}
                    or row.get("loss", "").strip().lower() == "invalid"):
                invalid += 1
                continue
            margin = min(scores[k] - limit for k, limit in thresholds.items())
            passed += int(margin >= 0)
            if best is None or margin > best["min_margin"]:
                best = {"file": str(path), "trial": row["trial"], "scores": scores, "min_margin": margin}
    return {"rows": total, "invalid": invalid, "passed": passed, "best_joint": best}


def main() -> None:
    """Print one JSON summary; write daily data only to a new file."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    daily = commands.add_parser("daily", help="arithmetic mean and valid count, local time")
    daily.add_argument("source", type=Path)
    daily.add_argument("output", type=Path)
    daily.add_argument("--timestamp", required=True)
    daily.add_argument("--value", required=True)
    daily.add_argument("--encoding", default="utf-8-sig")
    daily.add_argument("--sep", default=",")
    daily.add_argument("--missing", action="append", default=[])
    score = commands.add_parser("score", help="check daily pairs in one date-indexed CSV")
    score.add_argument("source", type=Path)
    score.add_argument("--start", required=True)
    score.add_argument("--end", required=True)
    score.add_argument("--target", nargs=3, action="append", required=True, metavar=("OBS", "SIM", "MIN_NSE"))
    trials = commands.add_parser("progress", help="monitor pre-scored trial CSVs")
    trials.add_argument("paths", nargs="+", type=Path)
    trials.add_argument("--target", nargs=2, action="append", required=True, metavar=("COLUMN", "MIN_NSE"))
    args = parser.parse_args()
    try:
        if args.command == "daily":
            raw = pd.read_csv(args.source, encoding=args.encoding, sep=args.sep, dtype={args.timestamp: str},
                              usecols=[args.timestamp, args.value], na_values=args.missing)
            days = daily_mean(raw, args.timestamp, args.value)
            days.to_csv(args.output, mode="x")
            result = {"days": len(days), "observed": int(days.value.count()),
                      "samples": int(days.n_samples.sum()), "output": str(args.output)}
        elif args.command == "score":
            result = score_daily(pd.read_csv(args.source, dtype=str), args.start, args.end, args.target)
        else:
            result = progress(args.paths, limits(args.target))
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.error(str(error))
    print(json.dumps(result, allow_nan=False))
    if args.command == "score" and not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
