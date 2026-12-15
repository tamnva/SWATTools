"""SWAT parameter definitions, sampling, and file updates."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, Sequence

import numpy as np
import pandas as pd

ChangeType = Literal["replace", "absolute", "relative"]


@dataclass(frozen=True)
class ParameterRange:
    """A SWAT text-file parameter and the range used for sampling.

    ``replace`` sets the parameter to the sampled value. ``absolute`` adds
    the sampled value to the existing value. ``relative`` multiplies the
    existing value by ``1 + sampled_value``; for example, ``-0.2`` means a
    20% reduction. ``file_pattern`` is matched recursively below the
    ``TxtInOut`` directory.
    """

    file_pattern: str
    name: str
    minimum: float
    maximum: float
    change: ChangeType = "replace"

    def __post_init__(self) -> None:
        if not self.file_pattern:
            raise ValueError("file_pattern must not be empty")
        if not self.name:
            raise ValueError("name must not be empty")
        if not np.isfinite(self.minimum) or not np.isfinite(self.maximum):
            raise ValueError("parameter bounds must be finite")
        if self.minimum > self.maximum:
            raise ValueError("minimum must be less than or equal to maximum")
        if self.change not in {"replace", "absolute", "relative"}:
            raise ValueError(f"unsupported change type: {self.change}")


def latin_hypercube_sample(
    parameters: Sequence[ParameterRange],
    n_samples: int,
    seed: int | None = None,
) -> pd.DataFrame:
    """Generate an LHS parameter table with one row per model run."""
    if n_samples < 1:
        raise ValueError("n_samples must be at least 1")
    if not parameters:
        raise ValueError("at least one parameter is required")

    rng = np.random.default_rng(seed)
    unit = np.empty((n_samples, len(parameters)), dtype=float)
    for column in range(len(parameters)):
        strata = (np.arange(n_samples) + rng.random(n_samples)) / n_samples
        unit[:, column] = rng.permutation(strata)

    samples = {
        parameter.name: parameter.minimum
        + unit[:, index] * (parameter.maximum - parameter.minimum)
        for index, parameter in enumerate(parameters)
    }
    return pd.DataFrame(samples, index=pd.RangeIndex(1, n_samples + 1, name="run"))


_NUMERIC_PREFIX = re.compile(
    r"^(?P<leading>\s*)(?P<value>[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)(?P<trailing>\s*)$"
)


def _format_like(original: str, value: float) -> str:
    if "e" in original.lower():
        return f"{value:.6E}"
    if "." in original:
        decimals = len(original.split(".", 1)[1])
        return f"{value:.{decimals}f}"
    return str(int(round(value))) if float(value).is_integer() else f"{value:.6f}"


def apply_parameter_set(
    txtinout_folder: str | Path,
    parameters: Sequence[ParameterRange],
    values: pd.Series | dict[str, float],
) -> dict[str, int]:
    """Apply one sampled parameter set and return replacement counts."""
    folder = Path(txtinout_folder)
    if not folder.is_dir():
        raise FileNotFoundError(folder)
    value_map = values.to_dict() if isinstance(values, pd.Series) else values
    counts: dict[str, int] = {}

    for parameter in parameters:
        if parameter.name not in value_map:
            raise KeyError(f"sample is missing parameter {parameter.name!r}")
        sampled = float(value_map[parameter.name])
        match_parameter = re.compile(rf"\|\s*{re.escape(parameter.name)}\s*:", re.IGNORECASE)
        changed = 0
        for path in sorted(folder.rglob(parameter.file_pattern)):
            if not path.is_file():
                continue
            original_lines = path.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)
            updated_lines: list[str] = []
            for line in original_lines:
                if not match_parameter.search(line):
                    updated_lines.append(line)
                    continue
                pipe = line.find("|")
                numeric = _NUMERIC_PREFIX.match(line[:pipe]) if pipe >= 0 else None
                if numeric is None:
                    raise ValueError(f"could not parse numeric value for {parameter.name} in {path.name}")
                current = float(numeric.group("value"))
                if parameter.change == "replace":
                    updated = sampled
                elif parameter.change == "absolute":
                    updated = current + sampled
                else:
                    updated = current * (1 + sampled)
                replacement = _format_like(numeric.group("value"), updated)
                prefix = numeric.group("leading") + replacement + numeric.group("trailing")
                updated_lines.append(prefix + line[pipe:])
                changed += 1
            if changed:
                path.write_text("".join(updated_lines), encoding="utf-8", newline="")
        if changed == 0:
            raise ValueError(f"parameter {parameter.name!r} was not found in {parameter.file_pattern!r}")
        counts[parameter.name] = changed
    return counts


__all__ = ["ChangeType", "ParameterRange", "apply_parameter_set", "latin_hypercube_sample"]
