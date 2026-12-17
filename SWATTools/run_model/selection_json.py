"""JSON records shared by calibration defaults, saved sessions and model runs."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def read_selection(path: Path) -> pd.DataFrame:
    """Load an array of selection objects, preserving blank parameter filters."""
    if path.suffix.lower() != ".json":
        raise ValueError(f"Expected a JSON selection file, got {path.name}")
    rows = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
        raise ValueError(f"{path.name} must contain a JSON array of objects")
    for row in rows:
        if isinstance(row.get("location"), list):
            row["location"] = ",".join(map(str, row["location"]))
    return pd.DataFrame(rows).fillna("")


def selection_json(table: pd.DataFrame) -> str:
    """Write numeric bounds and explicit location lists rather than CSV quoting."""
    rows = table.fillna("").to_dict(orient="records")
    for row in rows:
        if "location" in row:
            ids = str(row["location"]).strip()
            if not ids:
                row["location"] = []
            elif all(token.strip().isdecimal() for token in ids.split(",")):
                row["location"] = [int(token) for token in ids.split(",")]
    return json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
