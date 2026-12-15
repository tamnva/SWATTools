"""Readers for SWAT model output series."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_swat_output_series(output_file: str | Path, variable: str) -> pd.Series:
    """Extract a numeric variable from a whitespace-delimited SWAT output.

    This supports standard SWAT2012 files such as ``output.rch``,
    ``output.sub``, ``output.hru``, and ``watout.dat`` when the requested
    variable appears as a token in the file's column header.
    """
    path = Path(output_file)
    if not path.is_file():
        raise FileNotFoundError(path)

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    variable_lower = variable.lower()
    header_index = None
    column_index = None
    for index, line in enumerate(lines):
        tokens = line.split()
        lowered = [token.lower() for token in tokens]
        if variable_lower in lowered:
            header_index = index
            column_index = lowered.index(variable_lower)
            break
    if header_index is None or column_index is None:
        raise ValueError(f"variable {variable!r} was not found in {path.name}")

    values: list[float] = []
    for line in lines[header_index + 1 :]:
        tokens = line.split()
        if len(tokens) <= column_index:
            continue
        try:
            values.append(float(tokens[column_index]))
        except ValueError:
            continue
    if not values:
        raise ValueError(f"no numeric values found for {variable!r} in {path.name}")
    return pd.Series(values, name=variable, dtype=float)


__all__ = ["read_swat_output_series"]
