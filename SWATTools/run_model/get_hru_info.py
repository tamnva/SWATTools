"""Helpers for reading HRU metadata from a SWAT TxtInOut folder."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

_HRU_HEADER = re.compile(
    r"Watershed\s+HRU:(?P<hru_number>\d+)\s+"
    r"Subbasin:(?P<subbasin_number>\d+)\s+"
    r"HRU:\d+\s+Luse:(?P<land_use>\S+)\s+"
    r"Soil:\s*(?P<soil_type>\S+)\s+Slope:\s*(?P<slope>\S+)",
    re.IGNORECASE,
)

_COLUMNS = ["filename", "hru_number", "subbasin_number", "soil_type", "land_use", "slope"]


def get_hru_info(txtinout_folder: str | Path) -> pd.DataFrame:
    """Return HRU metadata and source filenames from a SWAT ``TxtInOut`` folder.

    The function reads the first line of every ``*.hru`` file in
    ``txtinout_folder``. Files without a SWAT HRU metadata header, such as
    ``output.hru``, are ignored.
    """
    folder = Path(txtinout_folder)
    if not folder.is_dir():
        raise FileNotFoundError(f"SWAT input folder not found: {folder}")

    records: list[dict[str, int | str]] = []
    for hru_file in sorted(folder.glob("*.hru")):
        header = hru_file.read_text(encoding="utf-8", errors="replace").splitlines()
        if not header:
            continue

        match = _HRU_HEADER.search(header[0])
        if match is None:
            continue

        values = match.groupdict()
        records.append(
            {
                "filename": hru_file.name,
                "hru_number": int(values["hru_number"]),
                "subbasin_number": int(values["subbasin_number"]),
                "soil_type": values["soil_type"],
                "land_use": values["land_use"],
                "slope": values["slope"],
            }
        )

    return pd.DataFrame.from_records(records, columns=_COLUMNS)


__all__ = ["get_hru_info"]
