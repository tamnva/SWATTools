"""SQLite persistence for QSWAT-compatible water-body inputs."""

from __future__ import annotations

import sqlite3
from dataclasses import asdict
from pathlib import Path
from typing import Iterable

from .reservoir import Reservoir


SCHEMA = """
CREATE TABLE IF NOT EXISTS reservoirs (
    id INTEGER PRIMARY KEY,
    reach INTEGER NOT NULL UNIQUE,
    subbasin INTEGER,
    iyres INTEGER,
    res_esa REAL NOT NULL,
    res_evol REAL NOT NULL,
    res_psa REAL NOT NULL,
    res_pvol REAL NOT NULL,
    res_vol REAL NOT NULL,
    res_drain REAL NOT NULL DEFAULT 0,
    res_name TEXT NOT NULL DEFAULT '',
    release_m3_s REAL NOT NULL DEFAULT 0,
    seepage_mm_h REAL NOT NULL DEFAULT 0
);
CREATE TABLE IF NOT EXISTS water_body_defaults (
    name TEXT PRIMARY KEY,
    res_sed REAL NOT NULL DEFAULT 0,
    res_nsed REAL NOT NULL DEFAULT 0,
    res_d50 REAL NOT NULL DEFAULT 10,
    res_k REAL NOT NULL DEFAULT 0,
    iresco INTEGER NOT NULL DEFAULT 0,
    ndtargr INTEGER NOT NULL DEFAULT 15,
    evrsv REAL NOT NULL DEFAULT 0.6,
    nostep INTEGER NOT NULL DEFAULT 24
);
"""

DEFAULTS = ("QSWAT/SWAT uncontrolled reservoir", 0, 0, 10, 0, 0, 15, 0.6, 24)


def initialize_water_bodies(path: str | Path) -> Path:
    """Create the app water-body database and its QSWAT-compatible defaults."""
    path = Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(path) as connection:
        connection.executescript(SCHEMA)
        connection.execute(
            """INSERT OR IGNORE INTO water_body_defaults
               (name, res_sed, res_nsed, res_d50, res_k, iresco, ndtargr, evrsv, nostep)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            DEFAULTS,
        )
    return path


def write_water_bodies(path: str | Path, reservoirs: Iterable[Reservoir]) -> Path:
    """Persist GUI reservoir edits using QSWAT field names and units.

    QSWAT stores areas in hectares and volumes in 10,000 m³.  The public
    ``Reservoir`` dataclass remains in m³, so conversion is kept at this
    persistence boundary and does not change model-input APIs.
    """
    path = initialize_water_bodies(path)
    rows = []
    for reservoir in reservoirs:
        values = asdict(reservoir)
        rows.append((
            reservoir.reach,
            reservoir.reach,
            None,
            None,
            reservoir.emergency_area_ha,
            reservoir.emergency_volume_m3 / 10_000,
            reservoir.principal_area_ha,
            reservoir.principal_volume_m3 / 10_000,
            reservoir.initial_volume_m3 / 10_000,
            0,
            f"Reservoir at reach {reservoir.reach}",
            values["release_m3_s"],
            values["seepage_mm_h"],
        ))
    with sqlite3.connect(path) as connection:
        connection.execute("DELETE FROM reservoirs")
        connection.executemany(
            """INSERT INTO reservoirs
               (id, reach, subbasin, iyres, res_esa, res_evol, res_psa, res_pvol,
                res_vol, res_drain, res_name, release_m3_s, seepage_mm_h)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            rows,
        )
    return path
