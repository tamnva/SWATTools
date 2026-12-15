"""Read the SWATTools reference tables through standard-library SQLite."""
from contextlib import closing
from pathlib import Path
import sqlite3


def load_reference(database: Path, soil_names: set[str]) -> dict:
    """Load model defaults and only the soil records required for this basin."""
    database = Path(database).resolve()
    if not database.is_file():
        raise FileNotFoundError(database)
    if database.suffix.lower() == ".mdb":
        raise ValueError("Convert the Access file using convert_reference_database and select the SQLite file.")
    tables = ("crop", "urban", "WGEN_user", "fert", "till", "pest", "OpSchedules",
              "bsnrng", "subrng", "rterng", "hrurng", "mgt1rng", "gwrng", "ciorng",
              "solrng", "swqrng", "pndrng", "wusrng", "wwqrng", "seprng", "septwqrng")
    with closing(sqlite3.connect(database.as_uri() + "?mode=ro", uri=True)) as db:
        db.row_factory = sqlite3.Row
        rows = {name: [dict(row) for row in db.execute(f'SELECT * FROM "{name}"')] for name in tables}
        rows["usersoil"] = [dict(row) for name in sorted(soil_names)
                           for row in db.execute("SELECT * FROM usersoil WHERE SNAM = ? COLLATE NOCASE", (name,))]
    return rows


def indexed_rows(rows: list[dict], key: str) -> dict[str, dict]:
    return {str(row[key]).strip(): row for row in rows if row.get(key) is not None}


def range_defaults(rows: list[dict]) -> dict[str, float | int | str]:
    """Convert QSWAT's parameter-range table DEFAULT column to typed values."""
    result = {}
    for row in rows:
        name, raw = str(row["CRNAME"]).strip(), row.get("DEFAULT")
        if raw is None or str(raw).lower() == "na" or name in {"OID"}:
            continue
        try:
            value = float(raw)
        except (ValueError, TypeError):
            value = str(raw).strip("' ")
        result[name] = value
    return result
