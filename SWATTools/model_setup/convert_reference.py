"""One-time Access import; only conversion needs Windows' 32-bit Jet provider."""
import base64
import json
import os
import sqlite3
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from contextlib import closing
from pathlib import Path


def _quote(name):
    return '"' + name.replace('"', '""') + '"'


def convert_reference_database(source: Path, destination: Path) -> Path:
    """Copy all user tables and their data to a new SQLite file (not Access forms or queries)."""
    source, destination = Path(source).resolve(), Path(destination).resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    if destination.exists():
        raise FileExistsError(destination)
    shell = Path(os.environ.get("SystemRoot", "C:/Windows")) / "SysWOW64/WindowsPowerShell/v1.0/powershell.exe"
    if not shell.is_file():
        raise RuntimeError("Conversion requires 32-bit Windows PowerShell and the Jet Access provider.")
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        folder = Path(temp)
        subprocess.run([str(shell), "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                        str(Path(__file__).resolve().parent.parent / "data" / "export_access.ps1"),
                        str(source), temp], check=True)
        schema = json.loads((folder / "schema.json").read_text(encoding="utf-8-sig"))
        with closing(sqlite3.connect(folder / "converted.sqlite")) as db, db:
            for table in schema:
                name = _quote(table["name"])
                columns = table["columns"]
                fields = []
                for col in columns:
                    typ = col["type"]
                    affinity = ("INTEGER" if typ.startswith(("Int", "UInt")) or typ in ("Boolean", "Byte")
                                else "REAL" if typ in ("Single", "Double")
                                else "BLOB" if typ == "Byte[]" else "TEXT")
                    fields.append(f'{_quote(col["name"])} {affinity}')
                db.execute(f"CREATE TABLE {name} ({', '.join(fields)})")
                insert = f"INSERT INTO {name} VALUES ({', '.join('?' for _ in columns)})"
                for _, row in ET.iterparse(folder / table["file"], events=("end",)):
                    if row.tag != "row":
                        continue
                    values = {child.tag: child.text or "" for child in row}
                    record = []
                    for col in columns:
                        value = values.get(col["tag"])
                        if value is not None and col["type"] == "Boolean":
                            value = int(value == "true")
                        elif value is not None and col["type"] == "Byte[]":
                            value = base64.b64decode(value)
                        record.append(value)
                    db.execute(insert, record)
                    row.clear()
                if db.execute(f"SELECT count(*) FROM {name}").fetchone()[0] != table["count"]:
                    raise ValueError(f"Row count mismatch for {name}")
            db.execute("CREATE INDEX IF NOT EXISTS pswat_soil_name ON usersoil(SNAM COLLATE NOCASE)")
            if db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
                raise ValueError("SQLite integrity check failed")
        os.link(folder / "converted.sqlite", destination)
    return destination
