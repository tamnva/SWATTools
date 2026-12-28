"""Local recurrence evidence, not instructions. One finding per task and pattern."""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
from contextlib import closing
from pathlib import Path

DATABASE = Path(__file__).resolve().parents[3] / "local" / "reviews.sqlite3"


def recent(database: Path) -> list[dict]:
    """Find existing keys without reading transcripts or dumping the database."""
    if not database.exists():
        return []
    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        rows = db.execute("""SELECT pattern, COUNT(*), MAX(rowid) FROM reviews
                             GROUP BY pattern ORDER BY MAX(rowid) DESC LIMIT 10""")
        return [{"pattern": name, "tasks": count} for name, count, _ in rows]


def key(value: str) -> str:
    """Only store short non-sensitive identifiers."""
    if not re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,63}", value):
        raise argparse.ArgumentTypeError("use a short lowercase slug")
    return value


def review(database: Path, pattern: str, task: str | None = None,
           status: str | None = None, note: str | None = None) -> dict:
    """Read or upsert a verified outcome. A retry never increases the task count."""
    if task is None:
        if not database.exists():
            return {"pattern": pattern, "tasks": 0}
        connection = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    else:
        if status not in {"watch", "applied", "blocked", "reuse"} or not note or not 1 <= len(note.strip()) <= 200:
            raise ValueError("supply a status and 1–200 characters of evidence and checks")
        database.parent.mkdir(parents=True, exist_ok=True)
        connection = sqlite3.connect(database)
    with closing(connection) as db, db:
        if task is not None:
            db.execute("""CREATE TABLE IF NOT EXISTS reviews (
                pattern TEXT, task TEXT, status TEXT, note TEXT,
                reviewed TEXT DEFAULT CURRENT_TIMESTAMP, PRIMARY KEY(pattern,task))""")
            db.execute("INSERT OR REPLACE INTO reviews(pattern,task,status,note) VALUES(?,?,?,?)",
                       (key(pattern), key(task), status, note.strip()))
        row = db.execute("""SELECT status, note, COUNT(*) OVER () FROM reviews
                            WHERE pattern=? ORDER BY rowid DESC LIMIT 1""", (pattern,)).fetchone()
        if not row:
            return {"pattern": pattern, "tasks": 0}
        return {"pattern": pattern, "tasks": row[2], "latest": row[0], "evidence": row[1]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pattern", type=key, nargs="?", help="omit for the ten most recent keys")
    parser.add_argument("--record", nargs=3, metavar=("TASK", "STATUS", "NOTE"),
                        help="watch, applied, blocked or reuse; no sensitive data")
    args = parser.parse_args()
    try:
        if args.record and not args.pattern:
            parser.error("recording requires a pattern")
        result = review(DATABASE, args.pattern, *(args.record or [])) if args.pattern else recent(DATABASE)
        print(json.dumps(result))
    except (ValueError, argparse.ArgumentTypeError, OSError, sqlite3.Error) as error:
        parser.error(str(error))
