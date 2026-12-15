"""Paged editing of existing reference records in the local Streamlit app."""

import sqlite3
from contextlib import closing
from pathlib import Path

import pandas as pd
import streamlit as st


def quote(name):
    return '"' + name.replace('"', '""') + '"'


def save_page(database, table, columns, rows, edits):
    """Apply one page atomically, comparing original values to detect stale edits."""
    with closing(sqlite3.connect(database.as_uri() + "?mode=rw", uri=True)) as db, db:
        db.execute("PRAGMA foreign_keys=ON")
        for index, changes in edits.items():
            original = rows[int(index)]
            names = list(changes)
            if not names or any(name not in columns for name in names):
                raise ValueError("Invalid column in edit")
            assignments = ", ".join(f"{quote(name)} = ?" for name in names)
            checks = " AND ".join(f"{quote(name)} IS ?" for name in names)
            values = [changes[name] for name in names]
            old = [original[columns.index(name) + 1] for name in names]
            result = db.execute(f"UPDATE {quote(table)} SET {assignments} WHERE rowid = ? AND {checks}",
                                [*values, original[0], *old])
            if result.rowcount != 1:
                raise ValueError("A record changed since this page was opened. Reload and retry.")


def reference_editor(database: Path, left, right):
    database = database.resolve()
    right.subheader("Reference database")
    right.caption(str(database))
    try:
        with closing(sqlite3.connect(database.as_uri() + "?mode=ro", uri=True)) as db:
            tables = [row[0] for row in db.execute(
                "SELECT name FROM sqlite_master WHERE type='table' AND name NOT GLOB 'sqlite_*' ORDER BY name")]
            if not tables:
                right.info("This database has no user tables.")
                return
            table = right.selectbox("Reference table", tables)
            count = db.execute(f"SELECT count(*) FROM {quote(table)}").fetchone()[0]
            page = right.number_input("Page", 1, max(1, (count + 49) // 50), step=1,
                                      key=f"page:{database}:{table}")
            signature = (str(database), table, page)
            if st.session_state.get("reference_page") != signature:
                schema = db.execute(f"PRAGMA table_info({quote(table)})").fetchall()
                columns = [field[1] for field in schema]
                rows = db.execute(f"SELECT rowid, * FROM {quote(table)} ORDER BY rowid LIMIT 50 OFFSET ?",
                                  ((page - 1) * 50,)).fetchall()
                st.session_state.update(reference_page=signature, reference_snapshot=(schema, columns, rows))
        schema, columns, rows = st.session_state.reference_snapshot
        generation = st.session_state.get("reference_generation", 0)
        key = f"reference_grid:{signature}:{generation}"
        right.caption("Edit cells in the table, then save before switching tables or pages.")
        save_col, reload_col = right.columns(2)
        save = save_col.button("Save changes", type="primary", width="stretch",
                               disabled=not st.session_state.get(
                                   f"reference_grid:{signature}:{st.session_state.get('reference_generation', 0)}",
                                   {}).get("edited_rows", {}))
        reload_page = reload_col.button("Reload page", width="stretch")
        if reload_page or save:
            key = f"reference_grid:{signature}:{st.session_state.get('reference_generation', 0)}"
            edits = st.session_state.get(key, {}).get("edited_rows", {})
            if save:
                save_page(database, table, columns, rows, edits)
                st.session_state["model_folder"] = None
                st.session_state["run_result"] = None
                st.session_state["reference_notice"] = f"Saved {len(edits)} edited record(s) in {table}."
            st.session_state.reference_page = None
            st.session_state.reference_generation = st.session_state.get("reference_generation", 0) + 1
            st.rerun()
        if notice := st.session_state.pop("reference_notice", None):
            right.success(notice)
        right.caption(f"{table} · {count:,} records · 50 per page")
        configs = {}
        for _, name, affinity, *_ in schema:
            if affinity.upper() in ("INTEGER", "REAL"):
                configs[name] = st.column_config.NumberColumn(step=1 if affinity.upper() == "INTEGER" else None)
            elif affinity.upper() == "TEXT":
                configs[name] = st.column_config.TextColumn()
        frame = pd.DataFrame.from_records([row[1:] for row in rows], columns=columns)
        right.data_editor(frame, key=key, hide_index=True, column_config=configs,
                          disabled=[f[1] for f in schema if f[2].upper() == "BLOB" or f[5]],
                          width="stretch")
    except (sqlite3.Error, ValueError) as error:
        right.error(f"Reference database: {error}")
