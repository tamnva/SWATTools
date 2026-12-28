"""Summarize a SWATTools run without launching SWAT or dumping the manifest."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def run_status(folder: Path) -> str:
    """Check completion, the expected worker files and their first data rows only."""
    folder = folder.resolve()
    data = json.loads((folder / "run_manifest.json").read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict) or data.get("completed") is not True:
        raise ValueError("run incomplete; check run_manifest.json and worker logs")
    workers, sets = data["n_workers"], data["n_parameter_sets"]
    if type(workers) is not int or type(sets) is not int or not 1 <= workers <= sets:
        raise ValueError("invalid worker or parameter-set count")
    names, files = data["observed_filenames"], data["output_files"]
    if not isinstance(names, list) or not names or not isinstance(files, list) or len(files) != workers * len(names):
        raise ValueError("unexpected number of output files")
    expected = {folder / f"{Path(name).stem}_worker_{i}.csv"
                for name in names for i in range(1, workers + 1)}
    if len(expected) != len(files) or expected != {folder / path for path in files}:
        raise ValueError("worker files do not match this run directory and selection")
    for path in sorted(expected):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = csv.reader(stream)
            if next(rows, []) != ["date", "value", "parameterset"] or len(next(rows, [])) != 3:
                raise ValueError(f"{path.name}: unexpected header or missing first row")
    start, end = data["evaluation_period"]
    return f"completed | configured {start}..{end} | sets={sets} workers={workers} outputs={len(files)}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    try:
        print(run_status(parser.parse_args().run_directory))
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as error:
        parser.error(str(error))
