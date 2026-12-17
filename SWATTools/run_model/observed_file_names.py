"""Map selected model outputs to the observed filenames required by calibration."""

import pandas as pd

from .output_catalogue import normalize_outputs, series_stem
from SWATTools.run_model.rswat_compat import get_rch_number


def observed_file_names(outputs: pd.DataFrame) -> pd.DataFrame:
    """Expand columns and matching ``*``-separated reach groups in output order.

    Based on R's printVariableNameObservedFiles for classic SWAT only, excluding
    SWAT+ and custom output readers, with explicit errors for
    unsupported file types and mismatched groups instead of silently omitting data.
    """
    columns = ["Variable number", "Output file name", "Variable",
               "Reach/HRU/Subbasin/Reservoir number", "Observed file name"]
    supported = {"output.rsv", "output.rch", "output.hru", "output.sub", "output.swr"}
    rows = []

    def append(filename, column, reach):
        number = len(rows) + 1
        rows.append([number, filename, column, reach, f"{series_stem(column, reach)}.csv"])

    for row in normalize_outputs(outputs).itertuples(index=False):
        filename = row.output_file.strip()
        selected = [value.strip() for value in row.column_name.split(",")]
        if filename == "watout.dat":
            for column in selected:
                if not column:
                    raise ValueError("Select a column for watout.dat.")
                append(filename, column, None)
        elif filename in supported:
            groups = get_rch_number(row.location)
            if len(groups) != len(selected) or not all(groups) or not all(selected):
                raise ValueError(f"{filename}: provide one reach group per column, separated by *.")
            for column, reaches in zip(selected, groups):
                for reach in reaches:
                    append(filename, column, reach)
        else:
            raise ValueError(f"Unsupported output file type: {filename}")
    return pd.DataFrame(rows, columns=columns)
