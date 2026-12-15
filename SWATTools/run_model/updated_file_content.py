"""Classic-SWAT equivalent of R's updatedFileContent/updateMultiFile helpers."""

from __future__ import annotations

from pathlib import Path
import re

import pandas as pd


def updated_file_content(
    hru_info: pd.DataFrame,
    selection: pd.DataFrame,
    swat_param: pd.DataFrame,
    txtinout_folder: str | Path,
) -> dict:
    """Plan the files and fixed-width fields changed by a SWAT parameter set.

    The returned ``files`` mapping contains ordered changes for each SWAT file.
    SWAT+ ``calibration.cal`` is deliberately not supported.
    """
    root = Path(txtinout_folder)
    if not root.is_dir():
        raise FileNotFoundError(root)
    if hru_info.shape[1] != 6:
        raise ValueError("Only classic SWAT HRU information is supported")
    hru = hru_info.rename(columns={"filename": "file", "hru_number": "hru",
                                   "subbasin_number": "sub", "soil_type": "soil",
                                   "land_use": "lu"})
    meta = swat_param.rename(columns={"line_number": "lineNumber",
                                     "start_position": "startPosition",
                                     "end_position": "endPosition",
                                     "absolute_min": "absoluteMin",
                                     "absolute_max": "absoluteMax"}).set_index("parameter")
    plan: dict[str, list[dict]] = {}
    bounds = []
    for index, row in enumerate(selection.itertuples(index=False, name=None)):
        name, method, lower, upper, *criteria = row
        name, method = str(name).strip(), str(method).strip()
        if method not in {"relative", "replace", "absolute"}:
            raise ValueError(f"Unsupported change method: {method}")
        if name not in meta.index:
            raise KeyError(f"Parameter absent from SWAT metadata: {name}")
        bounds.append((float(lower), float(upper)))
        parts = name.split(".")
        kind = parts[1]
        if len(parts) == 3:
            filenames = [f"{kind}.{parts[2]}"]
        elif kind in {"hru", "gw", "mgt", "chm", "sdr", "sep", "sol"}:
            selected = hru
            for column, value in zip(("sub", "lu", "soil", "slope"), criteria):
                allowed = [v.strip() for v in str(value).split(",")]
                if "All" not in allowed and allowed != [""]:
                    selected = selected[selected[column].astype(str).isin(allowed)]
            filenames = [re.sub(r"\.hru$", f".{kind}", str(file))
                         for file in selected["file"]]
        elif kind in {"sub", "rte", "swq", "pnd", "res"}:
            requested = str(criteria[0]).strip()
            if requested == "All":
                subbasins = sorted(set(hru["sub"].astype(int)))
            else:
                subbasins = [int(value.strip()) for value in requested.split(",")]
            filenames = [f"{number:05d}0000.{kind}" for number in subbasins]
        elif kind in {"wwq", "bsn"}:
            filenames = [f"basins.{kind}"]
        else:
            raise ValueError(f"Unsupported SWAT file type: {kind}")

        spec = meta.loc[name]
        change = {"parameter": name, "parameter_index": index,
                  "method": method, "line": int(spec.lineNumber),
                  "start": int(spec.startPosition), "end": int(spec.endPosition),
                  "precision": int(spec.precision),
                  "minimum": float(spec.absoluteMin),
                  "maximum": float(spec.absoluteMax)}
        for filename in filenames:
            if not (root / filename).is_file():
                raise FileNotFoundError(root / filename)
            plan.setdefault(filename, []).append(change.copy())
    contents = {name: (root / name).read_text(encoding="cp1252").splitlines()
                for name in plan}
    for filename, changes in plan.items():
        for change in changes:
            line = contents[filename][change["line"] - 1]
            # List-directed scalar inputs may be wider than legacy metadata.
            # Use the entire numeric field, not a truncated prefix (e.g. CH_K2).
            if change["start"] == 1 and "|" in line:
                field = line.split("|", 1)[0].rstrip()
                try:
                    float(field)
                except ValueError:
                    continue  # Never reinterpret a multi-value or labelled field.
                change["end"] = max(change["end"], len(field))
    return {"files": plan, "parameter_range": bounds, "file_content": contents}


def apply_parameter_set(plan: dict, values, output_folder: str | Path) -> None:
    """Apply one sampled row to copied TxtInOut files, matching R's SWAT rules."""
    root = Path(output_folder)
    for filename, changes in plan["files"].items():
        lines = plan["file_content"][filename].copy()
        for change in changes:
            row = change["line"] - 1
            start = change["start"] - 1
            end = change["end"]
            width = end - start
            positions = [(start, end)]
            layer_values = None
            if filename.endswith(".sol") and change["line"] >= 8:
                # Older generated soils have one extra space before the layer
                # array. Tokenize the complete array, then restore fixed widths.
                try:
                    layer_values = [float(token.replace("D", "E").replace("d", "e"))
                                    for token in lines[row][start:].split()]
                except ValueError as error:
                    raise ValueError(f"{filename}: {change['parameter']}, line {row + 1}: "
                                     "invalid soil layer values") from error
                if not layer_values:
                    raise ValueError(f"{filename}: {change['parameter']}: no soil layer values")
                count = len(layer_values)
                lines[row] = lines[row][:start]
                positions = [(start + i * width, end + i * width)
                             for i in range(count)]
            for layer, (left, right) in enumerate(positions):
                try:
                    current = (layer_values[layer] if layer_values is not None
                               else float(lines[row][left:right]))
                except ValueError as error:
                    raise ValueError(f"{filename}: {change['parameter']}, line {row + 1}, "
                                     f"columns {left + 1}-{right}: "
                                     f"invalid numeric field {lines[row][left:right]!r}") from error
                sampled = float(values[change["parameter_index"]])
                if change["method"] == "relative":
                    updated = current * (1 + sampled)
                elif change["method"] == "absolute":
                    updated = current + sampled
                else:
                    updated = sampled
                updated = min(max(updated, change["minimum"]), change["maximum"])
                formatted = f"{updated:{width}.{change['precision']}f}"
                if len(formatted) > width:
                    raise ValueError(f"{filename}: formatted value exceeds field width")
                lines[row] = lines[row][:left] + formatted + lines[row][right:]
        (root / filename).write_text("\n".join(lines) + "\n", encoding="cp1252")
