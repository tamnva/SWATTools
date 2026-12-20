"""Helpers for persisting GUI-specific SWAT run configuration."""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import asdict
from pathlib import Path
from typing import Any

from SWATTools.run_model.selection_json import selection_json
from SWATTools.model_setup.main import PACKAGE_CONFIG
from SWATTools.model_setup.water_bodies import write_water_bodies
from SWATTools.config import read_config, rebase_setup_paths

DATA = Path(__file__).resolve().parent.parent / "data"


def gui_config_path(output_root: Path) -> Path:
    """Keep the run config separate from both repository configuration files."""
    target = output_root / "config.json"
    protected = {PACKAGE_CONFIG.resolve(), DATA.parent.parent / "config.json"}
    if target.resolve() in protected:
        target = output_root / "GUI" / "config.json"
    return target


def save_gui_config(
    inputs: Any,
    *,
    output_root: Path,
    outlet_lon: float,
    outlet_lat: float,
    use_hyras: bool,
    start_year: int | None,
    end_year: int | None,
    session_state: Mapping[str, Any],
    template_config: Path | None = None,
) -> Path:
    """Persist GUI workflow inputs beside this run's generated files."""
    target = gui_config_path(output_root)
    template = (target if target.is_file() else
                template_config if template_config and template_config.is_file() else PACKAGE_CONFIG)
    document = read_config(template)
    if "model_setup" not in document and "model_run" not in document:
        document = {"model_setup": document}
    config = document.setdefault("model_setup", {})
    source_dem = (
        session_state["user_dem_path"]
        if not session_state.get("use_default_data", True)
        and session_state.get("dem_source") == "User DEM"
        and session_state.get("user_dem_path")
        else session_state["dem_path"]
    )
    config.update({
        "dem": str(Path(source_dem).expanduser().resolve()),
        "landuse": str(inputs.landuse.resolve()),
        "soil": str(inputs.soil.resolve()),
        "landuse_lookup": str(inputs.landuse_lookup.resolve()),
        "soil_lookup": str(inputs.soil_lookup.resolve()),
        "qswat_database": str(inputs.qswat_database.resolve()),
        "climate_data_dir": str((DATA / "metero_data").resolve()),
        "outlet": {"longitude": outlet_lon, "latitude": outlet_lat},
        "delineation": {
            "subbasin_area_km2": inputs.subbasin_area_km2,
            "snap_radius_m": inputs.snap_radius_m,
        },
        "hru": {"slope_threshold_percent": inputs.slope_threshold_percent},
    })
    if inputs.subbasin_outlets:
        config["delineation"]["subbasin_outlets"] = inputs.subbasin_outlets
    water_bodies = output_root / "water_bodies.sqlite"
    write_water_bodies(water_bodies, inputs.reservoirs)
    config["water_bodies_database"] = str(water_bodies.resolve())
    if inputs.reservoirs:
        config["reservoirs"] = [asdict(reservoir) for reservoir in inputs.reservoirs]
    else:
        config.pop("reservoirs", None)
    if inputs.management:
        config["management"] = [asdict(plan) for plan in inputs.management]
    else:
        config.pop("management", None)
    # The setup and run workflows use their packaged/model-local executable.
    config.pop("swat_executable", None)
    aoi = session_state.get("aoi_coordinates")
    if aoi:
        config.update(aoi)
    optional = config.setdefault("optional", {})
    default_output_value = session_state.get("default_output_path")
    is_generated_default = (
        default_output_value is not None
        and output_root.resolve() == Path(default_output_value).expanduser().resolve()
    )
    optional["output"] = (
        None if is_generated_default else str(output_root.resolve())
    )
    weather = optional.setdefault("weather", {})
    weather.update({
        "use_hyras": use_hyras,
        "start_year": start_year if use_hyras else None,
        "end_year": end_year if use_hyras else None,
    })
    # Keep both sections in the GUI snapshot; moved paths stay absolute.
    document["model_setup"] = rebase_setup_paths(config, template.parent)
    run = document.setdefault("model_run", {})
    legacy_parameter_file = run.pop("parameter_sets", None)
    if "input_parameters" not in run:
        if isinstance(legacy_parameter_file, str) and legacy_parameter_file.strip():
            run["input_parameters"] = {
                "from_input_file": {"parameter_file": legacy_parameter_file}
            }
        else:
            run["input_parameters"] = {
                "random_LHS": {
                    "n_parameter_sets": run.pop("n_parameter_sets", 1),
                    "seed": run.pop("seed", 42),
                }
            }
    else:
        run.pop("n_parameter_sets", None)
        run.pop("seed", None)
    for key in ("model_dir", "swat_executable", "output_dir", "parameter_selection",
                "parameter_metadata", "output_extraction"):
        if isinstance(run.get(key), str):
            run[key] = str((template.parent / run[key]).resolve())
    input_parameters = run.get("input_parameters")
    from_input_file = (input_parameters.get("from_input_file")
                       if isinstance(input_parameters, dict) else None)
    if isinstance(from_input_file, dict) and isinstance(from_input_file.get("parameter_file"), str):
        from_input_file["parameter_file"] = str(
            (template.parent / from_input_file["parameter_file"]).resolve()
        )
    run.update(model_dir=str((output_root / "TxtInOut").resolve()),
               parameter_metadata=str(Path(session_state.get("calibration_parameter_file")
                                           or DATA / "default_data" / "default_swat_parameters.csv").resolve()))
    run.pop("swat_executable", None)
    run.pop("evaluation_start", None)
    run.pop("evaluation_end", None)
    for setting, key, filename in (
        ("calibration_ranges", "parameter_selection", "parameter_selection.json"),
        ("calibration_outputs", "output_extraction", "output_extraction.json"),
    ):
        table = session_state.get(setting)
        if table is not None:
            output_root.mkdir(parents=True, exist_ok=True)
            (output_root / filename).write_text(selection_json(table), encoding="utf-8")
            if key == "parameter_selection":
                run.pop("parameters", None)
            run[key] = str((output_root / filename).resolve())
    behavioral = document.get("find_behavioral_simulation")
    if template.resolve() == PACKAGE_CONFIG.resolve():
        # A new GUI project must not write to or evaluate the packaged example run.
        run["output_dir"] = str((output_root / "ensemble").resolve())
        if isinstance(behavioral, dict):
            behavioral["manifest_file"] = str((output_root / "ensemble/run_manifest.json").resolve())
    if isinstance(behavioral, dict):
        # Preserve references when the GUI copies a template to a new directory.
        if isinstance(behavioral.get("manifest_file"), str) and behavioral["manifest_file"].strip():
            behavioral["manifest_file"] = str((template.parent / behavioral["manifest_file"]).resolve())
        observations = behavioral.get("observed_files")
        if isinstance(observations, list) and all(isinstance(p, str) and p.strip() for p in observations):
            behavioral["observed_files"] = [str((template.parent / p).resolve()) for p in observations]
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    return target


__all__ = ["gui_config_path", "save_gui_config"]
