"""Load a complete, portable JSON name list for a SWAT preparation run."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from SWATTools.config import read_config_section
from SWATTools.compile_model.executable import packaged_executable
from SWATTools.model_setup.management import Assignment, load_assignment
from SWATTools.model_setup.reservoir import Reservoir
from SWATTools.model_setup.delineate import Outlet


@dataclass(frozen=True)
class ModelInputs:
    namelist: Path
    dem: Path
    landuse: Path
    soil: Path
    landuse_lookup: Path
    soil_lookup: Path
    qswat_database: Path
    precipitation_station_list: Path
    temperature_station_list: Path
    climate_data_dir: Path
    swat_executable: Path
    outlet_lon: float
    outlet_lat: float
    subbasin_area_km2: float
    snap_radius_m: float
    slope_threshold_percent: float
    reservoirs: tuple[Reservoir, ...] = ()
    management: tuple[Assignment, ...] = ()
    subbasin_outlets: tuple[Outlet, ...] = ()


PATH_FIELDS = (
    "dem", "landuse", "soil", "landuse_lookup", "soil_lookup",
    "qswat_database", "precipitation_station_list",
    "temperature_station_list", "climate_data_dir", "swat_executable",
)

DEFAULT_SWAT_EXECUTABLE = packaged_executable()


def load_namelist(
    path: Path,
    *,
    validate_weather: bool = True,
    validate_executable: bool = True,
) -> ModelInputs:
    """Resolve input paths relative to the selected name-list file.

    All named inputs must exist before any GIS output is created unless their
    validation is explicitly disabled. The name list is JSON, not a Fortran
    namelist; it is easy to edit and validate.
    """
    path = Path(path).resolve()
    data = read_config_section(path, "model_setup")
    if not isinstance(data, dict):
        raise ValueError(f"Name list must contain a JSON object: {path}")
    # The executable is optional: setup uses the packaged SWAT binary by default.
    required = (set(PATH_FIELDS) - {"swat_executable"}) | {"outlet", "delineation", "hru"}
    if not validate_weather:
        required -= {"precipitation_station_list", "temperature_station_list"}
    missing = required - data.keys()
    unknown = data.keys() - set(PATH_FIELDS) - {"outlet", "delineation", "hru"} - {
        "optional", "latitude_min_max", "longitude_min_max", "reservoirs", "management",
        "water_bodies_database",
    }
    if missing or unknown:
        raise ValueError(f"Name list fields: missing={sorted(missing)}, unknown={sorted(unknown)}")
    paths = {}
    for key in PATH_FIELDS:
        if key not in data:
            if key == "swat_executable":
                paths[key] = DEFAULT_SWAT_EXECUTABLE
            else:
                paths[key] = Path()
            continue
        raw = data[key]
        if not validate_weather and key in {
            "precipitation_station_list", "temperature_station_list", "climate_data_dir"
        } and raw is None:
            paths[key] = Path()
            continue
        if not isinstance(raw, str) or not raw.strip():
            raise ValueError(f"{key} must be a nonempty path string")
        candidate = Path(raw)
        resolved = (candidate if candidate.is_absolute() else path.parent / candidate).resolve()
        if not validate_weather and key in {
            "precipitation_station_list", "temperature_station_list", "climate_data_dir"
        }:
            paths[key] = resolved
            continue
        if not validate_executable and key == "swat_executable":
            paths[key] = resolved
            continue
        if not (resolved.is_dir() if key == "climate_data_dir" else resolved.is_file()):
            raise FileNotFoundError(f"Missing {key}: {resolved}")
        paths[key] = resolved
    sections = {"outlet": {"longitude", "latitude"},
                "delineation": {"subbasin_area_km2", "snap_radius_m"},
                "hru": {"slope_threshold_percent"}}
    for section, fields in sections.items():
        value = data[section]
        if section == "delineation" and isinstance(value, dict) and "subbasin_outlets" in value:
            fields = fields | {"subbasin_outlets"}
        if not isinstance(value, dict) or set(value) != fields:
            raise ValueError(f"{section} must have exactly {sorted(fields)}")
    points = data["delineation"].get("subbasin_outlets", [])

    def valid_point(p):
        return (isinstance(p, list) and len(p) == 2 and all(type(v) in (int, float) for v in p)
                and -180 <= p[0] <= 180 and -90 <= p[1] <= 90)

    if not isinstance(points, list):
        raise ValueError("subbasin_outlets must be a list.")
    outlets = []
    for entry in points:
        if valid_point(entry):
            outlets.append(tuple(entry))
        elif isinstance(entry, list) and len(entry) >= 2 and all(map(valid_point, entry)):
            outlets.append(tuple(map(tuple, entry)))
        else:
            raise ValueError("Expected a WGS84 [longitude, latitude] pair or a group of confluence outlets.")
    try:
        lon = float(data["outlet"]["longitude"])
        lat = float(data["outlet"]["latitude"])
        area = float(data["delineation"]["subbasin_area_km2"])
        snap = float(data["delineation"]["snap_radius_m"])
        slope = float(data["hru"]["slope_threshold_percent"])
    except (TypeError, ValueError) as error:
        raise ValueError("Outlet and processing settings must be numeric") from error
    if not all(math.isfinite(value) for value in (lon, lat, area, snap, slope)):
        raise ValueError("Outlet and processing settings must be finite")
    if not (-180 <= lon <= 180 and -90 <= lat <= 90):
        raise ValueError("Outlet coordinates are outside WGS84 bounds")
    if area <= 0 or snap < 0 or slope <= 0:
        raise ValueError("Subbasin area and slope threshold must be positive; snap radius must be nonnegative")
    reservoirs = data.get("reservoirs", [])
    if not isinstance(reservoirs, list):
        raise ValueError("reservoirs must be a list of reservoir settings")
    try:
        reservoir_settings = tuple(Reservoir(**item) for item in reservoirs)
    except TypeError as error:
        raise ValueError(f"Invalid reservoir settings: {error}") from error
    management = data.get("management", [])
    if not isinstance(management, list):
        raise ValueError("management must be a list of HRU management plans")
    try:
        plans = tuple(load_assignment(item) for item in management)
    except TypeError as error:
        raise ValueError(f"Invalid management plan: {error}") from error
    return ModelInputs(path, **paths, outlet_lon=lon, outlet_lat=lat,
                       subbasin_outlets=tuple(outlets),
                       subbasin_area_km2=area, snap_radius_m=snap,
                       slope_threshold_percent=slope, reservoirs=reservoir_settings, management=plans)


def load_config(
    path: Path,
    *,
    validate_weather: bool = True,
    validate_executable: bool = True,
) -> tuple[ModelInputs, dict]:
    """Load model inputs and optional workflow settings from a JSON config."""
    path = Path(path).resolve()
    data = read_config_section(path, "model_setup")
    optional = data.get("optional", {})
    if not isinstance(optional, dict):
        raise ValueError("optional must be a JSON object")
    unknown = set(optional) - {"output", "weather"}
    if unknown:
        raise ValueError(f"Unknown optional config fields: {sorted(unknown)}")
    paths = {}
    for key in ("output",):
        value = optional.get(key)
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError(f"optional.{key} must be null or a nonempty path string")
        paths[key] = Path(value) if value is not None else None
    weather = optional.get("weather", {})
    if not isinstance(weather, dict):
        raise ValueError("optional.weather must be a JSON object")
    if set(weather) - {"use_hyras", "start_year", "end_year"}:
        raise ValueError("optional.weather contains unknown fields")
    if not isinstance(weather.get("use_hyras", False), bool):
        raise ValueError("optional.weather.use_hyras must be boolean")
    for key in ("start_year", "end_year"):
        value = weather.get(key)
        if value is not None and (not isinstance(value, int) or isinstance(value, bool)):
            raise ValueError(f"optional.weather.{key} must be an integer or null")
    settings = {
        **paths,
        "latitude_min_max": _coordinate_range(data, "latitude_min_max", -90, 90),
        "longitude_min_max": _coordinate_range(data, "longitude_min_max", -180, 180),
        "weather": {
            "use_hyras": weather.get("use_hyras", False),
            "start_year": weather.get("start_year"),
            "end_year": weather.get("end_year"),
        },
    }
    use_hyras = settings["weather"]["use_hyras"]
    model_inputs = load_namelist(
        path,
        validate_weather=validate_weather and not use_hyras,
        validate_executable=validate_executable,
    )
    return model_inputs, settings


def _coordinate_range(data: dict, key: str, minimum: float, maximum: float) -> tuple[float, float]:
    """Read and validate a [min, max] geographic coordinate pair."""
    value = data.get(key)
    if (not isinstance(value, list) or len(value) != 2 or
            any(isinstance(item, bool) or not isinstance(item, (int, float)) for item in value)):
        raise ValueError(f"{key} must be a two-number [min, max] list")
    low, high = map(float, value)
    if not all(math.isfinite(item) for item in (low, high)) or not minimum <= low < high <= maximum:
        raise ValueError(f"{key} must satisfy {minimum} <= min < max <= {maximum}")
    return low, high
