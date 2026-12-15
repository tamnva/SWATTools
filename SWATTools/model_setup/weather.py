"""Extract daily HYRAS weather series for SWAT subbasins."""

from __future__ import annotations

from datetime import date
from pathlib import Path
import re
import shutil
import tempfile
from urllib.request import urlopen

import fiona
import numpy as np
from netCDF4 import Dataset, num2date
from pyproj import CRS, Transformer
from shapely.geometry import shape
from shapely.ops import transform as transform_geometry
from shapely import contains_xy


_FILE_PATTERN = re.compile(r"^(pr|tasmax|tasmin)_.*_(\d{4})_.*\.nc$", re.IGNORECASE)

_HYRAS_BASE_URL = (
    "https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de"
)
_HYRAS_DATASETS = {
    "pr": "precipitation",
    "tasmax": "air_temperature_max",
    "tasmin": "air_temperature_min",
}


def download_hyras_data(
    start: int | None = None,
    end: int | None = None,
    output_folder: str | Path | None = None,
    *,
    timeout: float = 60.0,
    overwrite: bool = False,
) -> Path:
    """Download daily HYRAS NetCDF files for an inclusive year range.

    For every year from ``start`` through ``end``, the precipitation,
    maximum-temperature, and minimum-temperature files are written to
    ``output_folder``. When omitted, the range defaults to the previous two
    years through the current year.
    When no folder is supplied, a new temporary directory named ``hyras-*`` is
    created. Existing non-empty files in that folder are reused unless
    ``overwrite=True``. The returned path is the directory containing the
    files.

    Parameters
    ----------
    start:
        First calendar year to download. Defaults to two years before the
        current year.
    end:
        Last calendar year to download, inclusive. Defaults to the current
        year.
    output_folder:
        Destination directory, or ``None`` for a temporary directory.
    timeout:
        Maximum number of seconds to wait for each DWD response.
    overwrite:
        Replace files that already exist in the destination directory.
    """
    if end is None:
        end = date.today().year
    if start is None:
        start = end - 2

    try:
        start = int(start)
    except (TypeError, ValueError) as error:
        raise ValueError("start must be an integer year >= 1950") from error
    try:
        end = int(end)
    except (TypeError, ValueError) as error:
        raise ValueError("end must be an integer year >= start") from error
    if start < 1950:
        raise ValueError("start must be greater than or equal to 1950")
    if end < start:
        raise ValueError("end must be greater than or equal to start")
    if timeout <= 0:
        raise ValueError("timeout must be greater than zero")

    output = (
        Path(tempfile.mkdtemp(prefix="hyras-"))
        if output_folder is None
        else Path(output_folder).expanduser().resolve()
    )
    output.mkdir(parents=True, exist_ok=True)

    for year in range(start, end + 1):
        for variable, dataset in _HYRAS_DATASETS.items():
            filename = f"{variable}_hyras_1_{year:04d}_v6-1_de.nc"
            destination = output / filename
            if destination.is_file() and destination.stat().st_size > 0 and not overwrite:
                continue

            url = f"{_HYRAS_BASE_URL}/{dataset}/{filename}"
            temporary_path: Path | None = None
            try:
                with tempfile.NamedTemporaryFile(
                    mode="wb",
                    prefix=f".{filename}.",
                    suffix=".part",
                    dir=output,
                    delete=False,
                ) as temporary_file:
                    temporary_path = Path(temporary_file.name)
                    with urlopen(url, timeout=timeout) as response:
                        shutil.copyfileobj(response, temporary_file)
                if temporary_path.stat().st_size == 0:
                    raise OSError("DWD returned an empty response")
                temporary_path.replace(destination)
            except Exception as error:
                if temporary_path is not None:
                    temporary_path.unlink(missing_ok=True)
                raise RuntimeError(
                    f"Could not download {variable} HYRAS data for {year} from {url}"
                ) from error

    return output


def _read_subbasins(path: Path, target_crs: CRS):
    with fiona.open(path) as source:
        if not source.crs_wkt and not source.crs:
            raise ValueError(f"Subbasin shapefile has no CRS: {path}")
        source_crs = CRS.from_user_input(source.crs_wkt or source.crs)
        project = Transformer.from_crs(source_crs, target_crs, always_xy=True).transform
        features = []
        for feature in source:
            properties = dict(feature["properties"])
            subbasin = properties.get("Subbasin")
            if subbasin is None:
                raise ValueError("Subbasin shapefile must have a 'Subbasin' field")
            geometry = transform_geometry(project, shape(feature["geometry"]))
            if geometry.is_empty or not geometry.is_valid:
                raise ValueError(f"Invalid geometry for subbasin {subbasin}")
            features.append((int(subbasin), properties, geometry))
    if not features:
        raise ValueError(f"No subbasins found in {path}")
    return sorted(features, key=lambda item: item[0])


def _year_files(source_dir: Path, prefix: str, start_year: int, end_year: int):
    matches = []
    for path in source_dir.glob(f"{prefix}_*.nc"):
        match = _FILE_PATTERN.match(path.name)
        if match and match.group(1).lower() == prefix and start_year <= int(match.group(2)) <= end_year:
            matches.append((int(match.group(2)), path))
    return [path for _, path in sorted(matches)]


def _extract_variable(files, variable_name, shapefile, start_year, end_year):
    daily = {}
    for path in files:
        with Dataset(path) as dataset:
            variable = dataset.variables[variable_name]
            x = np.asarray(dataset.variables["x"][:], dtype=float)
            y = np.asarray(dataset.variables["y"][:], dtype=float)
            crs_variable = dataset.variables[variable.getncattr("grid_mapping")]
            target_crs = CRS.from_user_input(
                getattr(crs_variable, "epsg_code", None)
                or getattr(crs_variable, "crs_wkt", None)
                or getattr(crs_variable, "spatial_ref")
            )
            time_variable = dataset.variables["time"]
            dates = num2date(time_variable[:], time_variable.units,
                             calendar=getattr(time_variable, "calendar", "standard"),
                             only_use_cftime_datetimes=False,
                             only_use_python_datetimes=True)
            geometries = _read_subbasins(shapefile, target_crs)
            for subbasin, _, _ in geometries:
                daily.setdefault(subbasin, {})
            for subbasin, _, geometry in geometries:
                minx, miny, maxx, maxy = geometry.bounds
                if maxx < x.min() or minx > x.max() or maxy < y.min() or miny > y.max():
                    raise ValueError(f"Subbasin {subbasin} does not overlap {path.name}")
                columns = np.flatnonzero((x >= minx) & (x <= maxx))
                rows = np.flatnonzero((y >= miny) & (y <= maxy))
                inside = np.zeros((rows.size, columns.size), dtype=bool)
                if rows.size and columns.size:
                    xx, yy = np.meshgrid(x[columns], y[rows])
                    inside = contains_xy(geometry, xx, yy)
                if not inside.any():
                    # Small subbasins can lie between HYRAS grid centers.
                    # Leave them without a station so SWAT can use the
                    # nearest valid station assigned by the writer.
                    continue
                for index, timestamp in enumerate(dates):
                    day = date(timestamp.year, timestamp.month, timestamp.day)
                    if not (start_year <= day.year <= end_year):
                        continue
                    block = np.ma.asarray(variable[index, rows[0]:rows[-1] + 1,
                                                   columns[0]:columns[-1] + 1])
                    values = block[inside]
                    values = values.compressed() if np.ma.isMaskedArray(values) else values
                    if values.size:
                        daily[subbasin][day] = float(np.mean(values))
    return daily


def extract_subbasin_weather(
    subbasin_shapefile: str | Path,
    start_year: int | None = None,
    end_year: int | None = None,
    output_folder: str | Path | None = None,
    source_folder: str | Path | None = None,
) -> Path:
    """Write SWAT precipitation and min/max temperature series per subbasin.

    NetCDF files are selected from the packaged ``data/metero_data`` directory
    by variable prefix and year in the filename. Daily grid-cell means are
    calculated for each polygon. Subbasins containing no HYRAS grid center are
    omitted from the station lists; SWAT can then assign them the nearest
    remaining station. The returned folder is a fresh temporary directory when
    ``output_folder`` is omitted, otherwise the requested folder.
    """
    shapefile = Path(subbasin_shapefile).expanduser().resolve()
    if not shapefile.is_file():
        raise FileNotFoundError(shapefile)
    source = (Path(source_folder).expanduser().resolve() if source_folder else
              Path(__file__).resolve().parents[1] / "data" / "metero_data")
    available = []
    for prefix in ("pr", "tasmax", "tasmin"):
        years = {int(match.group(2)) for path in source.glob(f"{prefix}_*.nc")
                 if (match := _FILE_PATTERN.match(path.name)) and match.group(1).lower() == prefix}
        available.append(years)
    common_years = sorted(set.intersection(*available)) if all(available) else []
    if not common_years:
        raise FileNotFoundError(f"No matching pr/tasmax/tasmin NetCDF years found in {source}")
    start_year = min(common_years) if start_year is None else int(start_year)
    end_year = max(common_years) if end_year is None else int(end_year)
    if start_year < 1 or end_year < start_year:
        raise ValueError("Years must satisfy 1 <= start_year <= end_year")
    output = Path(tempfile.mkdtemp(prefix="swat-weather-")) if output_folder is None else Path(output_folder).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)

    precipitation_files = _year_files(source, "pr", start_year, end_year)
    maximum_files = _year_files(source, "tasmax", start_year, end_year)
    minimum_files = _year_files(source, "tasmin", start_year, end_year)
    if not precipitation_files or not maximum_files or not minimum_files:
        raise FileNotFoundError(f"Missing pr/tasmax/tasmin NetCDF files for {start_year}-{end_year} in {source}")

    with fiona.open(shapefile) as source_shape:
        shape_crs = CRS.from_user_input(source_shape.crs_wkt or source_shape.crs)
        polygons = [(int(feature["properties"]["Subbasin"]), dict(feature["properties"]),
                     shape(feature["geometry"])) for feature in source_shape]
    polygons.sort(key=lambda item: item[0])
    precip = _extract_variable(precipitation_files, "pr", shapefile, start_year, end_year)
    tmax = _extract_variable(maximum_files, "tasmax", shapefile, start_year, end_year)
    tmin = _extract_variable(minimum_files, "tasmin", shapefile, start_year, end_year)
    weather_polygons = []
    for polygon in polygons:
        subbasin = polygon[0]
        dates_by_variable = (set(precip[subbasin]), set(tmax[subbasin]),
                             set(tmin[subbasin]))
        if dates_by_variable[0] and dates_by_variable[0] == dates_by_variable[1] == dates_by_variable[2]:
            weather_polygons.append(polygon)
    if not weather_polygons:
        raise ValueError("No subbasins contain HYRAS grid cells")
    polygons = weather_polygons
    first_subbasin = polygons[0][0]
    dates = sorted(precip[first_subbasin])
    for subbasin, _, _ in polygons[1:]:
        if (set(precip[subbasin]) != set(dates) or set(tmax[subbasin]) != set(dates)
                or set(tmin[subbasin]) != set(dates)):
            raise ValueError(f"Daily climate records do not align for subbasin {subbasin}")
    if not dates:
        raise ValueError("No complete daily dates were found across the requested years")

    precipitation_rows = ["ID,NAME,LAT,LONG,ELEVATION"]
    temperature_rows = ["ID,NAME,LAT,LONG,ELEVATION"]
    for station_id, (subbasin, properties, geometry) in enumerate(polygons, 1):
        center = properties.get("Lat"), properties.get("Long_"), properties.get("Elev")
        if any(value is None for value in center):
            representative = geometry.representative_point()
            # Use centroid coordinates in WGS84; elevation is unavailable.
            source_to_wgs84 = Transformer.from_crs(shape_crs, 4326, always_xy=True).transform
            lon, lat = source_to_wgs84(representative.x, representative.y)
            elevation = 0.0
        else:
            lat, lon, elevation = map(float, center)
        p_name = f"subbasin_{subbasin}_precipitation"
        t_name = f"subbasin_{subbasin}_temperature_min_max"
        precipitation_rows.append(f"{station_id},{p_name},{lat:.4f},{lon:.4f},{float(elevation):.4f}")
        temperature_rows.append(f"{station_id},{t_name},{lat:.4f},{lon:.4f},{float(elevation):.4f}")
        pvalues = [precip[subbasin][day] for day in dates]
        high = [tmax[subbasin][day] for day in dates]
        low = [tmin[subbasin][day] for day in dates]
        (output / f"{p_name}.txt").write_text(
            dates[0].strftime("%Y%m%d") + "\n" + "\n".join(f"{value:.3f}" for value in pvalues) + "\n",
            encoding="utf-8")
        (output / f"{t_name}.txt").write_text(
            dates[0].strftime("%Y%m%d") + "\n" + "\n".join(f"{maximum:.3f},{minimum:.3f}" for maximum, minimum in zip(high, low)) + "\n",
            encoding="utf-8")
    (output / "precipitation_list.txt").write_text("\n".join(precipitation_rows) + "\n", encoding="utf-8")
    (output / "temperature_min_max_list.txt").write_text("\n".join(temperature_rows) + "\n", encoding="utf-8")
    return output
