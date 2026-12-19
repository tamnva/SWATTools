"""Write SWAT 2012 files from GIS, QSWAT lookup CSVs and QSWATRef2012.sqlite.

The bundled layout file contains field order and labels only. Model values
come from the SQLite database, GIS measurements, weather observations, or
explicitly documented neutral initial conditions; no example TxtInOut model
file is read or copied at runtime.
"""

from __future__ import annotations

import csv
import json
import math
import re
from collections import defaultdict
from datetime import datetime, timedelta
from pathlib import Path

import fiona
from pyproj import Geod

from .hru_overlay import read_lookup
from .namelist import ModelInputs
from .qswat_database import indexed_rows, load_reference, range_defaults


USER_DATA = Path(__file__).resolve().parent.parent / "data" / "user_data"
LAYOUTS = json.loads((USER_DATA / "swat2012_layouts.json").read_text(encoding="utf-8"))
# Keep this spelling identical to the temperature filename written in file.cio.
TEMPERATURE_WEATHER_FILE = "tmp1.tmp"


def swat_name(subbasin: int, hru: int = 0) -> str:
    if not (1 <= subbasin <= 99999 and 0 <= hru <= 9999):
        raise ValueError("Subbasin or HRU number exceeds SWAT filename width")
    return f"{subbasin:05d}{hru:04d}"


def save(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n", encoding="cp1252")


def number(value: object, default: float = 0.0) -> float:
    if value is None or value == "":
        return default
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Non-finite SWAT parameter: {value}")
    return result


def format_field(value: object, key: str, width: int = 16) -> str:
    if value is None:
        value = 0
    if isinstance(value, str):
        return (f"{value:<20}" if key.endswith("FILE") or key.endswith("DB")
                else f"{value:>{width}}    ")
    if float(value).is_integer():
        return f"{int(value):>{width}}    "
    return f"{float(value):>{width}.6f}    "


def fixed_real(value: object, width: int, precision: int) -> str:
    """Keep large database values inside their Fortran field (no column shifts)."""
    value = number(value)
    text = f"{value:{width}.{precision}f}"
    if len(text) > width:
        text = f"{value:{width}.{max(0, width - 7)}E}"
    if len(text) > width:
        raise ValueError(f"Value {value} exceeds a {width}-column SWAT field")
    return text


def render(kind: str, defaults: dict, overrides: dict | None = None) -> list[str]:
    """Fill a format-only SWAT layout with SQLite defaults and GIS overrides."""
    values = {**defaults, **(overrides or {})}
    lines = []
    for line in LAYOUTS[kind]:
        match = re.match(r"\{\{([A-Z][A-Z0-9_]*)\}\}    (\|.*)", line)
        if match:
            key, comment = match.groups()
            lines.append(format_field(values.get(key, 0), key,
                                      width={"rte": 14, "sep": 13}.get(kind, 16)) + comment)
        else:
            lines.append(line)
    return lines


def station_list(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        result = [{"id": row["ID"], "name": row["NAME"],
                   "lat": float(row["LAT"]), "lon": float(row["LONG"]),
                   "elev": float(row["ELEVATION"])} for row in csv.DictReader(handle)]
    if not result or len({row["id"] for row in result}) != len(result):
        raise ValueError(f"Empty or duplicate weather station list: {path}")
    return result


def daily_series(path: Path, columns: int) -> tuple[datetime, list[tuple[float, ...]]]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines() if line.strip()]
    start = datetime.strptime(lines[0], "%Y%m%d")
    data = [tuple(float(item) for item in line.split(",")) for line in lines[1:]]
    if not data or any(len(row) != columns for row in data):
        raise ValueError(f"Malformed weather data: {path}")
    return start, data


def write_weather(precipitation_list: Path, temperature_list: Path,
                  climate_dir: Path, output: Path) -> tuple[list[dict], list[dict], datetime, datetime, list[tuple[float, float, float]]]:
    precip = station_list(precipitation_list)
    temp = station_list(temperature_list)
    date_start = None
    day_count = None
    for stations, columns, name in ((precip, 1, "pcp1.pcp"),
                                    (temp, 2, TEMPERATURE_WEATHER_FILE)):
        all_series = []
        for item in stations:
            start, series = daily_series(climate_dir / (item["name"] + ".txt"), columns)
            if date_start is None:
                date_start, day_count = start, len(series)
            if start != date_start or len(series) != day_count:
                raise ValueError("Weather series must share start date and length")
            all_series.append(series)
        width = 5 * columns
        lines = ["Station  " + ",".join(row["name"] for row in stations) + ",",
                 "Lati    " + "".join(f"{row['lat']:{width}.1f}" for row in stations),
                 "Long    " + "".join(f"{row['lon']:{width}.1f}" for row in stations),
                 "Elev    " + "".join(f"{row['elev']:{width}.0f}" for row in stations)]
        for offset in range(day_count):
            date = date_start + timedelta(days=offset)
            values = "".join(format(value, "05.1f")
                             for series in all_series for value in series[offset])
            lines.append(f"{date.year:04d}{date.timetuple().tm_yday:03d}" + values)
        save(output / name, lines)
    p_start, p_data = daily_series(climate_dir / (precip[0]["name"] + ".txt"), 1)
    t_start, t_data = daily_series(climate_dir / (temp[0]["name"] + ".txt"), 2)
    climate = [(p[0], t[0], t[1]) for p, t in zip(p_data, t_data)]
    return precip, temp, date_start, date_start + timedelta(days=day_count - 1), climate


def nearest_station(lat: float, lon: float, stations: list[dict]) -> int:
    geod = Geod(ellps="WGS84")
    return min(range(len(stations)),
               key=lambda i: geod.inv(lon, lat, stations[i]["lon"], stations[i]["lat"])[2]) + 1


def load_features(path: Path) -> dict[int, dict]:
    with fiona.open(path) as source:
        return {int(item["properties"]["Subbasin"]): dict(item["properties"]) for item in source}


def load_hrus(path: Path, land_lookup: dict[int, str], soil_lookup: dict[int, str]) -> dict[int, list[dict]]:
    grouped = defaultdict(list)
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            land, soil = int(row["LANDUSE"]), int(row["SOIL"])
            if land not in land_lookup or soil not in soil_lookup:
                raise ValueError(f"HRU has unmapped land use or soil ID: {row['HRU_ID']}")
            if row["LUSE_CODE"] != land_lookup[land] or row["SOIL_NAME"] != soil_lookup[soil]:
                raise ValueError(f"HRU lookup and overlay disagree: {row['HRU_ID']}")
            grouped[int(row["Subbasin"])].append(row)
    return dict(grouped)


def fig_command(command: str, *numbers: int) -> str:
    return f"{command:<14}{numbers[0]:>2}" + "".join(f"{value:>6}" for value in numbers[1:])


def write_figure(output: Path, downstream: dict[int, int],
                 reservoir_ids: dict[int, int] | None = None) -> None:
    reservoir_ids = reservoir_ids or {}
    upstream = {number: [] for number in downstream}
    outlets = [number for number, target in downstream.items() if target == 0]
    if len(outlets) != 1:
        raise ValueError("Routing must have exactly one outlet")
    for number, target in downstream.items():
        if target:
            if target not in upstream or target == number:
                raise ValueError("Invalid downstream subbasin")
            upstream[target].append(number)
    lines = []
    for number in sorted(downstream):
        lines.extend((fig_command("subbasin", 1, number, number).ljust(58) + f"Subbasin: {number}",
                      f"          {swat_name(number)}.sub"))
    next_node = max(downstream)
    visited = set()

    def route(number: int) -> int:
        nonlocal next_node
        if number in visited:
            raise ValueError("Routing cycle")
        visited.add(number)
        sources = [number] + [route(child) for child in sorted(upstream[number])]
        current = sources[0]
        for other in sources[1:]:
            next_node += 1
            lines.append(fig_command("add", 5, next_node, current, other))
            current = next_node
        next_node += 1
        lines.extend((fig_command("route", 2, next_node, number, current),
                      f"          {swat_name(number)}.rte{swat_name(number)}.swq"))
        if number in reservoir_ids:
            reach_outflow = next_node
            next_node += 1
            lines.extend((fig_command("routres", 3, next_node, reservoir_ids[number], reach_outflow),
                          f"          {swat_name(number)}.res"))
        return next_node

    outlet_node = route(outlets[0])
    if visited != set(downstream):
        raise ValueError("Disconnected reach")
    lines.extend((fig_command("saveconc", 14, outlet_node, 1, 0),
                  "          watout.dat", fig_command("finish", 0)))
    save(output / "fig.fig", lines)


def write_soil(path: Path, row: dict, title: str) -> None:
    count = int(row["NLAYERS"])
    if not 1 <= count <= 10:
        raise ValueError(f"Invalid soil layer count for {row['SNAM']}: {count}")
    lines = [title, f" Soil Name: {row['SNAM']}", f" Soil Hydrologic Group: {row['HYDGRP']}",
             f" Maximum rooting depth(mm) : {number(row['SOL_ZMX']):.2f}",
             f" Porosity fraction from which anions are excluded: {number(row['ANION_EXCL']):.3f}",
             f" Crack volume potential of soil: {number(row['SOL_CRK']):.3f}",
             f" Texture 1                : {row.get('TEXTURE') or 'not_available'}"]
    labels = (("Depth                [mm]", "SOL_Z"),
              ("Bulk Density Moist [g/cc]", "SOL_BD"),
              ("Ave. AW Incl. Rock Frag  ", "SOL_AWC"),
              ("Ksat. (est.)      [mm/hr]", "SOL_K"),
              ("Organic Carbon [weight %]", "SOL_CBN"),
              ("Clay           [weight %]", "CLAY"),
              ("Silt           [weight %]", "SILT"),
              ("Sand           [weight %]", "SAND"),
              ("Rock Fragments   [vol. %]", "ROCK"),
              ("Soil Albedo (Moist)      ", "SOL_ALB"),
              ("Erosion K                ", "USLE_K"),
              ("Salinity (EC, Form 5)    ", "SOL_EC"),
              ("Soil pH                  ", "SOL_PH"),
              ("Soil CACO3               ", "SOL_CAL"))
    for label, field in labels:
        values = "".join(f"{number(row.get(f'{field}{i}')):12.3f}" for i in range(1, count + 1))
        # readsol uses (27x, 15f12.2): the first value starts at column 28.
        lines.append(f" {label}:{values}")
    lines.append(" ")
    save(path, lines)


def write_crop_database(output: Path, rows: list[dict]) -> None:
    groups = (("BIO_E", "HVSTI", "BLAI", "FRGRW1", "LAIMX1", "FRGRW2", "LAIMX2", "DLAI", "CHTMX", "RDMX"),
              ("T_OPT", "T_BASE", "CNYLD", "CPYLD", "BN1", "BN2", "BN3", "BP1", "BP2", "BP3"),
              ("WSYF", "USLE_C", "GSI", "VPDFR", "FRGMAX", "WAVP", "CO2HI", "BIOEHI", "RSDCO_PL", "ALAI_MIN"))
    lines = []
    for row in sorted(rows, key=lambda item: int(item["ICNUM"])):
        lines.append(f"{int(row['ICNUM']):>4} {row['CPNM']:<5}{int(row['IDC']):>4}")
        for group in groups:
            lines.append("".join(f"{number(row.get(key)):>11.4f}" for key in group))
        # readplant's final record is (f8.3, i5, 5f8.3), not list-directed.
        lines.append(fixed_real(row.get("BIO_LEAF"), 8, 3)
                     + f"{int(number(row.get('MAT_YRS'))):5d}"
                     + "".join(fixed_real(row.get(key), 8, 3) for key in
                               ("BMX_TREES", "EXT_COEF", "BM_DIEOFF", "RSR1", "RSR2")))
    save(output / "plant.dat", lines)


def write_aux_databases(output: Path, data: dict) -> None:
    lines = []
    for row in sorted(data["urban"], key=lambda item: int(item["IUNUM"])):
        lines.append(f"{int(row['IUNUM']):>3} {str(row['URBNAME'])[:4]:<4}"
                     f"{str(row['URBFLNM'])[:56]:>56}"
                     + fixed_real(row['FIMP'], 8, 3) + fixed_real(row['FCIMP'], 8, 3))
        lines.append("    " + "".join(fixed_real(row[key], 8, 3) for key in
                             ("CURBDEN", "URBCOEF", "DIRTMX", "THALF", "TNCONC",
                              "TPCONC", "TNO3CONC")) + fixed_real(row['URBCN2'], 6, 1))
    save(output / "urban.dat", lines)
    lines = []
    for row in sorted(data["fert"], key=lambda item: int(item["IFNUM"])):
        lines.append(f"{int(row['IFNUM']):4d} {str(row['FERTNM'])[:8]:>8}"
                     + "".join(fixed_real(row[key], 8, 3) for key in
                               ("FMINN", "FMINP", "FORGN", "FORGP", "FNH3N",
                                "BACTPDB"))
                     + fixed_real(row['BACTLPDB'], 11, 0) + fixed_real(row['BACTKDDB'], 11, 0))
    save(output / "fert.dat", lines)
    lines = []
    for row in sorted(data["till"], key=lambda item: int(item["ITNUM"])):
        lines.append(f"{int(row['ITNUM']):4d}   {str(row['TILLNM'])[:8]:<8}"
                     + "".join("        " + fixed_real(row[key], 8, 3)
                               for key in ("EFTMIX", "DEPTIL", "RRNS")))
    save(output / "till.dat", lines)
    lines = []
    for row in sorted(data["pest"], key=lambda item: int(item["IPNUM"])):
        lines.append(f"{int(row['IPNUM']):3d}{str(row['PNAME'])[:16]:>17}"
                     + "".join(fixed_real(row[key], width, precision) for key, width, precision in
                               (("SKOC", 10, 1), ("WOF", 5, 2), ("HLIFE_F", 8, 1),
                                ("HLIFE_S", 8, 1), ("AP_EF", 5, 2), ("WSOL", 11, 3))))
    save(output / "pest.dat", lines)


def write_management(path: Path, land: dict, soil: dict, schedules: list[dict], title: str,
                     urban: bool = False) -> None:
    group = str(soil["HYDGRP"]).strip().upper()
    if group not in "ABCD":
        raise ValueError(f"Unsupported soil hydrologic group: {group}")
    lines = [title,
             f"{0:>16}    | NMGT:Management code",
             "Initial Plant Growth Parameters",
             f"{0:>16}    | IGRO: Land cover status: 0-none growing; 1-growing",
             f"{0:>16}    | PLANT_ID: Land cover ID number (IGRO = 1)",
             f"{0:>16.2f}    | LAI_INIT: Initial leaf area index",
             f"{0:>16.2f}    | BIO_INIT: Initial biomass (kg/ha)",
             f"{0:>16.2f}    | PHU_PLT: heat units to maturity",
             "General Management Parameters",
             f"{0.2:>16.2f}    | BIOMIX: Biological mixing efficiency",
             f"{number(land[f'CN2{group}']):>16.2f}    | CN2: Initial SCS CN II value",
             f"{1:>16.2f}    | USLE_P: USLE support practice factor",
             f"{0:>16.2f}    | BIO_MIN: Minimum biomass for grazing",
             f"{0:>16.3f}    | FILTERW: filter strip width",
             "Urban Management Parameters",
             f"{2 if urban else 0:>16}    | IURBAN: urban simulation code",
             f"{int(land['IUNUM']) if urban else 0:>16}    | URBLU: urban land type",
             "Irrigation Management Parameters",
             f"{0:>16}    | IRRSC: irrigation code",
             f"{0:>16}    | IRRNO: irrigation source location",
             f"{0:>16.3f}    | FLOWMIN: min in-stream flow",
             f"{0:>16.3f}    | DIVMAX: max irrigation diversion",
             f"{0:>16.3f}    | FLOWFR: fraction of flow",
             "Tile Drain Management Parameters",
             f"{0:>16.3f}    | DDRAIN: depth to subsurface tile drain",
             f"{0:>16.3f}    | TDRAIN: time to drain soil",
             f"{0:>16.3f}    | GDRAIN: drain tile lag time",
             "Management Operations:",
             f"{1:>16}    | NROT: number of years of rotation",
             "Operation Schedule:"]
    for operation in schedules:
        lines.append(_management_operation_line(operation, land))
    lines.append(f"{17:>18}")
    save(path, lines)


def _management_operation_line(operation: dict, land: dict) -> str:
    """Render one SWAT 2012 management operation from an OpSchedules row.

    SWAT uses a fixed-column operation record: HUSC, MGT_OP, followed by up to
    nine operation-specific fields.  Keeping the column positions here lets
    the writer consume QSWAT's full OpSchedules table, including operation 11
    (auto fertilization), instead of silently dropping database parameters.
    """
    try:
        op = int(operation["MGT_OP"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"Invalid SQLite management operation for {land.get('CPNM', land.get('URBNAME'))}") from error

    # The bundled and QSWAT reference databases use operations 1-14.  Op 15
    # is accepted as well because SWAT 2012 documents continuous pesticides.
    if op not in range(1, 16):
        raise ValueError(f"Unsupported SQLite management operation {op} for {land.get('CPNM', land.get('URBNAME'))}")

    # (start column, width, integer-or-real) for mgt1 ... mgt9.  Columns are
    # zero-based and correspond to the SWAT 2012 .mgt fixed-width format.
    slots = ((19, 4, "int"), (24, 3, "int"), (28, 2, "int"),
             (31, 12, "real5"), (44, 6, "real2"), (51, 11, "real5"),
             (63, 4, "real2"), (68, 6, "real2"), (75, 5, "real2"))
    fields: list[object | None] = [None] * 9

    def set_field(index: int, name: str) -> None:
        fields[index - 1] = operation.get(name)

    if op == 1:  # planting / beginning of growing season
        for index, name in ((1, "PLANT_ID"), (3, "CURYR_MAT"), (4, "HEATUNITS"),
                            (5, "LAI_INIT"), (6, "BIO_INIT"), (7, "HI_TARG"),
                            (8, "BIO_TARG"), (9, "CNOP")):
            set_field(index, name)
    elif op == 2:  # irrigation
        set_field(4, "IRR_AMT")
    elif op == 3:  # fertilizer application
        for index, name in ((1, "FERT_ID"), (4, "FRT_KG"), (5, "FRT_SURFACE")):
            set_field(index, name)
    elif op == 4:  # pesticide application
        for index, name in ((1, "PEST_ID"), (4, "PST_KG"), (5, "PST_DEP")):
            set_field(index, name)
    elif op == 5:  # harvest and kill
        for index, name in ((4, "CNOP"), (5, "HI_OVR"), (6, "FRAC_HARVK")):
            set_field(index, name)
    elif op == 6:  # tillage
        for index, name in ((1, "TILLAGE_ID"), (4, "CNOP")):
            set_field(index, name)
    elif op == 7:  # harvest only
        for index, name in ((3, "IHV_GBM"), (4, "HARVEFF"), (5, "HI_OVR")):
            set_field(index, name)
    elif op == 8:  # kill / end of growing season
        pass
    elif op == 9:  # grazing
        for index, name in ((1, "GRZ_DAYS"), (2, "MANURE_ID"), (4, "BIO_EAT"),
                            (5, "BIO_TRMP"), (6, "MANURE_KG")):
            set_field(index, name)
    elif op == 10:  # auto irrigation initialization
        for index, name in ((1, "WSTRS_ID"), (2, "IRR_SCA"), (3, "IRR_NOA"),
                            (4, "AUTO_WSTRS"), (5, "IRR_SALT"), (6, "IRR_EFM"),
                            (7, "IRR_SQ")):
            set_field(index, name)
    elif op == 11:  # auto fertilization initialization
        for index, name in ((1, "AFERT_ID"), (4, "AUTO_NSTRS"), (5, "AUTO_NAPP"),
                            (6, "AUTO_NYR"), (7, "AUTO_EFF"), (8, "AFRT_SURFACE")):
            set_field(index, name)
    elif op == 12:  # street sweeping
        for index, name in ((4, "SWEEPEFF"), (5, "FR_CURB")):
            set_field(index, name)
    elif op == 13:  # release / impound
        set_field(1, "IMP_TRIG")
    elif op == 14:  # continuous fertilization
        for index, name in ((1, "FERT_DAYS"), (2, "CFRT_ID"), (3, "IFRT_FREQ"),
                            (4, "CFRT_KG")):
            set_field(index, name)
    elif op == 15:  # continuous pesticide (supported by newer SWAT 2012 builds)
        for index, name in ((1, "CPST_ID"), (2, "PEST_DAYS"), (3, "IPEST_FREQ"),
                            (4, "CPST_KG")):
            set_field(index, name)

    chars = [" "] * 80
    chars[7:15] = f"{number(operation.get('HUSC')):8.3f}"
    chars[16:18] = f"{op:2d}"
    for value, (start, width, kind) in zip(fields, slots):
        if value is None or value == "":
            continue
        if kind == "int":
            text = f"{int(number(value)):>{width}d}"
        else:
            precision = 5 if kind == "real5" else 2
            text = f"{number(value):>{width}.{precision}f}"
        if len(text) > width:
            raise ValueError(f"Management value {value!r} does not fit mgt field width {width}")
        chars[start:start + width] = text
    return "".join(chars).rstrip()


def write_generator(path: Path, sub: dict, start: datetime,
                    climate: list[tuple[float, float, float]]) -> None:
    """Estimate local monthly WGN statistics from measured precipitation/temp.

    Solar, dew point, and wind are not supplied and remain explicitly neutral
    placeholders; these must be replaced for physically defensible simulation.
    """
    bins = defaultdict(list)
    for day, triple in enumerate(climate):
        month = (start + timedelta(days=day)).month
        bins[month].append(triple)
    def mean(vals):
        return sum(vals) / len(vals) if vals else 0.0
    def sd(vals):
        avg = mean(vals)
        return math.sqrt(mean([(v - avg) ** 2 for v in vals]))
    fields = [[] for _ in range(14)]
    for month in range(1, 13):
        rows = bins[month]
        rain = [max(0.0, x[0]) for x in rows]
        highs = [x[1] for x in rows]
        lows = [x[2] for x in rows]
        wet = [v for v in rain if v > 0]
        wet_before = [rain[i] > 0 for i in range(len(rain) - 1)]
        wet_next = [rain[i + 1] > 0 for i in range(len(rain) - 1)]
        fields[0].append(mean(highs)); fields[1].append(mean(lows))
        fields[2].append(sd(highs)); fields[3].append(sd(lows))
        fields[4].append(mean(rain) * 30.44); fields[5].append(sd(wet))
        fields[6].append(0.0)
        fields[7].append(sum(b for a, b in zip(wet_before, wet_next) if not a) / max(1, sum(not a for a in wet_before)))
        fields[8].append(sum(b for a, b in zip(wet_before, wet_next) if a) / max(1, sum(a for a in wet_before)))
        fields[9].append(mean(wet))
        fields[10].append(max(rain) if rain else 0.0)
        fields[11].append(15.0); fields[12].append(mean(lows)); fields[13].append(2.0)
    lines = [f" .Wgn file Subbasin: {sub['Subbasin']} STATION NAME: derived from observations",
             f"  LATITUDE = {sub['Lat']:6.2f} LONGITUDE = {sub['Long_']:7.2f}",
             f"  ELEV [m] = {sub['Elev']:6.2f}",
             f"  RAIN_YRS = {len(climate) / 365.25:6.2f}"]
    lines += ["".join(f"{value:6.2f}" for value in row) for row in fields]
    save(path, lines)


def write_txtinout(inputs: ModelInputs, gis: Path, output: Path) -> dict:
    """Generate all model files without reading the example TxtInOut folder."""
    subs = load_features(gis / "subs1.shp")
    reaches = load_features(gis / "riv1.shp")
    land_lookup = read_lookup(inputs.landuse_lookup, "LANDUSE_ID", "SWAT_CODE")
    soil_lookup = read_lookup(inputs.soil_lookup, "SOIL_ID", "SNAM")
    hrus = load_hrus(gis / "hrus.csv", land_lookup, soil_lookup)
    if not subs or subs.keys() != reaches.keys() or subs.keys() != hrus.keys():
        raise ValueError("Subbasin, reach and HRU IDs do not agree")
    reservoirs = {reservoir.reach: reservoir for reservoir in inputs.reservoirs}
    if len(reservoirs) != len(inputs.reservoirs):
        raise ValueError("Only one reservoir is supported per reach.")
    if unknown_reaches := reservoirs.keys() - reaches.keys():
        raise ValueError(f"Reservoir reaches not found in the delineation: {sorted(unknown_reaches)}")
    data = load_reference(inputs.qswat_database,
                          {row["SOIL_NAME"] for group in hrus.values() for row in group})
    soils = indexed_rows(data["usersoil"], "SNAM")
    crops = indexed_rows(data["crop"], "CPNM")
    urbans = indexed_rows(data["urban"], "URBNAME")
    for group in hrus.values():
        for row in group:
            if row["SOIL_NAME"] not in soils:
                raise ValueError(f"Soil lookup name absent from SQLite usersoil: {row['SOIL_NAME']}")
            if row["LUSE_CODE"] not in crops and row["LUSE_CODE"] not in urbans:
                raise ValueError(f"Land-use SWAT code absent from SQLite crop/urban: {row['LUSE_CODE']}")
    defaults = {kind: range_defaults(data.get(table, [])) for kind, table in
                (("cio", "ciorng"), ("bsn", "bsnrng"), ("sub", "subrng"),
                 ("rte", "rterng"), ("hru", "hrurng"), ("gw", "gwrng"),
                 ("swq", "swqrng"), ("pnd", "pndrng"), ("wwq", "wwqrng"),
                 ("sep", "seprng"), ("septwq", "septwqrng"))}
    output.mkdir(parents=True, exist_ok=False)
    pcp, tmp, start, end, _ = write_weather(inputs.precipitation_station_list,
                                            inputs.temperature_station_list,
                                            inputs.climate_data_dir, output)
    write_crop_database(output, data["crop"])
    write_aux_databases(output, data)
    save(output / "cst.cst", [])
    # readatmodep skips five headers, then reads one annual record per subbasin.
    save(output / "ATMO.ATM", render("atm", {})[:5]
         + ["".join(f"{0:10.3f}" for _ in range(4)) for _ in subs])
    save(output / "basins.wwq", render("wwq", defaults["wwq"]))
    save(output / "septwq.dat", render("septwq", defaults["septwq"]))
    save(output / "basins.bsn", render("bsn", defaults["bsn"], {"WWQFILE": "basins.wwq"}))
    cio = render("cio", defaults["cio"],
                 {"NBYR": end.year - start.year + 1, "IYR": start.year,
                  "IDAF": start.timetuple().tm_yday, "IDAL": end.timetuple().tm_yday,
                  "PCPSIM": 1, "TMPSIM": 1, "WINDSIM": 2,
                  "NRGAGE": 1, "NRTOT": len(pcp),
                  "NRGFIL": len(pcp), "NTGAGE": 1, "NTTOT": len(tmp),
                  "NTGFIL": len(tmp), "NYSKIP": 1, "IPRINT": 1,
                  # Disable optional output files; SWAT2012 still creates
                  # standard output.hru/sub/std files during the run.
                  "ILOG": 0, "IPRP": 0, "IPHR": 0, "ISTO": 0,
                  "ISOL": 0, "IA_B": 0, "IHUMUS": 0, "ITEMP": 0,
                  "ISNOW": 0, "IMGT": 0, "IWTR": 0,
                  "FCSTYR": 0, "FCSTDAY": 0, "FCSTCYCLES": 0,
                  "FCSTFILE": "", "BSNFILE": "basins.bsn",
                  "PLANTDB": "plant.dat", "TILLDB": "till.dat",
                  "PESTDB": "pest.dat", "FERTDB": "fert.dat",
                  "URBANDB": "urban.dat"})
    cio[3] = "Generated by Python SWAT setup"
    # IPDHRU=0 in every slot prints all HRUs. Select the first modeled HRU
    # in each subbasin (up to SWAT2012's 20-slot limit) for compact daily output.
    printed_hrus = []
    next_hru = 1
    for number in sorted(hrus):
        if len(printed_hrus) < 20:
            printed_hrus.append(next_hru)
        next_hru += len(hrus[number])
    printed_hrus.extend([0] * (20 - len(printed_hrus)))
    cio[cio.index("HRU data to be printed:") + 1] = "".join(
        f"{number:4d}" for number in printed_hrus)
    save(output / "file.cio", cio)
    downstream = {number: int(row["SubbasinR"]) for number, row in reaches.items()}
    reservoir_ids = {reach: index for index, reach in enumerate(sorted(reservoirs), 1)}
    for reach, reservoir in reservoirs.items():
        save(output / f"{swat_name(reach)}.res", reservoir.input_lines(start.year))
    write_figure(output, downstream, reservoir_ids)
    schedules = defaultdict(list)
    for row in data["OpSchedules"]:
        schedules[str(row["LANDUSE"]).strip()].append(row)
    assignments = {}
    for number in sorted(subs):
        sub, reach = subs[number], reaches[number]
        prefix = swat_name(number)
        pcp_index = nearest_station(sub["Lat"], sub["Long_"], pcp)
        tmp_index = nearest_station(sub["Lat"], sub["Long_"], tmp)
        assignments[number] = {"pcp": pcp_index, "tmp": tmp_index}
        sub_lines = render("sub", defaults["sub"],
                           {"SUB_KM": sub["Area"] / 100,
                            "LATITUDE": sub["Lat"], "ELEV": sub["Elev"],
                            "IRGAGE": pcp_index, "ITGAGE": tmp_index,
                            "WGNFILE": f"{prefix}.wgn", "CH_L1": sub["Len1"] / 1000,
                            "CH_S1": sub["Slo1"] / 100, "CH_W1": sub["Wid1"],
                            "PNDFILE": f"{prefix}.pnd", "WUSFILE": f"{prefix}.wus",
                            "HRUTOT": len(hrus[number])})
        sub_lines[0] = f" .sub file Subbasin: {number} generated from GIS and QSWATRef2012.sqlite"
        link = sub_lines.index("{HRU_LINKS}")
        links = []
        for index, row in enumerate(hrus[number], 1):
            hru_prefix = swat_name(number, index)
            links.append(f"{hru_prefix}.hru{hru_prefix}.mgt{hru_prefix}.sol"
                         f"{hru_prefix}.chm {hru_prefix}.gw             {hru_prefix}.sep")
        sub_lines[link:link + 1] = links
        save(output / f"{prefix}.sub", sub_lines)
        rte = render("rte", defaults["rte"],
                     {"CHW2": reach["Wid2"], "CHD": reach["Dep2"],
                      "CH_S2": reach["Slo2"] / 100, "CH_L2": reach["Len2"] / 1000,
                      "CH_WDR": reach["Wid2"] / reach["Dep2"]})
        rte[0] = f" .rte file Subbasin: {number} generated from GIS and QSWATRef2012.sqlite"
        for line_index, line in enumerate(rte):
            if "| HRU_SALT" in line:
                comment = line[line.index("|"):]
                values = "".join(f"{float(defaults['rte'].get(f'HRU_SALT{i}', 1)):6.2f}"
                                 for i in range(1, 13))
                rte[line_index] = values + comment
        save(output / f"{prefix}.rte", rte)
        for kind in ("swq", "pnd", "wus"):
            lines = render(kind, defaults.get(kind, {}))
            lines[0] = f" .{kind} file Subbasin: {number} generated by Python SWAT setup"
            if kind == "pnd":
                lines = [line.replace("{LID_FILE}", f"{prefix}.lid") for line in lines]
            save(output / f"{prefix}.{kind}", lines)
        p_start, p_series = daily_series(inputs.climate_data_dir / (pcp[pcp_index - 1]["name"] + ".txt"), 1)
        t_start, t_series = daily_series(inputs.climate_data_dir / (tmp[tmp_index - 1]["name"] + ".txt"), 2)
        if p_start != t_start or len(p_series) != len(t_series):
            raise ValueError("Precipitation and temperature station series do not align")
        write_generator(output / f"{prefix}.wgn", sub, p_start,
                        [(p[0], t[0], t[1]) for p, t in zip(p_series, t_series)])
        total_area = sum(float(row["AREA_HA"]) for row in hrus[number])
        for index, row in enumerate(hrus[number], 1):
            hru_prefix = swat_name(number, index)
            soil = soils[row["SOIL_NAME"]]
            code = row["LUSE_CODE"]
            crop = crops.get(code)
            urban = urbans.get(code)
            land = crop if crop is not None else urban
            slope_label = (f"0-{inputs.slope_threshold_percent:g}" if int(row["SLOPECLS"]) == 1
                           else f"{inputs.slope_threshold_percent:g}-9999")
            title = (f"Watershed HRU:{row['HRU_ID']} Subbasin:{number} HRU:{index} "
                     f"Luse:{code} Soil:{row['SOIL_NAME']} Slope:{slope_label}")
            hru_lines = render("hru", defaults["hru"],
                               {"HRU_FR": float(row["AREA_HA"]) / total_area,
                                "SLSUBBSN": sub["Sll"],
                                "HRU_SLP": float(row["MEAN_SLOPE"]) / 100,
                                "OV_N": land["OV_N"]})
            hru_lines[0] = f" .hru file {title}"
            save(output / f"{hru_prefix}.hru", hru_lines)
            write_soil(output / f"{hru_prefix}.sol", soil, f" .Sol file {title}")
            schedule_name = str(land.get("OpSchedule") or code)
            write_management(output / f"{hru_prefix}.mgt", land, soil,
                             schedules.get(schedule_name, []) if crop else [],
                             f" .mgt file {title}", urban=crop is None)
            gw_lines = render("gw", defaults["gw"])
            gw_lines[0] = f" .gw file {title}"
            save(output / f"{hru_prefix}.gw", gw_lines)
            chm_lines = render("chm", {})
            chm_lines[0] = f" .chm file {title}"
            save(output / f"{hru_prefix}.chm", chm_lines)
            sep_lines = render("sep", defaults["sep"])
            sep_lines[0] = f" .sep file {title}"
            save(output / f"{hru_prefix}.sep", sep_lines)
    return {"subbasins": len(subs), "modeled_hrus": sum(map(len, hrus.values())),
            "reservoir_ids_by_reach": reservoir_ids,
            "weather_start": start.date().isoformat(), "weather_end": end.date().isoformat(),
            "source_database": str(inputs.qswat_database),
            "soil_source_table": "usersoil", "landuse_source_table": "crop",
            "soil_records": {name: {"OBJECTID": row["OBJECTID"], "NLAYERS": row["NLAYERS"]}
                             for name, row in soils.items()},
            "landuse_records": {**{code: {"table": "crop", "ICNUM": row["ICNUM"]}
                                   for code, row in crops.items()
                                   if any(hru["LUSE_CODE"] == code for group in hrus.values() for hru in group)},
                                **{code: {"table": "urban", "IUNUM": row["IUNUM"]}
                                   for code, row in urbans.items()
                                   if any(hru["LUSE_CODE"] == code for group in hrus.values() for hru in group)}},
            "precipitation_temperature_gages": assignments,
            "limitations": ["Solar, dew point and wind generator values are placeholders until local observations are supplied",
                            "Hydrologic parameters are SQLite defaults and require calibration"]}
