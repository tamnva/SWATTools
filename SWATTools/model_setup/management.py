"""Read and write SWAT2012 fixed-column HRU rotations and dated practices."""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import date
from difflib import SequenceMatcher
import math

from .management_catalog import CHOICES, DATABASE, DEFAULTS, MGT, OPS, REMOVALS, SETTINGS
from .water_management import PointSource, Transfer, WaterUse

# Zero-based start, field width, decimal places (None = integer).
# readmgt.f90 and readops.f90 FORMAT 5200. Blank numeric fields read as zero.
_MGT = ((19, 4, None), (24, 3, None), (28, 2, None), (31, 12, 5), (44, 6, 2),
        (51, 11, 5), (63, 4, 2), (68, 6, 2), (75, 5, 2), (80, 12, None))
_OPS = ((19, 4, None), (24, 3, None), (28, 6, 2), (35, 12, 5), (48, 6, 2),
        (55, 11, 5), (67, 8, 2), (76, 6, 2), *((83 + i * 5, 5, 2) for i in range(15)))
INTEGERS = set(CHOICES) | set(DATABASE) | {
    "NMGT", "IRRNO", "CURYR_MAT", "IRR_NO", "IRR_NOA", "GRZ_DAYS", "IRR_DAYMIN",
    "FERT_DAYS", "IFRT_FREQ", "PEST_DAYS", "IPEST_FREQ", "NDAYS_MON", "SALT_FLAG",
    "YEAR", "MONTH", "DAY", "MGT_OP",
}
FRACTIONS = {
    "POT_FR", "FLD_FR", "RIP_FR",
    "BIOMIX", "USLE_P", "FLOWFR", "IRR_EFM", "IRR_SQ", "FRT_SURFACE", "FRAC_HARVK",
    "HARVEFF", "HI_RSD", "IRR_EFF", "IRR_ASQ", "AUTO_NSTRS", "AFRT_SURFACE", "SWEEPEFF",
    "FR_CURB", "BURN_FRLB", "TERR_P", "CONT_P", "STRIP_P", "STRIP_C", "FILTER_CON", "FILTER_CH",
}
POSITIVE = {"NDAYS_MON", "GRZ_DAYS", "FERT_DAYS", "IFRT_FREQ", "PEST_DAYS", "IPEST_FREQ",
            "TERR_SL", "CONT_CN", "FIRE_CN", "STRIP_CN", "STRIP_N", "GWATW"}


@dataclass(frozen=True)
class ManagementPlan:
    """Replace only the selected sections. [] explicitly removes dated practices."""

    targets: list[str]
    settings: dict = field(default_factory=dict)
    rotation: list[list[dict]] | None = None
    practices: list[dict] | None = None
    # In a multi-HRU scenario, propagate differences, not the template's calibration.
    edit_template: str | None = None

    def __post_init__(self):
        if not isinstance(self.targets, list) or not self.targets or not all(isinstance(t, str) for t in self.targets):
            raise ValueError("Select one or more management files.")
        if self.edit_template is not None and self.edit_template not in self.targets:
            raise ValueError("The template must be one of the selected HRUs.")
        if not isinstance(self.settings, dict) or set(self.settings) - set(SETTINGS):
            raise ValueError("Unknown management header setting.")
        if not self.settings and self.rotation is None and self.practices is None:
            raise ValueError("Choose a setting, a rotation or a dated practice to change.")
        for key, value in self.settings.items():
            numeric(key, value)
        if self.rotation is not None:
            rotation_lines(self.rotation)
        if self.practices is not None:
            practice_lines(self.practices)


Assignment = ManagementPlan | WaterUse | Transfer | PointSource


def load_assignment(row: dict) -> Assignment:
    if not isinstance(row, dict):
        raise ValueError("Expected a management assignment.")
    for key, cls in (("targets", ManagementPlan), ("variable", WaterUse),
                     ("source_type", Transfer), ("frequency", PointSource)):
        if key in row:
            return cls(**row)
    raise ValueError("Unknown management assignment.")


def numeric(key: str, raw: object) -> float | int:
    try:
        value = float(raw)
    except (ValueError, TypeError, OverflowError) as error:
        raise ValueError(f"{key} must be a number.") from error
    if not math.isfinite(value) or (key != "DIVMAX" and value < 0):
        raise ValueError(f"Invalid {key}: {raw}")
    if key in INTEGERS and (not value.is_integer() or value > 2147483647):
        raise ValueError(f"{key} must be a whole number in range.")
    if key in CHOICES and value not in CHOICES[key]:
        raise ValueError(f"Invalid {key} choice: {raw}")
    if key in POSITIVE and not value:
        raise ValueError(f"{key} must be positive.")
    if key in FRACTIONS and value > 1:
        raise ValueError(f"{key} must be a fraction from 0 to 1.")
    if (key in REMOVALS or key.endswith("_CN") or key in ("CN2", "CNOP")) and value > 100:
        raise ValueError(f"{key} cannot exceed 100.")
    if key == "SALT_FLAG" and value > 10:
        raise ValueError("At most 10 salt constituents are supported.")
    return int(value) if key in INTEGERS else value


def _format(key: str, raw: object, width: int, precision: int | None) -> str:
    value = numeric(key, raw)
    if precision is None:
        text = str(int(value))
    else:
        text = f"{value:.{precision}f}"
        # Never drop the decimal point: Fortran Fw.d scales undotted inputs.
        if len(text) > width:
            text = text.rstrip("0")
        if value and not float(text):
            raise ValueError(f"{key} is below the resolution of this SWAT field.")
    if len(text) > width:
        raise ValueError(f"{key} = {raw} does not fit the SWAT field ({width} columns).")
    return text.rjust(width)


def _read(line: str, start: int, width: int, precision: int | None) -> int | float:
    text = line[start:start+width].strip().upper().replace("D", "E") or "0"
    if precision is None:
        return int(text)
    return float(text) if "." in text or "E" in text else int(text) / 10**precision


def _slots(code: int, dated: bool):
    for slot, key in (OPS if dated else MGT)[code].slots.items():
        # A salt event consumes four physical records, ten concentrations each.
        if dated and code == 11 and slot >= 3:
            row, index = divmod(slot - 3, 10)
            yield row, key, _OPS[index + 2]
        else:
            yield 0, key, (_OPS if dated else _MGT)[slot-1]


def event_lines(event: dict, dated: bool = False) -> list[str]:
    if not isinstance(event, dict):
        raise ValueError("Expected a management event.")
    code = numeric("MGT_OP", event.get("MGT_OP"))
    catalog = OPS if dated else MGT
    if code not in catalog or code == 17:
        raise ValueError(f"Unsupported {'practice' if dated else 'operation'} {code}.")
    extra = set(event) - set(catalog[code].slots.values()) - {"MGT_OP", "MONTH", "DAY", "YEAR" if dated else "HUSC"}
    if extra:
        raise ValueError(f"Unexpected fields for {catalog[code].name}: {sorted(extra)}")
    if not dated and event.get("HUSC"):
        if event.get("MONTH") or event.get("DAY"):
            raise ValueError("Use either a calendar day or heat units, not both.")
        timing = " " * 7 + _format("HUSC", event["HUSC"], 8, 3)
    else:
        year = numeric("YEAR", event.get("YEAR")) if dated else 2000
        month, day = numeric("MONTH", event.get("MONTH")), numeric("DAY", event.get("DAY"))
        date(year, month, day)
        timing = f" {month:2} {day:2}     " + (f"{year:4}" if dated else "    ")
    rows = [list(f"{timing} {code:2}".ljust(158)) for _ in range(4 if dated and code == 11 else 1)]
    for row, key, (start, width, decimals) in _slots(code, dated):
        raw = event.get(key, DEFAULTS.get(key, 0))
        if key in DATABASE and not numeric(key, raw):
            raise ValueError(f"Choose a database entry for {key}.")
        if key == "AUTO_WSTRS" and event.get("WSTRS_ID", 1) == 1 and numeric(key, raw) > 1:
            raise ValueError("Plant stress must be a fraction from 0 to 1.")
        rows[row][start:start+width] = _format(key, raw, width, decimals)
    return ["".join(row).rstrip() for row in rows]


def rotation_lines(years: list[list[dict]]) -> list[str]:
    if not isinstance(years, list) or not years or not all(isinstance(year, list) for year in years):
        raise ValueError("A rotation must have at least one year.")
    lines = []
    for index, year in enumerate(years, 1):
        previous = (0, 0)
        for event in year:
            lines.extend(event_lines(event))
            if not event.get("HUSC"):
                when = int(event["MONTH"]), int(event["DAY"])
                if when < previous:
                    raise ValueError(f"Put calendar dates in order in rotation year {index}.")
                previous = when
        lines.append(f"{17:18}")
    if len(lines) > 2000:
        raise ValueError("SWAT supports 2,000 rotation records including year boundaries.")
    return lines


def practice_lines(events: list[dict]) -> list[str]:
    if not isinstance(events, list) or len(events) > 20:
        raise ValueError("Use a list of up to 20 dated practices per HRU.")
    lines = []
    previous = (0, 0, 0)
    for event in events:
        lines.extend(event_lines(event, True))
        when = tuple(int(event[k]) for k in ("YEAR", "MONTH", "DAY"))
        if when < previous:
            raise ValueError("Put dated practices in chronological order.")
        previous = when
    return lines


def parse_schedule(lines: list[str], dated: bool = False) -> list:
    """Decode lines after the .ops title or the 30-line .mgt header."""
    years, events = [], []
    i = 0
    while i < len(lines):
        line = lines[i]
        code = _read(line, 16, 2, None)
        if not code and not any(s.strip() for s in lines[i:]):
            break
        if not dated and code in (0, 17):
            years.append(events)
            events = []
            i += 1
            continue
        if code not in (OPS if dated else MGT):
            raise ValueError(f"Cannot edit unknown schedule code {code} at record {i+1}.")
        event = {"MGT_OP": code}
        if dated:
            event["YEAR"] = _read(line, 11, 4, None)
        if not dated and not line[1:6].strip(" 0"):
            event["HUSC"] = _read(line, 7, 8, 3)
        else:
            event["MONTH"], event["DAY"] = _read(line, 1, 2, None), _read(line, 4, 2, None)
        for row, key, spec in _slots(code, dated):
            if i + row >= len(lines):
                raise ValueError("Incomplete salt event: expected four records.")
            event[key] = _read(lines[i + row], *spec)
        events.append(event)
        i += 4 if dated and code == 11 else 1
    if dated:
        return events
    if events or not years:
        years.append(events)
    return years


def _flatten(schedule: list, dated: bool) -> list:
    if dated:
        return schedule
    return [event for year in schedule for event in [*year, {"MGT_OP": 17}]]


def _align(before: list, after: list) -> dict[int, int]:
    """Pair unchanged operations across insertions, then pair edits of the same kind."""
    def keys(events):
        return [tuple(sorted(event.items())) for event in events]

    paired = {}
    matcher = SequenceMatcher(None, keys(before), keys(after), autojunk=False)
    for action, i, end, j, stop in matcher.get_opcodes():
        if action in ("equal", "replace"):
            for old, new in zip(range(i, end), range(j, stop)):
                if before[old]["MGT_OP"] == after[new]["MGT_OP"]:
                    paired[new] = old
    return paired


def merge_edits(template: list, edited: list, target: list, dated: bool) -> list:
    """Apply a group's field-level edits without copying local rates, IDs or dates."""
    if template == edited:
        return target
    before, after, local = (_flatten(s, dated) for s in (template, edited, target))
    if [r["MGT_OP"] for r in before] != [r["MGT_OP"] for r in local]:
        raise ValueError("Schedules differ. Split the HRUs into matching groups or explicitly copy the full schedule.")
    pairs = _align(before, after)
    result, year = [], []
    for i, event in enumerate(after):
        if not dated and event["MGT_OP"] == 17:
            result.append(year)
            year = []
            continue
        if i in pairs:
            j = pairs[i]
            event = {k: local[j].get(k, v) if before[j].get(k) == v else v for k, v in event.items()}
            # Heat and calendar triggers are mutually exclusive. Keep the whole
            # local trigger if it was not edited, including its timing method.
            timing = ("HUSC", "MONTH", "DAY", "YEAR")
            if all(before[j].get(k) == after[i].get(k) for k in timing):
                event = {k: v for k, v in event.items() if k not in timing}
                event.update({k: local[j][k] for k in timing if k in local[j]})
        year.append(event)
    return year if dated else result


def edit_records(original: list[bytes], schedule: list, dated: bool, newline: bytes) -> list[bytes]:
    """Keep untouched columns, line endings and annotations on existing records."""
    current = parse_schedule([s.decode("latin1").rstrip("\r\n") for s in original], dated)
    if current == schedule:
        return original
    before, after = _flatten(current, dated), _flatten(schedule, dated)
    pairs = _align(before, after)
    blocks = []
    offset = 0
    for event in before:
        size = 4 if dated and event["MGT_OP"] == 11 else 1
        blocks.append(original[offset:offset+size])
        offset += size

    output = []
    for i, event in enumerate(after):
        code = event["MGT_OP"]
        fresh = [f"{17:18}"] if not dated and code == 17 else event_lines(event, dated)
        j = pairs.get(i)
        if j is None or not blocks[j]:
            output.extend(s.encode("ascii") + newline for s in fresh)
            continue
        rows = list(blocks[j])
        if before[j] != event:
            slots = list(_slots(code, dated))
            for row in range(len(rows)):
                slots.extend([(row, "MONTH", (1, 2, None)), (row, "DAY", (4, 2, None)),
                              (row, "YEAR", (11, 4, None)) if dated else (row, "HUSC", (7, 8, 3))])
            for row, key, (start, width, _) in slots:
                if before[j].get(key) == event.get(key):
                    continue
                old = rows[row].rstrip(b"\r\n")
                end = start + width
                field = fresh[row][start:end].ljust(width).encode("ascii")
                rows[row] = old[:start].ljust(start) + field + old[end:] + rows[row][len(old):]
        output.extend(rows)
    output.extend(original[offset:])
    for i in range(len(output)-1):
        if not output[i].endswith(b"\n"):
            output[i] += newline
    return output


def database_rotation(schedules: list[dict]) -> list[list[dict]]:
    """Project sparse QSWAT OpSchedules rows into the active operation fields."""
    years = [[]]
    next_year = 1
    for row in schedules:
        year = numeric("YEAR", row.get("YEAR") or next_year)
        if not 1 <= year <= 2000:
            raise ValueError(f"Invalid rotation year {year}.")
        while len(years) < year:
            years.append([])
        code = numeric("MGT_OP", row.get("MGT_OP"))
        if code not in MGT:
            raise ValueError(f"Unknown SQLite management operation {code}.")
        if code == 17:
            next_year = year + 1
            continue
        event = {"MGT_OP": code}
        keys = ("MONTH", "DAY") if row.get("MONTH") else ("HUSC",)
        for key in (*keys, *MGT[code].slots.values()):
            value = row.get(key, row.get("HI_OVR") if key == "HI_BMS" else None)
            if value not in (None, ""):
                event[key] = value
        years[year-1].append(event)
    return years
