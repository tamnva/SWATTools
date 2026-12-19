"""Water management from SWAT theory §6:2 and the bundled SWAT2012 readers."""
from __future__ import annotations

from dataclasses import dataclass
from datetime import date, timedelta
from math import isfinite


USES = {"WUPND": "Pond", "WURCH": "Reach", "WUSHAL": "Shallow aquifer",
        "WUDEEP": "Deep aquifer", "WURESN": "Reservoir"}
RULES = {1: "Fraction of available water", 2: "Leave a minimum flow (m³/s)",
         3: "Divert a specified flow (m³/s)"}
FREQUENCIES = {11: "Constant", 8: "Yearly", 7: "Monthly", 10: "Daily", 6: "Subdaily"}
# readcnst / readyr / readmon / recday / rechour (same order; per day except for RECHOUR).
LOADS = {
    "FLOW": "Water (m³)", "SED": "Sediment (t)", "ORGN": "Organic N (kg)", "ORGP": "Organic P (kg)",
    "NO3": "Nitrate N (kg)", "NH3": "Ammonia N (kg)", "NO2": "Nitrite N (kg)", "MINP": "Soluble P (kg)",
    "CBOD": "Carbonaceous oxygen demand (kg)", "DISOX": "Dissolved oxygen (kg)",
    "CHLA": "Chlorophyll a (kg)", "SOLPST": "Soluble pesticide (mg)", "SRBPST": "Sorbed pesticide (mg)",
    "BACTP": "Persistent bacteria (count)", "BACTLP": "Less persistent bacteria (count)",
    **{f"CMTL{i}": f"Conservative metal {i} (kg)" for i in range(1, 4)},
}


@dataclass(frozen=True)
class WaterUse:
    variable: str
    site: int
    monthly: list[float]
    return_fraction: float | None = None

    def __post_init__(self):
        if self.variable not in USES or len(self.monthly) != 12:
            raise ValueError("Choose a water source and supply 12 monthly values.")
        if any(not isfinite(v) or (v < 0 and self.variable != "WUSHAL") for v in self.monthly):
            raise ValueError("Only shallow aquifer recharge takes negative values.")
        if self.return_fraction is not None and (self.variable != "WURESN" or not 0 <= self.return_fraction <= 1):
            raise ValueError("Reservoir return fraction must be in [0, 1].")


@dataclass(frozen=True)
class Transfer:
    source_type: int
    source: int
    destination_type: int
    destination: int
    rule: int
    amount: float
    first_month: int = 1
    last_month: int = 12
    transfer_id: int | None = None

    def __post_init__(self):
        if self.source_type not in (1, 2) or self.destination_type not in (1, 2) or self.rule not in RULES:
            raise ValueError("Invalid transfer type or rule.")
        if (self.source_type, self.source) == (self.destination_type, self.destination):
            raise ValueError("Choose a different destination.")
        if not (1 <= self.first_month <= 12 and 1 <= self.last_month <= 12):
            raise ValueError("Use month numbers 1 to 12.")
        if not isfinite(self.amount) or self.amount < 0 or (self.rule == 1 and self.amount > 1):
            raise ValueError("Specify a nonnegative amount or a fraction of 0–1.")
        real_field(self.amount)


def real_field(value: float) -> str:
    """readfig 5000, F6.3 with explicit decimal (no implied scaling)."""
    text = f"{value:.3f}".rstrip("0")
    if len(text) > 6 or float(text) != value:
        raise ValueError("Routing value must fit six columns with at most three decimals.")
    return text.rjust(6)


@dataclass(frozen=True)
class PointSource:
    frequency: int
    reach: int
    area: float
    records: list[list[float]]
    file_id: int | None = None

    def __post_init__(self):
        if self.frequency not in FREQUENCIES or not isfinite(self.area) or self.area < 0:
            raise ValueError("Invalid point-source frequency or drainage area.")
        real_field(self.area)
        if not self.records or (self.frequency == 11 and len(self.records) != 1):
            raise ValueError("Supply the required point-source records.")
        for row in self.records:
            if len(row) != len(LOADS) or any(not isfinite(v) or v < 0 for v in row):
                raise ValueError("Each point-source record needs 18 nonnegative values.")


def periods(frequency: int, start: date, end: date, step_minutes: int):
    """SWAT record prefixes; monthly/annual tables include complete calendar years."""
    if frequency == 11:
        yield ()
    elif frequency in (7, 8):
        for year in range(start.year, end.year + 1):
            if frequency == 8:
                yield (year,)
            else:
                for month in range(1, 13):
                    yield month, year
    else:
        if frequency == 6 and (step_minutes <= 0 or 1440 % step_minutes):
            raise ValueError("Subdaily point sources need an existing subdaily simulation (IDT in minutes).")
        for i in range((end - start).days + 1):
            day = start + timedelta(days=i)
            prefix = day.timetuple().tm_yday, day.year
            if frequency == 10:
                yield prefix
            else:
                for step in range(1, 1440 // step_minutes + 1):
                    yield (*prefix, step)


def point_records(plan: PointSource, start: date, end: date, step_minutes: int) -> list[bytes]:
    lines = []
    for period, row in zip(periods(plan.frequency, start, end, step_minutes), plan.records, strict=True):
        text = " ".join([*map(str, period), *(f"{v:.12g}" for v in row)])
        if len(text) > 350:
            raise ValueError("Point-source record exceeds SWAT's 350-column limit.")
        lines.append(text.encode("ascii"))
    return lines
