"""Inputs for a SWAT2012 reservoir at the downstream end of a reach."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite


def _scalar(value: int | float, name: str, description: str) -> str:
    """Align the comment at column 21 without truncating long values."""
    token = str(value) if isinstance(value, int) else format(value, ".10g")
    prefix = token.rjust(16).ljust(20) if len(token) <= 20 else token + "    "
    return f"{prefix}| {name}: {description}"


@dataclass(frozen=True)
class Reservoir:
    reach: int
    principal_area_ha: float
    principal_volume_m3: float
    emergency_area_ha: float
    emergency_volume_m3: float
    initial_volume_m3: float = 0.0
    release_m3_s: float = 0.0
    seepage_mm_h: float = 0.0

    def __post_init__(self) -> None:
        if type(self.reach) is not int or self.reach < 1:
            raise ValueError("Reservoir reach must be a positive integer.")
        values = (self.principal_area_ha, self.principal_volume_m3, self.emergency_area_ha,
                  self.emergency_volume_m3, self.initial_volume_m3, self.release_m3_s,
                  self.seepage_mm_h)
        if not all(isinstance(value, (int, float)) and isfinite(value) and value >= 0
                   for value in values):
            raise ValueError(f"Reach {self.reach}: reservoir values must be finite and nonnegative.")
        if not (0 < self.principal_area_ha < self.emergency_area_ha and
                0 < self.principal_volume_m3 < self.emergency_volume_m3):
            raise ValueError(f"Reach {self.reach}: emergency area and volume must exceed positive principal values.")
        if self.initial_volume_m3 > self.emergency_volume_m3:
            raise ValueError(f"Reach {self.reach}: initial storage cannot exceed emergency capacity.")

    def input_lines(self, start_year: int, *, subbasin: int | None = None,
                    nostep: int = 24, ires_nut: int = 0) -> list[str]:
        """Return .res records for the built-in uncontrolled release (IRESCO=0)."""
        lines = [
            f"Reservoir at outlet of reach {self.reach}",
            _scalar(subbasin or self.reach, "RES_SUB", "Reservoir subbasin [ID]"),
            _scalar(1, "MORES", "First operational month [month]"),
            _scalar(start_year, "IYRES", "First operational year [year]"),
            _scalar(self.emergency_area_ha, "RES_ESA", "Emergency spillway area [ha]"),
            _scalar(self.emergency_volume_m3 / 10_000, "RES_EVOL", "Emergency spillway storage [10^4 m3]"),
            _scalar(self.principal_area_ha, "RES_PSA", "Principal spillway area [ha]"),
            _scalar(self.principal_volume_m3 / 10_000, "RES_PVOL", "Principal spillway storage [10^4 m3]"),
            _scalar(self.initial_volume_m3 / 10_000, "RES_VOL", "Initial storage [10^4 m3]"),
            _scalar(0, "RES_SED", "Initial sediment concentration [mg/L]"),
            _scalar(0, "RES_NSED", "Normal sediment concentration [mg/L]"),
            _scalar(10, "RES_D50", "Median sediment diameter [um]"),
            _scalar(self.seepage_mm_h, "RES_K", "Bed hydraulic conductivity [mm/h]"),
            _scalar(0, "IRESCO", "Release method [code]"),
        ]
        zeros = "0 0 0 0 0 0"
        for field in ("OFLOWMX", "OFLOWMN"):
            lines.extend((f"{field} January–June", zeros, f"{field} July–December", zeros))
        lines.extend((
            _scalar(self.release_m3_s, "RES_RR", "Principal spillway release [m3/s]"),
            " " * 13,  # RESMONO (A13)
            _scalar(0, "IFLOD1R", "Non-flood season start [month]"),
            _scalar(0, "IFLOD2R", "Non-flood season end [month]"),
            _scalar(15, "NDTARGR", "Time to target storage [days]"),
            "STARG January–June", zeros, "STARG July–December", zeros,
            " " * 13,  # RESDAYO (A13)
            "WURESN January–June", zeros, "WURESN July–December", zeros,
            _scalar(0, "WURTNF", "Withdrawal return flow [fraction]"),
            _scalar(0.6, "EVRSV", "Evaporation coefficient [-]"),
            _scalar(0, "OFLOWMN_FPS", "Minimum outflow [fraction of RES_PVOL]"),
            _scalar(1, "STARG_FPS", "Target storage [fraction of RES_PVOL]"),
            _scalar(nostep, "NOSTEP", "Routing steps [steps/day]"),
            _scalar(0, "WEIRC", "Weir discharge coefficient [-]"),
            _scalar(0, "WEIRK", "Weir flow factor [m^0.5/step]"),
            _scalar(0, "WEIRW", "Weir width [m]"),
            _scalar(0, "ACOEF", "Area-depth coefficient [1/m]"),
            _scalar(0, "BCOEF", "Linear storage-depth coefficient [1/m]"),
            _scalar(0, "CCOEF", "Quadratic storage-depth coefficient [1/m2]"),
            _scalar(ires_nut, "IRES_NUT", "Nutrient equation selection [code]"),
        ))
        return lines
