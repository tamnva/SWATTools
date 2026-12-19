"""Inputs for a SWAT2012 reservoir at the downstream end of a reach."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite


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
        fields = (
            ("RES_SUB", subbasin or self.reach), ("MORES", 1), ("IYRES", start_year),
            ("RES_ESA", self.emergency_area_ha), ("RES_EVOL", self.emergency_volume_m3 / 10_000),
            ("RES_PSA", self.principal_area_ha), ("RES_PVOL", self.principal_volume_m3 / 10_000),
            ("RES_VOL", self.initial_volume_m3 / 10_000), ("RES_SED", 0), ("RES_NSED", 0),
            ("RES_D50", 10), ("RES_K", self.seepage_mm_h), ("IRESCO", 0),
        )
        lines = [f"Reservoir at outlet of reach {self.reach}"]
        lines.extend(f"{value:>16.10g} | {name}" for name, value in fields)
        zeros = "0 0 0 0 0 0"
        for field in ("OFLOWMX", "OFLOWMN"):
            lines.extend((f"{field} January–June", zeros, f"{field} July–December", zeros))
        lines.extend((f"{self.release_m3_s:>16.10g} | RES_RR", " " * 13,
                      "0 | IFLOD1R", "0 | IFLOD2R", "15 | NDTARGR",
                      "STARG January–June", zeros, "STARG July–December", zeros,
                      " " * 13, "WURESN January–June", zeros, "WURESN July–December", zeros,
                      "0 | WURTNF", "0.6 | EVRSV", "0 | OFLOWMN_FPS", "1 | STARG_FPS",
                      f"{nostep} | NOSTEP", "0 | WEIRC", "0 | WEIRK", "0 | WEIRW",
                      "0 | ACOEF", "0 | BCOEF", "0 | CCOEF", f"{ires_nut} | IRES_NUT"))
        return lines
