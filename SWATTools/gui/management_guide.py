"""Searchable, source-specific reference for the management editor."""
from __future__ import annotations

import streamlit as st

from SWATTools.model_setup.management import FRACTIONS, POSITIVE
from SWATTools.model_setup.management_catalog import (
    CHOICES, DATABASE, DEFAULTS, DRAINS, HEADER, HINTS, HRU_FIELDS, LABELS, MGT, OPS,
)
from SWATTools.model_setup.water_management import LOADS, USES


def field_help(key: str) -> str:
    details = [HINTS.get(key, "")]
    if key in DATABASE:
        details.append(f"Choose an ID from the project's {DATABASE[key]} database.")
    if key in FRACTIONS:
        details.append("Use 0–1, not a percentage.")
    if key in POSITIVE:
        details.append("Enter a positive value.")
    if key in DEFAULTS:
        details.append(f"Default: {DEFAULTS[key]:g}.")
    if key in CHOICES:
        details.append("; ".join(f"{n}: {name}" for n, name in CHOICES[key].items()) + ".")
    return " ".join(x for x in details if x) or "Enter the value in the indicated units."


def guide(key: str) -> None:
    st.subheader("Management guide")
    st.caption("SWAT2012 · Search by operation, SWAT variable, code, unit or process. "
               "Existing values take priority over defaults; zero can request a model fallback.")
    query = st.text_input("Search management options and inputs", key=key + "_search",
                          placeholder="Try crop rotation, irrigation, CNOP or kg/ha").strip().casefold()
    category = st.radio("Show", ["All", "HRU settings", "Rotation", "Dated practices", "Water"],
                        horizontal=True, key=key + "_category")
    with st.expander("How scheduling works and how to verify a scenario", expanded=not query):
        st.markdown(
            "**Crop rotation (.mgt)** repeats from year 1. Plant a crop, schedule field work, then harvest. "
            "Duplicate the year and change the plant for a second crop. An empty year has no operations. "
            "SWAT adds no missing harvest. The editor writes the year boundary (17) and year count (NROT).\n\n"
            "**Timing:** MONTH and DAY are a calendar trigger. Alternatively HUSC is a heat-unit fraction, "
            "based on annual base-zero heat units before planting and crop heat units during growth. "
            "For example, 0.5 means half the heat requirement, not half a calendar year. "
            "Events run in sequence; an unmet trigger can prevent later work.\n\n"
            "**Dated practices (.ops)** run once on a specific YEAR, MONTH and DAY. Use chronological "
            "dates inside the simulation period. SWAT converts dates to day numbers; check leap years. "
            "Practice 9 (minimum residue) has no active input reader in this version.\n\n"
            "**Check the result:** rerun an unchanged baseline and the scenario with identical weather. "
            "With IMGT = 1, check output.mgt for dates and crops. Check HRU yield, runoff, sediment or "
            "nutrient loads before attributing an outlet change to a practice. No response at the target "
            "HRU can indicate an unmet trigger, inactive process or unsuitable parameters."
        )
    groups = [
        ("Water", "Reservoirs at reach outlets", "In Model setup → 5. Management → Water management → Reservoirs, select "
         "one or more reaches. Reservoir IDs follow ascending reach numbers. Each reservoir uses an "
         "uncontrolled spillway (IRESCO = 0). Enter surface area in ha and storage in m³ at the principal "
         "(RES_PSA, RES_PVOL) and emergency (RES_ESA, RES_EVOL) spillways. Emergency values must exceed "
         "principal values. Initial storage (RES_VOL) cannot exceed emergency capacity. RES_RR is mean "
         "release in m³/s; RES_K is bed hydraulic conductivity in mm/h. Compare inflow, release and "
         "storage against a baseline to check whether the reservoir delays peak flows.", [], ""),
        ("Water", "Monthly consumptive water use", "Daily average withdrawals by month in 10⁴ m³/day "
         "from a pond, reach, shallow or deep aquifer (.wus), or reservoir (.res). WURTNF is the "
         "reservoir fraction returned downstream. Negative WUSHAL adds recharge.", list(USES), ""),
        ("Water", "Transfer · routing command 4", "Divert water between reaches or reservoirs. "
         "Use a fraction (0–1), a minimum flow to leave, or a requested rate in m³/s. "
         "Select the first and last months of operation. Transfer flow can arrive a day later depending "
         "on routing order.", [], "The transfer routine uses a shared destination number across water bodies. "
         "Avoid complete drawdown; check daily flows and storage before and after the diversion."),
        ("Water", "Point sources", "Add discharge to a reach or replace a loading series. Specify quantities "
         "per day for constant (11), yearly (8), monthly (7) and daily (10) series; per model step for "
         "subdaily (6). AREA is contributing drainage area in km². A new source changes routing only at "
         "the receiving reach.", list(LOADS), ""),
        ("HRU settings", "Potholes, cover, urban treatment and drainage", "These settings are stored in the HRU file. "
         "Check POT_FR and POT_VOLX before using impound or release.", list(HRU_FIELDS.values()), ""),
        ("HRU settings", "Subsurface drains", "Overrides basin defaults in a linked .sdr file. Set tile depth "
         "in the HRU settings and check which drainage equation the basin uses.", list(DRAINS.values()), ""),
        ("HRU settings", "Initial conditions and management", "Change only selected inputs. "
         "Each other value stays specific to its HRU.", list(HEADER.values()), ""),
        ("Rotation", "Timing and crop rotation", "MONTH / DAY or HUSC. NROT is the number of rotation years. "
         "MGT_OP identifies the action. Use 17 to end each year (automatic).", [], ""),
        ("Dated practices", "9 · Minimum residue", "Not read by readops.f90 in this build.", [], ""),
    ]
    for section, catalog in (("Rotation", MGT), ("Dated practices", OPS)):
        for code, op in catalog.items():
            groups.append((section, f"{code} · {op.name}", op.meaning, list(op.slots.values()), op.caution))
    matches = 0
    for section, name, meaning, fields, caution in groups:
        if category not in ("All", section):
            continue
        description = f"{section} · {name} {meaning} {caution}".casefold()
        rows = [{"Variable": k, "Meaning": LABELS[k], "Input guidance": field_help(k)} for k in fields if k in LABELS]
        if section == "Water":
            rows = [{"Variable": k, "Meaning": LOADS.get(k, USES.get(k)),
                     "Input guidance": "Daily average by month (10⁴ m³/day)" if k in USES else
                     "Quantity per day or per subdaily step"} for k in fields]
        if query not in description:
            rows = [r for r in rows if query in " ".join(r.values()).casefold()]
            if not rows:
                continue
        matches += 1
        with st.expander(f"{section} · {name}", expanded=bool(query)):
            st.write(meaning)
            if caution:
                st.warning(caution)
            if rows:
                st.dataframe(rows, hide_index=True, width="stretch",
                             column_config={"Input guidance": st.column_config.TextColumn(width="large")})
    if not matches:
        st.info("No matching options. Try a variable name or a shorter search.")
    st.caption("Sources: [SWAT2012 I/O, ch. 20](https://swat.tamu.edu/media/69296/swat-io-documentation-2012.pdf#page=268) · "
               "[routing](https://swat.tamu.edu/media/69296/swat-io-documentation-2012.pdf#page=45) · "
               "[water use](https://swat.tamu.edu/media/69296/swat-io-documentation-2012.pdf#page=308) · "
               "[ch. 33](https://swat.tamu.edu/media/69296/swat-io-documentation-2012.pdf#page=496) · "
               "[SWAT theory, §6](https://swat.tamu.edu/media/99192/swat2009-theory.pdf#page=381). "
               "Where versions differ, controls follow the bundled readmgt, sched_mgt, readops and schedule_ops routines.")
