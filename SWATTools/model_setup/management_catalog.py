"""SWAT2012 management vocabulary shared by the input codec, editor and guide.

Numbers in MGT and OPS are *Fortran slot numbers*, not token positions.
See readmgt/sched_mgt and readops/schedule_ops in model_code. The SWAT2012
I/O manual (20, 33) describes an older subset of these records.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Operation:
    name: str
    meaning: str
    slots: dict[int, str]
    caution: str = ""


# One-based .mgt line numbers. NROT on line 29 is derived from the schedule.
HEADER = {
    2: "NMGT", 4: "IGRO", 5: "PLANT_ID", 6: "LAI_INIT", 7: "BIO_INIT", 8: "PHU_PLT",
    10: "BIOMIX", 11: "CN2", 12: "USLE_P", 13: "BIO_MIN", 14: "FILTERW",
    16: "IURBAN", 17: "URBLU", 19: "IRRSC", 20: "IRRNO", 21: "FLOWMIN",
    22: "DIVMAX", 23: "FLOWFR", 25: "DDRAIN", 26: "TDRAIN", 27: "GDRAIN",
}

# Companion inputs used by the same HRU processes (readhru and readsdr).
HRU_FIELDS = {
    5: "OV_N", 9: "CANMX", 12: "RSDIN", 15: "POT_FR", 16: "FLD_FR", 17: "RIP_FR",
    19: "POT_TILE", 20: "POT_VOLX", 21: "POT_VOL", 22: "POT_NSED", 23: "POT_NO3L",
    24: "DEP_IMP", 28: "EVPOT", 33: "SED_CON", 34: "ORGN_CON", 35: "ORGP_CON",
    36: "SOLN_CON", 37: "SOLP_CON", 38: "POT_SOLP", 39: "POT_K",
    41: "N_LAG", 42: "N_LN", 43: "N_LNCO",
}
DRAINS = {2: "RE", 3: "SDRAIN", 4: "DRAIN_CO", 5: "PC", 6: "LATKSATF", 7: "SSTMAXD"}
SETTINGS = (*HEADER.values(), *HRU_FIELDS.values(), *DRAINS.values())

PLANT = {1: "PLANT_ID", 3: "CURYR_MAT", 4: "HEATUNITS", 5: "LAI_INIT",
         6: "BIO_INIT", 7: "HI_TARG", 8: "BIO_TARG", 9: "CNOP"}
MONSOON = {2: "NDAYS_MON", 3: "PEREN", 7: "TRIG"}

MGT = {
    1: Operation("Plant / start growing season", "Start a crop, cover crop or perennial. Choose the plant for this season.", PLANT),
    2: Operation("Irrigate", "Supply water once, subject to source availability and diversion limits.",
                 {2: "IRR_SC", 4: "IRR_AMT", 5: "IRR_SALT", 6: "IRR_EFM", 7: "IRR_SQ", 10: "IRR_NO"},
                 "Specifying salt does not guarantee that the model routes salinity."),
    3: Operation("Apply fertilizer", "Add mineral or organic nutrients using the product composition in the fertilizer database.",
                 {1: "FERT_ID", 4: "FRT_KG", 5: "FRT_SURFACE"}),
    4: Operation("Apply pesticide", "Apply an active ingredient to vegetation and soil.",
                 {1: "PEST_ID", 4: "PST_KG", 5: "PST_DEP"}),
    5: Operation("Harvest and kill", "Remove yield and end growth. Remaining material contributes to residue.",
                 {4: "CNOP", 5: "HI_OVR", 6: "FRAC_HARVK"}),
    6: Operation("Till", "Mix soil and residue according to implement depth and efficiency.",
                 {1: "TILLAGE_ID", 4: "CNOP"}),
    7: Operation("Harvest only", "Cut biomass without ending the season, for example repeated hay cuts.",
                 {4: "HARVEFF", 5: "HI_BMS", 6: "HI_RSD"}),
    8: Operation("Kill / end growing season", "End growth without harvesting. Plant material becomes residue.", {}),
    9: Operation("Graze", "Remove, trample and return biomass as manure over a grazing period. See BIO_MIN.",
                 {1: "GRZ_DAYS", 2: "MANURE_ID", 4: "BIO_EAT", 5: "BIO_TRMP", 6: "MANURE_KG"}),
    10: Operation("Automatic irrigation", "Start a recurring irrigation rule based on stress or soil deficit.",
                  {1: "WSTRS_ID", 2: "IRR_SCA", 3: "IRR_DAYMIN", 4: "AUTO_WSTRS", 5: "IRR_EFF",
                   6: "IRR_MX", 7: "IRR_ASQ", 10: "IRR_NOA"}),
    11: Operation("Automatic fertilization", "Supply fertilizer when nitrogen stress crosses the threshold.",
                  {1: "AFERT_ID", 2: "NSTRESS", 4: "AUTO_NSTRS", 5: "AUTO_NAPP",
                   6: "AUTO_NYR", 7: "AUTO_EFF", 8: "AFRT_SURFACE"}),
    12: Operation("Sweep streets", "Remove accumulated solids from urban surfaces.",
                  {4: "SWEEPEFF", 5: "FR_CURB"},
                  "Use IURBAN = 2. sweep.f90 does not reliably pass the curb fraction; verify loads."),
    13: Operation("Impound or release water", "Switch rice-field storage between retention and release.",
                  {1: "IMP_TRIG"}, "Requires a configured pothole in the HRU inputs."),
    14: Operation("Continuous fertilizer", "Repeat nutrient additions at a fixed interval.",
                  {1: "FERT_DAYS", 2: "CFRT_ID", 3: "IFRT_FREQ", 4: "CFRT_KG"},
                  "For CSWAT = 2, check fertilizer results: confert.f90 uses an unset local product index."),
    15: Operation("Continuous pesticide", "Repeat pesticide doses at a fixed interval.",
                  {1: "CPST_ID", 2: "PEST_DAYS", 3: "IPEST_FREQ", 4: "CPST_KG"},
                  "hruallo.f90 counts pesticides from single applications and soil inputs. Additional products used only here may exceed allocation."),
    16: Operation("Burn biomass", "Reduce live biomass and residue by burning. Use a dated fire practice for a runoff change.",
                  {4: "BURN_FRLB"}),
    17: Operation("End rotation year", "Added automatically for every year, including a fallow year. The sequence repeats after the last year.", {}),
    18: Operation("Monsoon planting", "Use a rainfall to potential evapotranspiration trigger for tropical growth.",
                  {**PLANT, **MONSOON}),
    19: Operation("Monsoon reset", "Restart perennial development using a monsoon trigger.", MONSOON),
}

PATHWAYS = ("Surface runoff", "Lateral flow", "Groundwater", "Tile flow")
SALTS = {f"{prefix}_SALT_{i}": f"{path} · constituent {i} (mg/L)"
         for prefix, path in zip(("SRO", "SLT", "GW", "TILE"), PATHWAYS) for i in range(1, 11)}
REMOVALS = {f"RO_BMP_{code}{suffix}": f"{path} · {item} removal (%)"
            for suffix, path in (("", "Surface"), ("S", "Subsurface"), ("T", "Tile"))
            for code, item in (("FLO", "flow"), ("SED", "sediment"), ("PP", "particulate P"),
                               ("SP", "soluble P"), ("PN", "particulate N"), ("SN", "soluble N"),
                               ("BAC", "bacteria"))}
OPS = {
    1: Operation("Terracing", "Shorten effective hillslope length and change erosion and runoff factors.",
                 {4: "TERR_P", 5: "TERR_CN", 6: "TERR_SL"}),
    2: Operation("Install tile drains", "Route excess soil water to subsurface drains.",
                 {4: "DRAIN_D", 5: "DRAIN_T", 6: "DRAIN_G", 7: "DRAIN_IDEP"}),
    3: Operation("Contour farming", "Change runoff and erosion factors for cultivation along contours.",
                 {4: "CONT_CN", 5: "CONT_P"}),
    4: Operation("Vegetated filter strip", "Trap material from field runoff before it reaches the channel.",
                 {1: "FILTER_I", 3: "FILTER_RATIO", 4: "FILTER_CON", 5: "FILTER_CH"}),
    5: Operation("Strip cropping", "Alternate crop strips to change flow resistance and erosion.",
                 {4: "STRIP_N", 5: "STRIP_CN", 6: "STRIP_C", 7: "STRIP_P"},
                 "STRIP_C is read but not applied in schedule_ops.f90."),
    6: Operation("Fire runoff change", "Change the runoff curve number after fire. This does not burn biomass.", {4: "FIRE_CN"}),
    7: Operation("Grassed waterway", "Slow concentrated flow and modify sediment transport in a vegetated channel.",
                 {1: "GWATI", 3: "GWATN", 4: "GWATSPCON", 5: "GWATD", 6: "GWATW", 7: "GWATL", 8: "GWATS"}),
    8: Operation("Update plant parameters", "Change potential harvest index and maximum canopy size.",
                 {1: "CROPNO_UPD", 4: "HI_UPD", 5: "LAIMX_UPD"},
                 "Changes the shared plant table during simulation. Other HRUs growing this crop can be affected."),
    10: Operation("Generic conservation practice", "Set percentage reductions by transport pathway. Enter 25 for 25%.",
                  {1: "RO_BMP_FLAG", **dict(enumerate(REMOVALS, 3))}),
    11: Operation("Salt concentrations", "Set up to ten concentrations on each of four water pathways.",
                  {1: "SALT_FLAG", **dict(enumerate(SALTS, 3))},
                  "The reader registers the last salt record for virtual.f90; do not assume date-based switching."),
}

LABELS = {
    "OV_N": "Overland flow Manning roughness", "CANMX": "Maximum canopy storage (mm)",
    "RSDIN": "Initial surface residue (kg/ha)", "POT_FR": "HRU fraction draining to pothole",
    "FLD_FR": "HRU fraction draining to floodplain", "RIP_FR": "HRU fraction draining to riparian area",
    "POT_TILE": "Pothole outflow via drain (mm/day over HRU)", "POT_VOLX": "Pothole capacity (mm over HRU)",
    "POT_VOL": "Initial ponded water (mm over HRU)", "POT_NSED": "Normal suspended sediment (mg/L)",
    "POT_NO3L": "Pothole nitrate decay (1/day)", "DEP_IMP": "Depth to impermeable layer (mm)",
    "EVPOT": "Pothole evaporation coefficient", "POT_SOLP": "Pothole soluble P loss rate (1/day)",
    "POT_K": "Pothole bed hydraulic conductivity (mm/h)", "SED_CON": "Urban BMP sediment concentration (mg/L)",
    "ORGN_CON": "Urban BMP organic N concentration (mg/L)", "ORGP_CON": "Urban BMP organic P concentration (mg/L)",
    "SOLN_CON": "Urban BMP soluble N concentration (mg/L)", "SOLP_CON": "Urban BMP soluble P concentration (mg/L)",
    "N_LAG": "Tile nitrate lag coefficient", "N_LN": "Tile nitrate exponent", "N_LNCO": "Tile nitrate coefficient",
    "RE": "Effective drain radius (mm)", "SDRAIN": "Spacing between drains (mm)",
    "DRAIN_CO": "Drainage coefficient (mm/day)", "PC": "Pump capacity (mm/h)",
    "LATKSATF": "Lateral conductivity multiplier", "SSTMAXD": "Static depression storage (mm)",
    "NMGT": "Management identifier", "IGRO": "Vegetation at simulation start",
    "PLANT_ID": "Plant or crop", "LAI_INIT": "Initial leaf area index (m²/m²)",
    "BIO_INIT": "Initial dry biomass (kg/ha)", "PHU_PLT": "Heat units to maturity for initial crop (°C·d)",
    "BIOMIX": "Biological soil mixing efficiency (fraction)", "CN2": "Runoff curve number at average moisture",
    "USLE_P": "Erosion support practice factor", "BIO_MIN": "Minimum biomass for grazing (kg/ha)",
    "FILTERW": "Edge-of-field filter width (m)", "IURBAN": "Urban pollutant model", "URBLU": "Urban land type",
    "IRRSC": "Default irrigation source", "IRRNO": "Default source location ID",
    "FLOWMIN": "Minimum reach flow before diversion (m³/s)", "DIVMAX": "Maximum reach diversion (+mm or −10⁴ m³)",
    "FLOWFR": "Maximum fraction of reach flow diverted", "DDRAIN": "Tile depth (mm)",
    "TDRAIN": "Time to drain to field capacity (h)", "GDRAIN": "Tile drainage lag (h)",
    "CURYR_MAT": "Tree age at planting (years)", "HEATUNITS": "Heat units to maturity (°C·d)",
    "HI_TARG": "Target harvest index", "BIO_TARG": "Target dry biomass (t/ha)", "CNOP": "Curve number after operation",
    "IRR_SC": "Irrigation source", "IRR_AMT": "Water depth applied (mm)", "IRR_SALT": "Salt concentration (mg/kg)",
    "IRR_EFM": "Irrigation efficiency (fraction)", "IRR_SQ": "Irrigation runoff fraction", "IRR_NO": "Source location ID",
    "FERT_ID": "Fertilizer product", "FRT_KG": "Product applied (kg/ha)", "FRT_SURFACE": "Fraction placed in top 10 mm",
    "PEST_ID": "Pesticide", "PST_KG": "Active ingredient (kg/ha)", "PST_DEP": "Incorporation depth (mm)",
    "HI_OVR": "Harvest index override", "FRAC_HARVK": "Fraction of stover removed",
    "TILLAGE_ID": "Tillage implement", "HARVEFF": "Harvest efficiency (fraction)",
    "HI_BMS": "Biomass harvest index", "HI_RSD": "Residue harvest index",
    "GRZ_DAYS": "Grazing duration (days)", "MANURE_ID": "Manure product", "BIO_EAT": "Biomass eaten (kg/ha/day)",
    "BIO_TRMP": "Biomass trampled (kg/ha/day)", "MANURE_KG": "Manure deposited (kg/ha/day)",
    "WSTRS_ID": "Water trigger type", "IRR_SCA": "Automatic irrigation source", "IRR_DAYMIN": "Minimum interval (days)",
    "AUTO_WSTRS": "Trigger threshold (fraction or mm)", "IRR_EFF": "Delivery efficiency (fraction)",
    "IRR_MX": "Maximum application (mm)", "IRR_ASQ": "Runoff fraction", "IRR_NOA": "Automatic source location ID",
    "AFERT_ID": "Automatic fertilizer product", "NSTRESS": "Nitrogen limit method",
    "AUTO_NSTRS": "Nitrogen stress threshold (fraction)", "AUTO_NAPP": "Maximum N per application (kg N/ha)",
    "AUTO_NYR": "Annual nitrogen limit (kg N/ha)", "AUTO_EFF": "Nitrogen application multiplier",
    "AFRT_SURFACE": "Fraction placed in top 10 mm", "SWEEPEFF": "Sweeping efficiency (fraction)",
    "FR_CURB": "Fraction of curb accessible", "IMP_TRIG": "Water management action",
    "FERT_DAYS": "Application duration (days)", "CFRT_ID": "Fertilizer product", "IFRT_FREQ": "Application interval (days)",
    "CFRT_KG": "Product per application (kg/ha)", "CPST_ID": "Pesticide", "PEST_DAYS": "Treatment duration (days)",
    "IPEST_FREQ": "Treatment interval (days)", "CPST_KG": "Active ingredient per dose (kg/ha)",
    "BURN_FRLB": "Fraction of biomass left after burning", "NDAYS_MON": "Monsoon trigger window (days)",
    "PEREN": "Crop life cycle", "TRIG": "Rainfall / potential ET threshold",
    "TERR_SL": "Terrace slope length (m)", "DRAIN_D": "Depth of drains (mm)", "DRAIN_T": "Time to field capacity (h)",
    "DRAIN_G": "Drain lag (h)", "DRAIN_IDEP": "Depth to impermeable layer (mm)",
    "FILTER_I": "Filter status", "FILTER_RATIO": "Field area / filter area",
    "FILTER_CON": "Runoff fraction entering the most loaded tenth", "FILTER_CH": "Channelized fraction of concentrated flow",
    "STRIP_N": "Overland Manning roughness", "STRIP_C": "USLE cover factor",
    "GWATI": "Waterway status", "GWATN": "Channel Manning roughness", "GWATSPCON": "Sediment transport coefficient",
    "GWATD": "Channel depth (m)", "GWATW": "Channel width (m)", "GWATL": "Channel length (km)",
    "GWATS": "Channel slope (m/m)", "CROPNO_UPD": "Plant to update", "HI_UPD": "New harvest index",
    "LAIMX_UPD": "New maximum leaf area index (m²/m²)", "RO_BMP_FLAG": "Practice status",
    "SALT_FLAG": "Number of salt constituents (0–10)", **REMOVALS, **SALTS,
    **{f"{name}_CN": "New runoff curve number" for name in ("TERR", "CONT", "STRIP", "FIRE")},
    **{f"{name}_P": "New USLE support practice factor" for name in ("TERR", "CONT", "STRIP")},
}

DATABASE = {"PLANT_ID": "plant", "CROPNO_UPD": "plant", "URBLU": "urban", "TILLAGE_ID": "till",
            "PEST_ID": "pest", "CPST_ID": "pest", "FERT_ID": "fert", "CFRT_ID": "fert",
            "AFERT_ID": "fert", "MANURE_ID": "fert"}
SOURCE = {1: "Reach", 2: "Reservoir", 3: "Shallow aquifer", 4: "Deep aquifer", 5: "Outside watershed"}
CHOICES = {
    "IGRO": {0: "Not growing", 1: "Growing"}, "IURBAN": {0: "None", 1: "USGS regression", 2: "Buildup and washoff"},
    "IRRSC": {0: "Default (outside watershed)", **SOURCE},
    "IRR_SC": {0: "Use HRU source", **SOURCE}, "IRR_SCA": {0: "Use HRU source", **SOURCE},
    "WSTRS_ID": {1: "Plant water stress", 2: "Soil deficit (mm)", 3: "Unconditional where supported"},
    "NSTRESS": {0: "Crop nitrogen target", 1: "Annual limit"},
    "IMP_TRIG": {0: "Impound", 1: "Release"}, "PEREN": {0: "Annual", 1: "Perennial"},
    **{key: {0: "Off", 1: "On"} for key in ("FILTER_I", "GWATI", "RO_BMP_FLAG")},
}
DEFAULTS = {
    "BIOMIX": .2, "USLE_P": 1, "FLOWFR": 1, "TDRAIN": 24, "GDRAIN": 96, "HEATUNITS": 1700,
    "IRR_EFM": 1, "FRT_SURFACE": .2, "HARVEFF": 1, "WSTRS_ID": 1, "IRR_DAYMIN": 1, "IRR_EFF": 1,
    "IRR_MX": 25.4, "AUTO_NAPP": 250, "AUTO_NYR": 350, "AUTO_EFF": 1.3, "AFRT_SURFACE": .8,
    "DRAIN_IDEP": 6000, "FILTER_RATIO": 40, "FILTER_CON": .5, "GWATN": .35, "GWATSPCON": .005,
}
HINTS = {
    "POT_FR": "Set a contributing area and POT_VOLX storage before impounding water.",
    "SDRAIN": "Check the basin tile equation selector ITDRN. Use DDRAIN to set installation depth.",
    "RSDIN": "Mass already covering the soil at the start; this is not a minimum residue rule.",
    "IGRO": "For a crop already growing, set PLANT_ID, initial leaf area, biomass and heat units.",
    "CN2": "Higher numbers generally increase direct runoff. SWAT limits the initial number to 35–98.",
    "USLE_P": "1 means no reduction; lower values reduce estimated erosion.",
    "DDRAIN": "Zero defers to the basin setting. Check the soil and impermeable layer depths.",
    "URBLU": "A zero urban type disables urban simulation.",
    "IRRNO": "Use the reach, reservoir or aquifer subbasin ID. Zero defaults to the watershed HRU number.",
    "IRR_NO": "Zero inherits IRRNO; otherwise use the reach, reservoir or aquifer subbasin ID.",
    "IRR_NOA": "Zero inherits IRRNO; otherwise use the reach, reservoir or aquifer subbasin ID.",
    "HEATUNITS": "This build replaces values below 700 with 1700.",
    "BIO_TARG": "Zero lets SWAT simulate growth without a target.",
    "HI_TARG": "Zero uses the plant model rather than a fixed target.",
    "CNOP": "Zero leaves the previous runoff curve number in place.",
    "HI_OVR": "Zero uses the simulated harvest index.",
    "MANURE_KG": "Zero uses 95% of the biomass eaten.",
    "AUTO_WSTRS": "Use a stress fraction for type 1, millimetres of soil deficit for type 2.",
    "AUTO_NSTRS": "Higher thresholds initiate application under milder nitrogen stress.",
    "GWATL": "Zero uses the square root of HRU area in km².", "GWATD": "Zero uses 3/64 of channel width.",
    "GWATS": "Zero uses 75% of HRU slope.",
}
