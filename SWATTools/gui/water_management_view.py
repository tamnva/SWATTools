"""Water withdrawals, transfers and point-source controls for both management views."""
from __future__ import annotations

import calendar
import csv
from io import StringIO

import streamlit as st

from SWATTools.model_setup.reservoir_scenario import Project
from SWATTools.model_setup.water_management import (
    FREQUENCIES, LOADS, RULES, USES, PointSource, Transfer, WaterUse, periods,
)
from SWATTools.model_setup.water_project import constant_loads, current_use, existing_transfers, point_file


def _use(key, basins, reservoirs, project, plans):
    variable = st.selectbox("Water source", list(USES), format_func=lambda k: f"{USES[k]} · {k}", key=key+"_use")
    reservoir = variable == "WURESN"
    if reservoir and not reservoirs:
        st.info("Add a reservoir before assigning reservoir withdrawals.")
        return
    site = st.selectbox("Reservoir ID" if reservoir else "Subbasin ID", reservoirs if reservoir else basins,
                        key=f"{key}_{variable}_site")
    current = next((p for p in plans if isinstance(p, WaterUse) and (p.variable, p.site) == (variable, site)), None)
    if current is None:
        current = current_use(project, variable, site) if project else WaterUse(variable, site, [0.] * 12)
    st.caption("Average daily withdrawals by month, in 10⁴ m³/day. For example, 0.1 removes 1,000 m³/day. "
               "Water leaves the basin except for any specified reservoir return.")
    if variable == "WUSHAL":
        st.caption("Negative shallow aquifer values supply recharge instead.")
    prefix = f"{key}_{variable}_{site}"
    cols = st.columns(3)
    values = [cols[i % 3].number_input(calendar.month_name[i+1], min_value=None if variable == "WUSHAL" else 0.,
                                      value=float(v), step=.01, format="%.5f", key=f"{prefix}_{i}")
              for i, v in enumerate(current.monthly)]
    fraction = None
    if reservoir:
        fraction = st.number_input("Fraction returned downstream · WURTNF", 0., 1.,
                                   float(current.return_fraction or 0), step=.01, key=prefix+"_ret")
    return WaterUse(variable, site, values, fraction)


def _transfer(key, reaches, reservoirs, project):
    existing = existing_transfers(project) if project else {}
    selected = st.selectbox("Transfer", [None, *existing], format_func=lambda n: f"Edit transfer {n}" if n else "New transfer",
                            key=key+"_tr") if existing else None
    current = existing.get(selected)
    sites = [(1, n) for n in reaches] + [(2, n) for n in reservoirs]
    if len(sites) < 2:
        st.info("Transfers require two distinct water bodies.")
        return

    def label(pair):
        return ("Reach " if pair[0] == 1 else "Reservoir ") + str(pair[1])

    key += f"_{selected}"
    left, right = st.columns(2)
    source = left.selectbox("Divert from", sites, format_func=label, disabled=bool(current),
                            index=sites.index((current.source_type, current.source)) if current else 0,
                            key=key+"_source")
    destinations = [s for s in sites if s != source]
    dest = right.selectbox("Deliver to", destinations, format_func=label,
                           index=destinations.index((current.destination_type, current.destination)) if current else 0,
                           key=f"{key}_{source}_dest")
    rule = st.selectbox("Transfer rule", list(RULES), format_func=RULES.get,
                        index=current.rule-1 if current else 0, key=key+"_rule")
    amount = st.number_input("Fraction to divert" if rule == 1 else RULES[rule], min_value=0.,
                             value=float(current.amount) if current and current.rule == rule else 0.,
                             max_value=1. if rule == 1 else None, step=.01, format="%.3f", key=f"{key}_{rule}_amt")
    left, right = st.columns(2)
    first = left.number_input("First month", 1, 12, current.first_month if current else 1, key=key+"_first")
    last = right.number_input("Last month", 1, 12, current.last_month if current else 12, key=key+"_last")
    st.caption("Months can span December. Equal endpoints apply year-round in this build. A destination routed "
               "before the source receives the transfer on the following day. Check water balance at both locations.")
    if source[0] == 2:
        st.warning("Avoid emptying a reservoir: the transfer routine divides by the fraction left in storage.")
    return Transfer(*source, *dest, rule, amount, first, last, selected)


def _series(key, code, period):
    start, end, minutes = period
    dates = {8: ["YEAR"], 7: ["MONTH", "YEAR"], 10: ["DAY", "YEAR"], 6: ["DAY", "YEAR", "STEP"]}[code]
    header = [*dates, *LOADS]
    template = StringIO()
    writer = csv.writer(template)
    writer.writerow(header)
    for prefix in periods(code, start, end, minutes):
        writer.writerow([*prefix, *([0] * len(LOADS))])
    st.caption("Use the dated CSV template in order. DAY is day of year, STEP starts at 1. "
               "Monthly and yearly rows are daily averages, not totals.")
    st.download_button("Download blank series", template.getvalue(), f"{FREQUENCIES[code]}.csv",
                       "text/csv", key=key+"_template")
    upload = st.file_uploader("Completed series", type="csv", key=key+"_csv")
    if upload is None:
        return
    reader = csv.reader(StringIO(upload.getvalue().decode("utf-8-sig")))
    if next(reader, []) != header:
        raise ValueError("Keep the template's column names and order.")
    records = []
    for i, (row, prefix) in enumerate(zip(reader, periods(code, start, end, minutes), strict=True), 2):
        if row[:len(prefix)] != list(map(str, prefix)):
            raise ValueError(f"Unexpected time at CSV line {i}.")
        records.append([float(v) for v in row[len(prefix):]])
    return records


def _point(key, reaches, project, period):
    code = st.selectbox("Loading frequency", list(FREQUENCIES), format_func=FREQUENCIES.get, key=key+"_freq")
    key += f"_{code}"
    if code == 6 and period[2] <= 0:
        st.info("RECHOUR needs an existing subdaily model. The current model uses daily weather.")
        return
    sources = {c.number: project.lines[c.line+1][10:].decode("latin1").strip()
               for c in project.commands if c.code == code} if project else {}
    ident = st.selectbox("Source file", [None, *sources],
                         format_func=lambda n: "New point source" if n is None else f"Edit · {sources[n]}",
                         key=key+"_file") if sources else None
    if ident is not None:
        if code != 11:
            st.warning("This replaces the entire loading series for the selected source. Its routing is unchanged.")
        reach, area = 0, 0.
    else:
        reach = st.selectbox("Receiving reach", reaches, key=key+"_reach")
        area = st.number_input("Contributing area (km²)", min_value=0., format="%.3f", key=key+"_area",
                               help="Leave zero for a discharge without additional drainage area.") if code != 6 else 0.
    st.caption("Enter quantities per time step." if code == 6 else "Enter average quantities per day.")
    key += f"_{ident}"
    if code == 11:
        columns = st.columns(2)
        values = constant_loads(point_file(project, code, ident)) if ident is not None else [0.] * len(LOADS)
        records = [[columns[i % 2].number_input(label, min_value=0., value=values[i], format="%.5f", key=f"{key}_{k}")
                    for i, (k, label) in enumerate(LOADS.items())]]
    else:
        with st.expander("Constituents and units"):
            st.table([{"Column": k, "Quantity": label} for k, label in LOADS.items()])
        records = _series(key, code, period)
    if records:
        return PointSource(code, reach, area, records, ident)


def _label(plan):
    if isinstance(plan, WaterUse):
        return f"{USES[plan.variable]} {plan.site} · monthly water use"
    if isinstance(plan, Transfer):
        return f"Transfer {plan.source} → {plan.destination} · {RULES[plan.rule]}: {plan.amount:g}"
    target = f"file {plan.file_id}" if plan.file_id else f"reach {plan.reach}"
    return f"{FREQUENCIES[plan.frequency]} point source · {target}"


def water_editor(key: str, basins: list, reservoirs: list, period: tuple, plans: tuple,
                 project: Project | None = None) -> None:
    st.markdown("#### Water management")
    for i, plan in enumerate(plans):
        left, right = st.columns([4, 1])
        left.write(_label(plan))
        if right.button("Remove", key=f"{key}_remove_water_{i}"):
            st.session_state[key] = plans[:i] + plans[i+1:]
            st.rerun()
    action = st.radio("Water management option", ["Water use", "Transfer", "Point source"],
                      horizontal=True, key=key+"_action")
    reaches = sorted(project.reaches) if project else basins
    try:
        if action == "Water use":
            draft = _use(key, basins, reservoirs, project, plans)
        elif action == "Transfer":
            draft = _transfer(key, reaches, reservoirs, project)
        else:
            draft = _point(key, reaches, project, period)
        if draft and st.button("Assign water management", key=key+"_apply"):
            if isinstance(draft, WaterUse):
                plans = tuple(p for p in plans if not isinstance(p, WaterUse)
                              or (p.variable, p.site) != (draft.variable, draft.site))
            st.session_state[key] = (*plans, draft)
            st.rerun()
    except (ValueError, OSError, csv.Error) as error:
        st.error(f"Cannot prepare water management: {error}")
