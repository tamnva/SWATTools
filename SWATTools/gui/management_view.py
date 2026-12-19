"""Shared HRU management editor for model generation and scenario copies."""
from __future__ import annotations

from copy import deepcopy
from datetime import date
from pathlib import Path
from sqlite3 import Error as DatabaseError

import streamlit as st

from SWATTools.gui.management_guide import field_help, guide
from SWATTools.gui.reservoir_view import reservoir_controls
from SWATTools.gui.water_management_view import water_editor
from SWATTools.model_setup.management import (
    FRACTIONS, INTEGERS, ManagementPlan, event_lines, parse_schedule,
)
from SWATTools.model_setup.management_catalog import (
    CHOICES, DATABASE, DEFAULTS, LABELS, MGT, OPS, REMOVALS, SETTINGS,
)
from SWATTools.model_setup.management_project import (
    HRU, check_ids, companion_settings, project_hrus, project_tables, read_settings, setup_templates,
)
from SWATTools.model_setup.reservoir_scenario import Project
from SWATTools.model_setup.water_project import simulation_period


def _fields(names, values: dict, tables: dict, prefix: str, initial=False) -> dict:
    result = {}
    columns = st.columns(2)
    for i, key in enumerate(names):
        label = f"{LABELS[key]} · {key}"
        value = values.get(key, DEFAULTS.get(key, 0))
        options = CHOICES.get(key)
        if key in DATABASE:
            options = dict(tables[DATABASE[key]])
            if initial:
                options = {0: "Not set", **options}
        with columns[i % 2]:
            kwargs = {"key": f"{prefix}_{key}", "help": field_help(key)}
            if options is not None:
                ids = list(options)
                result[key] = st.selectbox(
                    label, ids, index=ids.index(value) if value in ids else None,
                    format_func=lambda n, labels=options: f"{n} · {labels[n]}",
                    placeholder="Select a value", **kwargs,
                )
            elif key in INTEGERS:
                result[key] = st.number_input(label, min_value=0, max_value=10 if key == "SALT_FLAG" else None,
                                              value=int(value), step=1, **kwargs)
            else:
                maximum = 1.0 if key in FRACTIONS else 100.0 if key in REMOVALS else None
                result[key] = st.number_input(label, min_value=None if key == "DIVMAX" else 0.0,
                                              max_value=maximum, value=float(value), format="%.5f",
                                              step=.01 if maximum == 1 else .1, **kwargs)
    return result


def _timing(event: dict) -> str:
    if "HUSC" in event:
        return f"Heat fraction {event['HUSC']:g}"
    year = f"{event['YEAR']}-" if "YEAR" in event else ""
    return f"{year}{event['MONTH']:02}-{event['DAY']:02}"


def _summary(years: list, dated: bool, tables: dict) -> None:
    catalog = OPS if dated else MGT
    rows = []
    for year, events in enumerate(years, 1):
        for event in events:
            op = catalog[event["MGT_OP"]]
            details = []
            for key in op.slots.values():
                value = event.get(key)
                if value is not None and (value or key in CHOICES):
                    name = tables[DATABASE[key]].get(value) if key in DATABASE else None
                    details.append(f"{key}: {name or value}")
            row = {} if dated else {"Year": year}
            rows.append({**row, "Trigger": _timing(event), "Operation": op.name, "Inputs": " · ".join(details)})
        if not dated and not events:
            rows.append({"Year": year, "Trigger": "—", "Operation": "No operations", "Inputs": ""})
    if rows:
        st.dataframe(rows, hide_index=True, width="stretch")
    elif dated:
        st.caption("No dated practices.")


def _events(events: list, draft: dict, tables: dict, key: str, dated: bool, start: int) -> None:
    catalog = OPS if dated else MGT
    prefix = f"{key}_{draft['revision']}"

    def label(i):
        if i < 0:
            return "New entry"
        event = events[i]
        return f"{i+1}. {_timing(event)} · {catalog[event['MGT_OP']].name}"

    index = st.selectbox("Schedule entry", range(-1, len(events)), format_func=label, key=prefix + "_entry")
    original = events[index] if index >= 0 else {}
    codes = [n for n in catalog if dated or n != 17]
    prefix += f"_{index}"
    code = st.selectbox("Dated practice" if dated else "Field operation", codes,
                        index=codes.index(original.get("MGT_OP", codes[0])),
                        format_func=lambda n: f"{n} · {catalog[n].name}", key=prefix + "_code")
    op = catalog[code]
    st.caption(op.meaning)
    if op.caution:
        st.warning(op.caution)
    event = {"MGT_OP": code}
    if dated or st.radio("Timing", ["Calendar day", "Heat units"], index=int("HUSC" in original),
                         key=prefix + "_timing", horizontal=True) == "Calendar day":
        cols = st.columns(3 if dated else 2)
        if dated:
            event["YEAR"] = cols[2].number_input("Calendar year", 1, 9999, original.get("YEAR", start),
                                                 key=prefix + "_year")
        event["MONTH"] = cols[0].number_input("Month", 1, 12, original.get("MONTH", 1), key=prefix + "_month")
        event["DAY"] = cols[1].number_input("Day", 1, 31, original.get("DAY", 1), key=prefix + "_day")
    else:
        event["HUSC"] = st.number_input("Heat-unit fraction · HUSC", min_value=.001,
                                        value=max(.001, original.get("HUSC", .15)), step=.01, format="%.3f",
                                        help="Annual heat fraction before planting; crop heat fraction during growth.",
                                        key=prefix + "_heat")
    defaults = original if code == original.get("MGT_OP") else {}
    if not dated and code == 19:
        defaults = {"PEREN": 1, **defaults}
    event.update(_fields(op.slots.values(), defaults, tables, f"{prefix}_{code}"))

    def change(action):
        if action == "save":
            if index < 0:
                events.append(event)
            else:
                events[index] = event
        elif action == "delete":
            events.pop(index)
        else:
            events.insert(index + action, events.pop(index))
        draft["revision"] += 1

    try:
        event_lines(event, dated)
        check_ids(event, tables)
        valid = True
    except ValueError as error:
        valid = False
        st.caption(f"To save this entry: {error}")
    cols = st.columns(4 if index >= 0 else 1)
    cols[0].button("Add entry" if index < 0 else "Update entry", key=prefix + "_save",
                   on_click=change, args=("save",), disabled=not valid)
    if index >= 0:
        cols[1].button("Move up", key=prefix + "_up", on_click=change, args=(-1,), disabled=index == 0)
        cols[2].button("Move down", key=prefix + "_down", on_click=change, args=(1,), disabled=index == len(events)-1)
        cols[3].button("Delete entry", key=prefix + "_delete", on_click=change, args=("delete",))


def _rotation(draft: dict, tables: dict, key: str, start: int) -> None:
    years = draft["rotation"]
    st.caption("SWAT repeats these years in order. Each year ends automatically (code 17). "
               "Use an empty year for no field work. Put calendar dates in order.")
    _summary(years, False, tables)

    def set_year(action):
        if action == "delete":
            years.pop(index)
            selected = min(index, len(years)-1)
        elif action == "empty":
            years[index] = []
            selected = index
        else:
            years.append(deepcopy(years[index]) if action == "copy" else [])
            selected = len(years)-1
        st.session_state[key + "_year"] = selected
        draft["revision"] += 1

    index = st.selectbox("Rotation year", range(len(years)), format_func=lambda i: f"Year {i+1}", key=key + "_year")
    cols = st.columns(4)
    for col, (name, action) in zip(cols, (("Add year", "add"), ("Duplicate year", "copy"),
                                         ("Clear year", "empty"), ("Delete year", "delete"))):
        col.button(name, key=key + "_" + action, on_click=set_year, args=(action,),
                   disabled=action == "delete" and len(years) == 1)
    _events(years[index], draft, tables, f"{key}_rotation_{index}", False, start)


def _assignment_label(plan: ManagementPlan) -> str:
    changes = list(plan.settings)
    if plan.rotation is not None:
        changes.append(f"{len(plan.rotation)} rotation year(s)")
    if plan.practices is not None:
        changes.append(f"{len(plan.practices)} dated practice(s)")
    return f"{len(plan.targets)} HRU(s) from {plan.targets[0]} · {', '.join(changes)}"


def _editor(key: str, hrus: dict[str, HRU], tables: dict, template, start: int, plans: tuple,
            *, scenario: bool = False) -> tuple:
    state = st.session_state
    version = key + f"_{state.setdefault(key + '_version', 0)}"
    if plans:
        st.markdown("#### Assigned changes")
        for plan in plans:
            with st.expander(_assignment_label(plan)):
                st.text(", ".join(plan.targets))
                if plan.settings:
                    st.write(plan.settings)
                if plan.rotation is not None:
                    _summary(plan.rotation, False, tables)
                if plan.practices is not None:
                    _summary([plan.practices], True, tables)
        editing = st.selectbox("Assignment", range(-1, len(plans)),
                               format_func=lambda i: "New group" if i < 0 else _assignment_label(plans[i]),
                               key=version + "_edit")
    else:
        editing = -1
    current = plans[editing] if editing >= 0 else None
    other = tuple(p for i, p in enumerate(plans) if i != editing)
    if current and st.button("Remove assignment", key=version + "_remove"):
        state[key] = other
        state[key + "_version"] += 1
        st.rerun()
    used = {name for p in other for name in p.targets}
    available = {name: h for name, h in hrus.items() if name not in used}
    if not available:
        st.info("All HRUs have assignments. Select an assignment to edit it.")
        return plans

    st.markdown("#### Target HRUs")
    version += f"_{editing}"
    left, right = st.columns(2)
    land = left.multiselect("Land use", sorted({h.land for h in available.values()}), key=version + "_land",
                            placeholder="All land uses")
    subs = right.multiselect("Subbasins", sorted({h.subbasin for h in available.values()}),
                             key=version + "_subs", placeholder="All subbasins")
    matches = [n for n, h in available.items() if (not land or h.land in land) and (not subs or h.subbasin in subs)]
    if not matches:
        st.info("No unassigned HRUs match these filters.")
        return plans
    all_matches = st.checkbox(f"Use all {len(matches)} matching HRUs", key=version + "_all")
    targets = matches if all_matches else st.multiselect(
        "HRUs to change", matches, default=[t for t in current.targets if t in matches] if current else matches[:1],
        format_func=lambda n: hrus[n].label, key=version + "_targets",
    )
    if not targets:
        st.info("Select at least one HRU.")
        return plans
    selected = current.edit_template if current else None
    name = st.selectbox("Template HRU", targets, format_func=lambda n: hrus[n].label, key=version + "_template",
                        index=targets.index(selected) if selected in targets else 0,
                        help="Start from this HRU’s current inputs. Unselected sections stay unchanged.")
    version += "_" + name
    mgt, ops, extra = template(name)
    with st.expander("Inspect existing inputs" if scenario else "Inspect setup defaults"):
        try:
            st.caption("Crop rotation · " + name)
            _summary(parse_schedule(mgt[30:]), False, tables)
            st.caption("Dated conservation practices")
            _summary([parse_schedule(ops, True)], True, tables)
        except ValueError as error:
            st.warning(f"Cannot display the full schedule: {error}")
        st.dataframe([{"Variable": k, "Meaning": LABELS[k], "Value": v}
                      for k, v in {**read_settings(mgt), **extra}.items()], width="stretch", hide_index=True)
    settings = {**read_settings(mgt), **extra}
    if current:
        settings.update(current.settings)
    st.caption(f"{len(targets)} target(s). Only selected settings and schedules are included. "
               "Changing the template starts a different draft.")
    selective = scenario and len(targets) > 1
    if selective:
        selective = not st.checkbox(
            "Copy entire edited schedules to all targets",
            value=bool(current and len(current.targets) > 1 and current.edit_template is None), key=version + "_full",
            help="Leave off to change only edited fields on matching operations, keeping each HRU’s own rates, "
                 "crops and dates. Enable to replace selected schedules even if operations differ.",
        )
        if selective:
            st.caption("Only differences from the template will be applied. Operation sequences must match.")
    elif not scenario and len(targets) > 1:
        st.caption("Edited schedules replace the selected HRUs’ database schedules.")
    st.markdown("#### HRU settings")
    fields = st.multiselect("Settings to override", SETTINGS,
                            default=list(current.settings) if current else [],
                            format_func=lambda k: f"{k} · {LABELS[k]}", key=version + "_header",
                            placeholder="Keep existing values")
    overrides = _fields(fields, settings, tables, version, initial=True)
    draft_key = version + "_draft"
    if draft_key not in state:
        state[draft_key] = {"revision": 0}
    draft = state[draft_key]
    with st.container(border=True):
        rotate = st.checkbox("Edit crop rotation and field operations", key=version + "_rotate",
                             value=current is not None and current.rotation is not None)
        if rotate:
            if "rotation" not in draft:
                draft["rotation"] = (deepcopy(current.rotation) if current and current.rotation is not None
                                     else parse_schedule(mgt[30:]))
            _rotation(draft, tables, version, start)
    with st.container(border=True):
        practices = st.checkbox("Edit dated conservation practices", key=version + "_practices",
                                value=current is not None and current.practices is not None)
        if practices:
            if "practices" not in draft:
                draft["practices"] = (deepcopy(current.practices) if current and current.practices is not None
                                      else parse_schedule(ops, True))
            st.caption("Up to 20 entries, earliest first. An empty list removes the practice schedule.")
            _summary([draft["practices"]], True, tables)
            _events(draft["practices"], draft, tables, version + "_dated", True, start)
    st.caption("Add or update entries first. Only the settings and schedule rows shown in the draft are assigned.")
    if st.button("Update assignment" if current else "Assign to selected HRUs", key=version + "_assign",
                 disabled=not (fields or rotate or practices)):
        check_ids(overrides, tables, initial=True)
        plan = ManagementPlan(targets, overrides, deepcopy(draft["rotation"]) if rotate else None,
                              deepcopy(draft["practices"]) if practices else None,
                              edit_template=name if selective else None)
        state[key] = (*other, plan)
        state[key + "_version"] += 1
        state.pop(draft_key, None)
        st.rerun()
    return plans


def scenario_management(project: Project, disabled: bool) -> tuple:
    if disabled:
        st.info("Management editing is available after the current job finishes.")
        return ()
    hrus = project_hrus(project)
    # Discard stale drafts after an in-place save or an external input edit.
    paths = {project.figure, *(project.folder / name for name in hrus)}
    paths.update(p for h in hrus.values() for p in (h.subfile, h.hru, h.ops, h.drain) if p)
    paths.update(p for p in project.folder.iterdir()
                 if p.suffix.lower() in {".wus", ".res", ".cio", ".dat", ".txt", ".ptf", ".pnt", ".rec", ".ps",
                                         ".day", ".mon", ".yr", ".hr"})
    revision = hash(frozenset((p, p.stat().st_mtime_ns) for p in paths))
    key = f"_management_{project.folder}_{revision}"

    def template(name):
        hru = hrus[name]
        mgt = (project.folder / name).read_text(encoding="latin1").splitlines()
        ops = hru.ops.read_text(encoding="latin1").splitlines()[1:] if hru.ops else []
        return mgt, ops, companion_settings(hru)

    state = st.session_state
    water_key = key + "_water"
    water = state.get(water_key, ())
    if st.radio("Management area", ["HRU management", "Water management"], horizontal=True,
                key=key+"_section") == "Water management":
        basins = sorted({h.subbasin for h in hrus.values()})
        water_editor(water_key, basins, sorted(project.reservoirs), simulation_period(project), water, project)
    else:
        _editor(key, hrus, project_tables(project.folder), template, project.year,
                state.get(key, ()), scenario=True)
    return state.get(key, ()) + water


@st.dialog("SWAT input reference", width="large")
def setup_guide() -> None:
    guide("setup_reference")


@st.dialog("Water management", width="large")
def _setup_dialog(key: str, folder: Path, database: Path, start: int, end: int,
                  reservoir_key: str, hru_ready: bool):
    views = ["Reservoirs"]
    if hru_ready:
        views.extend(["HRU management", "Water use and routing"])
    view = st.radio("View", [*views, "Management guide"],
                    horizontal=True, key=key + "_view")
    if view == "Management guide":
        guide(key + "_help")
        return
    try:
        reservoirs = st.session_state[reservoir_key]
        if view == "Reservoirs":
            draft = reservoir_controls(folder / "riv1.shp", reservoirs, disabled=False)
            st.caption("Save to apply these reaches and storage settings to the next TxtInOut generation. "
                       "Clear the reach selection and save to remove all reservoirs.")
            if st.button("Save reservoirs", key=key + "_save_reservoirs", type="primary",
                         disabled=draft is None):
                st.session_state[reservoir_key] = draft
                st.rerun()
            return
        hrus, tables, template = setup_templates(folder, database)
        if view == "Water use and routing":
            basins = sorted({h.subbasin for h in hrus.values()})
            period = date(start, 1, 1), date(end, 12, 31), 0
            water_editor(key + "_water", basins, list(range(1, len(reservoirs)+1)),
                         period, st.session_state[key + "_water"])
        else:
            _editor(key, hrus, tables, template, start, st.session_state[key])
    except (OSError, ValueError, DatabaseError, KeyError) as error:
        st.error(f"Cannot prepare management inputs: {error}")


def setup_management(folder: Path, database: Path, start: int, end: int, reservoir_defaults: tuple,
                     defaults: tuple, disabled: bool, *, hru_ready: bool) -> tuple[tuple, tuple]:
    # Reservoirs belong to the reach network, not the HRU overlay or dialog widgets.
    network = folder / "riv1.dbf"
    reservoir_key = f"_reservoirs_{network}_{network.stat().st_mtime_ns}"
    reservoirs = st.session_state.setdefault(reservoir_key, reservoir_defaults)
    overlay = folder / "hrus.csv"
    key = f"_setup_management_{overlay}_{overlay.stat().st_mtime_ns if overlay.exists() else 0}_{database}"
    plans = st.session_state.setdefault(key, tuple(p for p in defaults if isinstance(p, ManagementPlan)))
    water = st.session_state.setdefault(key + "_water", tuple(p for p in defaults if not isinstance(p, ManagementPlan)))
    if st.button("Water management", disabled=disabled, key="edit_management", width="stretch"):
        _setup_dialog(key, folder, database, start, end, reservoir_key, hru_ready)
    if reservoirs:
        st.caption("Reservoirs: " + ", ".join(f"{i} → reach {r.reach}" for i, r in enumerate(reservoirs, 1)))
    if not hru_ready:
        st.caption("Create HRUs in step 4 to assign field operations and water use.")
        return reservoirs, ()
    if plans or water:
        st.caption(f"{len(plans)} HRU group(s) · {sum(len(p.targets) for p in plans)} HRUs · "
                   f"{len(water)} water assignment(s)")
    else:
        st.caption("Crop rotations and operations use database defaults unless assigned.")
    return reservoirs, plans + water
