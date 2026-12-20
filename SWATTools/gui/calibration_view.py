"""Streamlit presentation helpers for the Calibration stage."""

from __future__ import annotations

from pathlib import Path
import json
from typing import Any
from tempfile import TemporaryDirectory

import pandas as pd
import altair as alt
import streamlit as st

from SWATTools.run_model.selection_json import read_selection, selection_json
from SWATTools.run_model.get_hru_info import get_hru_info
from SWATTools.run_model.observed_file_names import observed_file_names
from SWATTools.run_model.output_catalogue import (
    LOCATIONS, RESERVOIR_FILES, location_ids, normalize_outputs, output_catalogue, reservoir_file,
    validate_outputs, variable_name,
)
from SWATTools.run_model.behavioral import (
    behavioral_uncertainty_table, read_behavioral_observations, select_behavioral_simulations,
)
from SWATTools.run_model.objectives import OBJECTIVE_FUNCTIONS, calculate_performance_table
from SWATTools.run_model.rswat_compat import prepare_observed_data
from SWATTools.run_model.manual_run import manual_plot_data, run_automatic_swat, run_manual_swat
from SWATTools.gui.app_support import background_job_running, session_zip, start_background_job
from SWATTools.gui.workflow import choose_path, is_hosted_streamlit
from SWATTools.compile_model.executable import packaged_executable

DATA = Path(__file__).resolve().parent.parent / "data"


def _sync_default_path(setting: str, default_setting: str, default: Path) -> None:
    """Update a path while it still follows its previous generated default."""
    resolved_default = str(default.expanduser().resolve())
    previous_default = st.session_state.get(default_setting)
    current = st.session_state.get(setting)
    follows_default = current is None
    if current is not None and previous_default is not None:
        try:
            follows_default = (
                Path(current).expanduser().resolve()
                == Path(previous_default).expanduser().resolve()
            )
        except (OSError, RuntimeError):
            follows_default = current == previous_default
    if follows_default:
        st.session_state[setting] = resolved_default
    st.session_state[default_setting] = resolved_default


def initialize_calibration_defaults(
    output_root: Path,
    model_folder: str | Path | None,
) -> None:
    """Set or refresh Calibration defaults from Model setup and package data."""
    st.session_state.setdefault("calibration_use_default_data", True)
    txtinout_default = (
        Path(model_folder).expanduser()
        if model_folder and Path(model_folder).is_dir()
        else output_root / "TxtInOut"
    )
    _sync_default_path(
        "calibration_working_folder", "_calibration_working_folder_default", output_root,
    )
    _sync_default_path(
        "calibration_txtinout_folder", "_calibration_txtinout_folder_default",
        txtinout_default,
    )
    _sync_default_path(
        "calibration_swat_executable", "_calibration_swat_executable_default",
        packaged_executable(),
    )
    _sync_default_path(
        "calibration_parameter_file", "_calibration_parameter_file_default",
        DATA / "default_data" / "default_swat_parameters.csv",
    )


def _render_path_selector(
    container: Any,
    label: str,
    setting: str,
    *,
    directory: bool,
    file_filter: str | None = None,
) -> None:
    """Render a platform-aware picker button with path tooltip and selection state."""
    current_path = str(st.session_state.get(setting) or "")
    selected_key = f"{setting}_selected"
    if container.button(
        f"Select {label}",
        key=f"select_{setting}",
        help=current_path or f"Choose {label.lower()}",
        type="primary",
        width="stretch",
    ):
        selected = choose_path(
            directory=directory,
            raster_name=label,
            file_filter=file_filter,
            target_key=setting,
            selected_key=selected_key,
        )
        if selected:
            selected_path = Path(selected).expanduser().resolve()
            is_valid = selected_path.is_dir() if directory else selected_path.is_file()
            if is_valid:
                st.session_state[setting] = str(selected_path)
                st.session_state[selected_key] = True
                st.rerun()


CALIBRATION_STEPS = (
    "1. Select input data", "2. Calibrate parameters",
    "3. Select model outputs", "4. Select observed data", "5. Run SWAT",
)


def _output_table() -> pd.DataFrame:
    if "calibration_outputs" not in st.session_state:
        st.session_state["calibration_outputs"] = read_selection(DATA / "user_data" / "user_outputs.json")
        st.session_state["calibration_outputs_revision"] = 0
    if "FileType" in st.session_state["calibration_outputs"]:
        st.session_state["calibration_outputs"] = normalize_outputs(st.session_state["calibration_outputs"])
    return st.session_state["calibration_outputs"]


def _load_observed_uploads() -> None:
    """Preview selected CSVs and retain a calibration-ready set when complete."""
    st.session_state.pop("_calibration_manual_performance", None)
    st.session_state.pop("calibration_observed_data", None)
    st.session_state.pop("calibration_observed_preview", None)
    st.session_state.pop("calibration_observed_error", None)
    st.session_state.pop("calibration_observed_preview_file", None)
    files = st.session_state.get("calibration_observed_uploads") or []
    if not files:
        return
    try:
        expected = observed_file_names(_output_table())["Observed file name"].tolist()
        selected = [file.name for file in files]
        if len(set(selected)) != len(selected) or not set(selected).issubset(expected):
            raise ValueError("Select files listed under Show accepted file names.")
        for name in selected:
            if expected.count(name) > 1:
                raise ValueError(f"{name} matches multiple outputs. Select only one source for this variable and location.")
        with TemporaryDirectory() as folder:
            paths = []
            for file in files:
                path = Path(folder) / file.name
                path.write_bytes(file.getvalue())
                paths.append(path)
            result = prepare_observed_data(paths)
        if result["message"]:
            raise ValueError(result["message"])
        st.session_state["calibration_observed_preview"] = result["data"]
        st.session_state["calibration_observed_data"] = {
            "files": selected, "data": result["data"], "outputs": _output_table().copy(),
        }
    except (OSError, ValueError, KeyError, UnicodeError) as error:
        st.session_state["calibration_observed_error"] = str(error)


def _performance_table_for_result(
    result: dict, observed: dict | None,
) -> pd.DataFrame | None:
    """Score all uploaded observed files against the completed ensemble run."""
    if not observed or not observed["outputs"].equals(result["outputs"]):
        return None

    # Completed results and uploaded observations are replaced, not edited in place.
    cached = st.session_state.get("_calibration_manual_performance")
    if cached is not None and cached[0] is result and cached[1] is observed:
        return cached[2]

    with TemporaryDirectory(prefix="swat_gui_observed_") as folder:
        observed_paths = []
        for stem, frame in observed["data"].items():
            filename = Path(stem).name
            if Path(filename).suffix.lower() != ".csv":
                filename = f"{filename}.csv"
            path = Path(folder) / filename
            frame.to_csv(path, index=False)
            observed_paths.append(path)
        performance = calculate_performance_table(observed_paths, result["manifest"])
    if performance is not None:
        st.session_state["_calibration_manual_performance"] = (result, observed, performance)
    return performance


def _behavioral_chart(band: pd.DataFrame, observed: pd.DataFrame | None, title: str):
    """Build the linked detail and date navigator from the shared percentile data."""
    data = band[["date", "lower_2_5", "median", "upper_97_5", "best_value"]].copy()
    data["observed"] = float("nan")
    if observed is not None:
        data = data.drop(columns="observed").merge(
            observed[["date", "value"]].rename(columns={"value": "observed"}),
            on="date", how="outer", validate="one_to_one",
        )
    data = data.sort_values("date")
    best_label = f"Best run · {band.best_simulation.iloc[0]}"
    band_label = "95% ensemble band"
    fields = ["observed", "best_value", "median"]
    labels = ["Observed", best_label, "Ensemble median"]
    colors = alt.Scale(domain=[*labels, band_label],
                       range=["#c45124", "#245995", "#147d73", "#57b8ac"])
    legend = alt.Legend(orient="top", title=None, columns=2)
    date_range = alt.selection_interval(name="date_range", encodings=["x"], clear="dblclick")
    hover = alt.selection_point(
        name="hover_date", fields=["date"], nearest=True, on="pointerover",
        clear="pointerout", empty=False,
    )
    base = alt.Chart(data)
    date = alt.X("date:T", title=None, scale=alt.Scale(domain=date_range))
    spread = base.transform_calculate(label=json.dumps(band_label)).mark_area(opacity=0.28, clip=True).encode(
        x=date, y=alt.Y("lower_2_5:Q", title="Model output"),
        y2="upper_97_5:Q", color=alt.Color("label:N", scale=colors, legend=legend),
    )
    traces = (
        base.transform_fold(fields, as_=["series", "value"])
        .transform_calculate(label=f"{labels!r}[indexof({fields!r}, datum.series)]")
        # Draw actual gaps in the observations instead of connecting across missing values.
        .mark_line(strokeWidth=1.6, clip=True, invalid="break-paths-show-domains")
        .encode(
            x=date, y=alt.Y("value:Q", title="Model output"),
            color=alt.Color("label:N", scale=colors, legend=legend),
            strokeDash=alt.condition(alt.datum.series == "median", alt.value([5, 3]), alt.value([1, 0])),
        )
    )
    hover_target = base.mark_point(opacity=0, clip=True).encode(x=date).add_params(hover)
    cursor = base.mark_rule(color="#8391a1", clip=True).encode(
        x=date, opacity=alt.condition(hover, alt.value(0.7), alt.value(0)),
        tooltip=[
            alt.Tooltip("date:T", title="Date", format="%d %b %Y"),
            alt.Tooltip("observed:Q", title="Observed", format=",.3f"),
            alt.Tooltip("best_value:Q", title=best_label, format=",.3f"),
            alt.Tooltip("median:Q", title="Ensemble median", format=",.3f"),
            alt.Tooltip("lower_2_5:Q", title="2.5th percentile", format=",.3f"),
            alt.Tooltip("upper_97_5:Q", title="97.5th percentile", format=",.3f"),
        ],
    ).transform_filter(hover)
    detail = alt.layer(spread, traces, hover_target, cursor).properties(
        height=340, width="container", title=title,
    )
    return _with_date_navigator(detail, base, "upper_97_5", date_range, "#57b8ac")


def _with_date_navigator(detail, base, field: str, date_range, color: str):
    """Keep calibration charts visually consistent and brush only in the overview."""
    navigator = base.mark_area(color=color, opacity=0.45).encode(
        x=alt.X("date:T", title=None), y=alt.Y(field, type="quantitative", axis=None),
    ).properties(height=56, width="container").add_params(date_range)
    return (
        alt.vconcat(detail, navigator, spacing=12)
        .configure_view(stroke=None)
        .configure_axis(gridColor="#8391a1", gridOpacity=0.16, tickSize=4)
        .configure_title(anchor="start", fontSize=15, offset=12)
        .configure_legend(symbolSize=90, labelFontSize=12)
    )


def _manual_calibration_chart(data: pd.DataFrame, title: str):
    """Show manual simulation and observations with hover and a date navigator."""
    date_range = alt.selection_interval(name="manual_dates", encodings=["x"], clear="dblclick")
    hover = alt.selection_point(
        name="manual_hover", fields=["date", "series"], nearest=True,
        on="pointerover", clear="pointerout", empty=False,
    )
    date = alt.X("date:T", title=None, scale=alt.Scale(domain=date_range))
    colors = alt.Scale(domain=["Simulated", "Observed"], range=["#245995", "#c45124"])
    base = alt.Chart(data)
    lines = base.mark_line(strokeWidth=1.7, clip=True, invalid="break-paths-show-domains").encode(
        x=date, y=alt.Y("value:Q", title="Model output"),
        color=alt.Color("series:N", scale=colors, legend=alt.Legend(orient="top", title=None)),
    )
    points = base.mark_circle(size=60, clip=True).encode(
        x=date, y=alt.Y("value:Q", title="Model output"),
        color=alt.Color("series:N", scale=colors),
        opacity=alt.condition(hover, alt.value(1), alt.value(0)),
        tooltip=[
            alt.Tooltip("series:N", title="Series"),
            alt.Tooltip("date:T", title="Date", format="%d %b %Y"),
            alt.Tooltip("value:Q", title="Value", format=",.3f"),
        ],
    ).add_params(hover)
    detail = alt.layer(lines, points).properties(height=340, width="container", title=title)
    # A single envelope gives the navigator a clean silhouette over both date ranges.
    overview = base.transform_aggregate(value="max(value)", groupby=["date"])
    return _with_date_navigator(detail, overview, "value", date_range, "#7094bb")


def _render_automatic_results(result: dict) -> None:
    """Choose a behavioral rule and plot one observed model output at a time."""
    manifest = result["manifest"]
    performance = result["performance"]
    start, end = manifest["evaluation_period"]
    st.subheader("Behavioral simulations")
    st.caption(
        f"Run {Path(manifest['output_dir']).parent.name} · "
        f"{manifest['n_parameter_sets']} simulations · {start} to {end}"
    )
    with st.expander("Performance table"):
        st.dataframe(performance, hide_index=True, width="stretch")
        if performance["error"].astype(bool).any():
            st.caption("See the error column for missing pairs and undefined scores.")

    labels = {}
    for number, filename, column, unit, _ in result["variables"].itertuples(index=False, name=None):
        labels[number] = f"{number}. {variable_name(filename, column)} · {filename}"
        if pd.notna(unit):
            labels[number] += f" · location {unit:g}"

    controls = st.columns(3)
    metric = controls[0].selectbox(
        "Performance metric", list(OBJECTIVE_FUNCTIONS), format_func=str.upper,
        key="calibration_behavioral_metric",
    )
    periods = [period for period in ("calibration", "validation", "all")
               if period in performance["period"].values]
    period = controls[1].selectbox("Scoring period", periods, key="calibration_behavioral_period")
    minimize = metric in {"rmse", "mae", "pbias"}
    threshold = controls[2].number_input(
        "Maximum average" if minimize else "Minimum average",
        value=10.0 if metric == "pbias" else (1.0 if minimize else 0.25),
        step=0.05, key=f"calibration_behavioral_threshold_{metric}",
        help="PBIAS uses absolute values. Average scores for variables with comparable units.",
    )
    available = sorted(performance.loc[
        performance["period"].eq(period) & performance[metric].notna(), "variable_number"
    ].unique().tolist())
    if not available:
        st.warning("No valid scores for this metric and period. Check the performance table.")
        return
    requested = st.multiselect(
        "Variables to average for selection", available, default=available[:1],
        format_func=labels.__getitem__, key="calibration_behavioral_variables",
    )
    if not requested:
        st.info("Select at least one variable to rank the simulations.")
        return
    ranked = select_behavioral_simulations(
        performance, metric=metric, threshold=threshold, variables=requested, period=period,
    )
    accepted = ranked.loc[ranked["behavioral"], "simulation"]
    st.caption(f"{len(accepted)} of {len(ranked)} simulations meet the threshold.")
    if accepted.empty:
        st.info("No simulations meet this threshold. Adjust the metric or threshold to plot results.")
        return
    # Offer outputs with scores among accepted runs so “best” is defined for the plotted variable.
    plot_options = sorted(performance.loc[
        performance["period"].eq(period) & performance[metric].notna()
        & performance["simulation"].isin(accepted), "variable_number"
    ].unique().tolist())
    variable = st.selectbox("Model output to plot", plot_options, format_func=labels.__getitem__,
                            key="calibration_behavioral_plot_variable")
    try:
        band = behavioral_uncertainty_table(ranked, manifest, variables=[variable],
                                            performance=performance)
        observed = read_behavioral_observations(result["observed_paths"], variable, manifest)
        # Long daily runs can exceed Altair's default row limit; keep every timestep.
        with alt.data_transformers.enable("default", max_rows=None):
            st.altair_chart(_behavioral_chart(band, observed, labels[variable]), width="stretch",
                            key="calibration_behavioral_chart")
    except (OSError, ValueError, KeyError, TypeError) as error:
        st.error(f"Could not plot behavioral simulations: {error}")
        return
    st.caption("Hover for daily values. Drag across the lower chart to zoom; double-click it to reset.")
    if len(accepted) == 1:
        st.caption("With one qualifying simulation, both percentile bounds coincide.")


def _render_automatic_calibration() -> None:
    """Collect ensemble settings without re-entering data from steps 1–4."""
    source = st.selectbox(
        "Parameter sets", ["Latin hypercube sampling (LHS)", "Upload parameter CSV"],
        key="calibration_auto_source",
    )
    count, seed, parameter_csv = 1, None, None
    columns = st.columns(3)
    if source == "Latin hypercube sampling (LHS)":
        count = columns[0].number_input("Number of parameter sets", min_value=1, value=10,
                                        key="calibration_auto_count")
        seed = columns[1].number_input("Random seed", min_value=0, value=42,
                                       key="calibration_auto_seed")
    else:
        uploaded = st.file_uploader(
            "Parameter sets CSV", type="csv", key="calibration_auto_parameter_upload",
            help="One row per run. Use the parameter names from step 2 as column headers. "
                 "An optional simulation_id column can label the runs.",
        )
        if uploaded is not None:
            parameter_csv = uploaded.getvalue()
    workers = columns[2].number_input("Parallel workers", min_value=1, value=2,
                                      key="calibration_auto_workers")
    observed = st.session_state.get("calibration_observed_data")
    outputs = _output_table()
    matching = bool(observed and observed["outputs"].equals(outputs))
    if not matching:
        st.info("Upload matching observed data in step 4 to score the ensemble.")
    st.caption("Running again replaces the previous automatic calibration results.")
    if st.button(
        "Run automatic calibration", key="calibration_run_automatic", type="primary",
        disabled=background_job_running() or not matching
        or (source == "Upload parameter CSV" and not parameter_csv),
    ):
        try:
            if not matching:
                return
            outputs = validate_outputs(outputs, st.session_state["calibration_txtinout_folder"])
            run_folder = (Path(st.session_state["calibration_working_folder"]).expanduser().resolve()
                          / "automatic_runs" / "latest")
            started = start_background_job(
                "Running and scoring the SWAT ensemble", "calibration_automatic_run",
                run_automatic_swat,
                st.session_state["calibration_txtinout_folder"],
                st.session_state["calibration_swat_executable"],
                st.session_state["calibration_parameter_file"],
                st.session_state["calibration_working_folder"],
                _parameter_table().copy(), outputs.copy(),
                {stem: frame.copy() for stem, frame in observed["data"].items()},
                function_kwargs={"run_directory": run_folder, "count": count, "seed": seed,
                                 "workers": workers, "parameter_csv": parameter_csv, "overwrite": True},
            )
            if started:
                runs = st.session_state.setdefault("calibration_session_runs", [])
                if str(run_folder) not in runs:
                    runs.append(str(run_folder))
                st.session_state.pop("calibration_automatic_result", None)
                st.rerun()
        except (OSError, ValueError, KeyError) as error:
            st.error(f"Could not start SWAT: {error}")
    if result := st.session_state.get("calibration_automatic_result"):
        _render_automatic_results(result)


def _location_options(filename: str, folder: Path) -> dict[int, str]:
    if not folder.is_dir():
        return {}
    if filename == "output.hru":
        return {
            row.hru_number: (f"hru {row.hru_number} · subbasin {row.subbasin_number} · "
                             f"{row.land_use} · {row.soil_type} · slope {row.slope}")
            for row in get_hru_info(folder).itertuples()
        }
    ids = sorted(location_ids(filename, folder))
    return {i: f"{LOCATIONS[filename]} {i}" for i in ids}


def _individual_outputs(table: pd.DataFrame) -> pd.DataFrame:
    """Expand grouped selections in the exact order used for observed files."""
    rows = [(file, name, "" if pd.isna(unit) else f"{unit:g}")
            for _, file, name, unit, _ in observed_file_names(table).itertuples(index=False, name=None)]
    return pd.DataFrame(rows, columns=table.columns)


def _store_outputs(table: pd.DataFrame) -> None:
    # Keep adjacent locations together so the reader scans the file once.
    # Keep series in the same order as the run manifest.
    rows = []
    for file, name, location in table.itertuples(index=False, name=None):
        if location and rows and rows[-1][:2] == [file, name]:
            rows[-1][2] += "," + location
        else:
            rows.append([file, name, location])
    st.session_state["calibration_outputs"] = pd.DataFrame(rows, columns=table.columns)
    st.session_state["calibration_outputs_revision"] += 1


def render_calibration_outputs() -> None:
    """Search all source files by variable name, description or unit."""
    st.subheader("Model outputs")
    folder = Path(st.session_state.get("calibration_txtinout_folder") or "").expanduser()
    rsv = ""
    reservoirs: dict[int, str] = {}
    try:
        if (folder / "file.cio").is_file():
            rsv = reservoir_file(folder)
            reservoirs = _location_options(rsv, folder)
    except (OSError, ValueError) as error:
        st.warning(f"Could not identify routed reservoirs: {error}")
    try:
        table = _individual_outputs(_output_table())
        options = {f"{v.label} · {file}": (file, name)
                   for (file, name), v in output_catalogue().items()
                   if file not in RESERVOIR_FILES or (reservoirs and file == rsv)}
    except (OSError, ValueError, KeyError) as error:
        st.error(f"Could not load model outputs: {error}")
        return
    busy = background_job_running()
    choice = st.selectbox(
        "Search output variables", sorted(options), index=None,
        placeholder="Type a name, process or unit, e.g. flow_out, evapotranspiration or mm",
        key="calibration_variable_search", disabled=busy,
    )
    if choice and choice in options:
        file, name = options[choice]
        locations = [""]
        if file in LOCATIONS:
            try:
                labels = reservoirs if file in RESERVOIR_FILES else _location_options(file, folder)
            except OSError as error:
                st.error(f"Could not read model locations: {error}")
                return
            key = f"calibration_locations_{file}_{folder}"
            if labels:
                ids = st.multiselect(f"Select {LOCATIONS[file]} locations", list(labels),
                                     format_func=labels.__getitem__, key=key, disabled=busy)
                locations = [str(i) for i in ids]
            else:
                raw = st.text_input(f"{LOCATIONS[file]} IDs (comma-separated)",
                                    key=key + "_manual", disabled=busy)
                locations = list(dict.fromkeys(i.strip() for i in raw.split(",") if i.strip()))
                if any(not i.isdecimal() or int(i) < 1 for i in locations):
                    st.error("Use positive whole numbers for location IDs.")
                    locations = []
                locations = list(dict.fromkeys(str(int(i)) for i in locations))
        existing = set(table.loc[(table.output_file == file) & (table.column_name == name), "location"])
        additions = [(file, name, loc) for loc in locations if loc not in existing]
        if locations and not additions:
            st.caption("Already selected.")
        if st.button("Add output", key="calibration_add_output", disabled=busy or not additions,
                     type="primary"):
            table = pd.concat([table, pd.DataFrame(additions, columns=table.columns)], ignore_index=True)
            _store_outputs(table)
            st.rerun()

    st.markdown("#### Selected outputs")
    if table.empty:
        st.info("Search above and add an output to continue.")
        return
    rows = []
    for file, name, loc in table.itertuples(index=False, name=None):
        item = output_catalogue().get((file, name))
        rows.append({"variable": name, "description": item.description if item else "",
                     "unit": item.unit if item else "", "file": file,
                     "location": f"{LOCATIONS[file]} {loc}" if loc else "outlet"})
    revision = st.session_state["calibration_outputs_revision"]
    selection = st.dataframe(
        pd.DataFrame(rows), hide_index=True, width="stretch", on_select="rerun",
        selection_mode="multi-row", key=f"calibration_selected_outputs_{revision}",
    )
    remove = selection.selection.rows
    if st.button("Remove selected", disabled=busy or not remove, key="calibration_remove_outputs"):
        _store_outputs(table.drop(index=remove))
        st.rerun()


def _parameter_table() -> pd.DataFrame:
    """Keep selected ranges independent of the editor's widget lifecycle."""
    if "calibration_ranges" not in st.session_state:
        st.session_state["calibration_ranges"] = read_selection(DATA / "user_data" / "user_parameters.json")
        st.session_state["calibration_ranges_revision"] = 0
    return st.session_state["calibration_ranges"]


def _store_ranges(table: pd.DataFrame) -> None:
    st.session_state["calibration_ranges"] = table.reset_index(drop=True)
    st.session_state["calibration_ranges_revision"] += 1


def _save_range_edits(widget_key: str) -> None:
    table = _parameter_table().copy()
    for row, changes in st.session_state[widget_key]["edited_rows"].items():
        for column, value in changes.items():
            table.at[int(row), column] = value
    table = table.drop(index=st.session_state[widget_key].get("deleted_rows", []))
    _store_ranges(table)


def render_calibration_parameters() -> None:
    """Edit selected calibration ranges without modifying packaged defaults."""
    st.subheader("Calibration parameters")
    try:
        table = _parameter_table()
    except (OSError, ValueError) as error:
        st.error(f"Could not load default parameter ranges: {error}")
        return
    key = f"calibration_ranges_editor_{st.session_state['calibration_ranges_revision']}"
    st.data_editor(
        table, key=key, hide_index=True, width="stretch", disabled=["Parameter"],
        num_rows="dynamic",
        on_change=_save_range_edits, args=(key,),
        column_config={
            "Change": st.column_config.SelectboxColumn(
                "Change", options=["absolute", "relative", "replace"], required=True,
            ),
            "Min": st.column_config.NumberColumn("Min", required=True),
            "Max": st.column_config.NumberColumn("Max", required=True),
        },
    )
    if (table["Min"].isna() | table["Max"].isna() | (table["Min"] > table["Max"])).any():
        st.error("Each parameter requires a minimum no greater than its maximum.")
    st.caption("Edit or delete parameter rows in the table. Use the sidebar to add parameters. Changes are kept for this session.")


def _render_manual_parameter_sliders(container: Any) -> None:
    """Edit one manual value per selected calibration parameter."""
    try:
        table = _parameter_table()
    except (OSError, ValueError) as error:
        container.error(f"Could not load calibration parameters: {error}")
        return
    if table.empty:
        container.info("Select parameters in step 2 first.")
        return
    selected_values = st.session_state.setdefault("calibration_manual_values", {})
    for index, row in table.iterrows():
        name = str(row["Parameter"]).strip()
        if not name:
            continue
        lower = pd.to_numeric(row["Min"], errors="coerce")
        upper = pd.to_numeric(row["Max"], errors="coerce")
        if pd.isna(lower) or pd.isna(upper) or lower > upper:
            container.warning(f"{name}: set Min below Max in step 2 to use a slider.")
            continue
        lower, upper = float(lower), float(upper)
        if lower == upper:
            selected_values[name] = lower
            container.caption(f"{name}: fixed at {lower:g}")
            continue
        previous = selected_values.get(name, (lower + upper) / 2)
        current = min(max(float(previous), lower), upper)
        selected_values[name] = container.slider(
            name, min_value=lower, max_value=upper, value=current,
            key=f"calibration_manual_{st.session_state['calibration_ranges_revision']}_{index}",
            help=f"{row['Change']} change; selected range {lower:g} to {upper:g}",
        )


def _parameter_database() -> pd.DataFrame:
    """Reuse the read-only search table until the selected file changes."""
    path = Path(st.session_state["calibration_parameter_file"]).expanduser().resolve()
    stat = path.stat()
    signature = (path, stat.st_mtime_ns, stat.st_size, stat.st_ino)
    cached = st.session_state.get("_parameter_database_cache")
    if cached is not None and cached[0] == signature:
        return cached[1]
    database = pd.read_csv(path)
    if not {"parameter", "absolute_min", "absolute_max"}.issubset(database.columns):
        raise ValueError("Database requires parameter, absolute_min and absolute_max columns.")
    database = database.dropna(subset=["parameter"]).drop_duplicates("parameter")
    st.session_state["_parameter_database_cache"] = (signature, database)
    return database


def _render_parameter_controls(container: Any) -> None:
    try:
        table = _parameter_table()
    except (OSError, ValueError) as error:
        container.error(f"Could not load default parameter ranges: {error}")
        return
    try:
        database = _parameter_database()
        available = database.loc[~database["parameter"].isin(table["Parameter"]), "parameter"].tolist()
        selected = container.selectbox(
            "Search SWAT parameter database", available, index=None,
            placeholder="Type a parameter name", key="calibration_add_parameter",
        )
        if container.button(
            "Add", type="primary", width="stretch", disabled=selected is None, key="calibration_add",
        ):
            source = database.loc[database["parameter"] == selected].iloc[0]
            lower, upper = float(source["absolute_min"]), float(source["absolute_max"])
            if pd.isna(lower) or pd.isna(upper) or lower > upper:
                raise ValueError("Selected parameter has invalid minimum/maximum bounds.")
            row: dict[str, Any] = dict.fromkeys(table.columns, "All")
            row.update(Parameter=selected, Change="replace", Min=lower, Max=upper)
            _store_ranges(pd.concat([table, pd.DataFrame([row])], ignore_index=True))
            st.rerun()
    except (OSError, ValueError) as error:
        container.error(f"Could not use SWAT parameter database: {error}")


def _save_default_data_setting() -> None:
    """Keep the toggle across stages and restore generated paths when enabled."""
    enabled = st.session_state["_calibration_use_default_data_widget"]
    st.session_state["calibration_use_default_data"] = enabled
    if enabled:
        for setting in (
            "calibration_working_folder", "calibration_txtinout_folder",
            "calibration_swat_executable", "calibration_parameter_file",
        ):
            st.session_state[setting] = st.session_state[f"_{setting}_default"]
            st.session_state[f"{setting}_selected"] = False

def _select_calibration_section(index: int) -> None:
    st.session_state["calibration_active_section"] = index


def _calibration_section(container: Any, index: int) -> Any:
    active = st.session_state.setdefault("calibration_active_section", 0)
    is_active = active == index
    status = "active" if is_active else "inactive"
    section = container.container(key=f"workflow_stage_calibration_{index}_{status}")
    # One click updates both panels without a separate browser expander state.
    header = section.container(key=f"calibration_step_header_{index}")
    header.button(
        CALIBRATION_STEPS[index],
        icon=":material/expand_more:" if is_active else ":material/chevron_right:",
        key=f"calibration_section_button_{index}", width="stretch",
        on_click=_select_calibration_section, args=(index,),
    )
    return section


def render_calibration_content() -> None:
    """Show only the content belonging to the open sidebar section."""
    active = st.session_state.get("calibration_active_section", 0)
    if active == 0:
        st.subheader("Input data")
        st.caption("Default input data" if st.session_state["calibration_use_default_data"]
                   else "Selected input data")
        for label, setting in (
            ("Working folder", "calibration_working_folder"),
            ("TxtInOut folder", "calibration_txtinout_folder"),
            ("SWAT executable", "calibration_swat_executable"),
            ("SWAT parameter database", "calibration_parameter_file"),
        ):
            st.markdown(f"**{label}**")
            st.text(st.session_state.get(setting) or "Not selected")
    elif active == 1:
        render_calibration_parameters()
    elif active == 2:
        render_calibration_outputs()
    elif active == 3:
        st.subheader("Accepted observed data filenames")
        if st.session_state.get("calibration_show_accepted_names"):
            try:
                st.dataframe(observed_file_names(_output_table()), hide_index=True, width="stretch")
            except (ValueError, KeyError) as error:
                st.error(f"Check Model outputs: {error}")
            st.caption("Observed data template (CSV)")
            st.code(
                "date,value,calibration_or_validation\n"
                "2026-06-26,0.118,calibration\n"
                "2026-06-27,,calibration\n"
                "2026-06-28,0.121,\n"
                "2026-06-29,0.123,calibration\n"
                "2026-06-30,0.125,calibration\n"
                "2026-07-01,0.132,validation\n"
                "2026-07-02,,validation\n"
                "2026-07-03,0.128,\n"
                "2026-07-04,,\n"
                "2026-07-05,0.130,validation",
                language=None,
            )
            st.caption(
                "Leave value blank for a missing measurement (not zero). Leave "
                "calibration_or_validation blank to exclude the row from both periods."
            )
        else:
            st.info("Click Show accepted file names in the sidebar to view the required observed files.")
        if error := st.session_state.get("calibration_observed_error"):
            st.error(f"Could not read observed files: {error}")
        preview = st.session_state.get("calibration_observed_preview")
        if preview:
            st.markdown("#### Observed data preview")
            table_column, plot_column = st.columns([1, 2], gap="medium")
            with table_column:
                selected = st.selectbox(
                    "Observed file", list(preview), key="calibration_observed_preview_file",
                )
                frame = preview[selected]
                st.dataframe(frame, hide_index=True, width="stretch")
            with plot_column:
                st.markdown(f"**{selected}**")
                chart_data = frame.assign(date=pd.to_datetime(frame["date"]))
                st.line_chart(chart_data, x="date", y="value", width="stretch")
        loaded = st.session_state.get("calibration_observed_data")
        if loaded:
            if loaded["outputs"].equals(_output_table()):
                st.success(f"Loaded {len(loaded['data'])} observed files.")
            else:
                st.warning("Model outputs changed. Reload the observed files for the new selections.")
    elif active == 4:
        st.subheader("Run SWAT")
        manual = st.session_state.get("calibration_run_mode", "Manual") == "Manual"
        if manual and (model_copy := st.session_state.get("calibration_manual_model_dir")):
            st.caption("TxtInOut copy for the latest run")
            st.code(str(model_copy), language=None)
        if manual:
            parameter_column, plot_column = st.columns([1, 2], gap="medium")
            with parameter_column:
                st.markdown("#### Parameter values")
                _render_manual_parameter_sliders(st)
                nutrients = st.checkbox(
                    "Run nutrient processes",
                    value=st.session_state.get("calibration_nutrients", True),
                    key="calibration_run_nutrients",
                    disabled=background_job_running(),
                    help="Uncheck to disable nutrient and other constituent processes in this run's TxtInOut copy.",
                )
                st.session_state["calibration_nutrients"] = nutrients
                if st.button("Run SWAT", key="calibration_run_manual",
                             type="primary", disabled=background_job_running()):
                    try:
                        outputs = validate_outputs(_output_table(), st.session_state["calibration_txtinout_folder"])
                        run_folder = (Path(st.session_state["calibration_working_folder"])
                                      .expanduser().resolve() / "manual_runs" / "latest")
                        started = start_background_job(
                            "Running SWAT with selected parameters", "calibration_manual_run",
                            run_manual_swat,
                            st.session_state["calibration_txtinout_folder"],
                            st.session_state["calibration_swat_executable"],
                            st.session_state["calibration_parameter_file"],
                            st.session_state["calibration_working_folder"],
                            _parameter_table().copy(),
                            dict(st.session_state.get("calibration_manual_values", {})),
                            outputs,
                            function_kwargs={"run_directory": str(run_folder),
                                             "constituent_processes": nutrients, "overwrite": True},
                        )
                        if started:
                            runs = st.session_state.setdefault("calibration_session_runs", [])
                            if str(run_folder) not in runs:
                                runs.append(str(run_folder))
                            st.session_state["calibration_manual_model_dir"] = str(
                                run_folder / "results" / "TxtInOut_1")
                            st.session_state.pop("calibration_manual_result", None)
                            st.session_state.pop("_calibration_manual_performance", None)
                            st.session_state.pop("calibration_plot_variable", None)
                            st.rerun()
                    except (OSError, ValueError, KeyError) as error:
                        st.error(f"Could not start SWAT: {error}")
                st.caption("Runs one set and replaces the previous manual results. Source inputs stay unchanged.")
            with plot_column:
                st.markdown("#### Plot results")
                result = st.session_state.get("calibration_manual_result")
                if result:
                    variable = st.selectbox(
                        "Output variable", range(len(result["series"])),
                        format_func=lambda index: result["series"][index]["label"],
                        key="calibration_plot_variable",
                    )
                    observed = st.session_state.get("calibration_observed_data")
                    if observed and not observed["outputs"].equals(result["outputs"]):
                        st.warning("Observed data use different outputs. Reload them in step 4.")
                    chart = manual_plot_data(result, variable, observed)
                    # Preserve every daily point, even when both traces exceed the default row limit.
                    with alt.data_transformers.enable("default", max_rows=None):
                        plot = _manual_calibration_chart(chart, result["series"][variable]["label"])
                        # Scope responsive canvas sizing to this plot so its axes
                        # cannot extend beyond the controls in the results column.
                        with st.container(key="calibration_manual_plot_frame"):
                            st.altair_chart(plot, width="stretch", key="calibration_manual_chart")
                    st.caption("Hover for values. Drag across the lower chart to zoom; double-click it to reset.")
                    if "Observed" not in chart["series"].values:
                        if observed and observed["outputs"].equals(result["outputs"]):
                            st.caption("No observed file was uploaded for this output variable. Check the accepted file names in step 4.")
                        else:
                            st.caption("No matching observed data loaded. Check step 4.")
                    else:
                        simulated_dates = chart.loc[chart.series == "Simulated", "date"]
                        observed_dates = chart.loc[chart.series == "Observed", "date"]
                        if not observed_dates.between(simulated_dates.min(), simulated_dates.max()).any():
                            st.warning(
                                "Observed and simulated periods do not overlap: "
                                f"simulation {simulated_dates.min():%Y-%m-%d} to "
                                f"{simulated_dates.max():%Y-%m-%d}; observations "
                                f"{observed_dates.min():%Y-%m-%d} to "
                                f"{observed_dates.max():%Y-%m-%d}. Both are plotted, "
                                "but they cannot be compared until the dates overlap."
                            )
                    performance = _performance_table_for_result(result, observed)
                    if performance is not None:
                        st.markdown("##### Performance indices")
                        st.dataframe(performance, hide_index=True, width="stretch")
                        if performance["error"].astype(bool).any():
                            st.warning("Some performance rows contain missing values or could not be scored; see the Error column.")
                        st.caption("Metrics are calculated for each variable, simulation, and calibration/validation period using matching dates.")
                    st.caption("Showing the last completed run; slider edits apply to the next run.")
                else:
                    st.info("Select parameter values and press Run SWAT to plot results.")
        else:
            _render_automatic_calibration()
    else:
        st.info("Open a Calibration section in the sidebar to view its content.")


def render_calibration_sidebar(container: Any) -> None:
    """Render Calibration inputs and the TxtInOut readiness message."""
    # Older sessions could leave all steps closed.
    if st.session_state.get("calibration_active_section") is None:
        st.session_state["calibration_active_section"] = 0
    st.session_state["_calibration_use_default_data_widget"] = st.session_state[
        "calibration_use_default_data"
    ]
    use_default_data = container.toggle(
        "Use default data", key="_calibration_use_default_data_widget",
        on_change=_save_default_data_setting,
    )
    inputs = _calibration_section(container, 0)
    active = st.session_state["calibration_active_section"]
    if active == 0 and use_default_data:
        inputs.caption("Default folders and files are shown in the right panel.")
    if active == 0 and not use_default_data:
        _render_path_selector(
            inputs, "Working folder", "calibration_working_folder", directory=True,
        )
        _render_path_selector(
            inputs, "TxtInOut folder", "calibration_txtinout_folder", directory=True,
        )
        _render_path_selector(
            inputs, "SWAT executable", "calibration_swat_executable",
            directory=False, file_filter="Executable files (*.*)|*.*",
        )
        _render_path_selector(
            inputs, "SWAT parameter list",
            "calibration_parameter_file", directory=False,
            file_filter="CSV files (*.csv)|*.csv|All files (*.*)|*.*",
        )
    readiness = _calibration_section(container, 1)
    if active == 1:
        _render_parameter_controls(readiness)
        readiness.info("Use step 5 to run SWAT manually or sample these ranges in automatic mode.")
    outputs = _calibration_section(container, 2)
    if active == 2:
        outputs.caption("Search by variable or description, then select locations.")
    observed = _calibration_section(container, 3)
    if active == 3:
        observed.caption("Upload CSV files with date, value, and calibration_or_validation columns; extra columns are ignored.")
        if observed.button(
            "Show accepted file names", key="calibration_show_names", type="primary", width="stretch",
        ):
            st.session_state["calibration_show_accepted_names"] = True
        observed.file_uploader(
            "Select observed files", type=["csv"], accept_multiple_files=True,
            key="calibration_observed_uploads", on_change=_load_observed_uploads,
        )
    run_swat = _calibration_section(container, 4)
    if active == 4:
        hosted = is_hosted_streamlit()
        modes = ["Manual"] if hosted else ["Manual", "Automatic"]
        if hosted:
            st.session_state["calibration_run_mode"] = "Manual"
        run_swat.selectbox(
            "Calibration mode", modes, key="calibration_run_mode",
        )
        if hosted:
            run_swat.caption("Automatic calibration is unavailable on the Streamlit server.")
        if st.session_state["calibration_run_mode"] == "Manual":
            run_swat.caption("Set parameter sliders in the right panel, then press Run SWAT.")
        else:
            run_swat.caption("Choose parameter sets and run the ensemble in the right panel.")
    if is_hosted_streamlit():
        with container:
            _render_calibration_export()


@st.fragment
def _render_calibration_export() -> None:
    # Archive creation can be expensive; only read and compress runs on request.
    if not st.button(
        "Prepare calibration session ZIP", key="prepare_calibration_zip",
        type="primary", width="stretch",
    ):
        return
    try:
        data = calibration_session_zip(st.session_state)
    except (OSError, ValueError, TypeError) as error:
        st.error(f"Could not prepare calibration download: {error}")
        return
    st.download_button(
        "Download calibration session (ZIP)", data=data,
        file_name="calibration_session.zip", mime="application/zip",
        on_click="ignore", type="primary", width="stretch",
    )


def calibration_session_zip(state: Any) -> bytes:
    """Export this session's calibration selections, observations, and runs."""
    generated: dict[str, bytes] = {}
    settings = {
        key: str(state.get(key) or "") for key in (
            "calibration_working_folder", "calibration_txtinout_folder",
            "calibration_swat_executable", "calibration_parameter_file",
        )
    }
    settings["manual_values"] = dict(state.get("calibration_manual_values") or {})
    generated["calibration/session_config.json"] = (
        json.dumps(settings, indent=2) + "\n"
    ).encode("utf-8")
    for key, name in (("calibration_ranges", "parameter_selection.json"),
                      ("calibration_outputs", "output_extraction.json")):
        table = state.get(key)
        if table is not None:
            generated[f"calibration/{name}"] = selection_json(table).encode("utf-8")
    observed = state.get("calibration_observed_data")
    if observed:
        for stem, table in observed["data"].items():
            generated[f"calibration/observed/{Path(stem).name}.csv"] = (
                table.to_csv(index=False).encode("utf-8")
            )
    roots = {
        f"calibration/runs/run_{index}": Path(folder)
        for index, folder in enumerate(state.get("calibration_session_runs") or [], 1)
    }
    return session_zip(roots, generated=generated)


def render_calibration_hru_info() -> None:
    """Show HRU metadata from the currently selected TxtInOut folder."""
    selected_txtinout = st.session_state.get("calibration_txtinout_folder")
    if not selected_txtinout or not Path(selected_txtinout).is_dir():
        return
    try:
        hru_table = get_hru_info(selected_txtinout)
    except (OSError, UnicodeError) as error:
        st.error(f"Could not read HRU information: {error}")
        return

    st.subheader("HRU information")
    if hru_table.empty:
        st.warning("No SWAT HRU headers were found in this TxtInOut folder.")
    else:
        st.caption(f"{len(hru_table)} HRUs found in the SWAT input folder.")
        st.dataframe(hru_table, hide_index=True, width="stretch")


__all__ = [
    "render_calibration_content",
    "initialize_calibration_defaults",
    "render_calibration_hru_info",
    "render_calibration_sidebar",
    "render_calibration_parameters",
    "render_calibration_outputs",
]
