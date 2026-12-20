"""About landing page: purpose, capabilities, attribution and responsible use."""
from __future__ import annotations

import streamlit as st

from SWATTools.gui.app_support import STREAMLIT_AOI_LIMIT_KM2, select_stage


def render_about() -> None:
    """Explain the current interface separately from the research vision."""
    st.subheader("What would you like to do?")
    st.caption("New to SWAT? Start with Model setup. If you already have a model or results, jump straight to that task.")
    for column, (stage, label, description) in zip(st.columns(4), (
        ("model", "Build a model", "Draw a rectangle around your watershed in Germany, then extract the elevation map (DEM)."),
        ("calibration", "Run a model", "Select a SWAT input folder (TxtInOut). Run with your parameters or compare against observations."),
        ("scenario", "Prepare a scenario", "Change management in a copy of your model, then run it from Calibration."),
        ("visualization", "Explore results", "Choose Spatial for a map or Temporal for changes over time. Select an output variable to inspect."),
    )):
        with column.container(border=True):
            st.button(label, key=f"start_{stage}", width="stretch", on_click=select_stage, args=(stage,))
            st.write(description)
    st.caption("Created by Tam Nguyen with agentic AI (OpenAI Codex). "
               "This credit refers to SWATTools, not the original SWAT model or third-party datasets.")
    st.subheader("Our vision")
    st.write(
        "Develop an automated framework for testing and comparing management measures "
        "to improve watershed water balance, reduce hydrological risks, and limit flood- "
        "and drought-related damage. The aim is to connect reproducible experiments with "
        "transparent evidence about benefits, trade-offs and uncertainty. "
        "This is a development goal, not a claim that the full framework is available today."
    )
    st.markdown('''
<figure class="agentic-figure" aria-label="Conceptual agentic AI research loop: ask, prepare, experiment, interpret, review and refine.">
  <div class="agentic-heading"><span class="about-eyebrow">CONCEPT / HUMAN-SUPERVISED RESEARCH</span>
    <h3>From a water question to a testable explanation</h3>
    <p>AI coordinates the experiments. SWAT simulates the processes. People judge the evidence.</p></div>
  <div class="agentic-question"><strong>Example question</strong> Could measures that increase infiltration
    reduce flood peaks without worsening dry-season flows?</div>
  <ol class="agentic-loop">
    <li><span class="agentic-number">01</span><strong>Frame &amp; prepare</strong>
      <p>Define objectives; check rainfall, soils, land use and observed discharge.
      Calibrate and validate a baseline.</p><small>Agent role: organize data &amp; flag gaps</small></li>
    <li><span class="agentic-number">02</span><strong>Design &amp; run</strong>
      <p>Translate hypotheses into supported model changes. Run paired baseline and measure
      scenarios under the same forcing.</p><small>Agent role: coordinate reproducible runs</small></li>
    <li><span class="agentic-number">03</span><strong>Trace &amp; explain</strong>
      <p>Compare runoff, infiltration, soil storage, evapotranspiration and groundwater contributions.
      Test sensitivity and uncertainty.</p><small>Agent role: connect outputs to hypotheses</small></li>
    <li><span class="agentic-number">04</span><strong>Compare &amp; review</strong>
      <p>Assess peak flows, low flows and water-balance trade-offs. Experts review plausibility,
      feasibility and evidence before decisions.</p><small>Agent role: summarize evidence &amp; limits</small></li>
  </ol>
  <div class="agentic-feedback"><span aria-hidden="true">↶</span>
    <strong>Learn → challenge → refine → repeat</strong>
    <span>Unexpected results or weak evidence lead to revised hypotheses and new tests.</span></div>
  <div class="agentic-outcomes"><div><strong>Process understanding</strong>
    <span>Which modeled pathways explain the change, and how uncertain is that explanation?</span></div>
    <div><strong>Management insight</strong><span>Which measures merit further investigation,
    and where are the benefits, trade-offs and limits?</span></div></div>
  <figcaption>Conceptual development vision, not a feature running in this web interface.
    Model comparisons provide conditional evidence, not proof of real-world causation or guaranteed risk reduction.
    Human review remains essential throughout.</figcaption>
</figure>
''', unsafe_allow_html=True)
    st.markdown(f'''
<div class="about-cards">
  <article><span class="about-eyebrow">01 / WEB INTERFACE</span><h3>You direct the workflow</h3>
    <p>Set up watersheds, edit crop rotations and water management, and run SWAT.
    No autonomous agents are launched here; this interface does not support an agentic framework.</p></article>
  <article><span class="about-eyebrow">02 / LOCAL DEVELOPMENT</span><h3>Explore agentic workflows locally</h3>
    <p>Download or clone SWATTools and run it locally to work with Codex and the repository's
    agent guidance. Agent tooling must be configured separately; running the interface locally
    does not automatically enable an autonomous research workflow.</p></article>
  <article><span class="about-eyebrow">03 / HOSTED COMPUTE</span><h3>Start with a small basin</h3>
    <p>The Streamlit-hosted app supports small-basin setup because computing resources are limited.
    Keep the selected study area below {STREAMLIT_AOI_LIMIT_KM2:,.0f} km².
    Larger studies require a local installation with suitable resources.</p></article>
</div>
''', unsafe_allow_html=True)
    st.link_button("Get SWATTools · source & local setup", "https://github.com/tamnva/SWATTools")
    with st.expander("What is available today & how to use this app", expanded=True):
        st.markdown(
            "**1. Model setup** — Delineate the basin, create HRUs and write SWAT inputs. "
            "The bundled setup data cover Germany.\n\n"
            "- After delineation, open **5. Management → Water management → Reservoirs** "
            "to add uncontrolled reservoirs at reach outlets.\n"
            "- After creating HRUs, choose **HRU management** in the same dialog to edit HRU settings, "
            "build multi-year crop rotations and schedule field operations or dated conservation practices. "
            "Choose **Water use and routing** for withdrawals, transfers and point sources.\n\n"
            "**2. Calibration** — Run SWAT with manual parameter values or, on a local installation, "
            "run and score an ensemble in automatic mode.\n\n"
            "**3. Scenario simulation** — Edit management in an existing model with a backup or create "
            "a separate scenario copy. Choose **Reservoirs** for reservoir scenarios. "
            "Search the **Management guide** for input definitions and limitations. "
            "Run the prepared scenario from **Calibration**, not directly from this panel."
            "\n\n**4. Visualization** — Use the latest successful manual run or select local results. "
            "Choose a map layer and variable, or inspect a time series."
        )
    st.subheader("Built on shared science")
    st.write("We gratefully acknowledge the model developers, data providers and scientific community behind these resources.")
    st.markdown('''
| Resource | Acknowledgement |
| --- | --- |
| Original model & source code | [SWAT 2012 and the SWAT development team](https://swat.tamu.edu/software/swat/) |
| SWAT reference database | [QSWAT / SWAT Editor reference resources](https://swat.tamu.edu/software/swat/qswat/); used through the bundled QSWATRef2012 SQLite database |
| Soil | Soil map from [BÜK1000 V2.1 (BGR, Germany)](https://download.bgr.de/bgr/Boden/BUEK1000DE/shp/buek1000de_v21.zip); derived SWAT soil parameters and matching lookup. Datenquelle: BÜK1000 V2.1, © BGR, Hannover, 2013. |
| Elevation | [HydroSHEDS v1.1](https://www.hydrosheds.org/) |
| Land cover | [CORINE Land Cover 2018 · Copernicus Land Monitoring Service](https://land.copernicus.eu/en/products/corine-land-cover/clc2018) |
| Weather | [DWD HYRAS · German Weather Service](https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/) |
''')
    st.caption("Third-party software and data retain their own licenses, terms and citation requirements. "
               "Acknowledgement does not imply endorsement of SWATTools.")
    with st.container(border=True, key="about_responsibility"):
        st.subheader("Model thoughtfully. Validate independently.")
        st.markdown(
            "**Research software — provided as is.** SWATTools and its generated models, "
            "outputs and AI-assisted code may contain errors. No guarantee is made about "
            "accuracy, completeness, reliability or suitability for a particular purpose.\n\n"
            "**Your responsibility.** Check input data, model structure, calibration, validation "
            "and uncertainty before relying on results. Outputs are not a substitute for qualified "
            "professional judgement and must not be the sole basis for safety-critical, engineering "
            "or water-management decisions.\n\n"
            "**Limitation of liability.** To the extent permitted by applicable law, the developers "
            "and contributors disclaim warranties and liability for losses or damage arising from "
            "use of this app, incorrect models or outputs, or decisions based on them. "
            "Nothing in this notice excludes liability that cannot lawfully be excluded."
        )
