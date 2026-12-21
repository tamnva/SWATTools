"""About landing page: purpose, capabilities, attribution and responsible use."""
from __future__ import annotations

import streamlit as st

from SWATTools.gui.app_support import STREAMLIT_AOI_LIMIT_KM2, select_stage


_DIEBACK_PROMPT = """Use SWATTools to test whether spruce dieback increased both runoff and nitrate export in the Große Ohe catchment, Bavarian Forest National Park, Germany.

1. Verify the outlet
Delineate the basin at Taferlruck gauge 17413000 (WGS84: 48.938045° N, 13.412489° E). Check the stream and boundary against official maps and the reported 19.30 km² area. Report DEM resolution, snapped coordinates, snap distance and area difference. Resolve discrepancies before calibration.

2. Check the evidence
Retrieve discharge from Bavaria’s GKD portal and check nitrate coverage at nearby chemistry station 11801. Verify that both stations represent the same drainage area. Check dates, gaps, sampling frequency and units (NO₃⁻ versus NO₃-N). Find weather records and dated forest damage and recovery maps. List unavailable data and explain which tests remain possible.

3. Establish a baseline
Define the study periods and evaluation criteria before fitting. Use pre-disturbance observations to calibrate flow and nitrate, reserving independent data for validation where possible. Report fit and uncertainty for each variable. Do not tune the model to match published changes.

4. Test competing explanations
Compare intact forest, observed dieback and subsequent regrowth in separate runs with identical weather, soils and baseline calibration. Explain how SWAT2012 represents canopy loss, reduced plant uptake and decomposing biomass. Flag unsupported processes rather than treating dead forest as cleared land.

5. Interpret the results
At the outlet, compare annual runoff and evapotranspiration (mm/year), summer discharge (m³/s), nitrate concentration on sampling dates (mg N/L) and annual nitrate export (kg N/year). Does more nitrate leave the basin because flow increases, concentration rises, or both?

Show a catchment map, time series and a table of paired differences. Check water and nitrogen balances. State which hypotheses the evidence supports, contradicts or leaves unresolved. Distinguish field observations from simulations and suggest one follow-up test."""


def render_about() -> None:
    """Introduce interactive modeling and the local, supervised Codex workflow."""
    st.caption("Tam Nguyen built SWATTools with OpenAI Codex. This credit applies to the toolkit, "
               "not the original SWAT model or third-party datasets.")
    st.markdown('''
<section class="about-modes">
  <article>
    <span class="about-eyebrow">Interactive mode · Streamlit</span>
    <h2>Build your watershed model</h2>
    <p>Trace a basin in Germany, test a management change and see where river flows
    change on the map. Start below or open an existing SWAT2012 model.</p>
  </article>
  <article>
    <span class="about-eyebrow">Agentic AI mode · Local Codex</span>
    <h2>Turn a question into an experiment</h2>
    <p>Give Codex a research question and a local copy of SWATTools. It can prepare
    scenarios, run SWAT and compare results. You review the assumptions and evidence.</p>
  </article>
</section>
''', unsafe_allow_html=True)
    st.subheader("Start in the web app")
    for column, (stage, label, description) in zip(st.columns(4), (
        ("model", "Build a model", "Draw a rectangle around your watershed in Germany, then extract the elevation map (DEM)."),
        ("calibration", "Run a model", "Select a SWAT input folder (TxtInOut). Run with your parameters or compare against observations."),
        ("scenario", "Prepare a scenario", "Change management in a copy of your model, then run it from Calibration."),
        ("visualization", "Explore results", "Choose Spatial for a map or Temporal for changes over time. Select an output variable to inspect."),
    )):
        with column.container(border=True):
            st.button(label, key=f"start_{stage}", width="stretch", on_click=select_stage, args=(stage,))
            st.write(description)
    st.caption(
        f"On Streamlit Community Cloud, keep the selected area below {STREAMLIT_AOI_LIMIT_KM2:,.0f} km². "
        "Use a local installation for larger studies and automatic calibration."
    )
    st.markdown('''
<section class="about-study">
  <span class="about-eyebrow">Agentic AI example · Große Ohe, Bavarian Forest National Park</span>
  <h2>Does a river carry more nitrate after spruce dieback?</h2>
  <p>In the 19.3 km² catchment above Taferlruck, bark beetles killed large stands of spruce.
  Two changes could explain a rise in nitrate export: more water reaching the river, or more nitrate in each litre.</p>
  <ol>
    <li><strong>Water quantity</strong>Researchers observed less water returning to
    the atmosphere and more leaving the catchment as runoff after widespread forest damage.</li>
    <li><strong>Water quality</strong>Peak stream nitrate concentrations rose from
    about 5 to 9 mg NO₃⁻/L. A higher peak alone cannot tell us how much nitrate left the basin over a year.</li>
    <li><strong>Test the hypothesis</strong>Ask Codex to compare intact forest, dieback
    and regrowth under the same weather. Which change matters more for annual nitrate export?</li>
  </ol>
</section>
''', unsafe_allow_html=True)
    st.caption(
        "Scientific study: [Jung et al. (2021), Water Resources Research]"
        "(https://doi.org/10.1029/2020WR027264) — modeling nitrate concentrations after forest dieback.\n\n"
        "Field observations, not SWAT predictions: [runoff study (PDF)]"
        "(https://www.npsumava.cz/wp-content/uploads/2019/06/2_sg_24_beudertetal.pdf) · "
        "[nitrate study](https://doi.org/10.1111/conl.12153)."
    )
    with st.expander("Example prompt", expanded=False):
        st.caption("Copy this prompt into Codex with the local SWATTools repository open.")
        st.code(_DIEBACK_PROMPT, language=None, wrap_lines=True)
        st.markdown(
            "[Gauge location](https://www.hnd.bayern.de/pegel/donau_bis_passau/taferlruck-17413000/stammdaten) · "
            "[Discharge](https://www.gkd.bayern.de/de/fluesse/abfluss/passau/taferlruck-17413000/download) · "
            "[Water chemistry](https://www.gkd.bayern.de/de/fluesse/chemie/bayern/taferlruck-messstation-11801)"
        )
    st.markdown(
        "**Try it locally.** [Clone the repository](https://github.com/tamnva/SWATTools), "
        "install SWATTools and open the project in Codex. "
        "The **AGENTS.md** guide connects Codex to the project’s research skills. "
        "Codex requires separate setup and does not run inside this web app."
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
