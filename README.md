# SWATTools

Build and calibrate SWAT2012 watershed models for Germany, compare management
scenarios, and explore results on maps and time series.

## Two ways to work

- **Interactive · Streamlit:** Start with **Model setup** to build a watershed
  or **Calibration** to run an existing model. Automatic ensemble calibration
  requires a local installation.
- **Agentic AI · Codex:** Open the local repository in a separately configured
  Codex environment. [AGENTS.md](AGENTS.md) guides Codex through setup,
  calibration and scenario comparisons. You define the question and review
  the results. The web app does not launch an agent.

**Example question:** How might spruce dieback change streamflow and nitrate
levels? See **About this app** for a field study from the Bavarian Forest.

## Install/Run

With Python 3.12 or newer, run these commands from the repository root
in Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e .
streamlit run SWATTools/gui/app.py
```

## Reference

- [Data sources and inputs](SWATTools/data/README.md) · [Example configuration](SWATTools/data/user_data/user_config.json)
- [SWAT2012 source code changes and known issues](SWAT.md)
