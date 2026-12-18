"""Shared, section-aware configuration reading for setup, runs and the GUI."""

from __future__ import annotations

import json
from pathlib import Path

DATA_ROOT = Path(__file__).resolve().parent / "data"
DEFAULT_DATA = DATA_ROOT / "default_data"
USER_DATA = DATA_ROOT / "user_data"
DEFAULT_CONFIG = USER_DATA / "user_config.json"
# Recognize the old reserved section so existing setup and run configs still load.
CONFIG_SECTIONS = {"model_setup", "model_run", "calibration", "find_behavioral_simulation"}


def read_config(path: str | Path = DEFAULT_CONFIG) -> dict:
    """Read JSON with full-line // comments, without altering string values."""
    lines = Path(path).read_text(encoding="utf-8-sig").splitlines()
    document = json.loads("\n".join("" if line.lstrip().startswith("//") else line
                                    for line in lines))
    if not isinstance(document, dict):
        raise ValueError(f"Configuration must contain a JSON object: {path}")
    return document


def config_section(document: dict, section: str) -> dict:
    """Select only the requested section; accept legacy flat configurations."""
    if not CONFIG_SECTIONS.intersection(document):
        return document
    unknown = set(document) - CONFIG_SECTIONS
    if unknown:
        raise ValueError(f"Unknown configuration sections: {sorted(unknown)}")
    selected = document.get(section)
    if not isinstance(selected, dict):
        raise ValueError(f"Configuration requires a {section} object")
    return selected


def read_config_section(path: str | Path, section: str) -> dict:
    """Resolve section structure only; each consumer validates its own inputs."""
    return config_section(read_config(path), section)


def rebase_setup_paths(setup: dict, original_directory: Path) -> dict:
    """Keep setup paths portable when a GUI run saves its config elsewhere."""
    from copy import deepcopy
    from .model_setup.namelist import PATH_FIELDS

    setup = deepcopy(setup)
    for key in PATH_FIELDS:
        if setup.get(key):
            setup[key] = str((original_directory / setup[key]).resolve())
    optional = setup.get("optional", {})
    if optional.get("output"):
        optional["output"] = str((original_directory / optional["output"]).resolve())
    return setup
