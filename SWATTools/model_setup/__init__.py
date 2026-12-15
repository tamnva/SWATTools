"""Headless GIS and SWAT input preparation."""

from .convert_reference import convert_reference_database
from .delineate import delineate
from .hru_overlay import create_hru_overlay
from .namelist import ModelInputs, load_namelist
from .swat2012_writer import write_txtinout
from .weather import download_hyras_data, extract_subbasin_weather


def setup_model_from_config(config_file=None, *, output=None):
    """Prepare a model from config.json (or the bundled configuration)."""
    from .main import PACKAGE_CONFIG, setup_model_from_config as setup
    return setup(PACKAGE_CONFIG if config_file is None else config_file, output=output)

__all__ = [
    "setup_model_from_config",
    "convert_reference_database",
    "delineate",
    "create_hru_overlay",
    "ModelInputs",
    "load_namelist",
    "write_txtinout",
    "download_hyras_data",
    "extract_subbasin_weather",
]
