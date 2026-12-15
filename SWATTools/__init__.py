"""SWAT setup package.

Input-preparation dependencies are loaded only when those functions are used,
so calibration helpers do not require optional GIS packages.
"""

from importlib import import_module

_EXPORT_MODULES = {
    "setup_model_from_config": ".model_setup",
    "run_model_from_config": ".run_model",
    "run_swat_from_config": ".run_model.config",
    "convert_reference_database": ".model_setup.convert_reference",
    "delineate": ".model_setup.delineate",
    "create_hru_overlay": ".model_setup.hru_overlay",
    "ModelInputs": ".model_setup.namelist",
    "load_namelist": ".model_setup.namelist",
    "write_txtinout": ".model_setup.swat2012_writer",
}


def __getattr__(name):
    if name not in _EXPORT_MODULES:
        raise AttributeError(name)
    value = getattr(import_module(_EXPORT_MODULES[name], __name__), name)
    globals()[name] = value
    return value

__all__ = [
    "setup_model_from_config",
    "run_model_from_config",
    "run_swat_from_config",
    "ModelInputs",
    "convert_reference_database",
    "create_hru_overlay",
    "delineate",
    "load_namelist",
    "write_txtinout",
]
