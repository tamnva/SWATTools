"""Config-driven model execution and calibration helpers."""

from .get_hru_info import get_hru_info
from .rswat_compat import (get_info_hru_header, get_param_range, get_rch_number,
                           hru_subset, prepare_swat_parameter_value, read_file_content,
                           load_swat_param, get_sim_time, copy_all_except,
                           split_parameter_sets, validate_behavioral_threshold,
                           glue, pr_factor, read_all_out_var, lhs_range, per_criteria,
                           update_swat_parameter_file, sort_observed_data_file,
                           behavioral_simulations, prepare_worker_folders, run_swat_workers,
                           get_parameter_values, observed_to_list, sim_to_list,
                           yearly_output_locations, get_number_output_var,
                           read_swat_table, read_watout_file, read_output_file,
                           save_simulation_outputs, behavioral_indices,
                           update_single_file, update_multi_file, dds_candidate,
                           output_extraction_table, behavioral_uncertainty,
                           calibration_objectives, missing_swat_run_inputs,
                           prepare_observed_data, extract_example_data,
                           sampling_approach_defaults, build_parameter_update_plan)
from .objectives import calculate_objective, calculate_performance_table, kge, mae, nse, pbias, r_squared, rmse
from .output_series import read_swat_output_series
from .parameter_sampling import ParameterRange, apply_parameter_set, latin_hypercube_sample
from .updated_file_content import updated_file_content, apply_parameter_set as apply_updated_file_content
from .swat_sequential import run_swat_sequential
from .behavioral import select_behavioral_simulations, plot_behavioral_simulations, add_observed_data
from .behavioral import find_behavioral_simulations_from_config

def run_model_from_config(config_file=None):
    """Run the model_run section of config.json and return the run manifest."""
    from .config import DEFAULT_RUN_CONFIG, run_swat_from_config
    return run_swat_from_config(DEFAULT_RUN_CONFIG if config_file is None else config_file)


__all__ = [
    "find_behavioral_simulations_from_config",
    "select_behavioral_simulations", "plot_behavioral_simulations", "add_observed_data",
    "run_model_from_config",
    "run_swat_sequential",
    "updated_file_content", "apply_updated_file_content",
    "ParameterRange",
    "apply_parameter_set",
    "calculate_objective",
    "calculate_performance_table",
    "get_hru_info",
    "get_info_hru_header",
    "get_param_range",
    "get_rch_number",
    "hru_subset",
    "prepare_swat_parameter_value",
    "read_file_content",
    "load_swat_param", "get_sim_time", "copy_all_except", "split_parameter_sets",
    "validate_behavioral_threshold", "glue", "pr_factor", "read_all_out_var",
    "lhs_range", "per_criteria",
    "update_swat_parameter_file", "sort_observed_data_file", "behavioral_simulations",
    "prepare_worker_folders", "run_swat_workers", "get_parameter_values",
    "observed_to_list", "sim_to_list", "yearly_output_locations", "get_number_output_var",
    "read_swat_table", "read_watout_file", "read_output_file",
    "save_simulation_outputs", "behavioral_indices",
    "update_single_file",
    "update_multi_file",
    "dds_candidate", "output_extraction_table",
    "behavioral_uncertainty", "calibration_objectives",
    "missing_swat_run_inputs", "prepare_observed_data",
    "extract_example_data", "sampling_approach_defaults",
    "build_parameter_update_plan",
    "kge",
    "latin_hypercube_sample",
    "mae",
    "nse",
    "pbias",
    "r_squared",
    "read_swat_output_series",
    "rmse",
]
