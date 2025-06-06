import numpy as np
from scipy.optimize import minimize, Bounds
from compartment_model import get_t_b_conc, get_t_b_interps, solve_conc_odes
from constraints import CONSTRAINTS
from curve_checker import *
from patient_registry import get_patient  # Import registry function
import warnings


def optimize(patient=None):
    # If patient not provided, get from global registry
    if patient is None:
        patient = get_patient()
        
    model_time_points = patient.model_time_points
    AIF = patient.AIF
    sim_AIFs = patient.sim_AIFs
    sample_time_points = patient.sample_time_points
    sample_background_data = patient.sample_background_data
    sample_tumour_data = patient.sample_tumour_data

    def objective_function(params):
        K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = params
        k2t = K1t / k12t
        k2b = K1b / k12b

        t_tac_pen = 0
        r_tac_pen = 0

        transformed_params = [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]

        Cpet_t, Cpet_b = get_t_b_conc(params=transformed_params, AIF=AIF, model_t_points=model_time_points)
        t_interps, b_interps = get_t_b_interps(Cpet_t, Cpet_b, model_time_points, sample_time_points)

        difference_t = (t_interps - sample_tumour_data) ** 2
        difference_b = (b_interps - sample_background_data) ** 2

        if np.all((t_interps - sample_tumour_data) > 0) or np.all((t_interps - sample_tumour_data) < 0):
            t_tac_pen = 2**14

        if np.all((b_interps - sample_background_data) > 0) or np.all((b_interps - sample_background_data) < 0):
            r_tac_pen = 2**14

        return np.sum(difference_t) + np.sum(difference_b) + t_tac_pen + r_tac_pen

    bounds_combined = Bounds(
        [0.00001, 0.0001, 0.0001, 0.0001, 0.00001, 0.0001, 0.0001, 0.0001],
        [0.3, 1.75, 0.3, 0.05, 0.25, 2, 0.3, 0.05]
    )
    init_params = [0.05, 0.33, 0.02, 0.01, 0.02, 0.10, 0.005, 0.01]

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        optimized_result = minimize(objective_function,
                                    init_params, method='SLSQP', 
                                    bounds=bounds_combined, 
                                    constraints=CONSTRAINTS, 
                                    options={'disp': True, 'maxiter': 200})

    optimized_params_tumour = optimized_result.x[:4]
    optimized_params_background = optimized_result.x[4:]

    K1t, k12t, k3t, k4t = optimized_params_tumour
    k2t = K1t / k12t

    K1b, k12b, k3b, k4b = optimized_params_background
    k2b = K1b / k12b
    
    optimized_params = [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]

    Cpet_t, Cpet_b = get_t_b_conc(params=optimized_params, AIF=AIF, model_t_points=model_time_points)
    tumour_interps, background_interps = get_t_b_interps(Cpet_t, Cpet_b, model_time_points, sample_time_points)

    init_r_squared_t = calculate_r_squared(sample_tumour_data, tumour_interps)
    init_r_squared_b = calculate_r_squared(sample_background_data, background_interps)
    init_back_r_squared_t = calculate_back_r_squared(sample_tumour_data, tumour_interps)
    init_back_r_squared_b = calculate_back_r_squared(sample_background_data, background_interps)
    init_front_r_squared_t = calculate_front_r_squared(sample_tumour_data, tumour_interps)

    print(f"\nInitial parameter estimate R-squared (tumor): {init_r_squared_t:.4f}, R-squared (reference): {init_r_squared_b:.4f}")

    return optimized_params, init_r_squared_t, init_front_r_squared_t, init_back_r_squared_t, init_r_squared_b, init_back_r_squared_b