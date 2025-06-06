import sys
import os
from compartment_model import get_t_b_conc
from curve_checker import cnr_check
from patient_registry import get_patient

# Define constraints
def constraint_k1(params):
    K1t, _, _, _, K1b, _, _, _ = params
    K1batio = K1t - K1b
    return K1batio - 0 # K1t >= K1b

def constraint_k4_min(params):
    _, _, _, k4t, _, _, _, _ = params
    return k4t - 0.0001  # k4t >= 0.0001

def constraint_ki_ratio_max(params):
    K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = params
    k2t = K1t / k12t
    k2r = K1b / k12b
    Ki_t = (K1t * k3t) / (k2t + k3t + k4t)
    Ki_r = (K1b * k3b) / (k2r + k3b + k4b)
    Ki_ratio = Ki_t/Ki_r
    return 1200 - Ki_ratio  # Ki_ratio <= 1200

def constraint_ki_ratio_min(params):
    K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = params
    k2t = K1t / k12t
    k2r = K1b / k12b
    Ki_t = (K1t * k3t) / (k2t + k3t + k4t)
    Ki_r = (K1b * k3b) / (k2r + k3b + k4b)
    Ki_ratio = Ki_t/Ki_r
    return Ki_ratio - 0.05 # Ki_ratio >= 0.05

def constraint_k23_ratio_max(params):
    K1t, k12t, k3t, _, _, _, _, _ = params
    k2t = K1t / k12t
    k23_ratio = k2t/k3t
    return 60 - k23_ratio  # Ki_ratio <= 60

def constraint_k23_ratio_min(params):
    K1t, k12t, k3t, _, _, _, _, _ = params
    k2t = K1t / k12t
    k23_ratio = k2t/k3t
    return k23_ratio - 1 # K23 >= 1

def constraint_CNR(params):
    K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = params
    k2t = K1t / k12t
    k2r = K1b / k12b

    test_params = [K1t, k2t, k3t, k4t, K1b, k2r, k3b, k4b]

    # Get patient from global registry
    patient = get_patient()

    model_time_points = patient.model_time_points
    uniform_time_points = patient.uniform_time_points

    sim_AIFs = patient.sim_AIFs
    AIF = patient.AIF
    sim_doses = patient.sim_doses
    noise_function = patient.noise_function
    
    # Get the current model concentrations
    Cpet_t, Cpet_b = get_t_b_conc(params=test_params, AIF=AIF, model_t_points=model_time_points)

    # Calculate CNR penalty for original dose
    og_dose_CNR_penalty = cnr_check(Cpet_t, 
                                    Cpet_b, 
                                    model_time_points=model_time_points,
                                    uniform_time_points=uniform_time_points,
                                    noise_fun=noise_function,
                                    error_mode=2)
    
    if og_dose_CNR_penalty is None:
        og_dose_CNR_penalty = 0

    # Calculate CNR penalty for simulated doses if available
    sim_CNR_penalty = 0
    if sim_AIFs is not None and sim_doses is not None:
        sim_Cpet_t, sim_Cpet_b = get_t_b_conc(params=test_params, AIF=sim_AIFs, model_t_points=model_time_points, sim_doses=sim_doses)
        
        sim_CNR_penalty = cnr_check(sim_Cpet_t, 
                                    sim_Cpet_b, 
                                    model_time_points=model_time_points,
                                    uniform_time_points=uniform_time_points,
                                    noise_fun=noise_function,
                                    sim_doses=sim_doses,
                                    error_mode=2)
        if sim_CNR_penalty is None:
            sim_CNR_penalty = 0

    cnr_penalty = og_dose_CNR_penalty + sim_CNR_penalty

    return 1 - cnr_penalty  # cnr_penalty <= 1

# Match the constraints from the old optimizer
CONSTRAINTS = [
    {'type': 'ineq', 'fun': constraint_k1},
    {'type': 'ineq', 'fun': constraint_ki_ratio_max},
    {'type': 'ineq', 'fun': constraint_ki_ratio_min},
    {'type': 'ineq', 'fun': constraint_k23_ratio_max},
    {'type': 'ineq', 'fun': constraint_k23_ratio_min},
    {'type': 'ineq', 'fun': constraint_k4_min},
    {'type': 'ineq', 'fun': constraint_CNR},
]