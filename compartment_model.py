import numpy as np
from scipy.integrate import solve_ivp
import functools
from patient_registry import get_patient

def system_of_odes(t, y, K1, k2, k3, k4, C0_func):
    """
    Define the system of ODEs for a 2 tissue compartment model:
    dC₁/dt = K₁C₀(t) - (k₂ + k₃)C₁(t) + k₄C₂(t)
    dC₂/dt = k₃C₁(t) - k₄C₂(t)
    
    Parameters:
    t : float
        Current time point
    y : array
        Current values [C₁, C₂]
    K1, k2, k3, k4 : float
        Rate constants
    C0_func : function
        Function that returns C₀ at given time t
    
    Returns:
    array : [dC₁/dt, dC₂/dt]
    """
    C1, C2 = y
    C0 = C0_func(t)
    
    dC1_dt = K1 * C0 - (k2 + k3) * C1 + k4 * C2
    dC2_dt = k3 * C1 - k4 * C2
    
    return [dC1_dt, dC2_dt]

@functools.lru_cache(maxsize=1024)
def solve_conc_odes_cached(model_t_points_key, K1, k2, k3, k4, aif_id):
    """Cached version of solve_conc_odes"""
    # Get patient from registry
    patient = get_patient()
    model_t_points = patient.model_time_points
    
    # Select the appropriate AIF based on the aif_id
    if aif_id == "current":
        C0_func = patient.AIF
    elif aif_id.startswith("sim_"):
        # Extract the dose from the AIF ID (format: "sim_DOSE")
        dose = int(aif_id.split("_")[1])
        C0_func = patient.sim_AIFs[dose]
    else:
        # Default to current AIF
        C0_func = patient.AIF
    
    # Solve the ODE system
    y0 = [0, 0]
    t_span = (0, max(model_t_points))
    
    solution = solve_ivp(
        fun=lambda t, y: system_of_odes(t, y, K1, k2, k3, k4, C0_func),
        t_span=t_span,
        y0=y0,
        method='LSODA',
        t_eval=model_t_points,
        vectorized=True
    )
    
    return solution.y[0], solution.y[1]

def solve_conc_odes(model_t_points, K1, k2, k3, k4, C0_func, C1_0=0, C2_0=0):
    """Wrapper that uses the cached version"""
    # Create a unique ID for the AIF function to use in caching
    if C0_func == get_patient().AIF:
        aif_id = "current"
    elif hasattr(get_patient(), 'sim_AIFs') and C0_func in get_patient().sim_AIFs.values():
        # Find which dose this AIF corresponds to
        for dose, aif in get_patient().sim_AIFs.items():
            if C0_func == aif:
                aif_id = f"sim_{dose}"
                break
        else:
            aif_id = "unknown"  # Fallback
    else:
        aif_id = "unknown"

    # Use a simple key for caching since model_t_points will be the same for all calls
    model_t_points_key = "standard"
    
    return solve_conc_odes_cached(model_t_points_key, K1, k2, k3, k4, aif_id)

def get_t_b_conc(params, AIF, model_t_points, sim_doses=None):
    V_b = 0.04  # Blood volume fraction
    K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b = params

    if sim_doses is None:
        # Try to use precomputed AIF values if available
        try:
            patient = get_patient()
            if hasattr(patient, 'AIF_values') and patient.AIF_values is not None:
                # Use precomputed AIF values
                Cp = patient.AIF_values
            else:
                # Fall back to computing on-the-fly
                Cp = AIF(model_t_points)
        except:
            # Fall back if patient is not available or has no AIF values
            Cp = AIF(model_t_points)

        C1_t, C2_t = solve_conc_odes(model_t_points, K1t, k2t, k3t, k4t, AIF)
        Cpet_t = (1-V_b) * (C1_t + C2_t) + (V_b * Cp)

        C1_b, C2_b = solve_conc_odes(model_t_points, K1b, k2b, k3b, k4b, AIF)
        Cpet_b = (1-V_b) * (C1_b + C2_b) + (V_b * Cp)

        return Cpet_t, Cpet_b
    
    else:
        # Initialize empty dictionaries for the results
        Cpet_t = {}
        Cpet_b = {}
        
        for dose in sim_doses:
            # Try to use precomputed simulated AIF values if available
            try:
                patient = get_patient()
                if (hasattr(patient, 'sim_AIFs_values') and 
                    patient.sim_AIFs_values is not None and 
                    dose in patient.sim_AIFs_values):
                    # Use precomputed AIF values for this dose
                    Cp = patient.sim_AIFs_values[dose]
                else:
                    # Fall back to computing on-the-fly
                    Cp = AIF[dose](model_t_points)
            except:
                # Fall back if patient is not available or has no AIF values
                Cp = AIF[dose](model_t_points)

            C1_t, C2_t = solve_conc_odes(model_t_points, K1t, k2t, k3t, k4t, AIF[dose])
            Cpet_t[dose] = (1-V_b) * (C1_t + C2_t) + (V_b * Cp)

            C1_b, C2_b = solve_conc_odes(model_t_points, K1b, k2b, k3b, k4b, AIF[dose])
            Cpet_b[dose] = (1-V_b) * (C1_b + C2_b) + (V_b * Cp)

            del C1_t, C2_t, C1_b, C2_b, Cp

        return Cpet_t, Cpet_b

def get_t_b_interps(Cpet_t, Cpet_b, model_t_points, sample_t_points):
    t_interps = np.interp(sample_t_points, model_t_points, Cpet_t)
    b_interps = np.interp(sample_t_points, model_t_points, Cpet_b)

    return t_interps, b_interps