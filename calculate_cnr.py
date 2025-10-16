
import numpy as np
from scipy.ndimage import gaussian_filter1d

def gaussian(cnr_values, model_time_points, uniform_time_points):

    # Determine the window size for the Gaussian filter based on the time range (eq_mod_t < 7)
    window_size = np.sum((0 <= uniform_time_points) & (uniform_time_points < 7)) | 1  # Ensure window size is odd

    # Convert window size to sigma (standard deviation)
    sigma = window_size / 3  # Typical choice: sigma is approximately 1/3 of the window size

    uniform_cnr = np.interp(uniform_time_points, model_time_points, cnr_values)

    # Apply Gaussian smoothing
    smoooth_cnr = np.array(gaussian_filter1d(uniform_cnr, sigma))

    return smoooth_cnr

def calc_cnr(Cpet_t, Cpet_b, model_time_points, uniform_time_points, noise_fun):

    noise = np.array(noise_fun(Cpet_b))
    non_uniform_cnr = np.zeros_like(Cpet_b)
    non_uniform_cnr = np.abs(Cpet_t - Cpet_b) / noise
    smooth_cnr = gaussian(non_uniform_cnr, model_time_points, uniform_time_points)

    return smooth_cnr

def find_cnr_at_time(patient, dose=None, cnr_times=None):
    from compartment_model import get_t_b_conc

    if dose is None:
        current_AIF = patient.AIF
    else:
        current_AIF = patient.sim_AIFs[dose]
    params = patient.params
    model_time_points = patient.model_time_points
    uniform_time_points = patient.uniform_time_points
    noise_fun = patient.noise_function
    sample_time_points = patient.sample_time_points
    n_param_sets = len(patient.params)

    # Initialize dictionaries for storing results
    full_cnr = {}
    cnr_data = np.zeros((n_param_sets, (len(cnr_times)+2))) 
        
    # Initialize the CNR array for this dose
    full_cnr = np.zeros((len(params), len(uniform_time_points)))
    
    # Calculate CNR for all parameter sets with this dose
    for i, param_set in enumerate(params):
        # Calculate tissue and background concentrations with the dose-specific AIF
        Cpet_t, Cpet_b = get_t_b_conc(
            params=param_set, 
            AIF=current_AIF, 
            model_t_points=model_time_points
        )
        
        # Calculate CNR
        full_cnr[i, :] = calc_cnr(
            Cpet_t, 
            Cpet_b, 
            model_time_points, 
            uniform_time_points, 
            noise_fun
        )
    

    for i in reversed(range(n_param_sets)):     
        for j, times in enumerate(cnr_times):
            cnr_data[i, j] = np.interp(times, uniform_time_points, full_cnr[i, :])

        timecut_idx = (20 < uniform_time_points) & (uniform_time_points < sample_time_points.max())
        peak_index = np.argmax(full_cnr[i, :][timecut_idx])
        peak_t_value = uniform_time_points[timecut_idx][peak_index]
        peak_y_value = full_cnr[i, :][timecut_idx][peak_index]

        # Store values in the last two columns, regardless of cnr_times length
        cnr_data[i, len(cnr_times)] = peak_y_value
        cnr_data[i, len(cnr_times)+1] = peak_t_value

    return cnr_data

def check_agreement(patient):
    from compartment_model import get_t_b_conc

    current_AIF = patient.AIF
    params = patient.params
    model_time_points = patient.model_time_points
    uniform_time_points = patient.uniform_time_points
    noise_fun = patient.noise_function
    sample_time_points = patient.sample_time_points
    sample_cnr = patient.sample_cnr
    n_param_sets = len(patient.params)

    # Initialize dictionaries for storing results
    full_cnr = {}
    cnr_data = np.zeros((n_param_sets, (len(sample_time_points)))) 
        
    # Initialize the CNR array for this dose
    full_cnr = np.zeros((len(params), len(uniform_time_points)))
    
    # Calculate CNR for all parameter sets with this dose
    for i, param_set in enumerate(params):
        # Calculate tissue and background concentrations with the dose-specific AIF
        Cpet_t, Cpet_b = get_t_b_conc(
            params=param_set, 
            AIF=current_AIF, 
            model_t_points=model_time_points
        )
        
        # Calculate CNR
        full_cnr[i, :] = calc_cnr(
            Cpet_t, 
            Cpet_b, 
            model_time_points, 
            uniform_time_points, 
            noise_fun
        )
    

    for i in reversed(range(n_param_sets)):     
        for j, times in enumerate(sample_time_points):
            cnr_data[i, j] = np.interp(times, uniform_time_points, full_cnr[i, :])

        # timecut_idx = (20 < uniform_time_points) & (uniform_time_points < sample_time_points.max())
        # peak_index = np.argmax(full_cnr[i, :][timecut_idx])
        # peak_t_value = uniform_time_points[timecut_idx][peak_index]
        # peak_y_value = full_cnr[i, :][timecut_idx][peak_index]

    differences = (sample_cnr - cnr_data)**2
    return differences