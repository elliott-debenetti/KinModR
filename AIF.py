# AIF.py
# receives: patient characteristics 
# outputs: AIF

import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import convolve
from scipy.interpolate import CubicSpline

def gen_aif(weight, height, dose, end_time, preview=False):
    """Generate Arterial Input Function (AIF) based on patient characteristics.
    
    Parameters
    ----------
    weight : float
        Patient weight in kilograms (kg)
    height : float
        Patient height in meters (m)
    injected_dose : float
        Injected FDG dose in megabecquerels (MBq)
    end_time : float
        End time for simulation in minutes
    preview : bool, optional
        Whether to display a preview plot, by default False
        
    Returns
    -------
    function
        Interpolated AIF function that takes time (min) and returns activity (kBq/mL)
    """

    # Constants for the initial distribution volume (iDV) calculation
    # These values are based on the original paper by Naganawa et al.(2020)
    c, h, w = 1.18, 0.68, 0.45
    dc = 0.587  # delay constant (min)
    A1, A2, A3 = 88.9, 0.91, 0.68
    L1, L2, L3  = 6.66, 0.21, 0.012

    # Calculate the initial distribution volume (iDV)
    iDV = c * (height ** h) * (weight ** w)
    scaling_factor = dose / iDV  # PBIF scaling factor
    
    # Scaled PBIF (ideal bolus)
    def pbif(t):
        return np.where(t < dc, 0,
                            ((A1 * (t - dc) - A2 - A3) * np.exp(-np.clip(L1 * (t - dc), 0, 2048)) +
                            A2 * np.exp(-np.clip(L2 * (t - dc), 0, 2048)) +
                            A3 * np.exp(-np.clip(L3 * (t - dc), 0, 2048))))


    # Create discretized time points for modelling the AIF
    # The first 60 minutes are sampled at 2048 points, and the next 1024 points are sampled at the end time
    if end_time > 60:
        time_points = np.concatenate((np.linspace(0, 90, 2048, endpoint=False), np.linspace(90, end_time, 1024)))
    else:
        time_points = np.linspace(0, end_time, 2048)

    # Calculate PBIF values
    pbif_values = scaling_factor * pbif(time_points)

    # Create a square impulse function for convolution with matching sampling rate and length of time
    width = 1         # Width of the rectangle
    start = 0         # Start of the rectangle (centered around 0 for simplicity)
    end = 1            # End of the rectangle
    sampling_rate = (time_points[1] - time_points[0]) # Sampling rate

    # Generate the x values
    x = np.arange(start - width, end + width, sampling_rate)

    # Generate the rectangle function values
    square_impulse = np.where((x >= start) & (x <= end), 1, 0)

    # Pad the AIF values to avoid boundary effects
    pad_width = len(square_impulse) // 2
    padded_pbif_values = np.pad(pbif_values, pad_width, mode='constant', constant_values=0)
    padded_impulse_values = np.pad(square_impulse, pad_width, mode='constant', constant_values=0)

    # Convolve AIF with square impulse function
    convolved_signal = convolve(padded_pbif_values, padded_impulse_values, mode='same')

    # Trim the convolved signal to the original length
    convolved_signal = convolved_signal[pad_width:-pad_width] * (time_points[1] - time_points[0])
    
    # Perform cubic spline interpolation for the input function
    input_interp_function = CubicSpline(time_points, convolved_signal, extrapolate=True)

    if preview:
        plt.figure(figsize=(5, 5))
        plt.plot(time_points, pbif(time_points), linestyle='-', label='Template input function', alpha = 0.5, linewidth=2)
        plt.plot(time_points, input_interp_function(time_points), linestyle='-', color='red',label='Scaled input function', linewidth=2)
        plt.xlim(-0.1, 45)  # Show only the first hour
        plt.ylim(bottom=0)  # Ensure y-axis starts from 0
        plt.xlabel('Time (minutes)',fontsize=14)
        plt.ylabel('FDG Concentration (kBq/mL)',fontsize=14)
        plt.xticks(fontsize=14)
        plt.yticks(fontsize=14) 
        plt.legend(fontsize=14)
        plt.grid(False)
        plt.tight_layout()  # Add padding
        plt.show()



    return input_interp_function

def quick_AIF(patient, dose=None):
    """Quickly generate AIF for the current patient"""

    AIF = gen_aif(patient.weight, patient.height, dose, patient.end_time)

    return AIF