import sys
import os
import numpy as np
from calculate_cnr import calc_cnr


def calculate_r_squared(y_true, y_pred):
    residual_sum_of_squares = np.sum((y_true - y_pred) ** 2)
    total_sum_of_squares = np.sum((y_true - np.mean(y_true)) ** 2)
    r_squared = 1 - (residual_sum_of_squares / total_sum_of_squares)
    return r_squared

def calculate_back_r_squared(y_true, y_pred):
    # Use only the last two values
    y_true = y_true[-2:]
    y_pred = y_pred[-2:]

    residual_sum_of_squares = np.sum((y_true - y_pred) ** 2)
    total_sum_of_squares = np.sum((y_true - np.mean(y_true)) ** 2)
    r_squared = 1 - (residual_sum_of_squares / total_sum_of_squares)
    
    return r_squared

def calculate_front_r_squared(y_true, y_pred):
    # Use only the last two values
    y_true = y_true[:2]
    y_pred = y_pred[:2]

    residual_sum_of_squares = np.sum((y_true - y_pred) ** 2)
    total_sum_of_squares = np.sum((y_true - np.mean(y_true)) ** 2)
    r_squared = 1 - (residual_sum_of_squares / total_sum_of_squares)
    
    return r_squared

def detect_plateau(cnr_array, time_array, plateau_duration_threshold=120, cnr_threshold=4,use_peak=True):      
    # Find the index of the peak

    slope_threshold = np.mean(cnr_array) * 0.002
    
    if use_peak:
        peak_index = np.argmax(cnr_array)
    else:
        peak_index = 0
    # print(time_array[peak_index])
    
    # Compute the gradient (slope) of the CNR array with respect to the time in hours
    slopes = np.gradient(cnr_array, time_array)
    
    # Focus on post-peak region
    post_peak_slopes = slopes[peak_index:]
    post_peak_times = time_array[peak_index:]
    post_peak_cnrs = cnr_array[peak_index:]
    
    ## Detect points where the slope is smaller than the threshold (indicating a plateau)
    # plateau_indices = np.where(np.abs(post_peak_slopes) < slope_threshold)[0]

    # Detect points where the slope is smaller than the threshold (indicating a plateau)
    plateau_mask = (np.abs(post_peak_slopes) < slope_threshold) & (post_peak_cnrs > cnr_threshold)
    
    # Identify consecutive spans of plateau points
    plateau_spans = []
    current_span = []
    
    for i in range(len(plateau_mask)):
        if plateau_mask[i]:
            current_span.append(i)
        else:
            if len(current_span) > 0:
                plateau_spans.append(current_span)
                current_span = []
    
    # Append any remaining span
    if len(current_span) > 0:
        plateau_spans.append(current_span)
    
    # Now evaluate the duration of each plateau span and check if any exceed the threshold
    for span in plateau_spans:
        span_start_time = post_peak_times[span[0]]
        span_end_time = post_peak_times[span[-1]]
        span_duration = span_end_time - span_start_time
        
        # If a span exceeds the plateau duration threshold, return True
        if span_duration > plateau_duration_threshold:
            return True
    return False
    

def cnr_check(C_pet_t, C_pet_b, model_time_points, uniform_time_points, noise_fun, sim_doses=None, error_mode=0):
    def update_error_message(error_codes):
        errors = []

        if error_codes[0] == 1:
            errors.append("non-hyperbolic shape")
        if error_codes[1] == 1:
            errors.append("late +ive slope")
        if error_codes[2] == 1:
            errors.append("initial spike")
        if error_codes[3] == 1:
            errors.append("early max")
        if error_codes[4] == 1:
            errors.append("late dip")
        if error_codes[5] == 1:
            errors.append("early plateau")

        if not errors:
            errors.append("none")

        error_message = f"CNR check errors: {', '.join(errors)}"
        print(f"\r{' ' * 80}\r{error_message}", end="", flush=True)

    total_penalty = 0
    error_codes = np.array([0, 0, 0, 0, 0, 0])

    def check_single(C_pet_t, C_pet_b, skip_plateau=False):
        nonlocal total_penalty

        cnr = calc_cnr(C_pet_t, C_pet_b, model_time_points, uniform_time_points, noise_fun)

        max_idx = np.argmax(cnr)
        t_at_peak = uniform_time_points[max_idx]
        if t_at_peak < 45:
            total_penalty += 10
            error_codes[3] = 1
            if error_mode == 2:
                update_error_message(error_codes)
                return

        range_0_to_30 = (0 <= uniform_time_points) & (uniform_time_points < 45)
        cnr_peak_0_to_30 = np.max(cnr[range_0_to_30])

        # range_45_to_480 = (50 <= uniform_time_points) & (uniform_time_points < 480)
        # cnr_peak_45_to_480 = np.max(CNR[range_45_to_480])

        # if cnr_peak_0_to_30 > cnr_peak_45_to_480:
        #     total_penalty += 10
        #     error_codes[3] = 1
        #     if error_mode == 2:
        #         update_error_message(error_codes)
        #         return

        if not skip_plateau:
            idx_range_15_to_480 = (30 <= uniform_time_points) & (uniform_time_points < 480)
            uniform_time_points_in_range = uniform_time_points[idx_range_15_to_480]
            cnr_15_to_480 = cnr[idx_range_15_to_480]

            plateau_detected = detect_plateau(cnr_15_to_480, uniform_time_points_in_range)

            if plateau_detected:
                total_penalty += 2
                error_codes[0] = 1
                if error_mode == 2:
                    update_error_message(error_codes)
                    return
            elif plateau_detected is None:
                total_penalty += 2
                error_codes[0] = 1
                if error_mode == 2:
                    update_error_message(error_codes)
                    return

        range_360_to_480 = (360 <= uniform_time_points) & (uniform_time_points < 480)
        end_cnr = cnr[range_360_to_480]
        end_cnr_diff = np.diff(end_cnr)
        end_cnr_sign = np.sign(end_cnr_diff)

        n = 3
        positive_streak = 0

        for sign in end_cnr_sign:
            if sign > 0:
                positive_streak += 1
                if positive_streak >= n:
                    total_penalty += 2
                    error_codes[1] = 1
                    if error_mode == 2:
                        update_error_message(error_codes)
                        return
            else:
                positive_streak = 0

        range_0_to_15 = (0 <= uniform_time_points) & (uniform_time_points <= 15)
        if np.any(np.max(cnr[range_0_to_15]) > 10):
            total_penalty += 2
            error_codes[2] = 1
            if error_mode == 2:
                update_error_message(error_codes)
                return

        range_60_to_180 = (60 <= uniform_time_points) & (uniform_time_points < 180)
        cnr_peak_60_to_180 = np.max(cnr[range_60_to_180])

        range_180_to_480 = (180 <= uniform_time_points) & (uniform_time_points < 480)
        cnr_peak_180_to_480 = np.max(cnr[range_180_to_480])

        if cnr_peak_60_to_180 < cnr_peak_0_to_30 and cnr_peak_60_to_180 < cnr_peak_180_to_480:
            total_penalty += 2
            error_codes[4] = 1
            if error_mode == 2:
                update_error_message(error_codes)
                return

        idx_range_0_to_60 = (0 <= uniform_time_points) & (uniform_time_points < 60)
        uniform_time_points_in_range = uniform_time_points[idx_range_0_to_60]
        cnr_0_to_60 = cnr[idx_range_0_to_60]

    if isinstance(C_pet_t, dict) and isinstance(C_pet_b, dict):
        for dose in sim_doses:
            if dose in C_pet_t and dose in C_pet_b:
                check_single(C_pet_t[dose], C_pet_b[dose], skip_plateau=False)
    else:
        check_single(C_pet_t, C_pet_b)

    if error_mode == 1 or error_mode == 2:
        update_error_message(error_codes)

    return total_penalty