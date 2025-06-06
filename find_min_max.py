# from inital_optimize import objective_function
from scipy.optimize import minimize, Bounds
import numpy as np
from compartment_model import get_t_b_conc, get_t_b_interps
from patient_registry import get_patient
from curve_checker import *
import warnings

def min_max_params(patient):
    # Fixed initialization of all_params - make it a list of parameter sets
    all_params = []
    # Initialize new r-squared arrays to store values for all parameter sets
    r_squared_t_values = []
    r_squared_b_values = []
    
    # Add the initial parameters as the first set
    all_params.append(patient.params.copy())
    
    # Add the initial r-squared values as the first entries
    if hasattr(patient, 'r_squared_t_array') and patient.r_squared_t_array is not None:
        r_squared_t_values.append(patient.r_squared_t_array)
    else:
        r_squared_t_values.append(np.nan)
        
    if hasattr(patient, 'r_squared_b_array') and patient.r_squared_b_array is not None:
        r_squared_b_values.append(patient.r_squared_b_array)
    else:
        r_squared_b_values.append(np.nan)
    
    init_solved_params = patient.params.copy()
    sample_tumour_data = patient.sample_tumour_data
    sample_background_data = patient.sample_background_data
    sample_time_points = patient.sample_time_points
    init_r_squared_t = patient.r_squared_t_array
    init_r_squared_b = patient.r_squared_b_array
    model_time_points = patient.model_time_points
    uniform_time_points = patient.uniform_time_points
    sim_AIFs = patient.sim_AIFs
    AIF = patient.AIF
    sim_doses = patient.sim_doses
    noise_function = patient.noise_function

    init_front_r_squared_t = patient.front_r_squared_t
    init_back_r_squared_t = patient.back_r_squared_t
    init_back_r_squared_b = patient.back_r_squared_b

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

    def simulation_step(param_index, sim_count, all_params_list, r_squared_t_list, r_squared_b_list):
        # Wrapper function to lock parameters
        def objective_wrapper(free_params, fixed_params, locked_index):
            # Create a full list of parameters
            params = list(free_params)
            
            # Insert the fixed parameter at the correct position
            params.insert(locked_index, fixed_params)
            
            # Ensure the full list is of the correct length
            assert len(params) == 8
            
            # Call the original combined objective function with the full parameter list
            return objective_function(params)
        
        # Define the helper function to insert the fixed parameter
        def insert_fixed_param(params, fixed_param, param_index):
            full_params = list(params)
            full_params.insert(param_index, fixed_param)
            return full_params
        
        def high_sim_dev(params, bounds_combined, param_index, init_solved_params):
            if param_index == 0: #K1t

                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.01))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.0025    #K1t (high simulation 1/6)
                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.01    #K1t (high simulation 1/6)

            elif param_index == 1: #k12t
    
                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.02))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.005   #k12t (high simulation 2/6)
                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.02    #k12t (high simulation 2/6)

            elif param_index == 2: #k3t

                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.025))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.0025  #k3t (high simulation 3/6)
                
                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.01   #k3t (high simulation 3/6)

            elif param_index == 4: #K1b

                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.01))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.0025   #K1b (high simulation 4/6)

                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.01    #K1b (high simulation 4/6)

            elif param_index == 5: #k12b

                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.02))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.005   #k12b (high simulation 5/6)

                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.02    #k12b (high simulation 5/6)

            elif param_index == 6: #k3b

                if init_solved_params[param_index] >= (params[param_index] - (4 * (bounds_combined.ub[param_index] * 0.025))):
                    params[param_index] -= bounds_combined.ub[param_index] * 0.0025  #k3b (high simulation 6/6)

                else:
                    params[param_index] -= bounds_combined.ub[param_index] * 0.01   #k3b (high simulation 6/6)

            return params[param_index]

        def low_sim_dev(params, bounds_combined, param_index, init_solved_params):
            if param_index == 0:

                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 500))):
                    params[param_index] += bounds_combined.lb[param_index] * 125    #K1t (low simulation 1/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 500    #K1t (low simulation 1/6)

            elif param_index == 1:

                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 250))):
                    params[param_index] += bounds_combined.lb[param_index] * 31.125    #k12t (low simulation 2/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 125     #k12t (low simulation 2/6)

            elif param_index == 2:

                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 60))):
                    params[param_index] += bounds_combined.lb[param_index] * 15     #k3t (low simulation 3/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 60     #k3t (low simulation 3/6)

            elif param_index == 4:
            
                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 500))):
                    params[param_index] += bounds_combined.lb[param_index] * 125    #K1b (low simulation 4/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 500    #K1b (low simulation 4/6)

            elif param_index == 5:

                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 250))):
                    params[param_index] += bounds_combined.lb[param_index] * 31.125    #k12b (low simulation 5/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 125     #k12b (low simulation 5/6)

            elif param_index == 6:

                if init_solved_params[param_index] <= (params[param_index] + (4 * (bounds_combined.lb[param_index] * 30))):
                    params[param_index] += bounds_combined.lb[param_index] * 6.5     #k3b (low simulation 6/6)

                else:
                    params[param_index] += bounds_combined.lb[param_index] * 30     #k3b (low simulation 6/6)
            
            return params[param_index]

        # Update the constraint functions to accept fixed_params and param_index
        def constraint_k1(params, fixed_params, param_index):
            K1t, _, _, _, K1b, _, _, _ = insert_fixed_param(params, fixed_params, param_index)
            K1batio = K1t - K1b
            return K1batio - 0 # K1t >= K1b


        def constraint_k4_min(params, fixed_params, param_index):
            _, _, _, k4t, _, _, _, _ = insert_fixed_param(params, fixed_params, param_index)
            return k4t - 0.0001  # k4t >= 0.0005

        def constraint_ki_ratio_max(params, fixed_params, param_index):
            K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = insert_fixed_param(params, fixed_params, param_index)
            k2t = K1t / k12t
            k2b = K1b / k12b
            Ki_t = (K1t * k3t) / (k2t + k3t + k4t)
            Ki_r = (K1b * k3b) / (k2b + k3b + k4b)
            Ki_ratio = Ki_t / Ki_r
            return 1200 - Ki_ratio  # Ki_ratio <= 1200

        def constraint_ki_ratio_min(params, fixed_params, param_index):
            K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = insert_fixed_param(params, fixed_params, param_index)
            k2t = K1t / k12t
            k2b = K1b / k12b
            Ki_t = (K1t * k3t) / (k2t + k3t + k4t)
            Ki_r = (K1b * k3b) / (k2b + k3b + k4b)
            Ki_ratio = Ki_t / Ki_r
            return Ki_ratio - 0.05  # Ki_ratio >= 1

        def constraint_k23_ratio_max(params, fixed_params, param_index):
            K1t, k12t, k3t, _, _, _, _, _ = insert_fixed_param(params, fixed_params, param_index)
            k2t = K1t / k12t
            k23_ratio = k2t / k3t
            return 60 - k23_ratio  # Ki_ratio <= 40

        def constraint_k23_ratio_min(params, fixed_params, param_index):
            K1t, k12t, k3t, _, _, _, _, _ = insert_fixed_param(params, fixed_params, param_index)
            k2t = K1t / k12t
            k23_ratio = k2t / k3t
            return k23_ratio - 1  # K23 <= 1.1
        
        def constraint_CNR(params, fixed_params, param_index):
            K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = insert_fixed_param(params, fixed_params, param_index)
            k2t = K1t / k12t
            k2b = K1b / k12b

            test_params = [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]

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



        CONSTRAINTS_MIN_MAX = [
                        {'type': 'ineq', 'fun': lambda p: constraint_k1(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_ki_ratio_max(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_ki_ratio_min(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_k23_ratio_max(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_k23_ratio_min(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_k4_min(p, fixed_params, param_index)},
                        {'type': 'ineq', 'fun': lambda p: constraint_CNR(p, fixed_params, param_index)},
                    ]

        bounds_combined = Bounds(
        [0.00001, 0.0001, 0.0001, 0.0001, 0.00001, 0.0001, 0.0001, 0.0001],
        [0.3, 1.75, 0.3, 0.05, 0.25, 2, 0.3, 0.05]
    )
        
        low_params = [0.003, 0.005, 0.0001, 0, 0.001, 0.001, 0.00005, 0]

        """ Adjust parameter at param_index and perform optimization to achieve R-squared condition """
        upper_bound_success = False
        lower_bound_success = False
        params = init_solved_params.copy()

        params[param_index] = bounds_combined.ub[param_index]

        while not upper_bound_success and params[param_index] >= init_solved_params[param_index]:
            new_lb = bounds_combined.lb.copy()
            new_ub = bounds_combined.ub.copy()

            fixed_params = params[param_index]

            variable_params = np.delete(params, param_index)

            variable_lb = np.delete(new_lb, param_index)
            variable_ub = np.delete(new_ub, param_index)

            # Create a new Bounds object with the updated values
            variable_bounds = Bounds(variable_lb, variable_ub)

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                result = minimize(objective_wrapper, variable_params, args=(fixed_params, param_index), method='SLSQP', bounds=variable_bounds, constraints=CONSTRAINTS_MIN_MAX)

            optimized_params_with_deviation = insert_fixed_param(result.x, fixed_params, param_index)
            K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = optimized_params_with_deviation

            k2t = K1t / k12t
            k2b = K1b / k12b
            optimized_params_with_deviation = [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]

            # Get the current model concentrations
            Cpet_t, Cpet_b = get_t_b_conc(params=optimized_params_with_deviation, AIF=AIF, model_t_points=model_time_points)
            t_interps, b_interps = get_t_b_interps(Cpet_t, Cpet_b, model_time_points, sample_time_points)

            sim_Cpet_t, sim_Cpet_b = get_t_b_conc(params=optimized_params_with_deviation, AIF=sim_AIFs, model_t_points=model_time_points, sim_doses=sim_doses)

            r_squared_t = calculate_r_squared(sample_tumour_data, t_interps)
            r_squared_r = calculate_r_squared(sample_background_data, b_interps)
            back_r_squared_t = calculate_back_r_squared(sample_tumour_data, t_interps)
            back_r_squared_b = calculate_back_r_squared(sample_background_data, b_interps)
            front_r_squared_t = calculate_front_r_squared(sample_tumour_data, t_interps)


            
            print(f'\nInitial param: {(init_solved_params[param_index]):.4f}, Current test param: {(params[param_index]):.4f}')
            print(f'Target t R²: {(init_r_squared_t * 0.95):.2f}, Sim t R²: {r_squared_t:.2f}')
            print(f'Target r R²: {(init_r_squared_b * 0.95):.2f}, Sim r R²: {r_squared_r:.2f}')

            print(f'Inital tumour front R²: {init_front_r_squared_t:.2f}, Inital tumour back R²: {init_back_r_squared_t:.2f}, Inital normal back R²: {init_back_r_squared_b:.2f}')

            if init_front_r_squared_t > 0.10:
                print(f'Target tumour front R²: > 0, Sim back R²: {front_r_squared_t:.2f}')
            else:
                print(f'Target tumour front R²: > {((init_front_r_squared_t - 1)):.2f}, Sim back R²: {front_r_squared_t:.2f}')
            
            if init_back_r_squared_t > 0:
                print(f'Target tumour back R²: > {(-1*(2 - init_back_r_squared_t)):.2f}, Sim back R²: {back_r_squared_t:.2f}')
            else:
                print(f'Target tumour back R²: > {((1 - init_back_r_squared_t)):.2f}, Sim back R²: {back_r_squared_t:.2f}')

            if init_back_r_squared_b > 0:
                print(f'Target normal back R²: > {(-1*(2 - init_back_r_squared_b)):.2f}, Sim back R²: {back_r_squared_b:.2f}')
            else:
                print(f'Target normal back R²: > {((init_back_r_squared_b - 1)):.2f}, Sim back R²: {back_r_squared_b:.2f}')

            # Check the overall fit of tumour and normal TACs
            if r_squared_t >= (init_r_squared_t * 0.95) and r_squared_r >= (init_r_squared_b * 0.95):
                
                # Initialize a flag to determine if the third condition is met

                if abs(init_back_r_squared_t) < 20: 
                    back_r2_cond = False
                else:
                    back_r2_cond = True
                
                if abs(init_front_r_squared_t) < 20: 
                    front_r2_cond = False
                else:
                    front_r2_cond = True

                if abs(init_back_r_squared_b) < 20: 
                    back_r2r_cond = False
                else:
                    back_r2r_cond = True
                
                # Check the third condition based on the sign of init_back_r_squared_t
                if init_front_r_squared_t > 0.10:
                    if front_r_squared_t > 0:
                        front_r2_cond = True
                elif front_r_squared_t > (init_front_r_squared_t - 1):
                    front_r2_cond = True
                
                # Check the third condition based on the sign of init_back_r_squared_t
                if init_back_r_squared_t > 0:
                    if abs(back_r_squared_t) <= (2 - init_back_r_squared_t):
                        back_r2_cond = True
                elif abs(back_r_squared_t) <= abs(1 - init_back_r_squared_t):
                        back_r2_cond = True

                if init_back_r_squared_b > 0:
                    if abs(back_r_squared_b) <= (2 - init_back_r_squared_b):
                        back_r2r_cond = True
                elif abs(back_r_squared_b) <= abs(1 - init_back_r_squared_b):
                        back_r2r_cond = True

                # If any condition is met, execute the code block
                if back_r2_cond and front_r2_cond and back_r2r_cond:
                    
                    og_dose_CNR_penalty = 0
                    og_dose_CNR_penalty = cnr_check(Cpet_t,
                                                    Cpet_b,
                                                    model_time_points=model_time_points,
                                                    uniform_time_points=uniform_time_points,
                                                    noise_fun=noise_function)
                    if og_dose_CNR_penalty is None:
                        og_dose_CNR_penalty = 1

                    sim_CNR_penalty = 0
                    sim_CNR_penalty = cnr_check(sim_Cpet_t, 
                                                sim_Cpet_b, 
                                                model_time_points=model_time_points,
                                                uniform_time_points=uniform_time_points,
                                                noise_fun=noise_function,
                                                sim_doses=sim_doses)

                    if sim_CNR_penalty is None:
                        sim_CNR_penalty = 1

                    cnr_penalty = og_dose_CNR_penalty + sim_CNR_penalty

                    if cnr_penalty is None:
                        print(f'High simulation {sim_count}/6 discarded due to failed CNR profile. Repeating... \n')
                        params[param_index] = high_sim_dev(params, bounds_combined, param_index, init_solved_params)
                    if cnr_penalty == 0:
                        print(f'High simulation {sim_count}/6 completed and accepted. \n')
                        
                        # Add parameter set to the list
                        all_params_list.append(optimized_params_with_deviation)
                        
                        # Add R-squared values to their respective lists
                        r_squared_t_list.append(r_squared_t)
                        r_squared_b_list.append(r_squared_r)
                        
                        upper_bound_success = True
                    else:
                        print(f'High simulation {sim_count}/6 discarded due to failed CNR profile. Repeating... \n')
                        params[param_index] = high_sim_dev(params, bounds_combined, param_index, init_solved_params)
                else:
                    if front_r2_cond == False:
                        print(f'High simulation {sim_count}/6 discarded due to low front half R-squared. Repeating... \n')
                    elif back_r2_cond == False:
                        print(f'High simulation {sim_count}/6 discarded due to low back half R-squared (tumour). Repeating... \n')
                    else:
                        print(f'High simulation {sim_count}/6 discarded due to low back half R-squared (normal). Repeating... \n')
                    params[param_index] = high_sim_dev(params, bounds_combined, param_index, init_solved_params)
            else:
                print(f'High simulation {sim_count}/6 discarded due to low overall R-squared. Repeating... \n')
                params[param_index] = high_sim_dev(params, bounds_combined, param_index, init_solved_params)

        if upper_bound_success == False:
            print(f'High simulation {sim_count}/6 completed, Note: could not solve for a high-fit parameter > the initial solution. \n')
            # No need to add anything here as initial params are already in the list

        # Reset to the lower bound and attempt from the lower bound upwards
        locked_bounds = Bounds(lb=bounds_combined.lb.copy(), ub=bounds_combined.ub.copy())
        params = init_solved_params.copy()
        params[param_index] = low_params[param_index]

        while not lower_bound_success and params[param_index] <= init_solved_params[param_index]:
            new_lb = bounds_combined.lb.copy()
            new_ub = bounds_combined.ub.copy()

            fixed_params = params[param_index]

            variable_params = np.delete(params, param_index)

            variable_lb = np.delete(new_lb, param_index)
            variable_ub = np.delete(new_ub, param_index)

            # Create a new Bounds object with the updated values
            variable_bounds = Bounds(variable_lb, variable_ub)

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                result = minimize(objective_wrapper, variable_params, args=(fixed_params, param_index), method='SLSQP', bounds=variable_bounds, constraints=CONSTRAINTS_MIN_MAX)

            optimized_params_with_deviation = insert_fixed_param(result.x, fixed_params, param_index)
            K1t, k12t, k3t, k4t, K1b, k12b, k3b, k4b = optimized_params_with_deviation

            k2t = K1t / k12t
            k2b = K1b / k12b
            optimized_params_with_deviation = [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]

            Cpet_t, Cpet_b = get_t_b_conc(params=optimized_params_with_deviation, AIF=AIF, model_t_points=model_time_points)
            t_interps, b_interps = get_t_b_interps(Cpet_t, Cpet_b, model_time_points, sample_time_points)
            
            sim_Cpet_t, sim_Cpet_b = get_t_b_conc(params=optimized_params_with_deviation, AIF=sim_AIFs, model_t_points=model_time_points, sim_doses=sim_doses)

            r_squared_t = calculate_r_squared(sample_tumour_data, t_interps)
            r_squared_r = calculate_r_squared(sample_background_data, b_interps)
            back_r_squared_t = calculate_back_r_squared(sample_tumour_data, t_interps)
            back_r_squared_b = calculate_back_r_squared(sample_background_data, b_interps)
            front_r_squared_t = calculate_front_r_squared(sample_tumour_data, t_interps)
    
            print(f'\nInitial param: {(init_solved_params[param_index]):.4f}, Current test param: {(params[param_index]):.4f}')
            print(f'Target t R²: {(init_r_squared_t * 0.95):.2f}, Sim t R²: {r_squared_t:.2f}')
            print(f'Target r R²: {(init_r_squared_b * 0.95):.2f}, Sim r R²: {r_squared_r:.2f}')

            print(f'Inital tumour front R²: {init_front_r_squared_t:.2f}, Inital tumour back R²: {init_back_r_squared_t:.2f}, Inital normal back R²: {init_back_r_squared_b:.2f}')

            if init_front_r_squared_t > 0.10:
                print(f'Target tumour front R²: > 0, Sim back R²: {front_r_squared_t:.2f}')
            else:
                print(f'Target tumour front R²: > {((init_front_r_squared_t - 1)):.2f}, Sim back R²: {front_r_squared_t:.2f}')
            
            if init_back_r_squared_t > 0:
                print(f'Target tumour back R²: > {(-1*(2 - init_back_r_squared_t)):.2f}, Sim back R²: {back_r_squared_t:.2f}')
            else:
                print(f'Target tumour back R²: > {((1 - init_back_r_squared_t)):.2f}, Sim back R²: {back_r_squared_t:.2f}')

            if init_back_r_squared_b > 0:
                print(f'Target normal back R²: > {(-1*(2 - init_back_r_squared_b)):.2f}, Sim back R²: {back_r_squared_b:.2f}')
            else:
                print(f'Target normal back R²: > {((init_back_r_squared_b - 1)):.2f}, Sim back R²: {back_r_squared_b:.2f}')

            if r_squared_t >= (init_r_squared_t * 0.95) and r_squared_r >= (init_r_squared_b * 0.95):
                # Initialize a flag to determine if the third condition is met
                if abs(init_back_r_squared_t) < 20: 
                    back_r2_cond = False
                else:
                    back_r2_cond = True
                
                if abs(init_front_r_squared_t) < 20: 
                    front_r2_cond = False
                else:
                    front_r2_cond = True

                if abs(init_back_r_squared_b) < 20: 
                    back_r2r_cond = False
                else:
                    back_r2r_cond = True
                
                # Check the third condition based on the sign of init_back_r_squared_t
                if init_back_r_squared_t > 0:
                    if abs(back_r_squared_t) <= (2 - init_back_r_squared_t):
                        back_r2_cond = True
                elif abs(back_r_squared_t) <= abs(1 - init_back_r_squared_t):
                    back_r2_cond = True

                # Check the third condition based on the sign of init_back_r_squared_t
                if init_front_r_squared_t > 0.10:
                    if front_r_squared_t > 0:
                        front_r2_cond = True
                elif front_r_squared_t > (init_front_r_squared_t - 1):
                    front_r2_cond = True

                if init_back_r_squared_b > 0:
                    if abs(back_r_squared_b) <= (2 - init_back_r_squared_b):
                        back_r2r_cond = True
                elif abs(back_r_squared_b) <= abs(1 - init_back_r_squared_b):
                        back_r2r_cond = True

                # If any condition is met, execute the code block
                if back_r2_cond and front_r2_cond and back_r2r_cond:
                    og_dose_CNR_penalty = cnr_check(Cpet_t,
                                                    Cpet_b,
                                                    model_time_points,
                                                    uniform_time_points,
                                                    noise_function)
                    if og_dose_CNR_penalty is None:
                        og_dose_CNR_penalty = 1

                    sim_CNR_penalty = cnr_check(sim_Cpet_t,
                                                sim_Cpet_b,
                                                model_time_points,
                                                uniform_time_points,
                                                noise_function,
                                                sim_doses)

                    if sim_CNR_penalty is None:
                        sim_CNR_penalty = 1

                    cnr_penalty = og_dose_CNR_penalty + sim_CNR_penalty
                    
                    if cnr_penalty == 0:
                        print(f'Low simulation {sim_count}/6 completed and accepted. \n')
                        
                        # Add parameter set to the list
                        all_params_list.append(optimized_params_with_deviation)
                        
                        # Add R-squared values to their respective lists
                        r_squared_t_list.append(r_squared_t)
                        r_squared_b_list.append(r_squared_r)
                        
                        lower_bound_success = True
                    else:
                        print(f'Low simulation {sim_count}/6 discarded due to failed CNR profile. Repeating... \n')
                        # print(f"R-squared (tumor): {r_squared_t:.4f}, R-squared (reference): {r_squared_r:.4f}")
                        # print(optimized_params_with_deviation)

                        params[param_index] = low_sim_dev(params, bounds_combined, param_index, init_solved_params)
                else:
                    if front_r2_cond == False:
                        print(f'Low simulation {sim_count}/6 discarded due to low front half R-squared. Repeating... \n')
                    elif back_r2_cond == False:
                        print(f'Low simulation {sim_count}/6 discarded due to low back half R-squared (tumour). Repeating... \n')
                    else:
                        print(f'Low simulation {sim_count}/6 discarded due to low back half R-squared (normal). Repeating... \n')
                    params[param_index] = low_sim_dev(params, bounds_combined, param_index, init_solved_params)
            else:
                print(f'Low simulation {sim_count}/6 discarded due to low overall R-squared. Repeating... \n')
                # print(f"R-squared (tumor): {r_squared_t:.4f}, R-squared (reference): {r_squared_r:.4f}")
                # print(optimized_params_with_deviation)
                params[param_index] = low_sim_dev(params, bounds_combined, param_index, init_solved_params)
        
        if lower_bound_success == False:
            print(f'Low simulation {sim_count}/6 completed, Note: could not solve for a high-fit parameter < the initial solution. \n')
            # No need to add init_solved_params again since it's already the first element in all_params

        return sim_count

    def run_simulations():
        """ Run simulations for each parameter index """
        # Removed the local all_params list that was shadowing the outer scope variable
        sim_count = 0
        for i in [0, 1, 2, 4, 5, 6]:
            sim_count += 1
            sim_count = simulation_step(param_index=i, sim_count=sim_count, 
                                       all_params_list=all_params, 
                                       r_squared_t_list=r_squared_t_values, 
                                       r_squared_b_list=r_squared_b_values)
            if len(all_params) >= 13:
                break

    # Run the simulation
    run_simulations()
    
    # Update the patient's r-squared arrays
    patient.r_squared_t_array = np.array(r_squared_t_values)
    patient.r_squared_b_array = np.array(r_squared_b_values)
    
    # Return the updated parameter sets
    return all_params