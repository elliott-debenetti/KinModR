import matplotlib.pyplot as plt
from compartment_model import get_t_b_conc
import numpy as np
import os
from calculate_cnr import calc_cnr
from matplotlib.colors import LinearSegmentedColormap
from AIF import quick_AIF

def tac(patient, mode=1, save_plot=False):
    """
    Plot time-activity curves.
    
    Parameters:
    -----------
    patient : Patient
        Patient instance
    mode : int
        1 = plot initial parameter set only
        2 = plot all parameter sets
        3 = plot simulated doses
    save_plot : bool
        Whether to save the plot
    """
    import matplotlib.pyplot as plt
    from compartment_model import get_t_b_conc
    from AIF import quick_AIF
    import numpy as np
    import os
    
    params = patient.params
    patient_id = patient.patient_id
    actual_dose = patient.actual_dose
    model_time_points = patient.model_time_points
    sample_time_points = patient.sample_time_points
    sample_tumour_data = patient.sample_tumour_data
    sample_background_data = patient.sample_background_data

    plt.rcParams['font.family'] = 'Arial'

    # Check if params is a single parameter set or multiple sets
    if isinstance(params, list) and len(params) > 0:
        # If params[0] is a float, then params is a single parameter set
        if isinstance(params[0], (float, np.float64)):
            params = [params]  # Convert to list of parameter sets

    if mode == 1 or mode == 2:
        plt.close()  # Ensure we have a clean figure
        
        # Initialize a flag for adding labels once
        label_added = False

        plt.plot(sample_time_points / 60, sample_tumour_data, marker='s', color='r', linestyle='', label='Tumour Data', markersize=6)
        plt.plot(sample_time_points / 60, sample_background_data, marker='o', color='b', linestyle='', label='Background Data', markersize=6)
        
        # Now params is always a list of parameter sets
        for i, param_set in enumerate(params):
            Cpet_t, Cpet_b = get_t_b_conc(params=param_set, AIF=patient.AIF, model_t_points=model_time_points)
            
            if i == 0:
                # For the first row of params
                plt.plot(model_time_points / 60, Cpet_t, color='red', linewidth=2, alpha=1, label='Tumour Θ^0')
                plt.plot(model_time_points / 60, Cpet_b, color='blue', linewidth=2, alpha=1, label='Background Θ^0')
            elif mode == 2:
                # For params rows beyond the first row
                if not label_added:
                    plt.plot(model_time_points / 60, Cpet_t, color='red', alpha=0.33, linewidth=2, label='Tumour Θ_min/max')
                    plt.plot(model_time_points / 60, Cpet_b, color='blue', alpha=0.33, linewidth=2, label='Background Θ_min/max')
                    label_added = True
                else:
                    plt.plot(model_time_points / 60, Cpet_t, color='red', alpha=0.33, linewidth=2)
                    plt.plot(model_time_points / 60, Cpet_b, color='blue', alpha=0.33, linewidth=2)

        plt.xlabel('Uptake Time (hours)', fontsize=18)
        plt.xlim(left=0, right=(np.max(model_time_points)/60))
        plt.ylim(bottom=0)
        plt.ylabel('FDG Activity (kBq/mL)', fontsize=18)
        plt.xticks(fontsize=18)
        plt.yticks(fontsize=18)
        plt.legend(fontsize=18)

        if save_plot:
            tac_dir = os.path.join(patient.output_dir, "tacs")
            os.makedirs(tac_dir, exist_ok=True)
            file_name = f'pat{patient_id}_{actual_dose}_MBq_TAC.svg'
            output_path = os.path.join(tac_dir, file_name)
            plt.savefig(output_path, format='svg')

        plt.show()
        return
    
    if mode == 3:
        sim_doses = sorted(patient.sim_doses)
        
        # Process each dose separately
        for dose in sim_doses:
            plt.close()  # Create a new figure for each dose
            
            # Get simulated AIF for this dose
            current_AIF = patient.sim_AIFs[dose]
            
            # Initialize flag for labels
            label_added = False
            
            # Plot parameter sets
            for i, param_set in enumerate(params):
                # Use the simulated AIF for this dose
                Cpet_t, Cpet_b = get_t_b_conc(params=param_set, AIF=current_AIF, model_t_points=model_time_points)
                
                if i == 0:
                    # For the first row of params
                    plt.plot(model_time_points / 60, Cpet_t, color='red', linewidth=2, alpha=1, label='Tumour Θ^0')
                    plt.plot(model_time_points / 60, Cpet_b, color='blue', linewidth=2, alpha=1, label='Background Θ^0')
                else:
                    # For params rows beyond the first row
                    if not label_added:
                        plt.plot(model_time_points / 60, Cpet_t, color='red', alpha=0.33, linewidth=2, label='Tumour Θ_min/max')
                        plt.plot(model_time_points / 60, Cpet_b, color='blue', alpha=0.33, linewidth=2, label='Background Θ_min/max')
                        label_added = True
                    else:
                        plt.plot(model_time_points / 60, Cpet_t, color='red', alpha=0.33, linewidth=2)
                        plt.plot(model_time_points / 60, Cpet_b, color='blue', alpha=0.33, linewidth=2)
            
            # Set plot labels and formatting
            plt.title(f'Simulated Dose: {dose} MBq', fontsize=20)
            plt.xlabel('Uptake Time (hours)', fontsize=18)
            plt.xlim(left=0, right=(np.max(model_time_points)/60))
            plt.ylim(bottom=0)
            plt.ylabel('FDG Activity (kBq/mL)', fontsize=18)
            plt.xticks(fontsize=18)
            plt.yticks(fontsize=18)
            plt.legend(fontsize=18)
            
            # Save plot if requested
            if save_plot:
                tac_dir = os.path.join(patient.output_dir, "tacs")
                os.makedirs(tac_dir, exist_ok=True)
                file_name = f'pat{patient_id}_{dose}MBq_sim_TAC.svg'
                output_path = os.path.join(tac_dir, file_name)
                plt.savefig(output_path, format='svg')
            
            if mode == 1 or mode == 2:
                plt.show()
        
        return

def cnr(patient, mode=1, save_plot=False):
    """
    Plot contrast-to-noise ratio (CNR) curves.
    
    Parameters:
    -----------
    patient : Patient
        Patient instance
    mode : int
        1 = plot initial parameter set only
        2 = plot all parameter sets for the actual dose
        3 = plot simulated doses 
    save_plot : bool
        Whether to save the plot
    """
    import matplotlib.pyplot as plt
    from compartment_model import get_t_b_conc
    from calculate_cnr import calc_cnr
    from matplotlib.colors import LinearSegmentedColormap
    import numpy as np
    import os
    
    params = patient.params
    patient_id = patient.patient_id
    actual_dose = patient.actual_dose
    model_time_points = patient.model_time_points
    uniform_time_points = patient.uniform_time_points
    sample_time_points = patient.sample_time_points
    sample_cnr = patient.sample_cnr
    noise_fun = patient.noise_function

    # Check if params is a single parameter set or multiple sets
    if isinstance(params, list) and len(params) > 0:
        # If params[0] is a float, then params is a single parameter set
        if isinstance(params[0], (float, np.float64)):
            params = [params]  # Convert to list of parameter sets
    
    plt.rcParams['font.family'] = 'Arial'

    # Create gradient background
    colors = ['lightgrey', 'lightgrey', "#ffffff"]
    positions = [0, 3, 5]
    positions = [(pos - min(positions)) / (max(positions) - min(positions)) for pos in positions]
    cm = LinearSegmentedColormap.from_list('custom_gradient', list(zip(positions, colors)), N=64)

    x_fill = np.linspace(0, uniform_time_points.max() / 60, 126)
    y_fill = np.linspace(0, 5, 128)
    X, Y = np.meshgrid(x_fill, y_fill)
    Z = Y

    if mode == 1 or mode == 2:
        plt.figure()
        
        label_added = False

        plt.plot(sample_time_points / 60, sample_cnr, 's', color='black', label='Image CNR', markersize=6)
        

        if mode == 1:
            set = params[0]  # Get the first set of parameters
            Cpet_t, Cpet_b = get_t_b_conc(params=set, AIF=patient.AIF, model_t_points=model_time_points)
            cnr = calc_cnr(Cpet_t, Cpet_b, model_time_points, uniform_time_points, noise_fun)
            plt.plot(uniform_time_points / 60, cnr, color='slateblue', linewidth=2, label='Θ^0 CNR Curve')

        if mode == 2 and len(params) > 1: 
            cnr_array = np.zeros((len(params), len(uniform_time_points)))
            for i, set in enumerate(params):
                Cpet_t, Cpet_b = get_t_b_conc(params=set, AIF=patient.AIF, model_t_points=model_time_points)
                cnr_array[i, ] = calc_cnr(Cpet_t, Cpet_b, model_time_points, uniform_time_points, noise_fun)

                if i >= 0:
                    if not label_added:
                        plt.plot(uniform_time_points / 60, cnr_array[i,:], color='slateblue', alpha=0.15, linewidth=2, label='Individual CNR curves')
                        label_added = True            
                    else:
                        plt.plot(uniform_time_points / 60, cnr_array[i,:], color='slateblue', alpha=0.15, linewidth=2)

            

            if cnr_array.shape[0] > 1:
                cnr_mean = np.mean(cnr_array[1:], axis=0)
                cnr_at_60 = np.interp(60, uniform_time_points, cnr_mean)
                peak_index = np.argmax(cnr_mean)
                peak_time = uniform_time_points[peak_index]
                peak_value = cnr_mean[peak_index]

                plt.plot(uniform_time_points / 60, cnr_mean, color='slateblue', linewidth=2, label='Mean CNR curve')
                plt.hlines([cnr_at_60, peak_value], 0, [1, peak_time / 60], colors=['darkorange', 'mediumseagreen'], linestyles='--', linewidth=2)
                plt.vlines(peak_time / 60, 0, peak_value, colors='mediumseagreen', linestyles='--', linewidth=2)
                plt.vlines(1, 0, cnr_at_60, colors='darkorange', linestyles='--', linewidth=2)
                plt.plot(1, cnr_at_60, 'o',  color='darkorange', label='Standard Protocol', markersize=10)
                plt.plot(peak_time / 60, peak_value, 'D', color='mediumseagreen', label='Peak CNR', markersize=8)


        plt.xlabel('Uptake Time (hours)', fontsize=18)
        plt.xlim(left=0, right=(np.max(uniform_time_points)/60))
        plt.ylim(bottom=0)
        plt.ylabel('CNR', fontsize=18)
        plt.xticks(fontsize=18)
        plt.yticks(fontsize=18)
        plt.legend(fontsize=18)

        if save_plot:
            cnr_dir = os.path.join(patient.output_dir, "cnr")
            os.makedirs(cnr_dir, exist_ok=True)
            file_name = f'pat{patient_id}_{actual_dose}_MBq_CNR.svg'
            output_path = os.path.join(cnr_dir, file_name)
            plt.savefig(output_path, format='svg')
        plt.show()
        return

    if mode == 3:
        sim_doses = sorted(patient.sim_doses)
        
        # Create a 2x2 grid of subplots
        fig, axs = plt.subplots(2, 2, figsize=(12, 8))
        axs = axs.flatten()  # Flatten for easier indexing
        
        # Initialize dictionaries for storing results
        sim_CNR = {}
        cnr_mean = {}
        cnr_at_60 = {}
        peak_time = {}
        peak_value = {}
        max_cnr_values = []  # Track maximum CNR values across all doses
        
        # Step 1: Calculate all CNR values first to determine global y-axis scaling
        for dose in sim_doses:
            # Get the simulated AIF for this dose
            current_AIF = patient.sim_AIFs[dose]
            
            # Initialize the CNR array for this dose
            sim_CNR[dose] = np.zeros((len(params), len(uniform_time_points)))
            
            # Calculate CNR for all parameter sets with this dose
            for i, param_set in enumerate(params):
                # Calculate tissue and background concentrations with the dose-specific AIF
                Cpet_t, Cpet_b = get_t_b_conc(
                    params=param_set, 
                    AIF=current_AIF, 
                    model_t_points=model_time_points
                )
                
                # Calculate CNR
                sim_CNR[dose][i, ] = calc_cnr(
                    Cpet_t, 
                    Cpet_b, 
                    model_time_points, 
                    uniform_time_points, 
                    noise_fun
                )
            
            # Calculate mean CNR for this dose (excluding first set if there are multiple)
            if sim_CNR[dose].shape[0] > 1:
                cnr_mean[dose] = np.mean(sim_CNR[dose][1:], axis=0)
            else:
                cnr_mean[dose] = sim_CNR[dose][0]
                
            # Find peak values
            peak_index = np.argmax(cnr_mean[dose])
            peak_time[dose] = uniform_time_points[peak_index]
            peak_value[dose] = cnr_mean[dose][peak_index]
            
            # Calculate CNR at 60 minutes
            cnr_at_60[dose] = np.interp(60, uniform_time_points, cnr_mean[dose])
            
            # Track maximum CNR value for this dose
            max_cnr_values.append(np.max(sim_CNR[dose]))
        
        # Calculate global maximum CNR value across all doses (plus 10% margin)
        global_max = max(max_cnr_values) * 1.1
        
        # Common legend handles and labels
        legend_handles = []
        legend_labels = []
        
        # Step 2: Plot using consistent y-axis scaling
        for idx, dose in enumerate(sim_doses):
            if idx >= len(axs):  # Skip if we have more doses than subplots
                continue
                
            ax = axs[idx]
            
            # Add gradient background to subplot
            ax.pcolormesh(X, Y, Z, shading='auto', cmap=cm, alpha=1)
            
            # Plot individual CNR curves
            label_added = False
            for i, param_set in enumerate(params):
                # Plot individual curves
                if i >= 0:
                    if not label_added:
                        line, = ax.plot(uniform_time_points / 60, sim_CNR[dose][i,:], 
                                        color='slateblue', alpha=0.15, linewidth=2)
                        if idx == 0:  # Add to legend only for first subplot
                            legend_handles.append(line)
                            legend_labels.append('Individual CNR curves')
                        label_added = True
                    else:
                        ax.plot(uniform_time_points / 60, sim_CNR[dose][i,:], 
                                color='slateblue', alpha=0.15, linewidth=2)
            
            # Plot mean CNR curve for this dose
            line, = ax.plot(uniform_time_points / 60, cnr_mean[dose], 
                           color='slateblue', linewidth=2)
            if idx == 0:
                legend_handles.append(line)
                legend_labels.append('Mean CNR curve')
            
            # Add horizontal and vertical reference lines
            ax.hlines([cnr_at_60[dose], peak_value[dose]], 0, [1, peak_time[dose] / 60], 
                     colors=['darkorange', 'mediumseagreen'], linestyles='--', linewidth=2)
            ax.vlines(peak_time[dose] / 60, 0, peak_value[dose],
                     colors='mediumseagreen', linestyles='--', linewidth=2)
            ax.vlines(1, 0, cnr_at_60[dose], colors='darkorange', linestyles='--', linewidth=2)
            
            # Add markers for standard protocol and peak CNR
            marker1, = ax.plot(1, cnr_at_60[dose], 'o', color='darkorange', markersize=10)
            marker2, = ax.plot(peak_time[dose] / 60, peak_value[dose], 'D', color='mediumseagreen', markersize=8)
            
            if idx == 0:
                legend_handles.extend([marker1, marker2])
                legend_labels.extend(['Standard Protocol', 'Peak CNR'])

            # Set subplot title and labels
            ax.set_title(f'Dose: {dose} MBq', fontsize=16)
            ax.set_xlabel('Uptake Time (hours)', fontsize=14)
            ax.set_ylabel('CNR', fontsize=14)
            ax.tick_params(labelsize=12)
            
            # Use consistent x and y limits for all subplots
            ax.set_xlim(left=0, right=(np.max(uniform_time_points)/60))
            ax.set_ylim(bottom=0, top=global_max)

        # Hide empty subplots if we have fewer than 4 doses
        for idx in range(len(sim_doses), len(axs)):
            axs[idx].set_visible(False)
        
        # Add a common legend at the top instead of bottom
        fig.legend(handles=legend_handles, labels=legend_labels, 
                loc='upper center', bbox_to_anchor=(0.5, 0.98), 
                ncol=4, fontsize=14)
        
        # Adjust layout to make room for the legend at the top
        plt.tight_layout(rect=[0, 0, 1, 0.92])  # Leave space at the top for legend
        plt.subplots_adjust(hspace=0.40)  

        
        
        if save_plot:
            cnr_dir = os.path.join(patient.output_dir, "cnr")
            os.makedirs(cnr_dir, exist_ok=True)
            file_name = f'pat{patient_id}_CNR_dif_doses_subplot.svg'
            output_path = os.path.join(cnr_dir, file_name)
            plt.savefig(output_path, format='svg')    
            
        plt.show()
        return