import pandas as pd
import numpy as np
from scipy.optimize import curve_fit
import os
from patient_registry import get_patient, has_patient, set_patient  # Import registry functions

class Patient:
    """
    Class to represent patient data for AIF (Arterial Input Function) simulation.
    """
    
    def __init__(self, patient_id, output_dir):
        self.patient_id = patient_id # Unique patient ID
        self.output_dir = output_dir
        self.end_time = 8 * 60 # 8 hours in minutes
        self.model_time_points = np.concatenate((np.linspace(0, 60, 2048, endpoint=False),
                                                np.linspace(60, self.end_time, 1024)))  # will be in minutes
        
        self.uniform_time_points = np.linspace(0, self.model_time_points[-1], (round(len(self.model_time_points) * 0.5)))
        self.weight = None # will be in kg
        self.height = None # will be in m
        self.actual_dose = None # will be in MBq
        self.sim_doses = None
        # self.preview = None

        # Initialize data arrays
        self.sample_tumour_data = None  # Will be in kBq/mL
        self.sample_background_data = None  # Will be in kBq/mL
        self.sample_time_points = None  # Will be in minutes
        self.sample_background_sd = None  # Will be in kBq/mL

        # Initialize data arrays
        self.model_tumour_data = None  # Will be in kBq/mL
        self.model_background_data = None  # Will be in kBq/mL
        self.model_background_sd = None  # Will be in kBq/mL

        
        # Metadata
        self.csv_path = None
        self.AIF = None
        self.AIF_values = None
        self.sim_AIFs = None
        self.sim_AIF_values = None
        self.noise_function = None
        self.sample_cnr = None

        # Modelling results
        self.params = None
        self.r_squared_t_array = None
        self.r_squared_b_array = None
        self.front_r_squared_t = None
        self.back_r_squared_t = None
        self.back_r_squared_b = None

    def load_from_csv(self, csv_path):
        """Load patient data from CSV file with proper units"""
        try:
            # Store csv_path for reference
            self.csv_path = csv_path
            
            # Read CSV file into DataFrame
            df = pd.read_csv(csv_path)
            
            # Get sample image data
            self.sample_time_points = df['time (minutes)'].values
            self.sample_tumour_data = df['t activity (kBq/mL)'].values
            self.sample_background_data = df['r activity (kBq/mL)'].values
            self.sample_background_sd = df['sd (kBq/mL)'].values

            # Get patient characteristics
            if 'weight (kg)' in df.columns:
                self.weight = df.loc[0, 'weight (kg)']
            if 'height (m)' in df.columns:
                self.height = df.loc[0, 'height (m)']
            if 'injected dose (MBq)' in df.columns:
                self.actual_dose = df.loc[0, 'injected dose (MBq)']
            
            # Calculate sample CNR (dimensionless)
            # Extract magnitude for calculation, then create dimensionless quantity
            self.sample_cnr = (np.abs(self.sample_tumour_data - self.sample_background_data) / self.sample_background_sd)
            
            # Calculate noise function
            self.calculate_noise_function()

            self.add_sim_doses()
            
            print(f"Successfully loaded patient {self.patient_id} data from {csv_path}")
            print(f"Height: {self.height}, Weight: {self.weight}, Injected Dose: {self.actual_dose}")
            return True
            
        except Exception as e:
            print(f"Error loading patient data: {str(e)}")
            return False
        

    def load_param_file(self, param_path):
        """Load patient data from CSV file with proper units"""
        try:
            # Define the columns to copy
            param_columns = ["K1t", "k2t", "k3t", "k4t", "K1r", "k2r", "k3r", "k4r"]
            r_squared_columns = ["r2t", "r2r"]
            
            # Read the CSV file using pandas
            df = pd.read_csv(param_path.strip("'"))
            
            # Convert the DataFrame to a NumPy array
            params_array = df[param_columns].to_numpy()

            r_squared_columns = df[r_squared_columns].to_numpy()
            
            self.params = params_array
            self.r_squared_t_array = r_squared_columns[:, 0]
            self.r_squared_b_array = r_squared_columns[:, 1]


            print(f"Successfully loaded patient {self.patient_id} parameter sets from {param_path}")
            return True
            
        except Exception as e:
            print(f"Error loading patient data: {str(e)}")
            return False


    def calculate_noise_function(self):
        """Create noise function based on reference tissue data
        
        Returns:
        --------
        function
            Noise function that calculates standard deviation for a given activity level
        """
        if self.sample_background_data is None or self.sample_background_sd is None:
            print("Cannot calculate noise function: Missing background data")
            return None
        
        try:
            # Define noise function model using magnitude values
            def unfit_noise_fun(activity, b):
                return (0.22544879 * activity + b)
            
            # Fit the curve using scipy.optimize.curve_fit
            optimal_b, _ = curve_fit(unfit_noise_fun, self.sample_background_data, self.sample_background_sd)
            
            # Create and store the fitted noise function with unit support
            def noise_fun(activity):
                # Calculate and return with proper units
                result = (0.22544879 * activity + optimal_b[0])
                return result
            
            self.noise_function = noise_fun
            print(f"Noise function calculated with parameter b = {optimal_b[0]:.8f}")
            
            return noise_fun
            
        except Exception as e:
            print(f"Error calculating noise function: {str(e)}")
            return None
        
    def add_sim_doses(self):
        all_sim_doses = [37, 74, 185, 370]
        # Filter the doses that are not within 20% of the actual dose
        sim_doses = [dose for dose in all_sim_doses if not (dose * 0.8 <= self.actual_dose <= dose * 1.2)]

        self.sim_doses = sim_doses
        return
    
    def generate_aif(self, preview=False):
        from AIF import gen_aif

        try:
            self.AIF = gen_aif(self.weight, self.height, self.actual_dose, self.end_time, preview=preview)

            # Precompute and store values AIF values at model time points
            self.AIF_values = self.AIF(self.model_time_points)

            # Generate and precompute simulated AIFs if needed
            if self.sim_doses is not None:
                sim_AIF = {}
                sim_AIF_values = {}

                for dose in self.sim_doses:
                    # Generate the AIF function for this dose
                    sim_AIF[dose] = gen_aif(self.weight, self.height, dose, self.end_time)
                    
                    # Precompute and store values values
                    sim_AIF_values[dose] = sim_AIF[dose](self.model_time_points)

                self.sim_AIFs = sim_AIF
                self.sim_AIFs_values = sim_AIF_values

            print(f"Successfully generated and precomputed AIFs for patient {self.patient_id}")
            return True

        except Exception as e:
            print(f"Error generating AIF: {str(e)}")
            return False
        
    
    def optimize_initial_params(self):
        from inital_optimize import optimize

        try:
            # Perform initial TAC optimization
            self.params, self.r_squared_t_array, self.front_r_squared_t, self.back_r_squared_t, self.r_squared_b_array, self.back_r_squared_b = optimize(self)  # Can still be used with self reference

            return True
        
        except Exception as e:
            print(f"Error optimizing initial parameters: {str(e)}")
            return False
        
    def find_min_max_params(self):
        from find_min_max import min_max_params

        try:
            # Perform initial TAC optimization
            self.params = min_max_params(self)  # Can still be used with self reference

            return True
        
        except Exception as e:
            print(f"Error finding min max parameters: {str(e)}")
            return False
    
    def make_global(self):
        """Make this patient instance globally available"""
        set_patient(self)

    def plot_tac(self, mode=1, save_plot=False):
        from plotter import tac

        return tac(self, mode=mode, save_plot=save_plot)
    
    def plot_cnr(self, mode=1, save_plot=False):
        from plotter import cnr

        return cnr(self, mode=mode, save_plot=save_plot)
    
    def update_sim_doses(self, sim_doses=None): 
        """Update simulated doses and regenerate associated AIFs
        
        Parameters:
        -----------
        sim_doses : list
            List of doses in MBq to simulate
        """
        from AIF import gen_aif

        # Clear previous sim doses used for prospective CNR checks during parameter optimization
        self.sim_doses = None 
        self.sim_AIFs = None
        self.sim_AIFs_values = None
        
        
        # Set new sim doses
        self.sim_doses = sim_doses
        
        # Generate and precompute simulated AIFs if needed
        if self.sim_doses is not None:
            sim_AIF = {}
            sim_AIF_values = {}

            for dose in self.sim_doses:
                # Generate the AIF function for this dose
                sim_AIF[dose] = gen_aif(self.weight, self.height, dose, self.end_time)
                
                # Precompute and store values
                sim_AIF_values[dose] = sim_AIF[dose](self.model_time_points)

            self.sim_AIFs = sim_AIF
            self.sim_AIFs_values = sim_AIF_values
            
        return

    def save_params(self):
        import csv
        import numpy as np
        import os

        all_params = self.params
        output_dir = self.output_dir
        patient_id = self.patient_id
        base_name = f'pat{patient_id}'
        
        # Get R-squared arrays if they exist, otherwise create empty arrays
        if hasattr(self, 'r_squared_t_array') and self.r_squared_t_array is not None:
            r_squared_t_array = self.r_squared_t_array
            # Make sure it's the right length - only the first set has R-squared values in original optimization
            if len(r_squared_t_array) == 1 and len(all_params) > 1:
                # Extend with NaN values for the min-max params
                r_squared_t_array = np.append(r_squared_t_array, [np.nan] * (len(all_params) - 1))
        else:
            r_squared_t_array = np.array([np.nan] * len(all_params))
        
        if hasattr(self, 'r_squared_b_array') and self.r_squared_b_array is not None:
            r_squared_b_array = self.r_squared_b_array
            # Make sure it's the right length
            if len(r_squared_b_array) == 1 and len(all_params) > 1:
                # Extend with NaN values for the min-max params
                r_squared_b_array = np.append(r_squared_b_array, [np.nan] * (len(all_params) - 1))
        else:
            r_squared_b_array = np.array([np.nan] * len(all_params))

        # Calculate Ki values for each parameter set
        Ki_array = np.empty(len(all_params))
        for i, row in enumerate(all_params):
            # Ensure we have access to the correct parameter indexes
            if len(row) >= 4 and row[2] != 0 and (row[1] + row[2] + row[3]) != 0:
                Ki_array[i] = (row[0] * row[2]) / (row[1] + row[2] + row[3])
            else:
                Ki_array[i] = np.nan

        # Prepare data for CSV
        rows = []
        header_labels = ["Sim #", "K1t", "k2t", "k3t", "k4t", "Ki", "r2t", "K1b", "k2b", "k3b", "k4b", "r2b"]
        
        # Create each row of data
        for i, param_set in enumerate(all_params):
            if len(param_set) == 8:  # Ensure we have all 8 parameters
                K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b = param_set
                row = [i, K1t, k2t, k3t, k4t, Ki_array[i], r_squared_t_array[i] if i < len(r_squared_t_array) else np.nan,
                    K1b, k2b, k3b, k4b, r_squared_b_array[i] if i < len(r_squared_b_array) else np.nan]
                rows.append(row)
            else:
                print(f"Warning: Parameter set {i} has {len(param_set)} values instead of the expected 8")

        # Write to CSV
        file_name = f'{base_name}_params.csv'
        full_path = os.path.join(output_dir, file_name)
        
        with open(full_path, "w", newline='') as csvfile:
            csvwriter = csv.writer(csvfile)
            # Write the header
            csvwriter.writerow(header_labels)
            # Write the data rows
            for row in rows:
                csvwriter.writerow(row)
                
        print(f"Parameters saved to {full_path}")

    def save_cnr_data(self, times=None, sim_doses=None):
        from calculate_cnr import find_cnr_at_time, check_agreement
        from AIF import gen_aif
        import csv

        cnr_times = [60, 90, 120, 180]
        n_param_sets = len(self.params)

        cnr_dir = os.path.join(self.output_dir, "cnr")
        os.makedirs(cnr_dir, exist_ok=True)

        if sim_doses != None and len(sim_doses) > 0:
            sim_doses = [37, 74, 185, 370]
            self.update_sim_doses(sim_doses)
            for dose in sim_doses:
                cnr_data = find_cnr_at_time(patient=self, dose=dose, cnr_times=cnr_times)        
                header_labels = ["Parameter Set", "CNR at 1 h PI", "CNR at 1.5 h PI", "CNR at 2 h PI", "CNR at 3 h PI", "CNR peak", "time (mins)"]
                index_array = np.arange(n_param_sets).reshape(-1, 1)
                combined_data = np.hstack((index_array, cnr_data))

                csv_file = f'{cnr_dir}/pat{self.patient_id}_{dose}_MBq_CNR.csv'
                with open(csv_file, "w", newline='') as csvfile:
                    csvwriter = csv.writer(csvfile)
                    csvwriter.writerow(header_labels)
                    csvwriter.writerows(combined_data)
        
        else:
            cnr_data = find_cnr_at_time(patient=self, dose=None, cnr_times=cnr_times) 
            cnr_differences = check_agreement(patient=self)  

            header_labels = ["Parameter Set", "CNR at 1 h PI", "CNR at 1.5 h PI", "CNR at 2 h PI", "CNR at 3 h PI", "CNR peak", "time (mins)", "CNR Difference Image 1", "CNR Difference Image 2", "CNR Difference Image 3", "CNR Difference Image 4"]
            index_array = np.arange(n_param_sets).reshape(-1, 1)
            combined_data = np.hstack((index_array, cnr_data, cnr_differences))

            csv_file = f'{cnr_dir}/pat{self.patient_id}_{self.actual_dose}_MBq_CNR.csv'
            with open(csv_file, "w", newline='') as csvfile:
                csvwriter = csv.writer(csvfile)
                csvwriter.writerow(header_labels)
                csvwriter.writerows(combined_data)
            
        return

def get_patient_log_from_dir(directory):
    """
    Generates a list of patient IDs by scanning the first level of subfolders in the directory.
    
    Parameters:
        directory (str): Path to the directory containing patient folders.
        
    Returns:
        list: A list of patient IDs extracted from subfolder names.
    """
    patient_log = []
    
    # Check if directory exists
    if not os.path.isdir(directory):
        print(f"Error: Directory '{directory}' does not exist")
        return patient_log
        
    # Scan for patient folders (format: patXXX)
    for item in sorted(os.listdir(directory)):
        item_path = os.path.join(directory, item)
        if os.path.isdir(item_path) and item.startswith("pat"):
            patient_id = item[3:]  # Extract the ID part after "pat"
            patient_log.append([patient_id])
    
    return patient_log

# Example function to show how to use the global patient
def get_current_patient():
    """Get the current global patient instance"""
    if has_patient():
        return get_patient()
    else:
        print("No patient has been set globally")
        return None