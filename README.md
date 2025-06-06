# KinModR Documentation

## Table of Contents

1. [Overview](#overview)
2. [System Architecture](#system-architecture)
3. [Installation](#installation)
4. [Usage](#usage)
5. [Module Descriptions](#module-descriptions)
6. [API Reference](#api-reference)
7. [Example Workflows](#example-workflows)
8. [Troubleshooting](#troubleshooting)

<a name="overview"></a>

## 1. Overview

This software implements a comprehensive framework for Positron Emission Tomography (PET) kinetic modeling with a focus on simulating and optimizing FDG (fluorodeoxyglucose) tracer kinetic parameters around patient imaging data. The system models tumour and background tissue activity using a two-tissue compartment model, allowing for simulation and optimization of contrast-to-noise ratio (CNR) at different uptake times and injected doses.

### Key Features

- Patient-specific Arterial Input Function (AIF) generation based on height, weight, and injected dose
- Two-tissue compartment modeling for tumour and background tissues
- Parameter optimization to fit measured PET time-activity data
- Parameter sensitivity analysis through min/max exploration
- CNR simulation and optimization at various time points and doses
- Visualization of time-activity curves (TACs) and CNR profiles
- Parameter storage and export functionality

<a name="system-architecture"></a>

## 2. System Architecture

The software utilizes a modular design with several key components:

1. **Patient Data Management**: Handles loading, storing, and retrieving patient information
2. **AIF Generator**: Creates physiologically-based input functions
3. **Compartment Model**: Implements differential equations for tracer kinetics
4. **Parameter Optimization**: Fits model parameters to measured data
5. **Parameter Exploration**: Finds alternative parameter sets with good data fit
6. **CNR Analysis**: Calculates contrast-to-noise ratios
7. **Visualization**: Generates plots of TACs and CNR profiles

The system uses a global patient registry to share patient information between modules, supporting a consistent workflow from data loading through analysis and visualization.

<a name="installation"></a>
## 3. Installation

### Prerequisites

- Python 3.7+
- NumPy
- SciPy
- Pandas
- Matplotlib

### Setup

1. Clone the repository:
   ```
   git clone https://github.com/eideben/KinModR.git
   cd KinModR
   ```

2. Install dependencies:
   ```
   pip install numpy scipy pandas matplotlib
   ```

3. Verify installation by running the test script:
   ```
   python KinModR.py
   ```

<a name="usage"></a>

## 4. Usage

### Required Data Formatting

#### Input Directory Format

The input patient folder architecture must be in the following format:

```
<parent folder name>/
└── pat1/
    └── pat1.csv
```

The input parent folder can have any name, but the sub folders must have the name "patX" and contain the patient csv information file with the corresponding name: "patX.csv", where X is the patient ID number

#### Patient CSV File Format

The system expects patient data in CSV format with the following columns:
- `time (minutes)`: Sampling time points
- `t activity (kBq/mL)`: Tumour activity measurements
- `r activity (kBq/mL)`: Background tissue activity measurements
- `sd (kBq/mL)`: Standard deviation of reference measurements
- `height (m)`: Patient height in meters
- `weight (kg)`: Patient weight in kilograms
- `injected dose (MBq)`: Administered FDG dose in megabecquerels

Example CSV structure:
```
| time (minutes) | t activity (kBq/mL) | b activity (kBq/mL) | sd (kBq/mL) | height (m) | weight (kg) | injected dose (MBq) |
|----------------|---------------------|---------------------|-------------|------------|-------------|---------------------|
| 91             | 14.58773            | 2.2556778           | 0.6950752   | 1.524      | 52.3        | 75                  |
| 100            | 13.397159           | 2.2009014           | 0.709561    |            |             |                     |
| 281            | 5.342666            | 0.4626036           | 0.276805    |            |             |                     |
| 290            | 4.370427            | 0.324128            | 0.1719206   |            |             |                     |
```


The software can be run in two modes:

1. **New Simulation Mode**: Performs parameter optimization and exploration based on patient data
2. **Parameter Loading Mode**: Uses pre-existing parameter sets to generate visualizations

### Running a New Simulation

1. Launch the main script:
   ```
   python KinModR.py
   ```

2. Select option 1 for "Run new simulation"

3. Enter the directory path containing patient data folders

4. Enter the patient ID when prompted

5. The system will:
   - Load patient data from CSV
   - Generate AIF functions
   - Optimize initial parameters
   - Explore parameter variants
   - Create visualizations
   - Save parameter sets and plots

### Using Pre-existing Parameters

1. Launch the main script:
   ```
   python KinModR.py
   ```

2. Select option 2 for "Generate curves from pre-existing parameter set"

3. Enter the patient ID when prompted

4. Enter the path to the optimized parameter file

5. The system will:
   - Load patient data from CSV
   - Generate AIF functions
   - Load parameter sets from the specified file
   - Create and display time-activity curves (TACs) and CNR visualizations
   - Save visualizations to the output directory

#### Parameter File Format

The parameter file should be a CSV with the following columns:
- `Sim #`: Parameter set identifier
- `K1t`, `k2t`, `k3t`, `k4t`: Tumour kinetic parameters
- `Ki`: Net influx constant for tumour
- `r2t`: R-squared value for tumour fit
- `K1r`, `k2r`, `k3r`, `k4r`: Background kinetic parameters
- `r2r`: R-squared value for background fit

Example parameter file structure:
```
| Sim # | K1t     | k2t     | k3t     | k4t     | Ki      | r2t     | K1r     | k2r     | k3r     | k4r     | r2r     |
|-------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|---------|
| 0     | 0.0723  | 0.1682  | 0.0189  | 0.0023  | 0.0081  | 0.9825  | 0.0317  | 0.1421  | 0.0091  | 0.0031  | 0.9782  |
| 1     | 0.0892  | 0.1759  | 0.0162  | 0.0017  | 0.0082  | 0.9744  | 0.0355  | 0.1582  | 0.0105  | 0.0023  | 0.9722  |
```

### Simulating Additional Doses

After running either a new simulation or loading pre-existing parameters, you can simulate and visualize additional FDG doses:

1. When prompted "Simulate and visualize additional doses (y/n):", enter "y"

2. Enter the doses you wish to simulate in MBq, separated by commas (e.g., "37,74,185,370")

3. The system will:
   - Generate AIFs for each simulated dose
   - Create TAC and CNR visualizations for each dose
   - Display the visualizations
   - Save them to the output directory if requested

4. You can then save the CNR results to a CSV file when prompted

#### CNR Result Files

For each simulated dose, the system generates a CSV file containing CNR values at standard time points (60, 90, 120, and 180 minutes), as well as the peak CNR value and its corresponding time for each parameter set. These files are saved in the 'cnr' subdirectory of the output directory with filenames following the pattern 'patX_YYY_MBq_CNR.csv', where X is the patient ID and YYY is the dose in MBq.

<a name="module-descriptions"></a>
## 5. Module Descriptions

### AIF.py
Generates Arterial Input Function (AIF) based on patient characteristics such as weight, height, and injected dose. The module implements a population-based input function model with convolution to account for injection duration.

Key functions:
- `gen_aif(weight, height, dose, end_time, preview=False)`: Generates an AIF function that takes end time/duration (in minutes) as input and returns activity concentration

### calculate_cnr.py
Calculates Contrast-to-Noise Ratio (CNR) between tumour and background tissue activities, applying Gaussian smoothing to the resulting CNR profile to account for temporal resolution of a 7-minute PET aquisition.

Key functions:
- `gaussian(cnr_values, model_time_points, uniform_time_points)`: Applies Gaussian smoothing
- `calc_cnr(Cpet_t, Cpet_b, model_time_points, uniform_time_points, noise_fun)`: Calculates CNR values

### compartment_model.py
Implements a 2-tissue compartment model for PET tracer kinetics, solving the system of differential equations:

```
dC₁/dt = K₁C₀(t) - (k₂ + k₃)C₁(t) + k₄C₂(t)
dC₂/dt = k₃C₁(t) - k₄C₂(t)

Where:
- K₁ (mL/g/min) is the FDG tissue influx rate constant
- k₂ (/min) is the FDG tissue efflux rate constant
- k₃ (/min) is the FDG phosphorylation (trapping) rate constant
- k₄ (/min) is the FDG dephosphorylation (freeing) rate constant
- C₁ (kBq/mL) is the conentration of free FDG in the tissue
- C₂ (kBq/mL) is the conentration of trapped FDG in the tissue
- t (min) is time
```

Key functions:
- `system_of_odes(t, y, K1, k2, k3, k4, C0_func)`: Defines the system of ODEs
- `solve_conc_odes(model_t_points, K1, k2, k3, k4, C0_func, C1_0=0, C2_0=0)`: Solves the ODE system
- `get_t_b_conc(params, AIF, model_t_points, sim_doses=None)`: Calculates tumour and background concentrations
- `get_t_b_interps(Cpet_t, Cpet_b, model_t_points, sample_t_points)`: Interpolates model outputs to sample time points

### constraints.py
Defines physiological and mathematical constraints for parameter optimization, ensuring realistic parameter values and CNR profiles.

Key constraints:
- `constraint_k1`: Ensures K1_tumor ≥ K1_background
- `constraint_k4_min`: Ensures k4 ≥ 0.0001
- `constraint_ki_ratio_max/min`: Constrains the ratio of metabolic rates
- `constraint_k23_ratio_max/min`: Constrains the ratio of k2 to k3
- `constraint_CNR`: Ensures realistic CNR profile

### curve_checker.py
Contains functions to verify curve properties, calculate goodness-of-fit metrics (R-squared), and detect features like plateaus in CNR curves.

Key functions:
- `calculate_r_squared(y_true, y_pred)`: Calculates R² for model fit
- `calculate_back_r_squared(y_true, y_pred)`: Calculates R² for late time points
- `calculate_front_r_squared(y_true, y_pred)`: Calculates R² for early time points
- `detect_plateau(cnr_array, time_array, ...)`: Detects plateaus in CNR curves
- `cnr_check(C_pet_t, C_pet_b, ...)`: Checks CNR curve for undesirable features

### find_min_max.py
Implements parameter exploration algorithms to find alternative parameter sets that maintain good fits to the measured data while exploring parameter space.

Key functions:
- `min_max_params(patient)`: Main function to find parameter variations
- `objective_function(params)`: Defines the objective for fitting
- `simulation_step(param_index, sim_count, ...)`: Explores parameter variations

### inital_optimize.py
Performs initial parameter optimization to fit the compartment model to measured tumour and background time-activity data.

Key functions:
- `optimize(patient=None)`: Main optimization function
- `objective_function(params)`: Defines the objective for fitting

### KinModR.py
Main script that orchestrates the entire workflow, providing a command-line interface for running simulations or using pre-existing parameter sets.

Key functions:
- `main(patient_dir=None)`: Entry point for the application

### patient_data.py
Defines the Patient class for storing, managing, and manipulating patient data, including methods for loading from CSV, generating AIF, and creating visualizations.

Key methods and functions:
- `Patient.__init__(patient_id, output_dir)`: Constructor
- `Patient.load_from_csv(csv_path)`: Loads patient data
- `Patient.load_param_file(param_path)`: Loads pre-existing parameter sets
- `Patient.calculate_noise_function()`: Creates a noise model
- `Patient.generate_aif(preview=False)`: Generates AIFs
- `Patient.optimize_initial_params()`: Performs optimization
- `Patient.find_min_max_params()`: Explores parameter space
- `Patient.plot_tac(mode, save_plot)`: Plots time-activity curves
- `Patient.plot_cnr(mode, save_plot)`: Plots CNR profiles
- `Patient.update_sim_doses(sim_doses)`: Updates simulated doses
- `Patient.save_params()`: Saves parameter sets
- `Patient.save_cnr_data(sim_doses)`: Saves CNR data
- `get_patient_log_from_dir(directory)`: Utility to find patient directories

### patient_debug.py
Provides debugging utilities for verifying patient instance access and data integrity throughout the modeling process.

Key functions:
- `verify_patient_access(stage="all")`: Verifies patient data integrity
- `check_patient_in_constraint(params)`: Tests registry access in constraints

### patient_registry.py
Implements a global patient registry using the Singleton pattern to ensure consistent patient instance access across all modules.

Key classes and functions:
- `PatientRegistry`: Singleton registry class
- `set_patient(patient)`: Sets the current patient
- `get_patient()`: Retrieves the current patient
- `has_patient()`: Checks if a patient is set
- `clear_patient()`: Clears the current patient

### plotter.py
Contains visualization functions for creating time-activity curves (TACs) and CNR profiles, supporting both single parameter sets and parameter variations.

Key functions:
- `tac(patient, mode, save_plot)`: Plots time-activity curves
  - `mode=1`: Plot initial parameter set only
  - `mode=2`: Plot all parameter sets
  - `mode=3`: Plot simulated doses
- `cnr(patient, mode, save_plot)`: Plots CNR profiles
  - `mode=1`: Plot initial parameter set only
  - `mode=2`: Plot all parameter sets for the actual dose
  - `mode=3`: Plot simulated doses

<a name="api-reference"></a>
## 6. API Reference

### Patient Class
The core class for managing patient data and analysis workflows.

#### Constructor
```python
patient = Patient(patient_id, output_dir)
```
- `patient_id`: String identifier for the patient
- `output_dir`: Directory path for saving results

#### Properties
- `patient_id`: Patient identifier
- `output_dir`: Output directory path
- `weight`: Patient weight in kg
- `height`: Patient height in m
- `actual_dose`: Injected dose in MBq
- `sim_doses`: Array of simulated doses
- `sample_tumour_data`: Measured tumour activity values
- `sample_background_data`: Measured background activity values
- `sample_time_points`: Measurement time points
- `model_time_points`: Time points for model simulation
- `uniform_time_points`: Evenly spaced time points for display
- `AIF`: Arterial input function
- `sim_AIFs`: Simulated AIFs for different doses
- `params`: Optimized parameter sets
- `r_squared_t_array`: R² values for tumour fits
- `r_squared_b_array`: R² values for background fits

#### Key Methods
- `load_from_csv(csv_path)`: Load patient data from CSV file
  - Returns: Boolean success indicator
  
- `load_param_file(param_path)`: Load parameter sets from CSV file
  - Returns: Boolean success indicator
  
- `calculate_noise_function()`: Create noise model from background data
  - Returns: Noise function that takes activity as input
  
- `add_sim_doses()`: Add simulated doses that differ from actual dose
  - Returns: None
  
- `generate_aif(preview=False)`: Generate arterial input functions
  - Returns: Boolean success indicator
  
- `optimize_initial_params()`: Perform initial parameter optimization
  - Returns: Boolean success indicator
  
- `find_min_max_params()`: Explore parameter variations
  - Returns: Boolean success indicator
  
- `plot_tac(mode=1, save_plot=False)`: Plot time-activity curves
  - `mode=1`: Show only initial parameter set
  - `mode=2`: Show parameter variations
  - `mode=3`: Show simulated doses
  - Returns: None
  
- `plot_cnr(mode=1, save_plot=False)`: Plot CNR profiles
  - `mode=1`: Show only initial parameter set
  - `mode=2`: Show parameter variations
  - `mode=3`: Show simulated doses
  - Returns: None
  
- `update_sim_doses(sim_doses)`: Update simulated doses and regenerate AIFs
  - Returns: None
  
- `save_params()`: Save parameter sets to CSV
  - Returns: None
  
- `save_cnr_data(times=None, sim_doses=None)`: Save CNR data to CSV
  - Returns: None

### Patient Registry

#### Set Patient
```python
from patient_registry import set_patient
set_patient(patient_instance)
```
- `patient_instance`: Instance of the Patient class

#### Get Patient
```python
from patient_registry import get_patient
patient = get_patient()
```
- Returns: Current Patient instance
- Raises: ValueError if no patient is set

#### Check Patient Availability
```python
from patient_registry import has_patient
if has_patient():
    # Use patient instance
```
- Returns: Boolean indicating if a patient is set

#### Clear Patient
```python
from patient_registry import clear_patient
clear_patient()
```

### AIF Generation
```python
from AIF import gen_aif
aif_function = gen_aif(weight, height, dose, end_time, preview=False)
```
- `weight`: Patient weight in kg
- `height`: Patient height in m
- `dose`: Injected dose in MBq
- `end_time`: Simulation end time in minutes
- `preview`: Whether to display a preview plot
- Returns: Function that takes time (min) and returns activity (kBq/mL)

### Compartment Model
```python
from compartment_model import get_t_b_conc
Cpet_t, Cpet_b = get_t_b_conc(params, AIF, model_t_points)
```
- `params`: List of 8 parameters [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]
- `AIF`: Arterial input function
- `model_t_points`: Array of time points
- Returns: tumour and background concentration arrays

### CNR Calculation
```python
from calculate_cnr import calc_cnr
cnr = calc_cnr(Cpet_t, Cpet_b, model_time_points, uniform_time_points, noise_fun)
```
- `Cpet_t`: tumour concentration array
- `Cpet_b`: Background concentration array
- `model_time_points`: Original time points
- `uniform_time_points`: Target time points for output
- `noise_fun`: Noise function
- Returns: CNR array at uniform time points

<a name="example-workflows"></a>
## 7. Example Workflows

### Basic Workflow

```python
from patient_data import Patient
from patient_registry import set_patient

# Initialize patient object
patient = Patient(patient_id="712", output_dir="./output/")
set_patient(patient)

# Load patient data
patient.load_from_csv("./data/pat712.csv")

# Generate AIF functions
patient.generate_aif()

# Optimize parameters
patient.optimize_initial_params()

# Create visualizations
patient.plot_tac(save_plot=True)
patient.plot_cnr(mode=1, save_plot=True)

# Explore parameter variations
patient.find_min_max_params()

# Create visualizations with parameter variations
patient.plot_tac(save_plot=True)
patient.plot_cnr(mode=2, save_plot=True)

# Save parameters
patient.save_params()
```

### Working with Pre-existing Parameters

```python
from patient_data import Patient
from patient_registry import set_patient

# Initialize patient object
patient = Patient(patient_id="712", output_dir="./output/")
set_patient(patient)

# Load patient data from CSV
patient.load_from_csv("./data/pat712.csv")

# Generate AIF functions
patient.generate_aif()

# Load pre-existing parameter sets
parameter_file = "./results/pat712_params.csv"
patient.load_param_file(parameter_file)

# Create visualizations using loaded parameters
patient.plot_tac(mode=2, save_plot=True)
patient.plot_cnr(mode=2, save_plot=True)

# Simulate and visualize additional doses
sim_doses = [37, 74, 185, 370]
patient.update_sim_doses(sim_doses)
patient.plot_tac(mode=3, save_plot=True)
patient.plot_cnr(mode=3, save_plot=True)

# Save CNR data for all simulated doses
patient.save_cnr_data(sim_doses=sim_doses)
```

### Custom Parameter Analysis

```python
import numpy as np
from patient_data import Patient
from patient_registry import set_patient
from compartment_model import get_t_b_conc

# Initialize and load patient data
patient = Patient(patient_id="712", output_dir="./output/")
set_patient(patient)
patient.load_from_csv("./data/pat712.csv")
patient.generate_aif()

# Define custom parameters
# [K1t, k2t, k3t, k4t, K1b, k2b, k3b, k4b]
custom_params = [0.075, 0.15, 0.025, 0.005, 0.03, 0.20, 0.01, 0.005]

# Calculate time-activity curves
model_time_points = patient.model_time_points
Cpet_t, Cpet_b = get_t_b_conc(params=custom_params, AIF=patient.AIF, model_t_points=model_time_points)

# Set parameters and visualize
patient.params = [custom_params]
patient.plot_tac(save_plot=True)
patient.plot_cnr(mode=1, save_plot=True)
```

### Multiple Dose Simulation

```python
from patient_data import Patient
from patient_registry import set_patient
from compartment_model import get_t_b_conc
import numpy as np
import matplotlib.pyplot as plt

# Initialize and load patient data
patient = Patient(patient_id="712", output_dir="./output/")
set_patient(patient)
patient.load_from_csv("./data/pat712.csv")
patient.generate_aif()
patient.optimize_initial_params()

# Define doses to simulate
doses = [37, 74, 185, 370]  # MBq

# Create figure for comparison
plt.figure(figsize=(10, 6))

# Simulate each dose
for dose in doses:
    # Temporarily modify patient dose
    original_dose = patient.actual_dose
    patient.actual_dose = dose
    
    # Regenerate AIF for this dose
    patient.generate_aif()
    
    # Get concentrations using optimized parameters
    Cpet_t, Cpet_b = get_t_b_conc(
        params=patient.params[0], 
        AIF=patient.AIF, 
        model_t_points=patient.model_time_points
    )
    
    # Calculate CNR
    from calculate_cnr import calc_cnr
    cnr = calc_cnr(
        Cpet_t, Cpet_b, 
        patient.model_time_points, 
        patient.uniform_time_points, 
        patient.noise_function
    )
    
    # Plot CNR curve
    plt.plot(
        patient.uniform_time_points/60, 
        cnr, 
        label=f"{dose} MBq"
    )
    
    # Restore original dose
    patient.actual_dose = original_dose
    patient.generate_aif()

plt.xlabel('Uptake Time (hours)')
plt.ylabel('CNR')
plt.title('CNR vs Uptake Time for Different Doses')
plt.legend()
plt.grid(True)
plt.show()
```

<a name="troubleshooting"></a>
## 8. Troubleshooting

### CSV Loading Issues
- Ensure CSV files contain the required columns: `time (minutes)`, `t activity (kBq/mL)`, `r activity (kBq/mL)`, `sd (kBq/mL)`, `height (m)`, `weight (kg)`, and `injected dose (MBq)`
- Check for missing values or incorrect formatting
- Verify units match those expected by the system
- Common error: "KeyError: 'column_name'" indicates a missing required column

### Optimization Failures
- Check that initial parameter values are reasonable
- Ensure constraints aren't too restrictive
- Verify that sample data points are sufficient for fitting
- Common error: "OptimizeWarning: Optimization terminated successfully, but the final x is not a feasible point" indicates constraint violation

### Patient Registry Issues
- If modules can't access patient data, ensure `set_patient()` has been called
- Verify registry status with `has_patient()` before attempting to access patient data
- Use `verify_patient_access()` function from `patient_debug.py` to check data integrity
- Common error: "ValueError: No patient instance has been set" indicates registry setup issue

### Parameter Loading Issues
- Ensure parameter files have the correct column names (K1t, k2t, k3t, k4t, K1r, k2r, k3r, k4r, r2t, r2r)
- Verify that the parameter file is a valid CSV
- Check that parameter values are within physiological ranges
- Common error: "Error loading patient data: No such file or directory" indicates an incorrect file path

### Curve Fitting Problems
- Ensure time values are properly ordered
- Check for outliers in sample data that might affect fitting
- Try adjusting initial parameter values
- Common issue: Poor R² values often indicate insufficient data points or outliers

### Visualization Issues
- Ensure matplotlib is properly installed
- Check that output directory exists and is writable
- Verify that patient parameters have been successfully optimized before plotting
- Common error: "FileNotFoundError: [Errno 2] No such file or directory" indicates output path issue

### Memory Errors
- For large datasets, consider reducing the resolution of `model_time_points`
- Clear unused patient instances with `clear_patient()`
- Use parameter caching judiciously

### Runtime Warnings
- "RuntimeWarning: divide by zero encountered in double_scalars" typically occurs when calculating R², usually due to constant data
- "RuntimeWarning: invalid value encountered in double_scalars" can occur with NaN values in data

For further assistance, check the debugging output by enabling verbose mode or using the `patient_debug.py` module functions.
