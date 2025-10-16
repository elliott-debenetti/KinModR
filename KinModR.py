import os
import numpy as np
from datetime import datetime
import pandas as pd
from patient_data import Patient, get_patient_log_from_dir
from patient_registry import set_patient, clear_patient, has_patient  # Import registry functions
from patient_debug import verify_patient_access  # Import debug utility

"""
PET Modelling Script

This script performs PET modelling for a given patient ID. It reads in a CSV file,
extracts relevant data, It then generates an AIF, estimates compartmental model parameters, and models the CNR.

Parameters:
    patient_log (list): A list of patient IDs and corresponding information.
    input_path (str): The path to the CSV file for the patient.
    output_path (str): The path to the folder where output files will be saved.

Returns:
    None
"""

def get_yes_no_input(prompt):
    """
    Asks the user for a yes or no input.

    Parameters:
        prompt (str): The prompt to display to the user.

    Returns:
        bool: True if the user inputs 'yes', False otherwise.
    """    
    while True:
        user_input = input(prompt).strip().lower()
        if user_input in ['yes', 'y']:
            return True
        elif user_input in ['no', 'n']:
            return False
        else:
            print("Invalid input. Please enter 'y' or 'n'.")

def main(patient_dir=None):
    now = datetime.now()
    sim_doses = None
    date_time_string = now.strftime("%Y-%m-%d_%H-%M-%S")
    
    print("Please select an option:")
    print("1. Run new simulation")
    print("2. Generate curves from pre-existing paramater set ")
    selection = input("Enter the number of your selection: ")

    
    if selection == '1':
        if patient_dir is None:
            patient_dir = input("Enter the patient directory path: ")

        patient_log = get_patient_log_from_dir(patient_dir)
        
        if len(patient_log) <= 1:
            print(f"No patient folders found in {patient_dir}")
            return
            
        print(f"\n{len(patient_log)-1} patient directories found:")
        print(", ".join([patient[0] for patient in patient_log]))

        while True:
            patient_id = input("\nEnter patient ID: ")
            if any(patient_id == patient[0] for patient in patient_log):
                break
            else:
                print("Patient ID not found in the log. Please try again.")

        # Patient data folder location
        csv_path = os.path.join(patient_dir, f"pat{patient_id}/pat{patient_id}.csv")
        output_dir = os.path.join(patient_dir, f"pat{patient_id}/output/{date_time_string}/")
        
        # Create output directory for sim results
        os.makedirs(output_dir, exist_ok=True)
        
        # Initialize patient object
        print("\nInitializing Patient object...")
        patient = Patient(patient_id=patient_id, output_dir=output_dir)
        
        # Set the patient in the global registry
        set_patient(patient)
        print("Patient set in global registry")
        
        # Verify registry access
        if not has_patient():
            print("ERROR: Patient not properly set in registry!")
            return False
        
        # Load data from CSV
        print(f"Loading data from {csv_path}...")
        success = patient.load_from_csv(csv_path)
        if not success:
            print("Failed to load patient data")
            clear_patient()  # Clean up if we fail
            return False
        
        # Verify patient data after loading (only check data load stage)
        print("\nVerifying patient data after loading...")
        if not verify_patient_access(stage="data_load"):
            print("Patient data verification failed!")
            clear_patient()
            return False
        
        # Generate AIFs
        print("\nGenerating AIFs...")
        success = patient.generate_aif()
        if not success:
            print("Failed to generate AIFs")
            clear_patient()  # Clean up if we fail
            return False
        
        # Verify patient data after AIF generation (check AIF stage)
        print("\nVerifying patient data after AIF generation...")
        if not verify_patient_access(stage="aif_gen"):
            print("AIF verification failed!")
            clear_patient()
            return False
        
        # Now verify everything together before optimization
        print("\nFinal verification before optimization...")
        if not verify_patient_access(stage="all"):
            print("Final verification failed!")
            clear_patient()
            return False
        
        # Initial TAC optimization
        print("\nPerforming initial parameter optimization...")
        success = patient.optimize_initial_params()
        if not success:
            print("Failed to optimize initial TAC")
            clear_patient()  # Clean up if we fail
            return False
        
        
        patient.plot_tac(mode=1, save_plot=False)
        patient.plot_cnr(mode=1, save_plot=False)

        if get_yes_no_input("\nExplore min/max high-fit parameters? (y/n): "):
            patient.find_min_max_params()
            patient.plot_tac(mode=2, save_plot=True)
            patient.plot_cnr(mode=2, save_plot=True)

        if get_yes_no_input("\nSave parameters to CSV file? (y/n): "):
            patient.save_params()
            
            
        # print("\nPatient instance is now globally available to all modules.")
        
    elif selection == '2':
        patient_id = input("\nEnter patient ID: ")

        # Patient data folder location
        csv_path = os.path.join(patient_dir, f"pat{patient_id}/pat{patient_id}.csv")
        output_dir = os.path.join(patient_dir, f"pat{patient_id}/output/{date_time_string}/")
        
        # Create output directory for sim results
        os.makedirs(output_dir, exist_ok=True)
        
        # Initialize patient object
        print("\nInitializing Patient object...")
        patient = Patient(patient_id=patient_id, output_dir=output_dir)

        # Set the patient in the global registry
        set_patient(patient)
        print("Patient set in global registry")
        
        # Verify registry access
        if not has_patient():
            print("ERROR: Patient not properly set in registry!")
            return False
        
        # Load data from CSV
        print(f"Loading data from {csv_path}...")
        success = patient.load_from_csv(csv_path)
        if not success:
            print("Failed to load patient data")
            clear_patient()  # Clean up if we fail
            return False
        
        # Verify patient data after loading (only check data load stage)
        print("\nVerifying patient data after loading...")
        if not verify_patient_access(stage="data_load"):
            print("Patient data verification failed!")
            clear_patient()
            return False
        
        # Generate AIFs
        print("\nGenerating AIFs...")
        success = patient.generate_aif()
        if not success:
            print("Failed to generate AIFs")
            clear_patient()  # Clean up if we fail
            return False
        
        # Verify patient data after AIF generation (check AIF stage)
        print("\nVerifying patient data after AIF generation...")
        if not verify_patient_access(stage="aif_gen"):
            print("AIF verification failed!")
            clear_patient()
            return False
        
        params_path = input("\nEnter path to optimized parameter file: ")

        # Attaching parameters to patient object
        # Load data from CSV
        print(f"Loading parameter sets from {params_path}...")
        success = patient.load_param_file(params_path)
        if not success:
            print("Failed to load parameter data")
            clear_patient()  # Clean up if we fail
            return False
        
        patient.plot_tac(mode=2, save_plot=True)
        patient.plot_cnr(mode=2, save_plot=True)
        patient.save_params()

    if get_yes_no_input("\nSimulate and visualize additional doses (y/n): "):
        print(f"\nPatient {patient_id}'s actual FDG dose was {patient.actual_dose} MBq")
        doses_input = input("\n Please enter new FDG dose(s) in MBq to simulate (w,x,y,z): ")
        sim_doses = [int(dose.strip()) for dose in doses_input.split(',')]

        patient.update_sim_doses(sim_doses)
        patient.plot_tac(mode=3, save_plot=True)
        patient.plot_cnr(mode=3, save_plot=True)
    else:
        sim_doses = None

    if get_yes_no_input("\nSave CNR results to CSV file? (y/n): "):
        patient.save_cnr_data(sim_doses=sim_doses)

if __name__ == "__main__":
    # Define the patient directory
    patient_dir = '/Users/elliott/Documents/important/school/university/lakehead/2024-2025/NOHFC/PET Modelling/New Files/'
    

    main(patient_dir)