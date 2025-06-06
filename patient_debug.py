# patient_debug.py
"""
Debug utilities for verifying patient instance access
"""

from patient_registry import get_patient, has_patient
import numpy as np

def verify_patient_access(stage="all"):
    """Verify that patient instance is accessible and has required data
    
    Parameters:
    -----------
    stage : str
        'data_load' - Check only data loaded from CSV
        'aif_gen' - Check after AIF generation
        'all' - Check everything
    """
    if not has_patient():
        print("ERROR: No patient instance in registry!")
        return False
    
    try:
        patient = get_patient()
        print(f"SUCCESS: Got patient instance (ID: {patient.patient_id})")
    except Exception as e:
        print(f"ERROR: Could not get patient from registry: {e}")
        return False
    
    # Define stage-specific required attributes
    if stage == "data_load":
        required_attrs = [
            'model_time_points', 'sample_time_points', 
            'sample_tumour_data', 'sample_background_data', 
            'noise_function', 'actual_dose', 'sim_doses'
        ]
    elif stage == "aif_gen":
        required_attrs = ['AIF', 'sim_AIFs', 'AIF_values', 'sim_AIFs_values']
    else:  # all
        required_attrs = [
            'model_time_points', 'AIF', 'sample_time_points', 
            'sample_tumour_data', 'sample_background_data', 
            'noise_function', 'actual_dose', 'sim_doses', 'sim_AIFs',
            'AIF_values', 'sim_AIFs_values'
        ]
    
    missing_attrs = []
    none_attrs = []
    
    for attr in required_attrs:
        if not hasattr(patient, attr):
            missing_attrs.append(attr)
        elif getattr(patient, attr) is None:
            none_attrs.append(attr)
    
    if missing_attrs:
        print(f"ERROR: Missing attributes: {missing_attrs}")
        return False
    
    if none_attrs and stage != "data_load":  # None attrs are expected after data load
        print(f"WARNING: Attributes set to None: {none_attrs}")
        return False  # Return False if we expected these to be set
    
    # Check data shapes for applicable stage
    if stage in ["data_load", "all"]:
        print(f"Model time points shape: {np.array(patient.model_time_points).shape}")
        print(f"Sample time points shape: {np.array(patient.sample_time_points).shape}")
        print(f"Tumor data shape: {np.array(patient.sample_tumour_data).shape}")
        print(f"Background data shape: {np.array(patient.sample_background_data).shape}")
    
    # Test AIF function if applicable
    if stage in ["aif_gen", "all"]:
        try:
            test_aif_value = patient.AIF(0)
            print(f"AIF(0) = {test_aif_value}")
            
            # Check precomputed AIFs
            if patient.AIF_values is not None:
                print(f"AIF_values shape: {patient.AIF_values.shape}")
                print(f"First few AIF_values values: {patient.AIF_values[:5]}")
                
                # Verify consistency between function and precomputed values
                test_idx = min(10, len(patient.model_time_points)-1)
                test_time = patient.model_time_points[test_idx]
                func_value = patient.AIF(test_time)
                precomp_value = patient.AIF_values[test_idx]
                
                print(f"AIF consistency check at t={test_time:.2f}:")
                print(f"  Function value: {func_value:.6f}")
                print(f"  Precomputed value: {precomp_value:.6f}")
                print(f"  Difference: {abs(func_value - precomp_value):.6e}")
                
                if abs(func_value - precomp_value) > 1e-6:
                    print("WARNING: Inconsistency between AIF function and precomputed values!")
            else:
                print("WARNING: AIF_values is None!")
        except Exception as e:
            print(f"ERROR: AIF function call failed: {e}")
            return False
        
        # Test simulated AIFs if available
        if hasattr(patient, 'sim_AIFs') and patient.sim_AIFs is not None:
            try:
                for dose in patient.sim_AIFs:
                    test_sim_aif_value = patient.sim_AIFs[dose](0)
                    print(f"sim_AIFs[{dose}](0) = {test_sim_aif_value}")
                    
                    # Check precomputed simulated AIFs
                    if (patient.sim_AIFs_values is not None and 
                        dose in patient.sim_AIFs_values):
                        print(f"sim_AIFs_values[{dose}] shape: {patient.sim_AIFs_values[dose].shape}")
                        
                        # Verify consistency
                        test_idx = min(10, len(patient.model_time_points)-1)
                        test_time = patient.model_time_points[test_idx]
                        func_value = patient.sim_AIFs[dose](test_time)
                        precomp_value = patient.sim_AIFs_values[dose][test_idx]
                        
                        print(f"sim_AIFs[{dose}] consistency check at t={test_time:.2f}:")
                        print(f"  Function value: {func_value:.6f}")
                        print(f"  Precomputed value: {precomp_value:.6f}")
                        print(f"  Difference: {abs(func_value - precomp_value):.6e}")
                        
                        if abs(func_value - precomp_value) > 1e-6:
                            print(f"WARNING: Inconsistency in sim_AIFs[{dose}]!")
                    else:
                        print(f"WARNING: sim_AIFs_values[{dose}] is missing!")
            except Exception as e:
                print(f"ERROR: Simulated AIF function call failed: {e}")
                return False
    
    # Test noise function if applicable
    if stage in ["data_load", "all"]:
        try:
            test_noise_value = patient.noise_function(1.0)
            print(f"noise_function(1.0) = {test_noise_value}")
        except Exception as e:
            print(f"ERROR: noise_function call failed: {e}")
            return False
    
    print(f"All {stage} checks passed!")
    return True

def check_patient_in_constraint(params):
    """Check if patient is accessible from within constraint function"""
    try:
        patient = get_patient()
        print(f"Patient {patient.patient_id} accessible in constraint")
        return True
    except Exception as e:
        print(f"Cannot access patient in constraint: {e}")
        return False