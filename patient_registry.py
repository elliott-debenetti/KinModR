# patient_registry.py
"""
Global patient registry module to share patient instance across modules.
"""

class PatientRegistry:
    """Singleton registry for Patient instance"""
    _instance = None
    _patient = None
    
    def __new__(cls):
        if cls._instance is None:
            cls._instance = super(PatientRegistry, cls).__new__(cls)
        return cls._instance
    
    def set_patient(self, patient):
        """Set the current patient instance"""
        self._patient = patient
    
    def get_patient(self):
        """Get the current patient instance"""
        if self._patient is None:
            raise ValueError("No patient instance has been set")
        return self._patient
    
    def has_patient(self):
        """Check if a patient instance has been set"""
        return self._patient is not None
    
    def clear(self):
        """Clear the current patient instance"""
        self._patient = None

# Create global instance
registry = PatientRegistry()

# Helper functions for easy access
def set_patient(patient):
    """Set the global patient instance"""
    registry.set_patient(patient)

def get_patient():
    """Get the global patient instance"""
    return registry.get_patient()

def has_patient():
    """Check if a patient instance has been set"""
    return registry.has_patient()

def clear_patient():
    """Clear the global patient instance"""
    registry.clear()