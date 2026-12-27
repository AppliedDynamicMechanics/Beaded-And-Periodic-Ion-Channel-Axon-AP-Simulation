from neuron.units import mV, ms, μm
# inputs.py
# Configuration parameters for the NEURON simulation


# Basic configuration
num_axons = 20           # Number of axon sections
total_length = 5000      # Total length in μm
segments = 25001         # Number of segments per section
output_dir = 'outputs'  # Directory for output files
vel_positions = 10000  # Velocity calculation positions


"""
Calculations

"""

section_length = total_length / num_axons  # Length per section


Initial_P = 0.020 * μm   # 20 nm
Integ_P = 20

# Magnification calculation
Total_Integ = (total_length * Integ_P) / Initial_P
M = Total_Integ / (segments * num_axons)

""""""


# Periodic distribution parameters
P = 0.2 * M             # Period of 200 nm
sigma = 0.005 * M       # Standard deviation of 5 nm

# Conductance parameters
g_max = 0.3           # Sodium max conductance (S/cm²)
gkbar_max = 0.03       # Potassium max conductance (S/cm²)
gkl_max = 0.0005       # Potassium leak max conductance (S/cm²)
gl = 0.0003             # Leak conductance (S/cm²)
factor = 16.3

# Radius parameters
base_radius = 1.00000  # um
radius_period = 2.000000  # um
bead_gap = 2.000000  # um
radius_amp = 0.250000  # um
area_increase_percent = 10.1  # %
area_decrease_percent = 14.0  # %
damage_percent = 0     # Maximum channel damage in bead regions

pearl_gaps = [10, 10, 30, 30, 30, 30, 50, 50, 70]

# Toggles for periodic distributions
use_periodic_Na = False      # Toggle periodic sodium conductance
use_periodic_K_OOP = False      # Toggle periodic potassium conductance
use_periodic_K_IP = False
use_periodic_gKl = False     # Toggle periodic potassium leak conductance
use_periodic_radius = False
use_periodic_radius_bump = False
use_radius_pearls = False
use_single_damage_region = False  # Single central conductance reduction zone
use_single_bead_region = False  # Single central geometric bead (half-sinusoidal)
damage_region_width = 100  # Width of the central damage zone in µm

debug = False

# Constant values when periodic distributions are off
constant_gnabar = 0.3     # Constant sodium conductance (S/cm²)
constant_gkbar = 0.03      # Constant potassium conductance (S/cm²)
constant_gkl = 0.0005      # Constant potassium leak conductance (S/cm²)
constant_radius = 1.25  # um

# Voltage parameters
leak = -65  # Leak reversal potential in mV
K_leak = -85  # Potassium leak reversal potential in mV
cm = 0.9  # Membrane capacitance in μF/cm²
Ra = 100  # Axial resistance in Ω

# Stimulation parameters
delay = 5 * ms
duration = 0.1 * ms
amplitude = 10

# Simulation parameters
points = 400000   # Number of positions to record
positions = 400000
temp = 18.5  # Temperature in °C (18.5 is main one)
tstop = 40 * ms  # Simulation time in ms
initialize = -65  # Initial voltage in mV
dt = 0.05  # Time step in ms
use_crank_nicolson = False  # True = Crank-Nicolson, False = Backward Euler


plot_times = [delay + dt for dt in [-0.5, 1, 2, 3, 4]]  # ms

distribution_range = [2480, 2520]  # Range for periodic distributions (left, right for set_xlim)
vel_range = [2480, 2520]

target_positions = [1104.9535, 1105.9535] # Current-time plot

