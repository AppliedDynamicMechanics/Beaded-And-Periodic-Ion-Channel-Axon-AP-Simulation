# main.py
# Main script to run the NEURON simulation

import os
os.environ['NEURON_MODULE_OPTIONS'] = '-nogui'
import pickle
import neuron as nrn
from neuron import h
import inputs
import distributions
import outputs
import time

start_time = time.perf_counter()

print('Starting Simulation with Magnification', inputs.M)

# Initializing all used variables
sec_length = inputs.section_length
segments = inputs.segments
el = inputs.leak
ekl = inputs.K_leak
gl = inputs.gl
mem_cap = inputs.cm
resistivity = inputs.Ra
delay = inputs.delay
duration = inputs.duration
amplitude = inputs.amplitude
positions = inputs.positions
temp = inputs.temp
tstop = inputs.tstop
dt = inputs.dt
initialize = inputs.initialize

h.load_file("stdrun.hoc")
h.secondorder = 2 if inputs.use_crank_nicolson else 0

# Set up output directory
if os.path.exists(inputs.output_dir):
    for filename in os.listdir(inputs.output_dir):
        try:
            os.remove(os.path.join(inputs.output_dir, filename))
        except OSError:
            pass
else:
    os.makedirs(inputs.output_dir)

# Create axon sections
axons = {f'axon{i}': h.Section(name=f'axon{i}') for i in range(1, inputs.num_axons + 1)}

# Configure sections
for i, (name, sec) in enumerate(axons.items()):
    offset = i * sec_length
    sec.L = sec_length
    sec.nseg = segments
    sec.insert('hhmain')
    sec.insert('leak2')
    sec.el_hhmain = el
    sec.ekl_leak2 = ekl
    sec.cm = mem_cap
    sec.Ra = resistivity
    for seg in sec:
        global_x = offset + seg.x * sec.L
        seg.gnabar_hhmain = distributions.gnabar_func(global_x)
        # seg.gkbar_hhmain = distributions.gkbar_func(global_x, i=i, num_axons = inputs.num_axons)
        seg.gkbar_hhmain = distributions.gkbar_func(global_x)
        seg.gkl_leak2 = distributions.gkl_func(global_x)
        seg.gl_hhmain = gl
        seg.diam = 2 * distributions.radius_func(global_x)

# Connect sections
for i in range(1, inputs.num_axons):
    current_axon = axons[f'axon{i+1}']
    prev_axon = axons[f'axon{i}']
    current_axon.connect(prev_axon(1))

# Plot initial distributions
outputs.plot_distributions(axons, inputs.num_axons, inputs.section_length, inputs.output_dir)

# Set up stimulus
stim_axon = axons['axon1']
iclamp = h.IClamp(stim_axon(0))
iclamp.delay = delay
iclamp.dur = duration
iclamp.amp = amplitude
print(f"Stimulus placed at {stim_axon.name()}(0), amp=10 nA")

# Record time
t = h.Vector().record(h._ref_t)

# Record junction points (voltages and currents)
junction_recordings = {}
for i in range(1, inputs.num_axons):
    prev_axon = axons[f'axon{i}']
    next_axon = axons[f'axon{i+1}']
    junction_recordings[f'{prev_axon.name()}_end_v'] = h.Vector().record(prev_axon(0.99)._ref_v)
    junction_recordings[f'{next_axon.name()}_start_v'] = h.Vector().record(next_axon(0.01)._ref_v)

# Record along length (voltages and currents)
num_positions = positions
positions = [i / (num_positions - 1) for i in range(num_positions)]
v_recordings = []
i_recordings = []
for pos in positions:
    axon_idx = int(pos * inputs.num_axons) + 1
    axon_idx = min(axon_idx, inputs.num_axons)
    current_axon = axons[f'axon{axon_idx}']
    rel_pos = (pos * inputs.num_axons) - (axon_idx - 1)
    v_pos = h.Vector().record(current_axon(rel_pos)._ref_v)
    v_recordings.append((pos, v_pos))
    ina_pos = h.Vector().record(current_axon(rel_pos)._ref_ina)
    ik_pos = h.Vector().record(current_axon(rel_pos)._ref_ik)
    ikl_pos = h.Vector().record(current_axon(rel_pos)._ref_ikl_leak2)
    i_recordings.append((pos, ina_pos, ik_pos, ikl_pos))

# Before the main simulation
h.dt = dt
h.steps_per_ms = 1.0 / dt
h.tstop = 100  # Increased duration for steady state
iclamp.amp = 0
h.celsius = temp
h.stdinit()
h.finitialize(initialize)
h.run()
print("Pre-simulation completed to reach steady state")

# Reset time and recordings for the main simulation
h.t = 0
t.clear()
for _, v_vec in v_recordings:
    v_vec.clear()
for _, ina_vec, ik_vec, ikl_vec in i_recordings:
    ina_vec.clear()
    ik_vec.clear()
    ikl_vec.clear()
for key, vec in junction_recordings.items():
    vec.clear()

# Now proceed with the main simulation
h.tstop = tstop
iclamp.amp = amplitude
print("Starting main simulation with preserved steady state")
h.continuerun(tstop)
print("Main simulation completed")
# Plot results
if inputs.debug:
    outputs.plot_propagation(t, v_recordings, positions, inputs.total_length, inputs.output_dir)
    outputs.plot_junctions(t, junction_recordings, inputs.output_dir)
    outputs.plot_current_propagation(t, i_recordings, positions, inputs.total_length, inputs.output_dir)
    print(f"All debug plots saved to {inputs.output_dir} directory")

outputs.plot_voltages_at_intervals(t, v_recordings, positions, inputs.total_length, inputs.output_dir)
outputs.plot_distributions(axons, inputs.num_axons, inputs.section_length, inputs.output_dir, 
                          time=t, v_recordings=v_recordings, positions=positions, 
                          total_length=inputs.total_length)

velocities, average_velocity = outputs.calculate_velocity(t, v_recordings, positions, inputs.total_length)
if average_velocity is not None:
    print(f"Average velocity: {average_velocity:.2f} mm/s")
else:
    print("Could not calculate average velocity.")
outputs.plot_velocity(velocities, inputs.output_dir)

velocity_path = os.path.join(inputs.output_dir, 'velocity.txt')
with open(velocity_path, 'w') as f:
    if average_velocity is not None:
        f.write(f"\nAverage velocity: {average_velocity:.2f} mm/s\n")
    else:
        f.write("\nCould not calculate average velocity.\n")

outputs.plot_sum_currents_at_positions(t, i_recordings, positions, inputs.total_length, inputs.output_dir)

# ==============================================================================
# ADDED FOR EXPERIMENT ORCHESTRATOR - Save data for run_experiments.py
# ==============================================================================

# Create data_dump directory if it doesn't exist
data_dump_dir = 'data_dump'
if not os.path.exists(data_dump_dir):
    os.makedirs(data_dump_dir)

# Get case name from inputs (will be set by run_experiments.py)
case_name = getattr(inputs, 'case_name', 'default')

# Save velocity data (full array and average)
valid_velocities = [v for pos, v in velocities if v is not None]
velocity_data = {
    'velocities': valid_velocities,
    'average': average_velocity
}
velocity_data_path = os.path.join(data_dump_dir, f'velocity_data_{case_name}.pkl')
with open(velocity_data_path, 'wb') as f:
    pickle.dump(velocity_data, f)
print(f"[OK] Saved velocity data to {velocity_data_path}")  # Changed from ✓

# Save simulation data for spatial and time-series plots
simulation_data = {
    't': list(t),  # Time vector
    'v_recordings': v_recordings,  # Voltage recordings
    'i_recordings': i_recordings,  # Current recordings  
    'positions': positions,  # Position array
    'total_length': inputs.total_length
}
sim_data_path = os.path.join(data_dump_dir, f'simulation_data_{case_name}.pkl')
with open(sim_data_path, 'wb') as f:
    pickle.dump(simulation_data, f)
print(f"[OK] Saved simulation data to {sim_data_path}")  # Changed from ✓

# ==============================================================================

end_time = time.perf_counter()
elapsed_time = end_time - start_time
print(f"Simulation completed in {elapsed_time:.2f} seconds")