# outputs.py
# Functions for plotting and visualizing simulation results

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import os
import inputs
from scipy.signal import savgol_filter
from collections import Counter

plot_times = inputs.plot_times

def plot_distributions(axons, num_axons, section_length, output_dir, time=None, v_recordings=None, positions=None, total_length=None):
    """Plot periodic distributions along the axon with optional velocity subplot"""
    # Determine if we should include velocity subplot
    include_velocity = (time is not None and v_recordings is not None and 
                       positions is not None and total_length is not None)
    
    # Create figure with 3 subplots (removed ax4 from main figure)
    fig = plt.figure(figsize=(12, 8))
    ax1 = plt.subplot(311)
    ax2 = plt.subplot(312)
    ax3 = plt.subplot(313)
    
    x_vals, gnabar_vals, gkbar_vals, gkl_vals, rad_vals = [], [], [], [], []
    for i in range(num_axons):
        sec = axons[f'axon{i+1}']
        offset = i * section_length
        for seg in sec:
            global_x = offset + seg.x * sec.L
            x_vals.append(global_x)
            gnabar_vals.append(seg.gnabar_hhmain)
            gkbar_vals.append(seg.gkbar_hhmain)
            gkl_vals.append(seg.gkl_leak2)
            rad_vals.append(seg.diam / 2)
    
    # Conductances
    ax1.plot(x_vals, gnabar_vals, label='gnabar')
    ax1.plot(x_vals, gkbar_vals, label='gkbar')
    ax1.plot(x_vals, gkl_vals, label='gkl')
    ax1.set_ylabel('Conductance (S/cm²)')
    ax1.legend()
    ax1.grid(True)
    ax1.set_xlim(inputs.distribution_range)
    
    # Radius
    ax2.plot(x_vals, rad_vals)
    ax2.set_ylabel('Radius (μm)')
    ax2.grid(True)
    ax2.set_xlim(inputs.distribution_range)
    
    # Normalized
    ax3.plot(x_vals, np.array(gnabar_vals)/np.max(gnabar_vals), label='gnabar (norm)')
    ax3.plot(x_vals, np.array(gkbar_vals)/np.max(gkbar_vals), label='gkbar (norm)')
    ax3.plot(x_vals, np.array(rad_vals)/np.max(rad_vals), label='radius (norm)')
    ax3.set_xlabel('Position (μm)')
    ax3.set_ylabel('Normalized Values')
    ax3.legend()
    ax3.grid(True)
    ax3.set_xlim(inputs.distribution_range)
    
    if inputs.use_periodic_Na and (inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP):
        for pos in inputs.target_positions:
            ax1.axvline(pos, color='red', linestyle='--', linewidth=1)
    else:
        if inputs.target_positions:
            average_pos = sum(inputs.target_positions) / len(inputs.target_positions)
            ax1.axvline(average_pos, color='red', linestyle='--', linewidth=1)

    plt.suptitle('Periodic Distributions Along Axon')
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'all_distributions.svg'))
    plt.savefig(os.path.join(output_dir, 'all_distributions.jpg'))
    plt.close()
    
    # Create separate radius-velocity relationship plot
    # Create separate radius-velocity relationship plot
    if include_velocity:
        velocities, _ = calculate_velocity(time, v_recordings, positions, total_length)
        vel_positions = [pos for pos, vel in velocities if vel is not None]
        vel_values = [vel for pos, vel in velocities if vel is not None]
        
        # Create new figure for radius-velocity relationship
        fig_vel = plt.figure(figsize=(12, 6))
        ax_vel = fig_vel.add_subplot(111)
        
        # Create twin axis for radius
        ax_vel_radius = ax_vel.twinx()
        
        # Downsample radius data to reduce SVG file size
        # Keep only every Nth point (e.g., every 10th point)
        downsample_factor = 10
        x_vals_downsampled = x_vals[::downsample_factor]
        rad_vals_downsampled = rad_vals[::downsample_factor]
        
        # Fill the entire axon radius profile (shows both base and beads)
        ax_vel_radius.fill_between(x_vals_downsampled, 0, rad_vals_downsampled, 
                                    alpha=0.3, color='#E74C3C', 
                                    label='Axon radius')
        ax_vel_radius.set_ylabel('Radius (μm)', color='gray')
        ax_vel_radius.tick_params(axis='y', labelcolor='gray')
        ax_vel_radius.set_ylim([0, np.max(rad_vals) * 1.1])
        
        # Plot velocity on primary axis
        if vel_positions:
            ax_vel.plot(vel_positions, vel_values, '-o', color='blue', 
                    markersize=4, linewidth=2, label='Velocity')
            ax_vel.set_ylabel('Velocity (mm/s)', color='blue')
            ax_vel.tick_params(axis='y', labelcolor='blue')
            ax_vel.set_xlabel('Position (μm)')
            ax_vel.set_xlim(inputs.distribution_range)
            ax_vel.legend(loc='upper left')
            ax_vel_radius.legend(loc='upper right')
        
        plt.title('Radius-Velocity Relationship')
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'radius_velocity_relationship.jpg'), dpi = 1200)
        plt.savefig(os.path.join(output_dir, 'radius_velocity_relationship.svg'))
        plt.close()

# def plot_propagation(time, v_recordings, positions, total_length, output_dir):
#     """Plot action potential propagation with stimulus-aligned timing"""
#     time_np = time.as_numpy()
    
#     # Find stimulus onset time programmatically
#     stimulus_time = None
#     for pos, v_rec in v_recordings:
#         v = v_rec.as_numpy()
#         # Find first significant depolarization
#         depol_idx = np.where(v > -50)[0]  # Threshold above rest
#         if len(depol_idx) > 0:
#             candidate = time_np[depol_idx[0]]
#             if stimulus_time is None or candidate < stimulus_time:
#                 stimulus_time = candidate
    
#     # Default to absolute times if stimulus not found
#     if stimulus_time is None:
#         stimulus_time = 5  # ms, fallback to default
#         plot_times = [5, 6, 7, 8, 9]
#     else:
#         plot_times = [stimulus_time + dt for dt in [0.5, 1, 1.5, 2, 2,5, 3, 3.5, 4]]  # ms after stimulus
    
#     # Create plot
#     plt.figure(figsize=(12, 6))
#     for time_ms in plot_times: 
#         closest_t_idx = np.argmin(np.abs(time_np - time_ms))
#         voltages_at_time = []
#         actual_positions = []
#         for pos, v_rec in v_recordings:
#             v_np = v_rec.as_numpy()
#             voltages_at_time.append(v_np[closest_t_idx])
#             actual_positions.append(pos * total_length)
#         plt.plot(actual_positions, voltages_at_time, '-', label=f't = {time_np[closest_t_idx]:.1f} ms')
#     plt.title(f'Action Potential Propagation Along {len(positions)} Positions')
#     plt.xlabel('Position (μm)')
#     plt.ylabel('Membrane Potential (mV)')
#     plt.grid(True)
#     plt.tight_layout()
#     plt.legend()
#     plt.savefig(os.path.join(output_dir, 'axon_propagation.png'))
#     plt.close()

def plot_propagation(time, v_recordings, positions, total_length, output_dir):
    """Plot action potential propagation"""
    time_np = time.as_numpy()
    plt.figure(figsize=(12, 6))
    for time_ms in plot_times: 
        closest_t_idx = np.argmin(np.abs(time_np - time_ms))
        voltages_at_time = []
        actual_positions = []
        for pos, v_rec in v_recordings:
            v_np = v_rec.as_numpy()
            voltages_at_time.append(v_np[closest_t_idx])
            actual_positions.append(pos * total_length)
        plt.plot(actual_positions, voltages_at_time, '-', label=f't = {time_np[closest_t_idx]:.1f} ms')
    
    plt.title(f'Action Potential Propagation Along {len(positions)} Positions')
    plt.xlabel('Position (μm)')
    plt.ylabel('Membrane Potential (mV)')
    plt.xlim([2000, 3000])
    plt.grid(False)
    plt.tight_layout()
    plt.legend()
    plt.savefig(os.path.join(output_dir, 'axon_propagation.svg'), dpi=300)
    plt.savefig(os.path.join(output_dir, 'axon_propagation.png'))
    plt.close()

# def plot_propagation(time, v_recordings, positions, total_length, output_dir):
#     """Plot action potential propagation"""
#     time_np = time.as_numpy()
#     print(f"Available time points: {time_np[:10]} ms...")  # Debug first 10 points
#     plt.figure(figsize=(12, 6))
#     for time_ms in [0, 4.9, 5, 6, 7, 8, 9]:  # Added t = 4.9 ms
#         closest_t_idx = np.argmin(np.abs(time_np - time_ms))
#         print(f"Time {time_ms} ms, closest index: {closest_t_idx}, value: {time_np[closest_t_idx]:.2f} ms")
#         voltages_at_time = []
#         actual_positions = []
#         for pos, v_rec in v_recordings:
#             v_np = v_rec.as_numpy()
#             voltage = v_np[closest_t_idx]
#             voltages_at_time.append(voltage)
#             actual_positions.append(pos * total_length)
#             if time_ms == 4.9 and pos == 0:  # Log voltage at first position just before stimulus
#                 print(f"Voltage at pos 0 μm, t = 4.9 ms: {voltage:.2f} mV")
#         plt.plot(actual_positions, voltages_at_time, '-', label=f't = {time_np[closest_t_idx]:.1f} ms')
    
#     plt.title(f'Action Potential Propagation Along {len(positions)} Positions')
#     plt.xlabel('Position (μm)')
#     plt.ylabel('Membrane Potential (mV)')
#     plt.grid(True)
#     plt.tight_layout()
#     plt.legend()
#     plt.savefig(os.path.join(output_dir, 'axon_propagation.png'))
#     plt.close()

def plot_junctions(time, junction_recordings, output_dir):
    """Plot voltages at junction points"""
    time_np = time.as_numpy()
    plt.figure(figsize=(12, 6))
    for name, recording in junction_recordings.items():
        if name.endswith('_v'):  # Only plot voltage recordings
            rec_np = recording.as_numpy()
            plt.plot(time_np, rec_np, label=name)
    
    plt.title('Voltage at Junction Points')
    plt.xlabel('Time (ms)')
    plt.ylabel('Membrane Potential (mV)')
    plt.legend(loc='upper right')
    plt.grid(True)
    plt.xlim([0, 25])
    plt.savefig(os.path.join(output_dir, 'junction_voltages.svg'))
    plt.close()

def plot_current_propagation(time, i_recordings, positions, total_length, output_dir):
    """Plot current propagation along the axon for sodium, potassium, and leak currents"""
    time_np = time.as_numpy()
    
    # Plot for each current type
    for current_type, ylabel, filename in [
        ('ina', 'Sodium Current (mA/cm²)', 'current_propagation_ina.svg'),
        ('ik', 'Potassium Current (mA/cm²)', 'current_propagation_ik.svg'),
        ('ikl', 'Leak Current (mA/cm²)', 'current_propagation_ikl.png'),
        ('ina + ik', 'Sodium + Potassium Current (mA/cm^2)', 'current_propagation_ina+ik.svg')
    ]:
        plt.figure(figsize=(12, 6))
        for time_ms in plot_times:
            closest_t_idx = np.argmin(np.abs(time_np - time_ms))
            currents_at_time = []
            actual_positions = []
            for pos, ina_rec, ik_rec, ikl_rec in i_recordings:
                if current_type == 'ina':
                    i_np = ina_rec.as_numpy()
                    if inputs.use_periodic_Na:
                        i_np = i_np / 9
                elif current_type == 'ik':
                    i_np = ik_rec.as_numpy()
                    if inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP:
                        i_np = i_np / 9
                elif current_type == 'ina + ik':
                    i_na = ina_rec.as_numpy()
                    i_k = ik_rec.as_numpy()
                    if inputs.use_periodic_Na:
                        i_na = i_na / 9
                    if inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP:
                        i_k = i_k / 9
                    i_np = i_na + i_k
                else:  # ikl
                    i_np = ikl_rec.as_numpy()
                    if inputs.use_periodic_gKl:
                        i_np = i_np / 9
                currents_at_time.append(i_np[closest_t_idx])
                actual_positions.append(pos * total_length)
            plt.plot(actual_positions, currents_at_time, '-', label=f't = {time_np[closest_t_idx]:.1f} ms')
        
        plt.title(f'{current_type.upper()} Current Propagation Along {len(positions)} Positions')
        plt.xlabel('Position (μm)')
        plt.ylabel(ylabel)
        plt.grid(True)
        plt.tight_layout()
        plt.legend()
        plt.savefig(os.path.join(output_dir, filename))
        plt.close()

def plot_voltages_at_intervals(time, v_recordings, positions, total_length, output_dir, interval=500):
    """Plot voltage-time graphs at 500 μm intervals along the axon"""
    time_np = time.as_numpy()
    plt.figure(figsize=(12, 6))
    
    # Convert normalized positions to micrometers
    actual_positions = [pos * total_length for pos, _ in v_recordings]
    
    # Find positions closest to multiples of interval (500 μm)
    target_positions = np.arange(500, total_length + interval, interval)
    selected_indices = []
    for target in target_positions:
        if target > total_length:
            break
        # Find index of closest position
        idx = np.argmin(np.abs(np.array(actual_positions) - target))
        if idx not in selected_indices:  # Avoid duplicates
            selected_indices.append(idx)
    
    # Plot voltage traces for selected positions
    for idx in selected_indices:
        pos, v_rec = v_recordings[idx]
        v_np = v_rec.as_numpy()
        actual_pos = actual_positions[idx]
        plt.plot(time_np, v_np, label=f'Pos {actual_pos:.0f} μm')
    
    plt.title(f'Voltage Traces at {interval} μm Intervals')
    plt.xlabel('Time (ms)')
    plt.ylabel('Membrane Potential (mV)')
    plt.legend(loc='upper right')
    plt.grid(True)
    plt.xlim([0, 25])  # Consistent with plot_junctions
    plt.savefig(os.path.join(output_dir, 'voltage_intervals.png'))
    plt.close()


def calculate_velocity(time, v_recordings, positions, total_length, min_peak_voltage=-20.0):
    """
    Calculate action potential velocity using TIGHT PEAK DETECTION with cubic spline interpolation.
    
    Methodology:
    - Detects AP arrival at the voltage PEAK (dV/dt = 0, d²V/dt² < 0)
    - Uses CUBIC SPLINE interpolation on dV/dt for precise zero-crossing detection
    - Minimal smoothing to preserve true peak location
    - Direct zero-crossing search (no threshold region approach)
    
    Parameters:
    - time: NEURON Vector of time points
    - v_recordings: List of (position, voltage_vector) tuples
    - positions: List of normalized positions along the axon
    - total_length: Total length of the axon in micrometers
    - min_peak_voltage: Minimum voltage to consider as valid AP peak (mV, default -20)
    
    Returns:
    - velocities: List of (midpoint_position, velocity) tuples in mm/s
    - average_velocity: Average velocity across the axon in mm/s, or None if not calculable
    """
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    
    time_np = time.as_numpy()
    dt = np.diff(time_np).mean()  # Average time step in ms
    
    print(f"Velocity calculation: Using TIGHT PEAK DETECTION with cubic spline interpolation")
    print(f"  Time step dt = {dt:.4f} ms")
    
    # Subsample positions for efficiency
    total_positions = len(v_recordings)
    target_num_positions = inputs.vel_positions
    
    if total_positions > target_num_positions:
        indices = np.linspace(0, total_positions - 1, target_num_positions, dtype=int)
        v_recordings_subset = [v_recordings[i] for i in indices]
        positions_subset = [positions[i] for i in indices]
        print(f"  Subsampled from {total_positions} to {target_num_positions} positions")
    else:
        v_recordings_subset = v_recordings
        positions_subset = positions
        print(f"  Using all {total_positions} positions")
    
    # SPATIAL FILTER: Middle region to avoid boundary artifacts
    position_min_um = 0.2 * total_length
    position_max_um = 0.8 * total_length
    
    filtered_recordings = []
    filtered_positions = []
    for (pos, v_rec), pos_val in zip(v_recordings_subset, positions_subset):
        pos_um = pos_val * total_length
        if position_min_um <= pos_um <= position_max_um:
            filtered_recordings.append((pos, v_rec))
            filtered_positions.append(pos_val)
    
    print(f"  Using {len(filtered_positions)} positions in range [{position_min_um:.0f}-{position_max_um:.0f}] µm")
    
    if len(filtered_positions) >= 2:
        first_pos_um = filtered_positions[0] * total_length
        second_pos_um = filtered_positions[1] * total_length
        actual_spacing = second_pos_um - first_pos_um
        print(f"  Actual spacing between positions: {actual_spacing:.2f} µm")
    
    # Find arrival times using TIGHT PEAK DETECTION with cubic spline
    arrival_times = []
    detection_info = []
    
    for pos_val, (pos, v_rec) in zip(filtered_positions, filtered_recordings):
        v_np = v_rec.as_numpy()
        pos_um = pos_val * total_length
        
        # MINIMAL smoothing - just enough to handle numerical noise
        # Using a very small window to preserve peak location
        v_smooth = savgol_filter(v_np, window_length=5, polyorder=2)
        
        # Calculate dV/dt using central differences (more accurate than np.gradient)
        dvdt = np.zeros_like(v_smooth)
        dvdt[1:-1] = (v_smooth[2:] - v_smooth[:-2]) / (2 * dt)
        dvdt[0] = (v_smooth[1] - v_smooth[0]) / dt
        dvdt[-1] = (v_smooth[-1] - v_smooth[-2]) / dt
        
        # Find the approximate region where the AP peak should be
        # Look for where voltage exceeds threshold AND dV/dt changes sign
        peak_time = None
        
        # First, find candidate zero-crossings of dV/dt (positive to negative)
        candidates = []
        for i in range(1, len(dvdt) - 1):
            if dvdt[i-1] > 0 and dvdt[i+1] < 0 and v_smooth[i] > min_peak_voltage:
                candidates.append(i)
        
        if candidates:
            # Take the first valid candidate (the AP peak)
            idx = candidates[0]
            
            # CUBIC SPLINE INTERPOLATION for precise zero-crossing
            # Use a small window around the crossing point for the spline
            window = 3  # points on each side
            i_start = max(0, idx - window)
            i_end = min(len(time_np), idx + window + 1)
            
            t_window = time_np[i_start:i_end]
            dvdt_window = dvdt[i_start:i_end]
            
            if len(t_window) >= 4:  # Need at least 4 points for cubic spline
                try:
                    # Create cubic spline of dV/dt
                    cs = CubicSpline(t_window, dvdt_window)
                    
                    # Find the zero crossing using Brent's method
                    # Search in the interval where we know the sign change occurs
                    t_left = time_np[idx - 1] if idx > 0 else time_np[idx]
                    t_right = time_np[idx + 1] if idx < len(time_np) - 1 else time_np[idx]
                    
                    # Verify sign change exists in this interval
                    if cs(t_left) * cs(t_right) < 0:
                        peak_time = brentq(cs, t_left, t_right)
                    else:
                        # Fallback to linear interpolation
                        if dvdt[idx] != dvdt[idx+1]:
                            frac = -dvdt[idx] / (dvdt[idx+1] - dvdt[idx])
                            frac = max(0, min(1, frac))
                            peak_time = time_np[idx] + frac * dt
                        else:
                            peak_time = time_np[idx]
                except:
                    # Fallback to linear interpolation if spline fails
                    if dvdt[idx] != dvdt[idx+1]:
                        frac = -dvdt[idx] / (dvdt[idx+1] - dvdt[idx])
                        frac = max(0, min(1, frac))
                        peak_time = time_np[idx] + frac * dt
                    else:
                        peak_time = time_np[idx]
            else:
                # Not enough points for spline, use linear interpolation
                if idx < len(dvdt) - 1 and dvdt[idx] != dvdt[idx+1]:
                    frac = -dvdt[idx] / (dvdt[idx+1] - dvdt[idx])
                    frac = max(0, min(1, frac))
                    peak_time = time_np[idx] + frac * dt
                else:
                    peak_time = time_np[idx]
        
        arrival_times.append(peak_time)
        detection_info.append({
            'pos_um': pos_um,
            'peak_time': peak_time,
            'max_voltage': np.max(v_smooth)
        })
    
    # Diagnostic output
    valid_detections = sum(1 for t in arrival_times if t is not None)
    print(f"  Found {valid_detections} valid AP peak detections out of {len(arrival_times)} positions")
    
    if valid_detections < len(arrival_times):
        failed_positions = [info['pos_um'] for info, t in zip(detection_info, arrival_times) if t is None]
        print(f"  Failed positions: {[f'{p:.0f}' for p in failed_positions[:5]]}{'...' if len(failed_positions) > 5 else ''}")
    
    # Show sample arrival times
    valid_times = [(info['pos_um'], t) for info, t in zip(detection_info, arrival_times) if t is not None]
    if len(valid_times) >= 3:
        print(f"  Sample arrival times:")
        for pos_um, t in valid_times[:3]:
            t_fractional = (t / dt) % 1
            print(f"    {pos_um:.0f} µm: t = {t:.6f} ms (frac: {t_fractional:.4f})")
    
    # Calculate velocities between consecutive positions
    velocities = []
    time_diffs = []
    
    for i in range(len(filtered_positions) - 1):
        pos1_um = filtered_positions[i] * total_length
        pos2_um = filtered_positions[i+1] * total_length
        t1 = arrival_times[i]
        t2 = arrival_times[i+1]
        
        if t1 is not None and t2 is not None and t2 > t1:
            distance = pos2_um - pos1_um  # µm
            time_diff = t2 - t1  # ms
            time_diffs.append(time_diff)
            velocity = distance / time_diff  # µm/ms = mm/s
            velocities.append(((pos1_um + pos2_um) / 2, velocity))
        else:
            velocities.append(((pos1_um + pos2_um) / 2, None))
    
    # Diagnostics
    valid_velocity_count = sum(1 for _, v in velocities if v is not None)
    print(f"  Calculated {valid_velocity_count} velocity measurements")
    
    if time_diffs:
        print(f"  Time diff range: {min(time_diffs):.6f} to {max(time_diffs):.6f} ms")
        print(f"  Time diff mean: {np.mean(time_diffs):.6f} ms, std: {np.std(time_diffs):.6f} ms")
        
        unique_time_diffs = len(set([round(td, 6) for td in time_diffs]))
        print(f"  Unique time differences: {unique_time_diffs}")
    
    valid_velocities_raw = [v for _, v in velocities if v is not None]
    if valid_velocities_raw:
        print(f"  Velocity range: {min(valid_velocities_raw):.1f} to {max(valid_velocities_raw):.1f} mm/s")
        print(f"  Velocity mean: {np.mean(valid_velocities_raw):.1f} mm/s, std: {np.std(valid_velocities_raw):.1f} mm/s")
        
        cv = np.std(valid_velocities_raw) / np.mean(valid_velocities_raw) * 100
        print(f"  Coefficient of variation: {cv:.2f}%")
    
    # NO OUTLIER REMOVAL
    
    # Calculate average velocity
    valid_indices = [i for i, t in enumerate(arrival_times) if t is not None]
    if len(valid_indices) >= 2:
        first_idx = valid_indices[0]
        last_idx = valid_indices[-1]
        pos1 = filtered_positions[first_idx] * total_length
        pos2 = filtered_positions[last_idx] * total_length
        t1 = arrival_times[first_idx]
        t2 = arrival_times[last_idx]
        distance = pos2 - pos1
        time_diff = t2 - t1
        average_velocity = distance / time_diff if time_diff > 0 else None
    else:
        average_velocity = None
    
    return velocities, average_velocity


def remove_outliers_iqr(velocities, multiplier=1.5):
    """
    Remove outliers using Interquartile Range (IQR) method.
    NOTE: This function is kept for reference but is no longer called by calculate_velocity.
    
    Parameters:
    - velocities: List of (position, velocity) tuples
    - multiplier: IQR multiplier for outlier bounds (default 1.5)
    
    Returns:
    - filtered_velocities: List with outliers marked as None
    """
    # Extract valid velocities for statistical analysis
    valid_velocities = [v for _, v in velocities if v is not None]
    
    if len(valid_velocities) < 4:
        print("Outlier removal: Too few data points, skipping")
        return velocities
    
    # Calculate quartiles and IQR
    q1 = np.percentile(valid_velocities, 25)
    q3 = np.percentile(valid_velocities, 75)
    iqr = q3 - q1
    
    # Define outlier bounds
    lower_bound = q1 - multiplier * iqr
    upper_bound = q3 + multiplier * iqr
    
    # Filter outliers
    filtered = []
    outlier_count = 0
    for pos, vel in velocities:
        if vel is None:
            filtered.append((pos, None))
        elif lower_bound <= vel <= upper_bound:
            filtered.append((pos, vel))
        else:
            filtered.append((pos, None))
            outlier_count += 1
    
    print(f"Outlier removal: Removed {outlier_count} outliers")
    return filtered

def plot_velocity(velocities, output_dir):
    """
    Plot action potential velocity as a function of position.
    
    Parameters:
    - velocities: List of (position, velocity) tuples
    - output_dir: Directory to save the plot
    """
    positions = [pos for pos, vel in velocities if vel is not None]
    vels = [vel for pos, vel in velocities if vel is not None]
    if not positions:
        print("No valid velocities to plot.")
        return
    
    plt.figure(figsize=(10, 5))
    plt.plot(positions, vels, '-o', color='blue', markersize=4)
    plt.xlabel('Position (μm)')
    plt.ylabel('Velocity (mm/s)')
    plt.title('Action Potential Velocity Along Axon (Peak Detection Method)')
    plt.grid(True, alpha=0.3)
    
    # Dynamic y-axis: show ±20% around the data range, minimum 0
    if vels:
        vel_min, vel_max = min(vels), max(vels)
        vel_range = vel_max - vel_min
        y_min = max(0, vel_min - 0.2 * vel_range - 50)
        y_max = vel_max + 0.2 * vel_range + 50
        plt.ylim([y_min, y_max])
        
        # Add mean line
        mean_vel = np.mean(vels)
        plt.axhline(y=mean_vel, color='red', linestyle='--', alpha=0.7, 
                    label=f'Mean: {mean_vel:.1f} mm/s')
        plt.legend()
    
    # Use configured range or auto
    try:
        plt.xlim(inputs.vel_range)
    except:
        plt.xlim([min(positions) - 50, max(positions) + 50])
    
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'velocity.png'), dpi=150)
    plt.savefig(os.path.join(output_dir, 'velocity.svg'))
    plt.close()

def plot_sum_currents_at_positions(time, i_recordings, positions, total_length, output_dir, target_positions=inputs.target_positions):
    """Plot selected currents over time at positions along the axon, with conditional logic based on periodic flags"""
    time_np = time.as_numpy()
    
    # Convert normalized positions to micrometers
    actual_positions = [pos * total_length for pos, _, _, _ in i_recordings]
    
    # Find indices of closest positions to targets
    closest_indices = []
    for target in target_positions:
        closest_idx = np.argmin(np.abs(np.array(actual_positions) - target))
        closest_indices.append(closest_idx)
    
    # Create a single figure with 3 subplots: main currents, INa+IK, overlaid -INa and IK
    fig, axs = plt.subplots(3, 1, figsize=(12, 12), sharex=True)
    
    # Main plot (first subplot): Conditional currents
    if inputs.use_periodic_Na and ( inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP):
        # Both periodic: IK at second target, INa at first
        if len(target_positions) < 2:
            raise ValueError("At least 2 target positions required for periodic case.")
        idx_ina = closest_indices[0]  # First position for INa
        idx_ik = closest_indices[1]   # Second position for IK
        _, ina_rec_0, _, _ = i_recordings[idx_ina]
        _, _, ik_rec_0, _ = i_recordings[idx_ik]
        ina_np_0 = ina_rec_0.as_numpy()
        ik_np_0 = ik_rec_0.as_numpy()
        if inputs.use_periodic_Na:
            ina_np_0 = ina_np_0 / 9
        if inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP:
            ik_np_0 = ik_np_0 / 9
        axs[0].plot(time_np, ina_np_0, label=f'INa at Pos {actual_positions[idx_ina]:.4f} μm')
        axs[0].plot(time_np, ik_np_0, label=f'IK at Pos {actual_positions[idx_ik]:.4f} μm')
        axs[0].set_title('Currents (Periodic Na and K)')
    else:
        # Not both periodic: INa and IK at center positions
        # Assuming "center" means middle of the target positions; if only 2, use both; if more, use middle two
        num_targets = len(target_positions)
        if num_targets < 2:
            raise ValueError("At least 2 target positions required for non-periodic case.")
        center_idx_ina = closest_indices[num_targets // 2 - 1] if num_targets > 2 else closest_indices[0]
        center_idx_ik = closest_indices[num_targets // 2] 
        _, ina_rec_0, _, _ = i_recordings[center_idx_ina]
        _, _, ik_rec_0, _ = i_recordings[center_idx_ik]
        ina_np_0 = ina_rec_0.as_numpy()
        ik_np_0 = ik_rec_0.as_numpy()
        if inputs.use_periodic_Na:
            ina_np_0 = ina_np_0 / 9
        if inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP:
            ik_np_0 = ik_np_0 / 9
        axs[0].plot(time_np, ina_np_0, label=f'INa at Center Pos {actual_positions[center_idx_ina]:.4f} μm')
        axs[0].plot(time_np, ik_np_0, label=f'IK at Center Pos {actual_positions[center_idx_ik]:.4f} μm')
        axs[0].set_title('Currents (Non-Periodic Case)')
    
    axs[0].set_ylabel('Current (mA/cm²)')
    axs[0].legend(loc='upper right')
    axs[0].grid(True)
    axs[0].set_xlim([0, 25])
    
    # Second plot: INa + IK with conditional positions
    if inputs.use_periodic_Na and (inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP):
        # For periodic: INa from first pos + IK from second pos
        sum_current = ina_np_0 + ik_np_0
        label_str = f'INa (Pos {actual_positions[idx_ina]:.4f} μm) + IK (Pos {actual_positions[idx_ik]:.4f} μm)'
    else:
        # For non-periodic: Use a default middle position
        default_idx = closest_indices[len(closest_indices) // 2]
        _, ina_rec, ik_rec, _ = i_recordings[default_idx]
        ina_np = ina_rec.as_numpy()
        ik_np = ik_rec.as_numpy()
        if inputs.use_periodic_Na:
            ina_np = ina_np / 9
        if inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP:
            ik_np = ik_np / 9
        sum_current = ina_np + ik_np
        label_str = f'INa + IK at Pos {actual_positions[default_idx]:.4f} μm'
    axs[1].plot(time_np, sum_current, label=label_str, color='green')
    axs[1].set_title('INa + IK')
    axs[1].set_ylabel('Current (mA/cm²)')
    axs[1].legend(loc='upper right')
    axs[1].grid(True)
    axs[1].set_xlim([0, 25])
    
    # Third plot: Overlaid -INa and IK (flipped INa to positive), with conditional positions
    if inputs.use_periodic_Na and (inputs.use_periodic_K_IP or inputs.use_periodic_K_OOP):
        # For periodic: -INa from first, IK from second
        axs[2].plot(time_np, -ina_np_0, label=f'-INa at Pos {actual_positions[idx_ina]:.4f} μm', color='blue')
        axs[2].plot(time_np, ik_np_0, label=f'IK at Pos {actual_positions[idx_ik]:.4f} μm', color='orange')
    else:
        # For non-periodic: Use the same default position
        axs[2].plot(time_np, -ina_np, label=f'-INa at Pos {actual_positions[default_idx]:.4f} μm', color='blue')
        axs[2].plot(time_np, ik_np, label=f'IK at Pos {actual_positions[default_idx]:.4f} μm', color='orange')
    axs[2].set_title('-INa and IK (Overlaid)')
    axs[2].set_xlabel('Time (ms)')
    axs[2].set_ylabel('Current Magnitude (mA/cm²)')
    axs[2].legend(loc='upper right')
    axs[2].grid(True)
    axs[2].set_xlim([0, 25])
    
    plt.suptitle('Currents Over Time at Selected Positions')
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'sum_currents_over_time.svg'))
    plt.close()