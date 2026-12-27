# distributions.py
# Functions for setting up periodic distributions

import inputs
import numpy as np
from neuron.units import μm

def gnabar_func(x):
    """Sodium channel conductance distribution"""
    base_conductance = 0.0
    if inputs.use_periodic_Na:
        x_mod = x % inputs.P
        band_start = (4/9) * inputs.P
        band_end = (5/9) * inputs.P
        if band_start <= x_mod <= band_end:
            center = 0.5 * inputs.P
            base_conductance = inputs.factor * inputs.g_max * np.exp(-((x_mod - center) ** 2) / (2 * inputs.sigma ** 2))
        else:
            base_conductance = 0.0
    else:
        base_conductance = inputs.constant_gnabar

    # Apply channel damage in bump regions if use_periodic_radius is enabled
    if inputs.use_periodic_radius:
        phase = 2 * np.pi * x / inputs.radius_period
        if np.sin(phase) > 0:
            # Bump region: apply half-sinusoidal damage (or constant)
            t = x % inputs.radius_period
            bump_t = (t % (inputs.radius_period / 2)) / (inputs.radius_period / 2)  # Scale to [0, 1] for positive half
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor

    # Apply channel damage in bump regions if use_periodic_radius_bump is enabled
    if inputs.use_periodic_radius_bump:
        total_period = inputs.radius_period + inputs.bead_gap
        t = x % total_period
        if t < inputs.radius_period:
            # Bump region: apply half-sinusoidal damage (or constant)
            bump_t = t / inputs.radius_period  # Scale t to [0, 1]
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor

    # Apply channel damage in bead regions if use_radius_pearls is enabled
    if inputs.use_radius_pearls:
        total_period = inputs.radius_period + inputs.bead_gap
        t = x % total_period
        if t < inputs.radius_period:
            # Bead region: apply half-sinusoidal damage (or constant)
            bump_t = t / inputs.radius_period  # Scale t to [0, 1]
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor


    # Single central conductance reduction (works independently of bead geometry).
    if inputs.use_single_damage_region:
        center = inputs.total_length / 2
        half_w = inputs.damage_region_width / 2
        if (center - half_w) <= x <= (center + half_w):
            base_conductance *= 1 - (inputs.damage_percent / 100)

    return base_conductance

def gkbar_func(x):
    """Potassium channel conductance distribution"""
    base_conductance = 0.0
    if inputs.use_periodic_K_OOP:
        x_mod = x % inputs.P
        center = 0.0
        band_width = (1/9) * inputs.P
        delta_x = min(abs(x_mod - center), abs(x_mod - center - inputs.P), abs(x_mod - center + inputs.P))
        if delta_x <= band_width:
            base_conductance = inputs.factor * inputs.gkbar_max * np.exp(-(delta_x ** 2) / (2 * inputs.sigma ** 2))
        else:
            base_conductance = 0.0

    elif inputs.use_periodic_K_IP:
        x_mod = x % inputs.P
        band_start = (4/9) * inputs.P
        band_end = (5/9) * inputs.P
        if band_start <= x_mod <= band_end:
            center = 0.5 * inputs.P
            base_conductance = inputs.factor * inputs.gkbar_max * np.exp(-((x_mod - center) ** 2) / (2 * inputs.sigma ** 2))
        else:
            base_conductance = 0.0
    else:
        base_conductance = inputs.constant_gkbar


    # Apply channel damage in bump regions if use_periodic_radius is enabled
    if inputs.use_periodic_radius:
        phase = 2 * np.pi * x / inputs.radius_period
        if np.sin(phase) > 0:
            # Bump region: apply half-sinusoidal damage (or constant)
            t = x % inputs.radius_period
            bump_t = (t % (inputs.radius_period / 2)) / (inputs.radius_period / 2)  # Scale to [0, 1] for positive half
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor

    # Apply channel damage in bump regions if use_periodic_radius_bump is enabled
    if inputs.use_periodic_radius_bump:
        total_period = inputs.radius_period + inputs.bead_gap
        t = x % total_period
        if t < inputs.radius_period:
            # Bump region: apply half-sinusoidal damage (or constant)
            bump_t = t / inputs.radius_period  # Scale t to [0, 1]
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor

    # Apply channel damage in bead regions if use_radius_pearls is enabled
    if inputs.use_radius_pearls:
        total_period = inputs.radius_period + inputs.bead_gap
        t = x % total_period
        if t < inputs.radius_period:
            # Bead region: apply half-sinusoidal damage (or constant)
            bump_t = t / inputs.radius_period  # Scale t to [0, 1]
            # damage_factor = 1 - (inputs.damage_percent / 100) * np.sin(np.pi * bump_t)
            damage_factor = 1 - (inputs.damage_percent / 100)
            base_conductance *= damage_factor


    # Single central conductance reduction (works independently of bead geometry).
    if inputs.use_single_damage_region:
        center = inputs.total_length / 2
        half_w = inputs.damage_region_width / 2
        if (center - half_w) <= x <= (center + half_w):
            base_conductance *= 1 - (inputs.damage_percent / 100)

    return base_conductance

def gkl_func(x):
    """Leak channel conductance distribution"""
    if inputs.use_periodic_gKl:
        x_mod = x % inputs.P
        band_start = (4/9) * inputs.P
        band_end = (5/9) * inputs.P
        if band_start <= x_mod <= band_end:
            center = 0.5 * inputs.P
            return inputs.factor * inputs.gkl_max * np.exp(-((x_mod - center) ** 2) / (2 * inputs.sigma ** 2))
        return 0.0
    return 0.0  # Disable gkl_leak2 when periodic gKl is off

def radius_func(x):
    """Radius variation distribution"""
    # Base radius (periodic or constant)
    if inputs.use_periodic_radius:
        radius = inputs.base_radius + inputs.radius_amp * np.sin(2 * np.pi * x / inputs.radius_period)
    else:
        radius = inputs.base_radius  # ← CHANGED: Use base_radius instead of constant_radius
    
    # Add oscillating half-sinusoidal bumps with gaps if enabled
    if inputs.use_periodic_radius_bump:
        total_period = inputs.radius_period + inputs.bead_gap
        t = x % total_period
        if t < inputs.radius_period:
            bump_t = t / inputs.radius_period
            radius += inputs.radius_amp * np.sin(np.pi * bump_t)
    if inputs.use_radius_pearls:
        # Parameters from inputs
        base_radius = inputs.base_radius
        area_increase_percent = inputs.area_increase_percent
        area_decrease_percent = inputs.area_decrease_percent
        bead_width = inputs.radius_period  # Bead width in μm
        pearl_gaps = inputs.pearl_gaps  # Gap pattern: [10, 10, 30, 30, 30, 30, 50, 50, 70]
        
        # Calculate bead start positions dynamically from gap pattern
        # This creates 10 beads with the specified gaps between them
        bead_starts = [0]
        current_pos = bead_width  # End of first bead
        for gap in pearl_gaps:
            current_pos += gap  # Add gap
            bead_starts.append(current_pos)
            current_pos += bead_width  # Add next bead width
        
        # Total period ends after the last bead
        total_period = bead_starts[-1] + bead_width

        # Calculate bead amplitude for target area increase
        area_increase_factor = 1 + area_increase_percent / 100
        bead_area = np.pi * base_radius**2 * area_increase_factor
        bead_peak_radius = np.sqrt(bead_area / np.pi)
        bead_amplitude = bead_peak_radius - base_radius

        # Calculate contraction radius for target area decrease
        area_decrease_factor = 1 - area_decrease_percent / 100
        contraction_area = np.pi * base_radius**2 * area_decrease_factor
        contraction_radius = np.sqrt(contraction_area / np.pi)

        # Normalize x within the total period
        t = x % total_period

        in_bead = False
        for start in bead_starts:
            end = start + bead_width
            if start <= t < end:
                # Bead region: apply half-sinusoidal bump
                bump_t = (t - start) / bead_width
                radius = contraction_radius + bead_amplitude * np.sin(np.pi * bump_t)
                in_bead = True
                break
        if not in_bead:
            radius = contraction_radius

    # Single central bead: one half-sinusoidal bump centred at total_length/2.
    # Width and amplitude come from inputs.damage_region_width and inputs.radius_amp.
    # Overrides the base radius in that region (additive on top of base_radius).
    if inputs.use_single_bead_region:
        center = inputs.total_length / 2
        half_w = inputs.damage_region_width / 2
        if (center - half_w) <= x <= (center + half_w):
            bump_t = (x - (center - half_w)) / inputs.damage_region_width
            radius = inputs.base_radius + inputs.radius_amp * np.sin(np.pi * bump_t)
        else:
            radius = inputs.base_radius

    return radius