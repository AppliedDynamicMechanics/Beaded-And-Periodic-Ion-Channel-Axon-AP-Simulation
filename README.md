# Hodgkin-Huxley Axon Simulation with Periodic Ion Channel Distributions

A NEURON-based simulation framework for studying action potential propagation along unmyelinated axons with nanoscale periodic ion channel distributions and geometric beading (beads-on-a-string morphology). The simulation investigates how the spatial arrangement of Na⁺ and K⁺ channels, combined with axonal geometry, affects conduction velocity.

---

## Table of Contents

- [Overview](#overview)
- [Repository Structure](#repository-structure)
- [Getting Started](#getting-started)
  - [Option A: Apptainer Container (Recommended)](#option-a-apptainer-container-recommended)
  - [Option B: Local Installation](#option-b-local-installation)
- [Configuration](#configuration)
- [Outputs](#outputs)
- [Code Description](#code-description)
- [Citation](#citation)
- [License](#license)

---

## Overview

This simulation models a multi-compartment unmyelinated axon using the [NEURON simulator](https://www.neuron.yale.edu/neuron/). Ion channels (Na⁺, K⁺) are distributed with periodicity. The axon geometry can include periodic beading, defined as half-sinusoidal swellings separated by cylindrical gaps, to study the effect of morphological variations on signal propagation.

Key features:
- **Periodic ion channel distributions** with configurable period, bandwidth, and Gaussian profiles
- **Out-of-phase (OOP) or in-phase (IP) K⁺ channel placement** relative to Na⁺ channels
- **Geometric beading** with adjustable bead period, amplitude, and gap length
- **Magnification factor** that scales nanoscale spatial features to match the simulation's spatial resolution
- **Action potential velocity measurement** using cubic spline interpolation on dV/dt zero-crossings (peak detection)

---

## Repository Structure

```
├── main.py              # Simulation entry point — builds the axon, runs NEURON, generates outputs
├── inputs.py            # All configurable parameters (geometry, conductances, toggles, stimulation)
├── distributions.py     # Spatial distribution functions for ion channel conductances and radius
├── outputs.py           # Plotting, velocity calculation, and data export
├── mod/
│   ├── hhmain.mod       # Modified Hodgkin-Huxley mechanism (m³h Na⁺, n⁴ K⁺ gating)
│   └── leak2.mod        # Independent potassium leak channel
├── simulation.def       # Apptainer container definition file
├── requirements.txt     # Python dependencies
├── .gitignore           # Excludes compiled files, outputs, and OS artifacts
└── README.md
```

---

## Getting Started

### Option A: Apptainer Container (Recommended)

[Apptainer](https://apptainer.org/) (formerly Singularity) packages the simulation with all dependencies — Python, NEURON, compiled mechanisms, and numerical libraries — into a single portable file. This guarantees reproducible results regardless of the host system.

#### Prerequisites

Apptainer requires a Linux kernel. It runs natively on Linux and is the standard container runtime on HPC clusters.

- **macOS**: Use a Linux virtual machine (e.g., [UTM](https://mac.getutm.app/))
- **Windows**: Use [WSL2](https://learn.microsoft.com/en-us/windows/wsl/install) or a Linux VM

#### Installing Apptainer

**Ubuntu / Debian**:
```bash
sudo apt update
sudo apt install -y software-properties-common
sudo add-apt-repository -y ppa:apptainer/ppa
sudo apt update
sudo apt install -y apptainer
```

**Fedora / RHEL / CentOS**:
```bash
sudo dnf install -y apptainer
```

**HPC clusters**: Apptainer is often pre-installed. Check with `apptainer --version` or `module load apptainer`.

#### Building the Container

From the repository root:
```bash
apptainer build simulation.sif simulation.def
```

This produces `simulation.sif` (~500 MB), a self-contained executable image. Building requires root access or `--fakeroot` capability.

#### Running the Simulation

```bash
mkdir my_run && cd my_run
apptainer run /path/to/simulation.sif
```

Output files are written to `outputs/` and `data_dump/` in the current working directory.

#### Customizing Parameters

To run with different settings, extract the default `inputs.py`, edit it, and bind-mount it over the container's copy:

```bash
apptainer exec simulation.sif cat /app/inputs.py > inputs.py
# Edit inputs.py as needed
apptainer run --bind inputs.py:/app/inputs.py simulation.sif
```

#### Useful Commands

```bash
apptainer inspect simulation.sif                                              # Container metadata
apptainer exec simulation.sif python -c "import neuron; print(neuron.__version__)"  # NEURON version
apptainer shell simulation.sif                                                # Interactive shell
```

---

### Option B: Local Installation

#### Prerequisites

- Python 3.10+
- A C compiler (gcc or clang) and `make`
- [NEURON simulator](https://www.neuron.yale.edu/neuron/) 8.2+

#### Setup

1. Install Python dependencies:
   ```bash
   pip install -r requirements.txt
   ```

2. Compile the NEURON mechanism files:
   ```bash
   nrnivmodl mod
   ```
   This produces a platform-specific directory (e.g., `x86_64/`) containing the compiled shared library. NEURON auto-discovers it from the current working directory. Recompile only if the `.mod` files change.

3. Run the simulation:
   ```bash
   python main.py
   ```

Output files are written to `outputs/` and `data_dump/` in the current directory.

---

## Configuration

All simulation parameters are defined in `inputs.py`. Edit this file to change the simulation setup.

### Axon Geometry

| Parameter | Default | Description |
|-----------|---------|-------------|
| `num_axons` | 40 | Number of axon sections |
| `total_length` | 5000 | Total axon length (um) |
| `segments` | 25001 | Compartments per section (spatial resolution) |
| `base_radius` | 1.0 | Base axon radius (um) |

### Ion Channel Distributions

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_periodic_Na` | False | Enable periodic Na⁺ channel distribution |
| `use_periodic_K_OOP` | False | Enable periodic K⁺ channels, out-of-phase with Na⁺ |
| `use_periodic_K_IP` | False | Enable periodic K⁺ channels, in-phase with Na⁺ |
| `use_periodic_gKl` | False | Enable periodic K⁺ leak distribution |
| `g_max` | 0.3 | Na⁺ max conductance (S/cm²) |
| `gkbar_max` | 0.03 | K⁺ max conductance (S/cm²) |
| `rescale_gna` | 1.0 | Na⁺ conductance normalization factor |
| `rescale_gk` | 1.0 | K⁺ conductance normalization factor |

### Beading (Geometric Morphology)

| Parameter | Default | Description |
|-----------|---------|-------------|
| `use_periodic_radius_bump` | False | Enable periodic beading (half-sinusoidal swellings) |
| `radius_period` | 2.0 | Bead width (um) |
| `bead_gap` | 2.0 | Gap between beads (um) |
| `radius_amp` | 0.25 | Bead amplitude (um) |
| `damage_percent` | 0 | Channel conductance reduction in bead regions (%) |

### Simulation

| Parameter | Default | Description |
|-----------|---------|-------------|
| `temp` | 18.5 | Temperature (C) |
| `tstop` | 40 | Simulation duration (ms) |
| `dt` | 0.05 | Integration time step (ms) |
| `use_crank_nicolson` | False | Use Crank-Nicolson integration (True) or backward Euler (False) |
| `delay` | 5 | Stimulus onset (ms) |
| `amplitude` | 10 | Stimulus current (nA) |
| `debug` | False | Generate additional diagnostic plots |

---

## Outputs

### Plots (saved to `outputs/`)

| File | Description |
|------|-------------|
| `all_distributions.svg` | Na⁺, K⁺, and leak conductance profiles with radius along the axon |
| `velocity.svg`, `velocity.png` | Conduction velocity as a function of axonal position |
| `velocity.txt` | Average conduction velocity (text) |
| `voltage_intervals.png` | Membrane voltage traces at 500 um intervals |
| `radius_velocity_relationship.svg` | Radius profile overlaid with local velocity |
| `sum_currents_over_time.svg` | Na⁺ and K⁺ ionic currents vs. time at selected positions |

### Debug Plots (when `debug = True`)

| File | Description |
|------|-------------|
| `axon_propagation.svg` | Action potential wavefront snapshots at successive time points |
| `junction_voltages.svg` | Voltage at section boundaries |
| `current_propagation_*.svg` | Spatial profiles of individual ionic currents over time |

### Data (saved to `data_dump/`)

| File | Description |
|------|-------------|
| `velocity_data_<case>.pkl` | Pickled velocity array and average velocity |
| `simulation_data_<case>.pkl` | Pickled time, voltage, current, and position data |

---

## Code Description

### `inputs.py`

Central configuration file. Defines all simulation parameters: axon geometry, ion channel conductances, periodic distribution toggles, beading parameters, stimulation protocol, and numerical settings. The **magnification factor** `M` is computed here — it scales nanoscale spatial features (20 nm initial period) to the simulation's compartment resolution.

### `distributions.py`

Defines four spatial distribution functions evaluated at each compartment:

- **`gnabar_func(x)`** — Na⁺ conductance. When periodic, channels are confined to the central band [4/9, 5/9] of each period with a Gaussian profile. Conductance is reduced in bead regions by `damage_percent`.
- **`gkbar_func(x)`** — K⁺ conductance. Supports out-of-phase placement (band at edges [0, 1/9] of the period) or in-phase (same band as Na⁺).
- **`gkl_func(x)`** — Optional periodic K⁺ leak conductance.
- **`radius_func(x)`** — Axon radius. Supports sinusoidal variation, half-sinusoidal bumps with gaps (beading), pearl-string patterns, and single-bead configurations.

### `main.py`

Simulation entry point. Performs the following steps:

1. Creates `num_axons` NEURON sections connected end-to-end
2. Assigns conductances and radius to each compartment via the distribution functions
3. Places a current clamp stimulus at the proximal end
4. Runs a 100 ms pre-simulation (zero stimulus) to reach steady state
5. Clears recordings and runs the main simulation with the stimulus active
6. Calls output functions for plotting and velocity calculation
7. Saves pickled data for downstream analysis

### `outputs.py`

Visualization and analysis functions:

- **`plot_distributions()`** — Plots conductance and radius profiles; optionally overlays velocity
- **`plot_velocity()`** — Velocity vs. position with mean line
- **`calculate_velocity()`** — Detects action potential arrival at each recording site via dV/dt zero-crossing (peak detection) using cubic spline interpolation and Brent's method. Computes pairwise and endpoint-average velocities.
- **`plot_voltages_at_intervals()`** — Voltage-time traces sampled at 500 um intervals
- **`plot_sum_currents_at_positions()`** — Na⁺ and K⁺ currents over time, with logic for periodic vs. uniform channel arrangements
- Debug functions for propagation snapshots, junction voltages, and current spatial profiles

### `mod/hhmain.mod`

Modified Hodgkin-Huxley mechanism with standard m³h (Na⁺) and n⁴ (K⁺) gating kinetics. Provides separately adjustable `gnabar` and `gkbar` conductances per compartment.

### `mod/leak2.mod`

Independent potassium leak channel with its own reversal potential (`ekl`), separate from the standard HH leak.

---

## Citation

> **TODO**: Add paper citation here.
>
> ```bibtex
> @article{TODO,
>   title   = {},
>   author  = {},
>   journal = {},
>   year    = {},
>   doi     = {}
> }
> ```

## License

TODO: Choose a license. [MIT](https://choosealicense.com/licenses/mit/) is a common choice for academic code — it allows anyone to use, modify, and distribute the code with attribution.
