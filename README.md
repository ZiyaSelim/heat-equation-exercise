# 1‑D Heat Equation Solver (Finite‑Difference)  

A lightweight Python program that solves the linear heat equation  

\[
\frac{\partial u}{\partial t}= \alpha \frac{\partial^2 u}{\partial x^2},
\]

on a uniform 1‑D grid using the explicit FTCS scheme.  
Parameters (thermal diffusivity, spatial/temporal resolution, boundary and initial conditions) are read from **config.json**.  
After the final time step the temperature profile is plotted to **results.png**.  

---  

### Table of Contents  

1. [Installation](#installation)  
2. [Running the solver](#running-the-solver)  
3. [Configuration file (`config.json`)](#configuration-file-configjson)  
4. [Testing](#testing)  
5. [Code structure & key functions](#code-structure--key-functions)  
6. [License](#license)  

---  

### Installation  

```bash
# clone the repository (or copy the files into your project)
git clone https://github.com/your‑org/heat‑solver.git
cd heat-solver

# create a clean environment (optional but recommended)
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate

# install required packages
pip install -r requirements.txt   # contains: numpy, matplotlib, pytest
```

If you prefer not to use a `requirements.txt`, the only dependencies are:

```bash
pip install numpy matplotlib pytest
```

---  

### Running the solver  

```bash
python heat_solver.py
```

The script automatically  

1. reads **config.json**,  
2. checks the CFL stability condition (`α·dt/dx² ≤ 0.5`),  
3. integrates the heat equation for the requested number of time steps, and  
4. writes the plot to **results.png** (saved in the current working directory).  

You can change the configuration file and rerun the command to explore different setups.

---  

### Configuration file (`config.json`)  

| Field | Type | Description | Default |
|------|------|-------------|----------|
| `alpha` | float | Thermal diffusivity α (must be > 0). | – |
| `Nx` | int | Number of grid points in space (including the two boundaries). | – |
| `Nt` | int | Number of time steps. | – |
| `L` | float | Length of the rod. | `1.0` |
| `T` | float | Total physical time to integrate. | `0.5` |
| `bc_left` | float | Dirichlet value at \(x=0\). | `0.0` |
| `bc_right` | float | Dirichlet value at \(x=L\). | `0.0` |
| `init` | string / list | Initial temperature distribution. <br>* `"sin"` –  \(\sin(\pi x/L)\) <br>* `"gauss"` – Gaussian centred at \(L/2\) <br>* list of `Nx` numbers – custom values. | `"sin"` |

**Example** (`config.json`):

```json
{
    "alpha": 0.01,
    "Nx": 51,
    "Nt": 5000,
    "L": 1.0,
    "T": 0.5,
    "bc_left": 0.0,
    "bc_right": 0.0,
    "init": "sin"
}
```

> **Note:** The solver aborts with a clear error message if the CFL condition (`α·dt/dx² > 0.5`) is violated. Adjust `Nt` (smaller `dt`) or increase `Nx` (larger `dx`) to restore stability.

---  

### Testing  

A minimal test suite (`test_heat_solver.py`) uses **pytest**:

```bash
pytest test_heat_solver.py
```

The tests verify  

* that an unstable configuration raises a `ValueError`, and  
* that the solution with zero Dirichlet boundaries decays in total energy (a basic sanity check).

Feel free to extend the suite with additional analytical solutions (e.g., a pure diffusion of a Gaussian) for verification.

---  

### Code structure & key functions  

| Module / Function | Purpose |
|-------------------|---------|
| `read_config()` | Load and validate the JSON configuration, returning a dictionary of parameters. |
| `initial_condition(x, cfg)` | Generate the initial temperature field based on `cfg["init"]`. |
| `solve_heat(cfg)` | Perform the explicit FTCS integration; returns the spatial grid `x` and the final temperature vector `u`. |
| `plot_result(x, u, out_path)` | Produce a concise line plot and save it as `results.png`. |
| `main()` | Orchestrates the workflow when the script is executed directly. |

All functions are pure, documented with docstrings, and raise informative exceptions for invalid input.

---  

### License  

This project is released under the **MIT License** – see the `LICENSE` file for details.  

---  

*The solver is intended for educational and prototyping purposes. For production‑grade simulations, consider implicit schemes or higher‑order spatial discretisations.*