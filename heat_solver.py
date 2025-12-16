#!/usr/bin/env python3
"""
Finite‑difference solver for the 1‑D heat equation
    ∂u/∂t = α ∂²u/∂x²
Read parameters from *config.json*, integrate with explicit FTCS,
and save the temperature profile at the final time as *results.png*.
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path


def read_config(fname: str = "config.json"):
    """Load α, Nx, Nt and optional domain/initial‑condition parameters."""
    with open(fname, "r", encoding="utf-8") as f:
        cfg = json.load(f)

    # Required entries
    alpha = float(cfg["alpha"])
    Nx = int(cfg["Nx"])
    Nt = int(cfg["Nt"])

    # Optional entries with defaults
    L = float(cfg.get("L", 1.0))          # length of the rod
    T = float(cfg.get("T", 0.5))          # total integration time
    bc_left = float(cfg.get("bc_left", 0.0))
    bc_right = float(cfg.get("bc_right", 0.0))
    init = cfg.get("init", "sin")        # "sin", "gauss" or a list of values

    return {
        "alpha": alpha,
        "Nx": Nx,
        "Nt": Nt,
        "L": L,
        "T": T,
        "bc_left": bc_left,
        "bc_right": bc_right,
        "init": init,
    }


def initial_condition(x, cfg):
    """Create u(x,0) according to the chosen pattern."""
    init = cfg["init"]
    if isinstance(init, list):
        # Directly supplied values (must match Nx)
        return np.array(init, dtype=float)
    if init == "sin":
        return np.sin(np.pi * x / cfg["L"])
    if init == "gauss":
        return np.exp(-50 * (x - cfg["L"] / 2) ** 2)
    raise ValueError(f"Unknown init pattern '{init}'")


def solve_heat(cfg):
    """Explicit FTCS integration; returns grid points and final temperature."""
    α, Nx, Nt = cfg["alpha"], cfg["Nx"], cfg["Nt"]
    L, T = cfg["L"], cfg["T"]
    dx = L / (Nx - 1)
    dt = T / Nt

    # Stability condition for explicit scheme: α dt / dx² ≤ 0.5
    if α * dt / dx ** 2 > 0.5:
        raise ValueError(
            f"Unstable parameters: α·dt/dx² = {α*dt/dx**2:.3f} > 0.5. "
            "Reduce dt or increase dx."
        )

    x = np.linspace(0, L, Nx)
    u = initial_condition(x, cfg)

    # Apply Dirichlet boundary conditions
    u[0] = cfg["bc_left"]
    u[-1] = cfg["bc_right"]

    coeff = α * dt / dx ** 2
    for _ in range(Nt):
        u_new = u.copy()
        u_new[1:-1] = u[1:-1] + coeff * (u[2:] - 2 * u[1:-1] + u[:-2])
        # re‑apply BCs (useful if they are time‑dependent later)
        u_new[0] = cfg["bc_left"]
        u_new[-1] = cfg["bc_right"]
        u = u_new
    return x, u


def plot_result(x, u, out_path="results.png"):
    plt.figure(figsize=(6, 4))
    plt.plot(x, u, label="t = final")
    plt.xlabel("x")
    plt.ylabel("Temperature")
    plt.title("1D Heat Equation – Final State")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


def main():
    cfg = read_config()
    x, u = solve_heat(cfg)
    plot_result(x, u)
    print(f"Simulation finished – plot saved to {Path('results.png').resolve()}")


if __name__ == "__main__":
    main()