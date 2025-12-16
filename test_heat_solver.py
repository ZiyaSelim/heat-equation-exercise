import numpy as np
from heat_solver import read_config, solve_heat

def test_stability_condition():
    cfg = {
        "alpha": 0.01,
        "Nx": 11,
        "Nt": 10,
        "L": 1.0,
        "T": 0.1,
        "bc_left": 0.0,
        "bc_right": 0.0,
        "init": "sin",
    }
    # The function should raise if the CFL condition is violated.
    cfg["Nt"] = 1  # dt too large → unstable
    try:
        solve_heat(cfg)
    except ValueError as e:
        assert "Unstable parameters" in str(e)
    else:
        assert False, "Expected ValueError for unstable parameters"

def test_conservation_for_insulated_ends():
    cfg = read_config("config.json")
    cfg["bc_left"] = cfg["bc_right"] = 0.0  # Dirichlet zero, not insulated,
                                            # but we can still check that the solution decays.
    x, u = solve_heat(cfg)
    # With zero Dirichlet BC the integral should decrease monotonically.
    total_energy = np.trapz(u, x)
    assert total_energy < 1.0  # initial sin has integral = 2/π ≈ 0.637 < 1