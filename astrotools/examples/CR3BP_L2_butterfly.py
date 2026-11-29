# Example: L2 Butterfly orbit example 

from astrotools.stability import single_shoot_halo, propagate_stm
from astrotools.plotting import cr3bp_orbit_3view, cr3bp_orbit_3d
from astrotools.dynamics.cr3bp import jacobi_constant
from astrotools.constants import r12
import numpy as np
import matplotlib.pyplot as plt

# Initial Conditions (L2 butterfly)
r0 = np.array([0.90454, 0.0, 0.14388])
v0 = np.array([0.0, -0.049802, 0.0])
state0 = np.concatenate([r0, v0])

# Direction (consider vy sign and how where it approaches y=0 from)
dir = 1 

# Single shoot method call
state0_corr, statef, Phi_T, k, tf = single_shoot_halo(state0, dir, 7)
if state0_corr is None:
    print("Newton's method did not converge for the initial condition")
else:
    print(f"Converged in {k} iterations")
    print(f"Corrected initial state: {state0_corr}")

    # Define step/step sizes
    n = 2000
    dt = 2*tf/n

    # Full trajectory propagation
    traj, __ = propagate_stm(state0_corr[:3], state0_corr[3:], n, dt)

    # 3-view plot
    cr3bp_orbit_3view(traj, bounds_xy=[0.8, 1.2, -0.2, 0.2], bounds_z=[-0.2, 0.2])

    # 3D plot
    cr3bp_orbit_3d(traj, bounds_xy=[0.8, 1.2, -0.2, 0.2], bounds_z=[-0.2, 0.2])

# Dimensionalization
state0_corr_d = state0_corr * r12
print(f"Dimensionalized corrected initial state: {state0_corr_d}")

# Jacobi constant conservation check
C_i = jacobi_constant(state0_corr[:3], state0_corr[3:])
C_f = jacobi_constant(statef[:3], statef[3:])
print(f"Jacobi constant: {C_i:.6f}")
print(f"Jacobi constant difference: {abs(C_i - C_f):.8e}")

plt.show()