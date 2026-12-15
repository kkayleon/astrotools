# Example: Southern butterfly orbit
# JPL Three-Body Periodic Orbits Database: https://ssd.jpl.nasa.gov/tbp/periodic.html
# System: Earth-Moon, Orbit Type: Southern Butterfly, ID: 54

from astrotools.trajectory import cr3bp_trajectory
from astrotools.plotting import cr3bp_orbit_3view, cr3bp_orbit_3d
from astrotools.dynamics.cr3bp import jacobi_constant
import numpy as np
import matplotlib.pyplot as plt

# Initial conditions
r0 = np.array([9.6852653642554087E-1, -2.1563324125807781E-23, -4.6230010224106094E-1])
v0 = np.array([5.8808278354084494E-15, -1.6184486927197775E-1, 2.3638313405528143E-12])
T = 1.1333928636951818E+1
jacobi_constant_given = 2.7866655100182500

# Trajectory propagation
state0 = np.concatenate([r0, v0])
n = 1000
dt = T/n
trajectory = cr3bp_trajectory.trajectory(r0, v0, n, dt, rtol=3e-14, atol=1e-16)
jacobi_constants = np.array([jacobi_constant(state[:3], state[3:6]) for state in trajectory])

# 3-view plot
cr3bp_orbit_3view(trajectory, bounds_xy=[0.75, 1.20, -0.30, 0.30], bounds_z=[-0.50, 0.50])

# 3D plot
cr3bp_orbit_3d(trajectory, bounds_xy=[0.75, 1.20, -0.30, 0.30], bounds_z=[-0.50, 0.50])

# Jacobi constant along trajectory
print(f"-----------------------------------------------------------------")
print(f"Jacobi constant (JPL Database):            {jacobi_constant_given:.16f}")
print(f"Jacobi constant (initial):                 {jacobi_constants[0]:.16f}")
print(f"Maximum Jacobi drift from initial state:   {np.max(np.abs(jacobi_constants - jacobi_constants[0])):.3e}")
print(f"Maximum Jacobi difference from JPL result: {np.max(np.abs(jacobi_constants - jacobi_constant_given)):.3e}")
print(f"-----------------------------------------------------------------"), print(f"")
plt.show()
