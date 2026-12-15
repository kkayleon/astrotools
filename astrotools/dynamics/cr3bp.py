# Circular Restricted Three-Body Problem (CR3BP) dynamics

from astrotools.constants import pi1, pi2
import numpy as np
cos, sin, sqrt = np.cos, np.sin, np.sqrt

# Distance from the spacecraft to each primary. The mass ratio is m2 / (m1 + m2).
def r1r2(r, *, mass_ratio=pi2):
    primary_ratio = 1.0 - mass_ratio
    r1 = sqrt((r[0] + mass_ratio)**2 + r[1]**2 + r[2]**2)
    r2 = sqrt((r[0] - primary_ratio)**2 + r[1]**2 + r[2]**2)
    return r1, r2

# Non-dimensionalized EoM in rotating frame
def acceleration(r, v, *, mass_ratio=pi2):
    r1, r2 = r1r2(r, mass_ratio=mass_ratio)
    primary_gravity = (1.0 - mass_ratio) / r1**3
    secondary_gravity = mass_ratio / r2**3

    # Equations of motion
    ax = 2*v[1] + (1 - primary_gravity - secondary_gravity)*r[0]
    ax += (1.0 - mass_ratio)*secondary_gravity - mass_ratio*primary_gravity
    ay = -2*v[0] + (1 - primary_gravity - secondary_gravity)*r[1]
    az = -(primary_gravity + secondary_gravity)*r[2]

    return np.array([ax, ay, az])

# Jacobi constant
def jacobi_constant(r, v, *, mass_ratio=pi2):
    r1, r2 = r1r2(r, mass_ratio=mass_ratio)
    
    # Pseudo-potential 
    U_pseudo = 0.5*(r[0]**2 + r[1]**2) + ((1.0 - mass_ratio)/r1 + mass_ratio/r2)

    return 2*U_pseudo - np.dot(v, v)
