# Constants

import numpy as np

# General constants
G = 6.67430E-20             # [km^3/kg/s^2]
day = 86400.0               # [s]

# Earth 
mu_Earth = 398600.435507    # [km^3/s^2]
J2_Earth = 1.08263E-3       # []
r_Earth = 6378.1366         # [km]

# Moon
mu_Moon = 4902.800066       # [km^3/s^2]
r_Moon = 1737.1             # [km]


# Earth-Moon CR3BP characteristic units and conversions
mu1, mu2 = mu_Earth, mu_Moon
r12 = 389703                 # [km] Earth-Moon distance (characteristic length)
mu = mu1 + mu2               # [km^3/s^2] Characteristic gravitational parameter
pi1 = mu1/mu                 # [] Mass ratios
pi2 = 1.215058560962404E-2

L_star = r12                        # [km] characteristic length
T_star = 382981                     # [s] characteristic time (1/mean motion)
V_star = L_star / T_star            # [km/s] characteristic velocity

# Seconds to days
def t_to_days(t_nd):
    return np.asarray(t_nd) * T_star / day

# Days to seconds
def days_to_t(days):
    return np.asarray(days) * day / T_star

# Non-dimensional to dimensional 
def state_to_dimensional(state):
    # [] to [km, km/s]
    s = np.asarray(state, dtype=float)
    return np.concatenate([s[:3] * L_star, s[3:6] * V_star])

# Synodic frame to Moon-centered frame
def moon_centered_rotating(state):
    # Rotating axes so velocity is still the rotating-frame velocity
    s = state_to_dimensional(state)
    s[0] -= pi1 * L_star
    return s

# Nondimensional deltaV to dimensional
def dv_to_ms(dv_nd):
    # [] to [m/s]
    return np.asarray(dv_nd) * V_star * 1000.0
