# astrotools

A Python toolkit for astrodynamics — orbital propagation, coordinate transformations, and circular restricted three-body problem (CR3BP) analysis.

> **Status:** Work in progress. APIs and module layout may change.

---

## Table of contents

- [Features](#features)
- [Installation](#installation)
- [Project structure](#project-structure)
- [Examples](#examples)
  - [QZSS Tundra orbit](#qzss-tundra-orbit)
  - [CR3BP L2 Southern Butterfly Orbit](#cr3bp-l2-southern-butterfly-orbit)
  - [CR3BP 3:1 Resonant Orbit](#cr3bp-31-resonant-orbit)
  - [CR3BP L1 halo orbit (single shooting)](#cr3bp-l1-halo-orbit-single-shooting)
- [Roadmap](#roadmap)
- [References](#references)

---

## Features

- **Two-body propagation (R2BP)**, with optional J2 perturbation
- **CR3BP dynamics** — equations of motion, Jacobi constant, Lagrange/libration points
- **Numerical integrators** — 4th-order Yoshida symplectic, Dormand-Prince 8(5,3) (DOP853)
- **Differential correction** — state transition matrix (STM) propagation and planar/halo single-shooting
- **Epoch & frame utilities** — Julian date, Greenwich sidereal time, ECI → ECEF transforms
- **Plotting** — ground tracks, CR3BP rotating-frame trajectories, and 3-view (XY/YZ/XZ) projections for non-planar orbits

---

## Installation

```bash
git clone https://github.com/kkayleon/astrotools.git
cd astrotools
pip install -e .
```

Dependencies: `numpy`, `scipy`, `matplotlib`

---

## Project structure

```
astrotools/
├── constants.py                         # Physical/gravitational constants (Earth, Moon)
├── epoch.py                             # Julian date, GST, ECI->ECEF
├── plotting.py                          # Ground track & CR3BP orbit plots
├── points.py                            # Lagrange/libration point solver
├── stability.py                         # STM propagation, planar/halo single-shooting correction
├── dynamics/
│   ├── twobody.py                       # 2BP acceleration, orbital elements <-> state vector
│   ├── j2.py                            # 2BP + J2 perturbation
│   └── cr3bp.py                         # CR3BP acceleration, Jacobi constant
├── integrators/
│   ├── yoshida4.py                      # Symplectic integrator
│   └── dopr853.py                       # DOP853 (via scipy)
├── trajectory/
│   ├── trajectory.py                    # R2BP propagation wrapper
│   └── cr3bp_trajectory.py              # CR3BP propagation wrapper
└── examples/
    ├── R2BP_leo_sso.py                  # LEO sun-synchronous orbit + ground track
    ├── R2BP_molniya.py                  # Molniya orbit + ground track
    ├── R2BP_qzss_tundra.py              # QZSS Tundra orbit + ground track
    ├── CR3BP_2to1_resonant.py           # 2:1 resonant orbit
    ├── CR3BP_3to1_resonant.py           # 3:1 resonant orbit
    ├── CR3BP_L2_southern_butterfly.py  # JPL Earth–Moon southern butterfly orbit
    ├── CR3BP_L1_lyapunov.py             # L1 Lyapunov orbit
    ├── CR3BP_shooting_L1_lyapunov.py    # Single-shooting correction for L1 Lyapunov orbit
    └── CR3BP_shooting_halo.py           # Single-shooting correction for an L1 halo orbit
```

---

## Examples

### QZSS Tundra orbit

The [QZSS Tundra example](astrotools/examples/R2BP_qzss_tundra.py) propagates a two-body orbit with the fourth-order Yoshida integrator and plots its ground track.

![QZSS Tundra Ground Track](figures/qzss_tundra.png)

### CR3BP L2 Southern Butterfly Orbit

The [southern butterfly example](astrotools/examples/CR3BP_L2_southern_butterfly.py) uses DOP853 to propagate the Earth–Moon L2 southern butterfly orbit from the JPL Three-Body Periodic Orbits catalog [6] over one period (11.33393 TU). The initial state matches the southern-branch export. Across all 1,502 timestamps in the export, the maximum position difference was `3.13e-11 LU` and the maximum velocity difference was `2.33e-11 LU/TU`.

```text
Jacobi constant (JPL Database):            2.7866655100182500
Jacobi constant (initial):                 2.7866655100182514
Maximum Jacobi drift from initial state:   4.308e-14
Maximum Jacobi difference from JPL result: 4.441e-14
```

![Earth–Moon southern butterfly orbit in 3D](figures/southern_butterfly_3d.png)

![Southern butterfly orbit projected onto the XY, YZ, and XZ planes](figures/southern_butterfly_3view.png)

### CR3BP 3:1 Resonant Orbit

The [3:1 resonant orbit example](astrotools/examples/CR3BP_3to1_resonant.py) propagates initial conditions from Appendix B, Table B3 of [3]. Its rotating-frame plot shows all five libration points.

![3:1 resonant orbit and all five Earth?Moon libration points](figures/3to1_resonant.png)

### CR3BP L1 halo orbit (single shooting)

The [L1 halo example](astrotools/examples/CR3BP_shooting_halo.py) adjusts the initial position and velocity to find a periodic orbit using event-based single shooting [5]. The example converged in three iterations and plots the corrected orbit in the XY, YZ, and XZ planes.

![L1 Halo Orbit ? single-shooting correction, 3-view projection](figures/shooting_halo.png)

Browse [all runnable examples](astrotools/examples/).

---

## Roadmap

- [ ] Patched-conic / transfer trajectory tools

---

## References

[1] Koon, W.S., Lo, M.W., Marsden, J.E., Ross, S.D. (2011). *Dynamical Systems, the Three-Body Problem and Space Mission Design*. https://www.cds.caltech.edu/~marsden/volume/missiondesign/KoLoMaRo_DMissionBook_2011-04-25.pdf

[2] Curtis, H.D. (2021). *Orbital Mechanics for Engineering Students*. 4th ed. Butterworth-Heinemann.

[3] Patel, M., Shimane, Y., Lee, H.W., Ho, K. (2023). *Cislunar Satellite Constellation Design Via Integer Linear Programming*. https://arxiv.org/abs/2311.10252

[4] Yoshida, H. (1990). "Construction of higher order symplectic integrators." *Physics Letters A*, 150(5–7), 262–268.

[5] Fujiwara, M., & Ozaki, N. (2026). *Stochastic Differential Dynamic Programming for Trajectory Optimization under Partial Observability*. arXiv:2605.07529. https://arxiv.org/abs/2605.07529

[6] NASA Jet Propulsion Laboratory, Solar System Dynamics. [Three-Body Periodic Orbits](https://ssd.jpl.nasa.gov/tools/periodic_orbits.html).
