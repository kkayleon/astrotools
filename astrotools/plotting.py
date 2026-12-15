# Plotting

from unicodedata import name

from astrotools.constants import r_Earth
from astrotools.epoch import latLongECEF
from astrotools.dynamics.cr3bp import pi1, pi2
from astrotools.points import l_points
import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
cos, sin, sqrt = np.cos, np.sin, np.sqrt

# Ground track of satellite (Earth-Centered Earth-Fixed RF)
def groundTrack(traj, theta_G):
    # For R2BP only
    lat, long = latLongECEF(traj, theta_G)

    # Wrapping from 180deg -> -180deg
    long_plot = long.copy()
    wrap = np.abs(np.diff(long_plot)) > 180
    long_plot[1:][wrap] = np.nan

    fig, ax = plt.subplots(figsize=(14,7))

    # Mercator projection background (Reference [4])
    try: 
        img = plt.imread('earth.jpg')
        ax.imshow(img, extent=[-180, 180, -90, 90], aspect='auto', zorder=0)
    except:
        print(f"earth.jpg not found. Proceeding with plotting without background.")

    ax.plot(long_plot, lat, linewidth=1.0, c='yellow')

    ax.scatter(long_plot[0], lat[0], color='green', s=50, zorder=5, label='Start')
    ax.scatter(long_plot[-1], lat[-1], color='red', s=50, zorder=5, label='End')

    ax.set_xlabel('Longitude [deg]')
    ax.set_ylabel('Latitude [deg]')
    ax.set_title('Ground Track of Satellite')
    ax.set_xlim(-180, 180)
    ax.set_ylim(-90, 90)
    ax.grid(True)
    ax.legend()


# Circular restricted 3 body trajectory plot in orbital plane (z=0)
libration_points = l_points()
def cr3bp_orbit2d(traj, bounds=[-1.5, 1.5, -1.2, 1.2]):
    fig, ax = plt.subplots(figsize=(14, 7))
    names = ['L1', 'L2', 'L3', 'L4', 'L5']
    colors = ['red', 'red', 'red', 'green', 'green']
    for i, (name, color) in enumerate(zip(names, colors)):
        ax.scatter(libration_points[i][0], libration_points[i][1], color=color, s=50, zorder=5)
        ax.annotate(name, (libration_points[i][0], libration_points[i][1]), textcoords="offset points", xytext=(5,5))
    ax.scatter(-pi2, 0, color='blue', s=100, zorder=5, label='Earth')
    ax.scatter(pi1, 0, color='gray', s=30, zorder=5, label='Moon')
    ax.plot(traj[:,0], traj[:,1], label='Trajectory')
    ax.legend()
    ax.set_xlabel('x (non-dim)')
    ax.set_ylabel('y (non-dim)')
    ax.set_title('Trajectory in the Barycentered-Rotating Reference Frame')
    ax.set_xlim(bounds[0], bounds[1])
    ax.set_ylim(bounds[2], bounds[3])
    ax.grid(True)

# 3-dimension plot for CR3BP orbits
def cr3bp_orbit_3d(traj, bounds_xy=[-1.5, 1.5, -1.2, 1.2], bounds_z=[-0.3, 0.3]):
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection='3d')

    x, y, z = traj[:,0], traj[:,1], traj[:,2]

    # Trajectory
    ax.plot(x, y, z, linewidth=1.2, color='tab:blue', label='Trajectory')
    ax.scatter(x[0], y[0], z[0], color='black', marker='D', s=40, label='Initial')

    # Earth / Moon
    ax.scatter(-pi2, 0, 0, color='blue', s=100, label='Earth')
    ax.scatter(pi1, 0, 0, color='gray', s=30, label='Moon')

    # Libration points (z=0 plane)
    names = ['L1', 'L2', 'L3', 'L4', 'L5']
    colors = ['red', 'red', 'red', 'green', 'green']
    for i, (name, color) in enumerate(zip(names, colors)):
        px, py, pz = libration_points[i]
        ax.scatter(px, py, pz, color=color, s=50, axlim_clip=True)
        ax.text(px, py, pz, name, axlim_clip=True)

    # Labels, limits, aspect
    ax.set_xlabel('x (non-dim)')
    ax.set_ylabel('y (non-dim)')
    ax.set_zlabel('z (non-dim)')
    ax.set_xlim(bounds_xy[0], bounds_xy[1])
    ax.set_ylim(bounds_xy[2], bounds_xy[3])
    ax.set_zlim(bounds_z[0], bounds_z[1])
    ax.set_box_aspect([1,1,1])  # matplotlib >=3.3, keeps axes visually proportional
    ax.legend(loc='upper right', fontsize=8)
    ax.set_title('CR3BP Orbit 3D View')

    return fig, ax

# 3-view plot for nonplanar CR3BP orbits
def cr3bp_orbit_3view(traj, bounds_xy=[-1.5, 1.5, -1.2, 1.2], bounds_z=[-0.3, 0.3]):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    names = ['L1', 'L2', 'L3', 'L4', 'L5']
    colors = ['red', 'red', 'red', 'green', 'green']

    x, y, z = traj[:,0], traj[:,1], traj[:,2]

    panels = [
        (axes[0], x, y, 'x (non-dim)', 'y (non-dim)', bounds_xy[0:2], bounds_xy[2:4]),
        (axes[1], y, z, 'y (non-dim)', 'z (non-dim)', bounds_xy[2:4], bounds_z),
        (axes[2], x, z, 'x (non-dim)', 'z (non-dim)', bounds_xy[0:2], bounds_z),
    ]

    for ax, u, v, xlabel, ylabel, xlim, ylim in panels:
        ax.plot(u, v, linewidth=1.2, color='tab:blue', label='Trajectory')
        ax.scatter(u[0], v[0], color='black', marker='D', s=40, zorder=5, label='Initial')
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.grid(True)
        ax.set_aspect('equal', adjustable='box')

    # Earth/Moon 
    axes[0].scatter(-pi2, 0, color='blue', s=100, zorder=5, label='Earth')
    axes[0].scatter(pi1, 0, color='gray', s=30, zorder=5, label='Moon')
    axes[1].scatter(0, 0, color='gray', s=30, zorder=5, label='Moon')
    axes[2].scatter(-pi2, 0, color='blue', s=100, zorder=5)
    axes[2].scatter(pi1, 0, color='gray', s=30, zorder=5)

    # Libration points only meaningful in XY plane (z=0)
    for i, (name, color) in enumerate(zip(names, colors)):
        axes[0].scatter(libration_points[i][0], libration_points[i][1], color=color, s=50, zorder=5)
        axes[0].annotate(name, (libration_points[i][0], libration_points[i][1]), textcoords="offset points", xytext=(5,5))

    axes[0].legend(loc='upper right', fontsize=8)
    fig.suptitle('CR3BP Orbit — 3-View Projection')
    fig.tight_layout()
    
    return fig, axes
