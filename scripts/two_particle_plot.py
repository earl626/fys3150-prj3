
#
# NOTE: For the time being you have to toggle enable_coulomb
#       on or off to plot with or without coulomb
#

import os
import numpy as np
import matplotlib.pyplot as plt

#
# Enable or disable coulomb
#

enable_coulomb = False

if enable_coulomb:
    file_path = "output/two_particles_with_coulomb.csv"
else:
    file_path = "output/two_particles_without_coulomb.csv"

#
# Get the input file
#
    
if not os.path.isfile(file_path):
    file_path = "../" + file_path

while not os.path.isfile(file_path):
    file_path = input("Please enter the file path: ")

#
# Read input file
#

data = np.loadtxt(file_path, delimiter=",", skiprows=1)

#
# Extract Columns
#

t       = data[:, 0]
r1_x    = data[:, 1]
r1_y    = data[:, 2]
r1_z    = data[:, 3]
r2_x    = data[:, 4]
r2_y    = data[:, 5]
r2_z    = data[:, 6]
v1_x    = data[:, 7]
v1_y    = data[:, 8]
v1_z    = data[:, 9]
v2_x    = data[:, 10]
v2_y    = data[:, 11]
v2_z    = data[:, 12]

plt.figure(figsize=(7, 7))

#
# Plot XY trajectories
#

plt.plot(r1_x, r1_y, color="blue", label="Particle 1")
plt.scatter(r1_x[0], r1_y[0], color="blue", marker="o", s=40, label="Start P1")
plt.scatter(r1_x[-1], r1_y[-1], color="blue", marker="x", s=40, label="End P1")

plt.plot(r2_x, r2_y, color="red", label="Particle 2")
plt.scatter(r2_x[0], r2_y[0], color="red", marker="o", s=40, label="Start P2")
plt.scatter(r2_x[-1], r2_y[-1], color="red", marker="x", s=40, label="End P2")

#
# Formatting
#

plt.xlabel(r"x position [$\mu$m]")
plt.ylabel(r"y position [$\mu$m]")

if enable_coulomb:
    title = "Particle Motion in the XY Plane (with interaction)"
else:
    title = "Particle Motion in the XY Plane (without interaction)"

plt.title(title)
plt.legend()
plt.axis("equal") # keep aspect ratio square
plt.grid(True)
plt.tight_layout()

#
# Write or display plot
#

base, _ = os.path.splitext(file_path)
file_path = base + ".pdf"
plt.savefig(file_path)
plt.show()

#####################################################################################################

#
# Phase Space Plots
#

fig, axs = plt.subplots(2, 1, figsize=(10, 8))

# Phase space: (x, v_x)
axs[0].plot(r1_x, v1_x, label="Particle 1")
axs[0].plot(r2_x, v2_x, label="Particle 2", color="orange")

# Start and end markers for Particle 1
axs[0].scatter(r1_x[0], v1_x[0], color="blue", marker="o", s=40, label="Start P1")
axs[0].scatter(r1_x[-1], v1_x[-1], color="blue", marker="x", s=40, label="End P1")

# Start and end markers for Particle 2
axs[0].scatter(r2_x[0], v2_x[0], color="orange", marker="o", s=40, label="Start P2")
axs[0].scatter(r2_x[-1], v2_x[-1], color="orange", marker="x", s=40, label="End P2")

axs[0].set_xlabel("x [$\\mu$m]")
axs[0].set_ylabel("v_x [$\\mu$m/$\\mu$s]")
axs[0].set_title("Phase space: (x, v_x)")
axs[0].set_aspect('equal')
axs[0].legend()

# Phase space: (z, v_z)
axs[1].plot(r1_z, v1_z, label="Particle 1")
axs[1].plot(r2_z, v2_z, label="Particle 2", color="orange")

# Start and end markers for Particle 1
axs[1].scatter(r1_z[0], v1_z[0], color="blue", marker="o", s=40, label="Start P1")
axs[1].scatter(r1_z[-1], v1_z[-1], color="blue", marker="x", s=40, label="End P1")

# Start and end markers for Particle 2
axs[1].scatter(r2_z[0], v2_z[0], color="orange", marker="o", s=40, label="Start P2")
axs[1].scatter(r2_z[-1], v2_z[-1], color="orange", marker="x", s=40, label="End P2")

axs[1].set_xlabel("z [$\\mu$m]")
axs[1].set_ylabel("v_z [$\\mu$m/$\\mu$s]")
axs[1].set_title("Phase space: (z, v_z)")
axs[1].set_aspect('equal')
axs[1].legend()

plt.tight_layout()

base, _ = os.path.splitext(file_path)
file_path = base + "_phase_space.pdf"
plt.savefig(file_path)
plt.show()
