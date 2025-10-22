
import os
import numpy as np
import matplotlib.pyplot as plt

file_path = "output/single_particle_z.csv"
if not os.path.isfile(file_path):
    file_path = "../output/single_particle_z.csv"

while not os.path.isfile(file_path):
    file_path = input("Please enter the file path: ")

data = np.loadtxt(file_path, delimiter=",", skiprows=1)
t = data[:, 0] # MUs
z = data[:, 1] # MUm

plt.figure()
line, = plt.plot(t, z, linewidth=1.5, label=r"Particle 1")

# Mark start and end points
c = line.get_color()
plt.scatter(t[0], z[0], s=60, zorder=3, color=c)
plt.scatter(t[-1], z[-1], s=60, marker="*", zorder=3, color=c)

plt.xlabel(r"time $t$ [$\mu$s]")
plt.ylabel(r"$z$ [$\mu$m]")
plt.title("Single Ca$^+$ in Penning trap: $z(t)$")
plt.grid(True, alpha=0.3)
plt.legend(loc="upper right")
plt.tight_layout()

base, _ = os.path.splitext(file_path)
file_path = base + ".pdf"
plt.savefig(file_path)
plt.show()
