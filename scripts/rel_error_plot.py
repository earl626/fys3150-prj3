
import os
import numpy as np
import matplotlib.pyplot as plt

#
# Get path to the input files
#

file_path = "output/single_particle_analytical_rel_error_4000.csv"
if not os.path.isfile(file_path):
    file_path = "../" + file_path

while not os.path.isfile(file_path):
    file_path = input("Please enter the file path: ")

#
# Get the name of the four files we're after
#

dot_index = file_path.rfind(".") # last dot
underscore_index = file_path.rfind("_", 0, dot_index) # last underscore before that
file1 = file_path[:underscore_index+1] + str(4000) + ".csv"
file2 = file_path[:underscore_index+1] + str(8000) + ".csv"
file3 = file_path[:underscore_index+1] + str(16000) + ".csv"
file4 = file_path[:underscore_index+1] + str(32000) + ".csv"

#
# Read in the data from the files
#
    
data = np.loadtxt(file1, delimiter=",", skiprows=1)
t_4000 = data[:, 0]
fe_4000 = data[:, 1]
rk4_4000 = data[:, 2]

data = np.loadtxt(file2, delimiter=",", skiprows=1)
t_8000 = data[:, 0]
fe_8000 = data[:, 1]
rk4_8000 = data[:, 2]

data = np.loadtxt(file3, delimiter=",", skiprows=1)
t_16000 = data[:, 0]
fe_16000 = data[:, 1]
rk4_16000 = data[:, 2]

data = np.loadtxt(file4, delimiter=",", skiprows=1)
t_32000 = data[:, 0]
fe_32000 = data[:, 1]
rk4_32000 = data[:, 2]

#
# Create a figure with 2 subplots side by side
#

fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)

#
# Left subplot: RK4
#
axes[0].plot(t_4000, rk4_4000, linewidth=1.5, label="RK4 (4000)")
axes[0].plot(t_8000, rk4_8000, linewidth=1.5, label="RK4 (8000)")
axes[0].plot(t_16000, rk4_16000, linewidth=1.5, label="RK4 (16000)")
axes[0].plot(t_32000, rk4_32000, linewidth=1.5, label="RK4 (32000)")

axes[0].set_xlabel("Time")
axes[0].set_ylabel("Relative Error")
axes[0].set_yscale("log")
axes[0].set_title("RK4 error comparison")
axes[0].grid(True, alpha=0.3)
axes[0].legend(loc="upper right")

#
# Right subplot: Forward Euler
#
axes[1].plot(t_4000, fe_4000, linewidth=1.5, label="FE (4000)")
axes[1].plot(t_8000, fe_8000, linewidth=1.5, label="FE (8000)")
axes[1].plot(t_16000, fe_16000, linewidth=1.5, label="FE (16000)")
axes[1].plot(t_32000, fe_32000, linewidth=1.5, label="FE (32000)")

axes[1].set_xlabel("Time")
axes[1].set_yscale("log")
axes[1].set_title("Forward Euler error comparison")
axes[1].grid(True, alpha=0.3)
axes[1].legend(loc="upper right")

plt.tight_layout()

slash_index = file_path.rfind("/", 0, dot_index) # last slash before last dot
file_path = file_path[:slash_index+1] + "relative_error.pdf"
plt.savefig(file_path)
plt.show()
