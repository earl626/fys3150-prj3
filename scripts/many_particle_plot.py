
import os
import numpy as np
import matplotlib.pyplot as plt

#
# Set the file_name to the name of the input file (without the number and extention)
#

name1 = "resonance_scan_"
name2 = "resonance_zoom_without_coulomb_"
name3 = "resonance_zoom_with_coulomb_"

file_name = name3

#
# Get path to the input files
#

folder_path = "output/"
if not os.path.isdir(folder_path):
    folder_path = "../" + folder_path

while not os.path.isdir(folder_path):
    folder_path = input("Please enter the path to the folder containing the input files: ")

#
# Get the name of the three files we're after
#

files = [(folder_path + f) for f in os.listdir(folder_path) if f.startswith(file_name)]

file1 = files[0]
file2 = files[1]
file3 = files[2]

#
# Read in the data from the files
#
    
data01 = np.loadtxt(file1, delimiter=",", skiprows=1)
freq01 = data01[:, 0]
frac01 = data01[:, 1]

data04 = np.loadtxt(file2, delimiter=",", skiprows=1)
freq04 = data04[:, 0]
frac04 = data04[:, 1]

data07 = np.loadtxt(file3, delimiter=",", skiprows=1)
freq07 = data07[:, 0]
frac07 = data07[:, 1]

#
# Plot the data
#

plt.figure(figsize=(8,6))

plt.plot(freq01, frac01, label="f = 0.1", lw=2, linestyle="-")
plt.plot(freq04, frac04, label="f = 0.4", lw=2, linestyle="--")
plt.plot(freq07, frac07, label="f = 0.7", lw=2, linestyle=":")

plt.xlabel("Applied angular frequency")
plt.ylabel("Fraction of particles still trapped after 500 microseconds")
plt.title("Resonance scan of Penning trap (100 Ca+ ions, With Coulomb)")
plt.legend()
plt.grid(True)
plt.ylim(0,1.05)

output_name = folder_path + file_name + ".pdf"
plt.savefig(output_name)
plt.show()
