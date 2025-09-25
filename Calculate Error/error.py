# on_csv(filename, savepath): Interpolate algorithm error due to analyis in mm
# total_error(filename, savepath): Combine algorithm and camera error in mm


import pandas as pd
import numpy as np
from scipy.interpolate import griddata
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.animation as ani
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

# Define the depth and diameter values
depth_values = [5, 10, 15, 20, 25, 30, 35]
diameter_values = [40, 80, 120, 160, 200, 240]

# Read the CSV file into a DataFrame
depth_table = pd.read_csv("depth_error.csv", header=None)

# Set the column and row names
depth_table.columns = depth_values
depth_table.index = diameter_values

# Read the CSV file into a DataFrame
diameter_table = pd.read_csv("diameter_error.csv", header=None)

# Set the column and row names
diameter_table.columns = depth_values
diameter_table.index = diameter_values

# Read the CSV file into a DataFrame
volume_table = pd.read_csv("volume_error.csv", header=None)

# Set the column and row names
volume_table.columns = depth_values
volume_table.index = diameter_values

for depth in depth_values:
    for diameter in diameter_values:
        volume_table.loc[diameter,depth] = abs(volume_table.loc[diameter,depth]) / (4/3 * np.pi * diameter**2 * depth) * 100

plt.figure(figsize=(11,11))
plt.imshow(volume_table, cmap='summer', interpolation='none',aspect="auto", extent=[depth_values[0],depth_values[-1],diameter_values[-1],diameter_values[0]])

plt.title("Algorith Error (%) in crater volume")
plt.xlabel("Depth (mm)")
# plt.xticklabels(depth_values)
plt.ylabel("Diameter (mm)")
# plt.yticklabels(diameter_values)
plt.colorbar()
# plt.grid()
plt.show()

fig, ax = plt.subplots(figsize=(6, 6))


for diameter in diameter_values:
    colour = plt.cm.viridis(diameter / (diameter_values[-1] - 1) + 0.1)
    ax.plot(depth_values, volume_table.loc[diameter], label=diameter, color=colour)

# Add colorbar
norm = Normalize(vmin=min(diameter_values), vmax=max(diameter_values))
sm = ScalarMappable(cmap=plt.cm.viridis, norm=norm)
sm.set_array([])

# Specify the Axes for the colorbar
# cbar = plt.colorbar(sm, ax=ax, label="Diameter (mm)")
# cbar.set_ticks(diameter_values[::2])
# cbar.set_ticklabels(diameter_values[::2])

plt.title("Algorith Error in crater volume")
plt.xlabel("Depth (mm)")
plt.ylabel("Error (%)")
ax.legend(title="Diameter (mm)")
plt.grid()
plt.show()


def linear_interpolation(depth, diameter):
    # Create the grid of diameter and depth values
    grid_diameter, grid_depth = np.meshgrid(diameter_table.index, diameter_table.columns)

    # Flatten the grid and corresponding values
    points = np.column_stack((grid_diameter.ravel(), grid_depth.ravel()))
    values_depth = depth_table.values.ravel()
    values_diameter = diameter_table.values.ravel()
    values_volume = volume_table.values.ravel()

    # Perform linear interpolation for depth
    depth_error = griddata(points, values_depth, (diameter, depth), method='linear')

    # Perform linear interpolation for diameter
    diameter_error = griddata(points, values_diameter, (diameter, depth), method='linear')

    # Perform linear interpolation for volume
    volume_error = griddata(points, values_volume, (diameter, depth), method='linear')

    return abs(float(depth_error)), abs(float(diameter_error)), abs(float(volume_error))


def on_csv(filename,savepath):
    df = pd.read_csv(filename)
    df["Depth Error"] = ''
    df["Diameter Error"] = ''
    df["Volume Error"] = ''
    df["Ridge Height Error"] = ''
    for index, row in df.iterrows():
        dep = row["Depth (mm)"]
        dia = row["Diameter (mm)"]
        if dep < 5:
            dep = 5
        elif dep > 35:
            dep = 35
        if dia < 40:
            dia = 40
        elif dia > 240:
            dia = 240
        depth, diameter, volume = linear_interpolation(dep, dia)
        df.loc[index, "Depth Error"], df.loc[index, "Diameter Error"], df.loc[index, "Volume Error"] = depth, diameter, volume
        df.loc[index, "Ridge Height Error"] = depth
    df.to_csv(savepath, index=False)
    print("File Generated")

def total_error(filename, savepath):
    df = pd.read_csv(filename) # for analysis+error.csv
    df["Depth Total Error"] = ''
    df["Diameter Total Error"] = ''
    df["Volume Total Error"] = ''
    df["Ridge Height Total Error"] = ''
    for index, row in df.iterrows():
        dep = row["Depth (mm)"]
        dia = row["Diameter (mm)"]
        vol = row["Volume (mm^3)"]
        rh = row["Ridge Height (mm)"]
        dep_err = row["Depth Error"]
        dia_err = row["Diameter Error"]
        vol_err = row["Volume Error"]
        rh_err = row["Ridge Height Error"]

        delta_camera = 0.7 # Calculated value for Microsoft Azure Kinect DK

        delta_dep = delta_camera 
        delta_dia = 2*delta_camera
        delta_volume = (3*delta_dep/dep)*vol
        delta_rh = delta_camera

        df.loc[index,"Depth Total Error"] = np.sqrt(delta_dep**2 + dep_err**2)
        df.loc[index,"Diameter Total Error"] = np.sqrt(dia_err**2 + delta_dia**2)
        df.loc[index,"Volume Total Error"] = np.sqrt(vol_err**2 + delta_volume**2)
        df.loc[index,"Ridge Height Total Error"] = np.sqrt(delta_rh**2 + rh_err**2)

    # Reformatting the csv for matlab plots by adding units only referencing one total error
    df_save = df.copy(deep=True)
    df_save.drop(columns=['Depth Error', 'Diameter Error', 'Volume Error', 'Ridge Height Error'],  axis=1, inplace=True)
    df_save.rename(columns={"ID": "Filename","Depth Total Error" : "Depth Error (mm)", "Diameter Total Error" : "Diameter Error (mm)", "Volume Total Error" : "Volume Error (mm^3)", "Ridge Height Total Error" : "Ridge Height Error (mm)"}, inplace=True)

    # For user to fill out manually
    df_save['Date'] = ''
    df_save['ID'] = ''
    df_save['Chamber Pressure (Torr)'] = ''
    df_save['Nozzle Height (h/D)'] = ''
    df_save['Flow Rate (g/s)'] = ''
    df_save['Folder Index'] = ''
    
    df_save.to_csv(savepath, index=False)
    print("File Generated")
    return

# # Generate algorithm error for each instance
# file = "../Process Crater/Results/analysis.csv"
# savepath = "../Process Crater/Results/algo_errors.csv"
# on_csv(file, savepath)
# ############################################

# # Combined algorithm error and camera error for each instance
# file = "../Process Crater/Results/algo_errors.csv"
# savepath = "../Process Crater/Results/final.csv"
# total_error(file, savepath)
# #############################################
