# Crater Analysis

The purpose of this project is to provide meaningful analysis of craters in Plume Surface Interactions. The primary requirement is an interpretable 'stl' file. 

The program provides the depth, diameter, volume, ridge height and slices of the crater as well as a 3D topographical heat map of the crater. 

## Installation

Use the package manager [pip](https://pip.pypa.io/en/stable/) to install the following package which are required for this project.

```bash
pip install trimesh
pip install numpy-stl
pip install numpy
```

In addition to python and these modules, MATLAB is required for the data visualization segment. 

## Usage

The program can analyze a set and individual craters and provide. Save each The procedure to analyze a set is described below:

### Vital Info
- Save each "stl" file in the following naming convention for proper use of the program: "YYYY_MM_DD_{Chamber Pressure}Torr_h{Nozzle Height}_{Flow Rate}gs.stl". For example: "2022_10_25_6Torr_h15_860gs.stl" where (Chamber Pressure = 6 Torr), (Nozzle Height = 15 h/D), and (Flow Rate = 8.6 g/s) AND "2022_11_01_50mTorr_h10_032gs.stl" where (Chamber Pressure = 50 mTorr), (Nozzle Height = 10 h/D), and (Flow Rate = 0.32 g/s).

### **Process Crater**
Start with this folder. In the directory, there are three folders (**Processed**, **Raw** and **Results**) and two files of interest (*main.py* and *process_crater.py*). The procedure in as follows:

- Insert all the crater "stl" files in **Raw**
- Run *process_crater.py*. This will standardize the 3D meshes into the same reference frame to allow for consistent analysis and save these into **Processed**
- Finally, run *main.py*. This file will run the analysis on each crater and save the corresponding crater data and slices into a folder with the same as the crater in **Results**. There will also be one "csv" file with all the data saved in **Results**
- If you have to restart *main.py* because the run was interrupted, when rerun the program will skip already analyze craters but *analysis.csv* will be partially. In order to complete *analysis.csv* with all data, run *txt_to_csv.py*.

### **Calculate Error**
Proceed this folder in the root directory in order to obtain a final "csv" file with all the crater data and the error in each data point. Run *error.py* which will save two "csv"'s: "Process Crater/Results/algo_error.csv" and "Process Crater/Results/final.csv". *algo_error.csv* is an intermediary file while *final.csv* is the output "csv". Open *final.csv* and then fill out the empty columns with the test conditions at each data point.

### ***Generate Figures***
In order to generate and save figures of plots and X-slice graphs, run *generate.m* and *cross_sections_automatic.m* in MATLAB.

## Implementation

These programs use helper functions in order to analyze the crater. Read "helper_functions.py" as well as [Trimesh documentation](https://trimsh.org/index.html) for in-depth understanding of the code. Some more details of this program have been published in Scitech 2024: https://doi.org/10.2514/6.2024-1979