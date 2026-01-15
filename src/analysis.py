# ------------------------------ IMPORTS ------------------------------ #

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from scipy import interpolate

# ------------------------------ DEFINITIONS ------------------------------ #

L = 1.0  # replace with length of the nanowire
A = 1.0  # replace with Area of the nanowire
h = 1.0  # replace with thickness of the silicone oxide layer
r = 1.0  # replace with radius of the nanowire
N_nw = 1.0 # replace with number of nanowires
V_gs = 1.0  # replace with your value MAYBE NO NEED
eps_0 = 1.0  # replace with  void dielectric constant
eps_ox = 1.0  # replace with dielectric constant of the oxide
C_i = 1.0  # replace with simulated capacitance
C_1 = 2*np.pi*eps_ox*eps_0*L/(np.log(2*h/r))
C_2 = 2*np.pi*eps_ox*eps_0*L/(np.log((r+h)/r))
C_3 = 2*np.pi*eps_ox*eps_0*L/(np.log(2*(r+h)/r))
Vol_d = A*L # replace with volume 

colors = [cm.RdYlBu(x) for x in np.linspace(1, 0, 11)]

# ------------------------------ DATA LOADING AND RESHAPING ------------------------------ #

# Load your data into a pandas DataFrame
rows_to_skip = list(range(7)) + [8, 9]
df_4point = pd.read_csv('200723-CV_C-Q2D_4pts-5_dark_I14V23.lvm', delim_whitespace=True, skiprows=rows_to_skip)
df_3point = pd.read_csv('200723-CV_C-Q2D_3pts-1_dark_I14V23.lvm', delim_whitespace=True, skiprows=rows_to_skip)

# Reshape the data into 2D arrays
Vsd_outer_3pts = df_3point['Vsd_outer'].values.reshape(11, 81)
Vg_inner_3pts = df_3point['Vg_inner'].values.reshape(11, 81)
Isd_outer_3pts = df_3point['Isd_outer'].values.reshape(11, 81)

Vs_outer_4pts = df_4point['Vs_outer'].values.reshape(1, 81)
Im_outer_4pts = df_4point['Im_outer'].values.reshape(1, 81)
Vs_Inner_4pts = df_4point['Vs_Inner'].values.reshape(1, 81)

# ------------------------------ DATA ANALYSIS ------------------------------ #

# Calculate the derivative of the I-V curve for 4-point and 3-point measurements
voltage_range_4pts = np.linspace(df_4point['Vs_outer'].min(), df_4point['Vs_outer'].max(), 81)
voltage_range_3pts = np.linspace(df_3point['Vsd_outer'].min(), df_3point['Vsd_outer'].max(), 81)
voltage_range_gate = np.linspace(df_3point['Vg_inner'].min(), df_3point['Vg_inner'].max(), 11) # TO USE

# dI_dV_4point = np.gradient(Im_outer_4pts[0], Vs_outer_4pts[0])
# dI_dV_4point_inner = np.gradient(Im_outer_4pts[0], Vs_Inner_4pts[0])
# dI_dV_3point = np.zeros((11,81))
# for i in range(11):
#     dI_dV_3point[i] = np.gradient(Isd_outer_3pts[i], Vsd_outer_3pts[i])

# Find the slope of the I-V curve for 4-point measurements
slope_4pts, intercept_4pts = np.polyfit(Vs_outer_4pts[0], Im_outer_4pts[0], 1)
slope_4pts_inner, intercept_inner_4pts = np.polyfit(Vs_Inner_4pts[0], Im_outer_4pts[0], 1)

print(voltage_range_4pts)
print(voltage_range_4pts)

# Find the slope of the I-V curve for 3-point measurements
slopes_3pts_Vsd = []
intercepts_3pts_Vsd = []
for i in range(11):
    slope, intercept = np.polyfit(Vsd_outer_3pts[i], Isd_outer_3pts[i], 1)
    slopes_3pts_Vsd.append(slope)
    intercepts_3pts_Vsd.append(intercept)

dIsdVsd_dVg, intercept_dIsdVsd_dVg = np.polyfit(voltage_range_gate, slopes_3pts_Vsd, 1)


# Calculate mobility for 4-point and 3-point measurements TO CHANGE AND TO ADAPT FROM VALUES
mu = (dIsdVsd_dVg)*(1/N_nw)*(Vol_d/C_i)*(L/A)
muC1 = (dIsdVsd_dVg)*(1/N_nw)*(Vol_d/C_1)*(L/A)
muC2 = (dIsdVsd_dVg)*(1/N_nw)*(Vol_d/C_2)*(L/A)
muC3 = (dIsdVsd_dVg)*(1/N_nw)*(Vol_d/C_3)*(L/A)
# mu0 = dI_dV_4point * L / (V_gs * C_i)
# mu2 = (dI_dV_4point_inner*(L*L))/(C_i*Vol_d)

ro = 1/slope_4pts_inner

print("Mobility with simulated capacitance :", mu)
print("Mobility with C1:", muC1)
print("Mobility with C2:", muC2)
print("Mobility with C3:", muC3)
print("Resistivity :", ro)
# print("Mobility 0:", mu0)
# print("Mobility 2:", mu2)

# ------------------------------ PLOTS ------------------------------ #

# plot the I-V curve for 4-point and 3-point measurements
plt.figure()
plt.title('I-V curve 4-point & linear approx')
plt.plot(df_4point['Vs_outer'], df_4point['Im_outer'], label='4-point', color='C0')
plt.plot(df_4point['Vs_Inner'], df_4point['Im_outer'], label='4-point inner', color='C1')
plt.plot(voltage_range_4pts, slope_4pts*voltage_range_4pts+intercept_4pts, label=f'slope 4 pts = {slope_4pts}', color='C0', linewidth=3) 
plt.plot(voltage_range_4pts, slope_4pts_inner*voltage_range_4pts+intercept_inner_4pts, label=f'slope 4 pts inner = {slope_4pts_inner}', color='C1', linewidth=3) 
plt.axhline(y=0, color='k')
plt.axvline(x=0, color='k')
plt.grid(True, which='both')
plt.xlabel('Voltage (V)')
plt.ylabel('Current (A)')
plt.legend(loc=2, bbox_to_anchor=(1, 0.5))

plt.figure()
plt.title('I-V curve 3-point')
for index, sweep in enumerate(Isd_outer_3pts):
    plt.plot(Vsd_outer_3pts[0], sweep, label=f"Vg = {5 - index} [V]", color=colors[index])

plt.axhline(y=0, color='k')
plt.axvline(x=0, color='k')
plt.grid(True, which='both')
plt.xlabel('Voltage (V)')
plt.ylabel('Current (A)')
plt.legend(loc=2, bbox_to_anchor=(1, 0.5))

# plot the least-squares approx of the I-V curve for 4-point and 3-point measurements
plt.figure()
plt.title('linear approx of the I-V curve 3-point')
for index, sweep in enumerate(Isd_outer_3pts):
    plt.plot(voltage_range_3pts, slopes_3pts_Vsd[index]*voltage_range_3pts+intercepts_3pts_Vsd[index], label=f'slope = {slopes_3pts_Vsd[index]} [1/Ohm]', color=colors[index]) 

plt.axhline(y=0, color='k')
plt.axvline(x=0, color='k')
plt.grid(True, which='both')
plt.xlabel('Voltage (V)')
plt.ylabel('Current (A)')
plt.legend(loc=4, bbox_to_anchor=(1, 0.5))

# plot I-Vg curve for 3-point measurements 
plt.figure()
plt.title('I-Vg curve 3-point measurements')
for index, sweep in enumerate(Isd_outer_3pts):
    plt.plot(Vg_inner_3pts[index], sweep, label=f"Vg = {5 - index} [V]", color=colors[index])

plt.axhline(y=0, color='k')
plt.axvline(x=0, color='k')
plt.grid(True, which='both')
plt.xlabel('Voltage (V)')
plt.ylabel('Current (A)')
plt.legend(loc=2, bbox_to_anchor=(1, 0.5))

plt.show()