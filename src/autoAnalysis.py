# ------------------------------ IMPORTS ------------------------------ #

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.backends.backend_pdf import PdfPages
import argparse
import os
import glob
from matplotlib.offsetbox import OffsetImage, AnnotationBbox

# A bool variable for result validity
badresults = False
message = ""

# ------------------------------ CONSTANTS ------------------------------ #

eps_0 = 8.8541878128e-12  # F/m
q = 1.602176634e-19  # C

# ============================= FUNCTIONS DEFINITION ============================= #

def process_files(file_path_4point, file_path_3point, output_directory, A, L, h, N_nw, eps_ox, C_sim):

    global message

    plt.rcParams['font.family'] = 'DejaVu Sans'

    r = np.sqrt(A/np.pi) # approx value of radius

    L_ch = L/3 # length of the gated part of the nanowire
    
    Cap_CylinderW_PlaneOx = 2*np.pi*eps_ox*eps_0*L_ch/(np.log(2*h/r))
    Cap_Concentric_Cylinder = 2*np.pi*eps_ox*eps_0*L_ch/(np.log((r+h)/r))
    Cap_Concentric_Cylinder_adj = 2*np.pi*eps_ox*eps_0*L_ch/(np.arccosh((r+h)/r)) # change name everywhere

    Vol_d_Cap_Sim = A*L_ch
    Vol_d_Cap_CylinderW_PlaneOx = A*L_ch
    Vol_d_Cap_Concentric_Cylinder = A*L_ch
    Vol_d_Cap_Concentric_Cylinder_adj = A*L_ch

    colors = [cm.RdYlBu(x) for x in np.linspace(1, 0, 11)]

    # ------------------------------ DATA LOADING AND RESHAPING ------------------------------ #

    # Load your data into a pandas DataFrame
    rows_to_skip = list(range(7)) + [8, 9]
    df_4point = pd.read_csv(file_path_4point, delim_whitespace=True, skiprows=rows_to_skip)
    df_3point = pd.read_csv(file_path_3point, delim_whitespace=True, skiprows=rows_to_skip)

    # Reshape the data into 2D arrays
    Vsd_outer_3pts = df_3point['Vsd_outer'].values.reshape(11, 81)
    Vg_inner_3pts = df_3point['Vg_inner'].values.reshape(11, 81)
    Isd_outer_3pts = df_3point['Isd_outer'].values.reshape(11, 81)

    # relplace valeus on current grater in absolute value than 10e-3 by the previous value in the list
    for i in range(11):
        for j in range(81):
            if abs(Isd_outer_3pts[i][j]) > 10e-3:
                Isd_outer_3pts[i][j] = Isd_outer_3pts[i][j-1]

    Vs_outer_4pts = df_4point['Vs_outer'].values.reshape(1, 81)
    Im_outer_4pts = df_4point['Im_outer'].values.reshape(1, 81)
    Vs_Inner_4pts = df_4point['Vs_Inner'].values.reshape(1, 81)

    # relplace valeus on current grater in absolute value than 10e-3 by the previous value in the list
    for i in range(81):
        if abs(Im_outer_4pts[0][i]) > 10e-3:
            Im_outer_4pts[0][i] = Im_outer_4pts[0][i-1]

    # ------------------------------ DATA ANALYSIS ------------------------------ #

    # Calculate the derivative of the I-V curve for 4-point and 3-point measurements
    voltage_range_4pts = np.linspace(df_4point['Vs_outer'].min(), df_4point['Vs_outer'].max(), 81)
    voltage_range_3pts = np.linspace(df_3point['Vsd_outer'].min(), df_3point['Vsd_outer'].max(), 81)
    voltage_range_gate = np.linspace(df_3point['Vg_inner'].values[0], df_3point['Vg_inner'].values[-1], 11) # TO make more versatile and robust

    # Find the slope of the I-V curve for 4-point measurements
    slope_4pts, intercept_4pts = np.polyfit(Vs_outer_4pts[0], Im_outer_4pts[0], 1)
    slope_4pts_inner, intercept_inner_4pts = np.polyfit(Vs_Inner_4pts[0], Im_outer_4pts[0], 1)

    Res_outer = 1/slope_4pts
    Res_inner = 1/slope_4pts_inner

    if Res_outer < Res_inner:
        message += "The outer resistance is smaller than the inner resistance. This is not possible. Please check your data."

    Res_contact = (1/2*Res_outer-5/6*Res_inner) # TO CONFIRM

    if Res_contact < 0:
        message += "The contact resistance is negative. This is not possible. Please check your data."

    ro_inner = (A*Res_inner)/L 
    ro_outer = (A*Res_outer)/(14/6)*L

    Vch_3pts = np.zeros((11,81))

    for i in range(11):
        for j in range(81):
            Vch_3pts[i][j] = Vsd_outer_3pts[i][j] - 2*(ro_inner*L_ch/A)*Isd_outer_3pts[i][j]

    voltage_range_3pts_ch = np.linspace(Vch_3pts.min(), Vch_3pts.max(), 81)

    # Find the slope of the I-V curve for 3-point measurements
    slopes_3pts_Vsd = []
    intercepts_3pts_Vsd = []
    for i in range(11):
        slope, intercept = np.polyfit(Vsd_outer_3pts[i], Isd_outer_3pts[i], 1)
        slopes_3pts_Vsd.append(slope)
        intercepts_3pts_Vsd.append(intercept)

    dIsdVsd_dVg, intercept_dIsdVsd_dVg = np.polyfit(voltage_range_gate, slopes_3pts_Vsd, 1)

    Rtot_avg = 1/(np.mean(slopes_3pts_Vsd))
    slopes_ch = np.zeros(11)
    for i in range(11):
        slopes_ch[i] = 1/(1/slopes_3pts_Vsd[i] - 2*(ro_inner*L_ch/A) - 2*Res_contact)

    gm_Vch, intercept_gm_Vch = np.polyfit(voltage_range_gate, slopes_ch, 1)

    # Calculate mobility for 4-point and 3-point measurements TO CHANGE AND TO ADAPT FROM VALUES
    mu_ch = (gm_Vch)*(1/N_nw)*(Vol_d_Cap_Sim/C_sim)*(L_ch/A)
    mu_chCap_CylinderW_PlaneOx = (gm_Vch)*(1/N_nw)*(Vol_d_Cap_CylinderW_PlaneOx/Cap_CylinderW_PlaneOx)*(L_ch/A)
    mu_chCap_Concentric_Cylinder = (gm_Vch)*(1/N_nw)*(Vol_d_Cap_Concentric_Cylinder/Cap_Concentric_Cylinder)*(L_ch/A)
    mu_chCap_Concentric_Cylinder_adj = (gm_Vch)*(1/N_nw)*(Vol_d_Cap_Concentric_Cylinder_adj/Cap_Concentric_Cylinder_adj)*(L_ch/A)
    # mu0 = dI_dV_4point * L / (V_gs * C_sim)
    # mu2 = (dI_dV_4point_inner*(L*L))/(C_sim*Vol_d)

    # Make an average of the inverse of the slopes in slopes_3pts_Vsd
    n_ch = L_ch/((mu_ch*A*q)*(Rtot_avg - 2*ro_inner*q - 2*Res_contact))
    n_chCap_CylinderW_PlaneOx = L_ch/((mu_chCap_CylinderW_PlaneOx*A*q)*(Rtot_avg - 2*ro_inner*q - 2*Res_contact))
    n_chCap_Concentric_Cylinder = L_ch/((mu_chCap_Concentric_Cylinder*A*q)*(Rtot_avg - 2*ro_inner*q - 2*Res_contact))
    n_chCap_Concentric_Cylinder_adj = L_ch/((mu_chCap_Concentric_Cylinder_adj*A*q)*(Rtot_avg - 2*ro_inner*q - 2*Res_contact))


    # ------------------------------ FILE WRITING AND PLOTTING ------------------------------ #

    # Create a PdfPages object
    file_name_4point = os.path.basename(file_path_4point)
    file_name_3point = os.path.basename(file_path_3point)
    pdf_title = f"{file_name_4point}_{file_name_3point}_results.pdf"

    pdf_path = os.path.join(output_directory, pdf_title)
    with PdfPages(pdf_path) as pdf:

        fig = plt.figure(figsize=(8, 11))  # Standard page size
        plt.axis('off')  # Turn off axis numbers and ticks
        plt.text(0.5, 0.8, "Analysis Results", ha='center', va='center', fontsize=24)
        plt.text(0.5, 0.7, f"For files:\n {file_name_4point}\n&\n{file_name_3point}", ha='center', va='center', fontsize=12, wrap=True)
        pdf.savefig(fig)
        plt.close(fig)

        # plot the I-V curve for 4-point and 3-point measurements

        plt.figure(figsize=(10, 6))
        plt.title('I-V curve 4-point & linear approx')
        plt.plot(df_4point['Vs_outer'], df_4point['Im_outer'], label='4-point', color='C0')
        plt.plot(df_4point['Vs_Inner'], df_4point['Im_outer'], label='4-point inner', color='C1')
        plt.plot(voltage_range_4pts, slope_4pts*voltage_range_4pts+intercept_4pts, label=f'slope 4 pts = {slope_4pts}', color='C0', linewidth=3) 
        plt.plot(voltage_range_4pts, slope_4pts_inner*voltage_range_4pts+intercept_inner_4pts, label=f'slope 4 pts inner = {slope_4pts_inner}', color='C1', linewidth=3) 
        plt.axhline(y=0, color='k')
        plt.axvline(x=0, color='k')
        plt.grid(True, which='both')
        plt.xlabel('Voltage [V]')
        plt.ylabel('Current [A]')
        plt.legend(loc=4)
        pdf.savefig()
        plt.close()

        plt.figure()
        plt.figure(figsize=(10, 6))
        plt.title('I-V curve 3-point')
        for index, sweep in enumerate(Isd_outer_3pts):
            plt.plot(Vsd_outer_3pts[0], sweep, label=f"Vg = {5 - index} [V]", color=colors[index])

        plt.axhline(y=0, color='k')
        plt.axvline(x=0, color='k')
        plt.grid(True, which='both')
        plt.xlabel('Voltage [V]')
        plt.ylabel('Current [A]')
        plt.legend(loc=4)
        pdf.savefig()
        plt.close()

        # plot the least-squares approx of the I-V curve for 4-point and 3-point measurements
        plt.figure()
        plt.figure(figsize=(10, 6))
        plt.title('Linear approx of the I-V curve 3-point')
        for index, sweep in enumerate(Isd_outer_3pts):
            plt.plot(voltage_range_3pts, slopes_3pts_Vsd[index]*voltage_range_3pts+intercepts_3pts_Vsd[index], label=f'slope = {"{:.7g}".format(slopes_3pts_Vsd[index])} [1/Ohm]', color=colors[index]) 

        plt.axhline(y=0, color='k')
        plt.axvline(x=0, color='k')
        plt.grid(True, which='both')
        plt.xlabel('Voltage [V]')
        plt.ylabel('Current [A]')
        plt.legend(loc=4)
        pdf.savefig()
        plt.close()

        plt.figure()
        plt.figure(figsize=(10, 6))
        plt.title('dIsd/dVsd vs Vg')
        plt.plot(voltage_range_gate, slopes_3pts_Vsd, 'o', label='points dIsd/dVsd vs Vg', color='C1')
        plt.plot(voltage_range_gate, voltage_range_gate*dIsdVsd_dVg + intercept_dIsdVsd_dVg, label=f'dIsd/dVsd vs Vg = {dIsdVsd_dVg}', color='C0', linewidth=3)
        plt.axhline(y=0, color='k')
        plt.axvline(x=0, color='k')
        plt.grid(True, which='both')
        plt.xlabel('Vg [V]')
        plt.ylabel('dIsd/dVsd')
        plt.legend(loc=4)
        pdf.savefig()
        plt.close()

        plt.figure()
        plt.figure(figsize=(10, 6))
        plt.title('gm/Vch vs Vg')
        plt.plot(voltage_range_gate, slopes_ch, 'o', label='points gm/Vch vs Vg', color='C1')
        plt.plot(voltage_range_gate, voltage_range_gate*gm_Vch + intercept_gm_Vch, label=f'gm/Vch vs Vg = {gm_Vch}', color='C0', linewidth=3)
        plt.axhline(y=0, color='k')
        plt.axvline(x=0, color='k')
        plt.grid(True, which='both')
        plt.xlabel('Vg [V]')
        plt.ylabel('gm/Vch')
        plt.legend(loc=4)
        pdf.savefig()
        plt.close()

        # plot I-Vg curve for 3-point measurements 
        fig = plt.figure(figsize=(10, 6))
        ax = fig.add_axes([0.2, 0.2, 0.6, 0.6])  # Adjusting the width to leave space for the legend
        ax.set_title('I-Vg curve 3-point measurements')
        for index, sweep in enumerate(Isd_outer_3pts):
            ax.plot(Vg_inner_3pts[index], sweep, label=f"Vg = {5 - index} [V]", color=colors[index])

        ax.axhline(y=0, color='k')
        ax.axvline(x=0, color='k')
        ax.grid(True, which='both')
        ax.set_xlabel('Voltage [V]')
        ax.set_ylabel('Current [A]')
        ax.legend(loc=2, bbox_to_anchor=(1.05, 0.5))  # Adjusted to position the legend outside the plot area
        pdf.savefig()
        plt.close()

        fig_leakage = plot_IV_from_txt(output_directory)
        pdf.savefig(fig_leakage)
        plt.close(fig_leakage)

        fig = plt.figure(figsize=(8, 11))  # Standard page size
        plt.axis('off')  # Turn off axis numbers and ticks

        plt.text(0.5, 1.0, "Concluding Remarks", ha='center', va='center', fontsize=24)

        plt.text(0.5, 0.9, "Numerical results:", ha='center', va='center', fontsize=16)

        plt.text(0.5, 0.8, message, ha='center', va='center', fontsize=8, color='red')

        # For the data, aligning to the left might be more readable
        plt.text(0.05, 0.75, f"Mobility of channel with Simulated Capacitance:\n {mu_ch:.7g} [(m^2)/(V*s)]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.70, f"Mobility of channel with Capacitance of Cylindrical Wire and Plane Oxide approximation:\n {mu_chCap_CylinderW_PlaneOx:.7g} [(m^2)/(V*s)]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.65, f"Mobility of channel with Capacitance of Concentric Cylindrical Shells approximation:\n {mu_chCap_Concentric_Cylinder:.7g} [(m^2)/(V*s)]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.60, f"Mobility of channel with Capacitance of Adjusted Concentric Cylindrical Shells approximation:\n {mu_chCap_Concentric_Cylinder_adj:.7g} [(m^2)/(V*s)]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.55, f"Resistivity (from inner):\n {ro_inner:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.50, f"Resistivity (from outer):\n {ro_outer:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.45, f"Simulated Capacitance:\n {C_sim:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.40, f"Capacitance of Cylindrical Wire and Plane Oxide approximation:\n {Cap_CylinderW_PlaneOx:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.35, f"Capacitance of Concentric Cylindrical Shells approximation:\n {Cap_Concentric_Cylinder:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.30, f"Capacitance of Adjusted Concentric Cylindrical Shells approximation:\n {Cap_Concentric_Cylinder_adj:.7g} [Ohm*m]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.25, f"Carrier concentaration of channel with Simulated Capacitance:\n {n_ch:.7g} [1/m^3]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.20, f"Carrier concentaration of channel with Capacitance of Cylindrical Wire and Plane Oxide approximation:\n {n_chCap_CylinderW_PlaneOx:.7g} [1/m^3]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.15, f"Carrier concentaration of channel with Capacitance of Concentric Cylindrical Shells approximation:\n {n_chCap_Concentric_Cylinder:.7g} [1/m^3]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.10, f"Carrier concentaration of channel with Capacitance of Adjusted Concentric Cylindrical Shells approximation:\n {n_chCap_Concentric_Cylinder_adj:.7g} [1/m^3]", ha='left', va='center', fontsize=8)
        plt.text(0.05, 0.05, f"Contact resistance:\n {Res_contact:.7g} [Ohm]", ha='left', va='center', fontsize=8)


        pdf.savefig(fig)
        plt.close(fig)

        fig = plt.figure(figsize=(8, 11))  # Standard page size
        plt.axis('off')  # Turn off axis numbers and ticks
        plt.text(0.5, 0.8, "Annex", ha='center', va='center', fontsize=24)
        plt.text(0.5, 0.7, f"For files:\n {file_name_4point}\n&\n{file_name_3point}", ha='center', va='center', fontsize=12, wrap=True)
        pdf.savefig(fig)
        plt.close(fig)
        
        image_extensions = ["*.jpg", "*.jpeg", "*.png", "*.tiff"]
        for ext in image_extensions:
            images_found = glob.glob(os.path.join(output_directory, ext))
            for imgf in images_found:
                add_image_to_pdf(pdf, imgf)

        text_extensions = ["*.txt", "*.md", "*.log"]
        for ext in text_extensions:
            text_files_found = glob.glob(os.path.join(output_directory, ext))
            for txtf in text_files_found:
                add_text_to_pdf(pdf, txtf)

    # print("Mobility with Simulated Capacitance :", mu_ch)
    # print("Mobility with Capacitance of Cylindrical Wire and Plane Oxide aprroximation:", mu_chCap_CylinderW_PlaneOx)
    # print("Mobility with Capacitance of Concentric Cylindrical Shells approximation:", mu_chCap_Concentric_Cylinder)
    # print("Mobility with Capacitance of Adjusted Concentric Cylindrical Shells approximation:", mu_chCap_Concentric_Cylinder_adj)
    # print("Resistivity (from inner):", ro_inner)
    # print("Resistivity (from outer):", ro_outer)
    # print("dIsdVsd_dVg:", dIsdVsd_dVg)
    # print("Simulated Capacitance:", C_sim)
    # print("Capacitance of Cylindrical Wire and Plane Oxide approximation:", Cap_CylinderW_PlaneOx)
    # print("Capacitance of Concentric Cylindrical Shells approximation:", Cap_Concentric_Cylinder)
    # print("Capacitance of Adjusted Concentric Cylindrical Shells approximation:", Cap_Concentric_Cylinder_adj)
    # print("Volume of the gate oxide simulated:", Vol_d_Cap_Sim)
    # print("Volume of the gate oxide cylindrical wire and plane oxide:", Vol_d_Cap_CylinderW_PlaneOx)
    # print("Volume of the gate oxide concentric cylinders:", Vol_d_Cap_Concentric_Cylinder)
    # print("Volume of the gate oxide concentric cylinders adj:", Vol_d_Cap_Concentric_Cylinder_adj)
    # print("Mobility 0:", mu0)
    # print("Mobility 2:", mu2)

def add_image_to_pdf(pdf, image_path):
    plt.rcParams['font.family'] = 'DejaVu Sans'
    fig, ax = plt.subplots(figsize=(8, 11))
    ax.axis('off')
    
    img = plt.imread(image_path)
    imagebox = OffsetImage(img, zoom=0.3)  # Adjust zoom as needed
    ab = AnnotationBbox(imagebox, (0.5, 0.5), frameon=False, xycoords='axes fraction', boxcoords='axes fraction', box_alignment=(0.5, 0.5))
    ax.add_artist(ab)
    
    pdf.savefig(fig)
    plt.close(fig)

def add_text_to_pdf(pdf, text_file_path):
    plt.rcParams['font.family'] = 'DejaVu Sans'
    with open(text_file_path, 'r') as file:
        content = file.read()
    
    # if the name of the file is parameters.txt then we want to add a header Parameters
    if os.path.basename(text_file_path) == 'parameters.txt':
        content = 'Parameters:\n\n' + content
    else :
        content = 'Leakage Current tests:\n\n' + content
    fig, ax = plt.subplots(figsize=(8, 11))
    ax.axis('off')
    ax.text(0.05, 0.7, content, ha='left', va='center', transform=ax.transAxes, fontsize=12, wrap=True)
    
    pdf.savefig(fig)
    plt.close(fig)

def plot_IV_from_txt(directory_path):
    plt.rcParams['font.family'] = 'DejaVu Sans'
    # Check for all files in the directory
    files = [f for f in os.listdir(directory_path) if f.endswith('.txt')]

    figure = plt.figure(figsize=(10, 6))

    for file_name in files:
        file_path = os.path.join(directory_path, file_name)
        
        # Read file contents
        with open(file_path, 'r') as file:
            lines = file.readlines()

        # Check if the file has the correct format
        if lines[0].strip().startswith("Vsg [V]\t\tIsg [nA]") != True :
            print(f"File {file_path} doesn't have the expected format for leakage I-V!")
            continue

        # Extract voltage and current values
        voltages = []
        currents = []
        for line in lines[1:]:
            linesplit = line.split()
            if len(linesplit) < 2:
                continue
            v, i, *_ = linesplit
            voltages.append(float(v.replace('+', '')))  # Convert voltage values to float
            currents.append(float(i.replace('stop' or 'Stop', '0.0')))  # Convert current values to float

        # Plot
        fig = plt.figure(figsize=(10, 6))
        plt.plot(voltages, currents, 'o', label="Leakage Current")
        plt.title(f'Leakage Current vs. Gate Voltage ({file_name})')
        plt.xlabel('Voltage [V]')
        plt.ylabel('Current [nA]')
        plt.grid(True)
        plt.legend()
        
        figure = fig

    return figure


# ------------------------------ MAIN SCRIPT SETUP ------------------------------ #

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Analysis")
    
    # Mandatory arguments
    parser.add_argument("file_path_4point", help="Path to the 4-point LVM file.")
    parser.add_argument("file_path_3point", help="Path to the 3-point LVM file.")
    parser.add_argument("output_directory", help="Directory to save the results and plots.")
    parser.add_argument("--A", type=float, required=True, help="Area of the nanowire.")
    parser.add_argument("--L", type=float, required=True, help="Length of the nanowire.")
    parser.add_argument("--N_nw", type=float, required=True, help="Number of nanowires.")
    
    # Optional arguments with default values
    parser.add_argument("--h", type=float, default=1.0, help="Thickness of the silicone oxide layer.")
    parser.add_argument("--eps_ox", type=float, default=1.0, help="Dielectric constant of the oxide.")
    parser.add_argument("--C_sim", type=float, default=1.0, help="Your Simulated Capacitance value to approximate.")

    # Parse the arguments
    args = parser.parse_args()

    # Run the main function using provided arguments
    process_files(args.file_path_4point, args.file_path_3point, args.output_directory, args.A, args.L, args.h, args.N_nw, args.eps_ox, args.C_sim)