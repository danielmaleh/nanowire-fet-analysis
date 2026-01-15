# ------------------------------ IMPORTS ------------------------------ #
import os
import argparse
import subprocess

# ------------------------------ FUNCTIONS ------------------------------ #
def read_parameters_from_file(filename):
    params = {}
    with open(filename, 'r') as file:
        for line in file:
            # if line is not blank
            if line.strip():
                key, value = line.strip().split('=')
                value = value.split()[0]
                params[key] = value
    return params

def generate_commands(directory):
    # Read parameters from the file
    params = read_parameters_from_file(os.path.join(directory, 'parameters.txt'))

    # Assuming the files you are interested in end in .lvm
    all_files = [f for f in os.listdir(directory) if f.endswith('.lvm')]

    # Separate the 4-point and 3-point files
    # (This is just an example; modify based on your file naming convention or structure)
    files_4point = [f for f in all_files if "4pts" in f]
    files_3point = [f for f in all_files if "3pts" in f]


    output_directory = directory

    for f4, f3 in zip(files_4point, files_3point):
        cmd = f"python autoAnalysis.py \"{os.path.join(directory, f4)}\" \"{os.path.join(directory, f3)}\" \"{output_directory}\" --A {params['A']} --L {params['L']} --N_nw {params['N_nw']} --h {params['h']} --eps_ox {params['eps_ox']} --C_sim {params['C_sim']}"
        print(cmd)
        subprocess.run(cmd, shell=True)

# ------------------------------ MAIN SCRIPT SETUP ------------------------------ #
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Generate commands for files in the directory.')
    parser.add_argument('directory_path', type=str, help='Path to the directory containing the files.')

    args = parser.parse_args()

    generate_commands(args.directory_path)