# Nanowire FET Electrical Characterization Tool

A Python-based analysis tool for extracting electrical parameters from nanowire field-effect transistor (FET) measurements. This tool processes 3-point and 4-point I-V measurement data to calculate carrier mobility, resistivity, contact resistance, and carrier concentration.

## Overview

This tool was developed for characterizing semiconductor nanowire devices at the Laboratoire des Matériaux Semiconducteurs (LMSC). It analyzes current-voltage (I-V) curves from LabVIEW measurement files (.lvm) and generates comprehensive PDF reports with calculated parameters and visualizations.

## Features

- **4-Point Measurement Analysis**: Extract true resistivity by eliminating contact resistance
- **3-Point Gate-Modulated Analysis**: Measure transconductance and mobility
- **Multiple Capacitance Models**: Compare results using different analytical approximations
- **Automated PDF Report Generation**: Complete analysis with plots and calculated values
- **Batch Processing**: Process multiple measurement files automatically
- **Leakage Current Analysis**: Integrated gate leakage characterization

## Physical Quantities Extracted

| Parameter | Symbol | Description |
|-----------|--------|-------------|
| Carrier Mobility | μ | Drift velocity per unit electric field [m²/V·s] |
| Resistivity | ρ | Intrinsic material resistance [Ω·m] |
| Contact Resistance | R_contact | Parasitic resistance at metal-semiconductor interface [Ω] |
| Carrier Concentration | n | Charge carrier density [1/m³] |
| Transconductance | g_m | Rate of change of drain current with gate voltage [S] |

## Capacitance Models

The tool calculates mobility using multiple gate capacitance approximations:

### 1. Simulated Capacitance (C_sim)
User-provided value from finite element simulation (e.g., COMSOL).

### 2. Cylindrical Wire over Plane Oxide
```
C = 2πε_ox·ε_0·L / ln(2h/r)
```
Approximation for wire above a planar gate.

### 3. Concentric Cylindrical Shells
```
C = 2πε_ox·ε_0·L / ln((r+h)/r)
```
Coaxial capacitor approximation.

### 4. Adjusted Concentric Cylinders
```
C = 2πε_ox·ε_0·L / arccosh((r+h)/r)
```
Improved analytical model for cylindrical geometry.

## Measurement Configuration

### 4-Point Configuration
```
    [V+]----[S+]----[NW]----[S-]----[V-]
              |      |
              V_inner
```
- Eliminates contact resistance from measurement
- Provides true channel resistivity

### 3-Point Gate-Modulated Configuration
```
         Gate
          |
    [S]---[NW]---[D]
          |
         Vsd
```
- Sweeps gate voltage (Vg) from +5V to -5V
- Measures I-V characteristics at each gate bias
- Extracts transconductance from slope variation

## Installation

```bash
# Clone the repository
git clone <repository-url>
cd nanowire-fet-analysis

# Create virtual environment
python -m venv venv
source venv/bin/activate  # On Windows: venv\Scripts\activate

# Install dependencies
pip install -r requirements.txt
```

## Usage

### Single Analysis

```bash
python src/autoAnalysis.py <4-point.lvm> <3-point.lvm> <output_dir> \
    --A <area_m2> \
    --L <length_m> \
    --N_nw <num_nanowires> \
    --h <oxide_thickness_m> \
    --eps_ox <dielectric_constant> \
    --C_sim <simulated_capacitance_F>
```

### Example

```bash
python src/autoAnalysis.py \
    examples/Q2D/200723-CV_C-Q2D_4pts-5_dark_I14V23.lvm \
    examples/Q2D/200723-CV_C-Q2D_3pts-1_dark_I14V23.lvm \
    ./output \
    --A 1500e-18 \
    --L 2.0e-6 \
    --N_nw 18 \
    --h 40e-9 \
    --eps_ox 9.5 \
    --C_sim 7.0e-15
```

### Batch Processing

Create a `parameters.txt` file in your measurement directory:

```
A=1500e-18
L=2.0e-6
N_nw=18
h=40e-9
eps_ox=9.5
C_sim=7.0e-15
```

Then run:

```bash
python src/command_generation.py /path/to/measurement/directory
```

This will automatically pair 4-point and 3-point files and run analysis on each pair.

## Input File Format

The tool expects LabVIEW Measurement (.lvm) files with the following structure:

### 4-Point File Columns
- `Vs_outer`: Outer voltage sense
- `Im_outer`: Measured current
- `Vs_Inner`: Inner voltage sense

### 3-Point File Columns
- `Vsd_outer`: Source-drain voltage
- `Vg_inner`: Gate voltage
- `Isd_outer`: Source-drain current

## Output

The tool generates a comprehensive PDF report containing:

1. **Title Page**: File information
2. **4-Point I-V Curves**: Raw data and linear fit
3. **3-Point I-V Family**: Gate voltage sweep curves
4. **Transconductance Plot**: dI/dV vs Vg
5. **Leakage Analysis**: Gate leakage current (if available)
6. **Results Summary**: All calculated parameters
7. **Annex**: Microscopy images and notes

## Project Structure

```
nanowire-fet-analysis/
├── src/
│   ├── autoAnalysis.py        # Main analysis script with PDF generation
│   ├── analysis.py            # Interactive analysis (development)
│   └── command_generation.py  # Batch processing utility
├── examples/
│   └── Q2D/                   # Example measurement files
│       └── *.lvm              # LabVIEW measurement data
├── requirements.txt
├── LICENSE
└── README.md
```

## Dependencies

- **pandas**: Data manipulation and CSV parsing
- **numpy**: Numerical computing
- **matplotlib**: Plotting and PDF generation
- **scipy**: Scientific computing (interpolation)
- **argparse**: Command-line interface

## Physical Constants

| Constant | Value | Description |
|----------|-------|-------------|
| ε₀ | 8.854×10⁻¹² F/m | Vacuum permittivity |
| q | 1.602×10⁻¹⁹ C | Elementary charge |

## Limitations & Notes

- Current values > 10 mA are filtered as measurement artifacts
- The tool assumes 11 gate voltage steps from +5V to -5V
- Channel length is assumed to be L/3 (gated region)
- Negative contact resistance triggers a warning message

## Author

**Daniel Abraham Elmaleh**

Developed during internship at Laboratoire des Matériaux Semiconducteurs (LMSC)

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## References

- Nanowire field-effect transistor characterization techniques
- Four-point probe resistivity measurement
- Cylindrical capacitor approximations in nanoelectronics
