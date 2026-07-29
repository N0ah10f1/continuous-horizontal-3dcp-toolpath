# Continuous Horizontal 3DCP Toolpath Generation

This repository contains Python code for generating toolpaths and G-code for continuous horizontal three-dimensional concrete printing (3DCP) of shell-type structures.

## Project structure

```text
pipe/
├── function.py       # Common geometry, spline, discretization, and G-code functions
├── pipe_20.py        # Generate P_20 G-code
├── pipe_25.py        # Generate P_25 G-code
├── requirements.txt   # Python dependencies
└── README.md
```

## Installation

```bash
python -m venv .venv
```

Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

## Usage

Generate the 20-degree configuration:

```powershell
python pipe_20.py
```

Generate the 25-degree configuration:

```powershell
python pipe_25.py
```

The generated G-code files are saved in the `outputs/` directory.

## Units

The geometric coordinates and distances are expressed in millimetres unless otherwise specified.

## Method overview

The code projects the pipe-shell geometry according to the inclination angle, fits a quadratic spline to the curved shell segment using three-dimensional control points, discretizes that segment using approximate arc length, combines it with the straight segments, replicates the complete toolpath across the prescribed number of layers, and exports the full-pipe G-code for the P_20 and P_25 configurations.

