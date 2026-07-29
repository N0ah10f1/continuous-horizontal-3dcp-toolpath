# Continuous Horizontal 3DCP Toolpath Generation

## Method overview

The code projects the pipe-like shell geometry according to the inclination angle, fits a quadratic spline to the curved shell segment using three-dimensional control points, discretizes the segment using approximate arc length, combines it with the straight segments, replicates the complete toolpath across the prescribed number of layers, and exports complete layer-wise G-code toolpaths for the P_20 and P_25 shell structures used in three-dimensional concrete printing (3DCP).

## Usage

Generate the G-code for the P_20 shell structure:

```powershell
python pipe_20.py
```

Generate the G-code for the P_25 shell structure:

```powershell
python pipe_25.py
```

The generated G-code files are saved in the `outputs/` directory.




