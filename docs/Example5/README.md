# Example 5 | Flush microstrip feed at a dielectric interface

This advanced example compares a driven PMCHWT surface integral equation with HFSS volume FEM and openEMS FDTD. It illustrates how a good radiation pattern can coexist with uncertainty in the port impedance. The port remains an open validation problem.

## Run in MATLAB

Open `src/matlab/projects/Example5_BoardEdgePatch.m` and run the entire script. Keep the adjacent `BoardEdge` folder. Choose RunMode at the top.

* `reference` displays the saved current, gain and impedance data immediately. It needs no external solver.
* `single` solves CAESAR at 4.815 GHz and replaces that sample, both pattern cuts and the current map. Other frequencies retain their stored values.
* `sweep` computes all five CAESAR impedance samples and the fields at 4.815 GHz.

For fresh solves build the gateways with `src/c/mex/CompileAll.m`. Allow several minutes per frequency and several GB of free memory. No HFSS or openEMS installation is needed to run the example. The comparison data apply only to this geometry, mesh convention and feed. Keep a separate copy before experimenting.

## Model

A 46 mm square, 1.575 mm thick substrate has relative permittivity 2.2 and loss tangent 0.0009. PEC covers the bottom. The centered 24 by 19.3 mm patch and 1.6 mm wide, 13.35 mm long line lie on the top face. The 1.6 by 1.575 mm port is flush at y = -23 mm, with air outside and dielectric inside. There is no physical connector or reference-plane correction. This differs from Example 4, which places the port inside the board.

CAESAR uses 5,638 unknowns, two refinements of the radiating edges and three refinements of the port. The prescribed field is uniform and vertical. Its equivalent magnetic current continues onto adjacent dielectric panels. The two impedance readouts use the same solved fields. The reaction includes the prescribed magnetic current's self-term. See [the derivation](Derivation.md). HFSS uses a driven modal FEM model with a direct solver, a 50 ohm lumped port and a radiation boundary. The openEMS run uses 1,200,078 cells, a 50 ohm lumped port, eight-cell absorbing layers and a conductivity matching the loss tangent at 4.815 GHz. The port models and exterior boundary conditions are not identical.

## Results at 4.815 GHz

| Quantity | HFSS | CAESAR reaction | openEMS |
|---|---:|---:|---:|
| Input impedance (ohm) | 34.93 + j19.12 | 39.74 + j35.57 | 38.16 + j30.81 |
| Center current (peak A, 1 W accepted) | 1.508 | 1.459 | 1.466 |
| Broadside gain (dBi) | 8.04 | 7.72 | 7.87 |
| H-plane half-power width (degrees) | 71.2 | 72.7 | 71.6 |
| E-plane half-power width (degrees) | 75.6 | 78.9 | 76.6 |
| Broadside to back (dB) | 21.09 | 22.41 | 22.01 |

![Sheet current](Current.png)

The maps show top-metal current magnitude with a common color range from 1 to 251 A/m. Values outside this range are clipped for display only. For each y coordinate, integrate complex Jy across the conductor width and take the magnitude. The center value averages the two cuts at y = +/-0.1 mm. The relative L2 distance of this profile from HFSS is 4.2% over the patch and 22.6% on the line. Relative to openEMS the distances are 2.1% and 26.2%. Current on the feed line is more sensitive to the mesh and the current extraction than the central patch current.

CAESAR evaluates the physical electric trace difference pointwise with linear RWGs. HFSS samples complex H 10 micrometres above and below the metal. openEMS uses the nearest magnetic field cell centers on opposite sides, at z = 1.6975 and 1.4875 mm, with interpolation in x and y. Both sheet estimates use zhat cross (H_above - H_below). The finite offsets smooth local peaks. The comparison uses a common 0.2 mm sampling grid, peak phasors and 1 W accepted power. HFSS uses its default 1 W incident modal excitation with mismatch removed. CAESAR uses full-reaction input power. openEMS uses the port voltage and current spectra with their individual sampling times. Absolute phase is not aligned across solvers.

![Principal cuts](Gain.png)

Signed theta is measured from +z. The H-plane is xz and the E-plane is yz. Total gain excludes mismatch. Widths use the nearest -3 dB crossings around broadside, relative to the forward peak of each cut. The front-to-back value compares 0 and 180 degrees. Within +/-60 degrees, RMS gain differences in the H and E cuts are 0.24 and 0.23 dB against HFSS, and 0.10 and 0.09 dB against openEMS. The rear nulls show larger differences.

![Input impedance](Impedance.png)

Across five common samples from 4.750 to 4.875 GHz, RMS complex differences are 18.06 ohms for reaction vs HFSS, 5.87 ohms for reaction vs openEMS, and 12.47 ohms for openEMS vs HFSS. The current-jump readout differs from HFSS by 24.98 ohms RMS. No frequency alignment is applied. These five samples do not bracket a CAESAR reactance zero. The openEMS field run uses the previous finest grid but a separate time history, so small differences from the earlier impedance-only run are expected.

## Suggested investigation

Check whether the two input readouts converge under broader refinement of the feed line, ground and substrate sidewalls. Compare the width-integrated current along the line as well as Zin. Refining only the gap from two to 128 triangles increased the RMS separation between readouts from 6.70 to 7.85 ohms.

