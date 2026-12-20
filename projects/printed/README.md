# Two dipoles printed on an ungrounded board

This is an experimental port comparison. Prescribed fields, voltage probes and current probes differ across solvers. Agreement in a single observable cannot validate an entire feed model.

## Measured run

On Windows, MATLAB 26.2.0.3433840 (R2026b) Update 1 ran the prebuilt OpenMoM gateways. The selected C compiler was MinGW64 14.2.0. openEMS v0.37.0 with CSXCAD v0.7.0 reached the −60 dB energy target on both grids. The third solver was Ansys Electronics Desktop HFSS 2025.1.0.

HFSS validated the design and converged at pass 10 with 55,484 elements and maximum ΔS = 0.0034688. The 13-point sweep converged using eight basis frequencies. The 1 GHz adaptive and sweep values agree to exported precision because 1 GHz is a basis frequency. At that frequency |S11 − S22| = 0.00113 and S21 equals S12 at exported precision. During adaptation the console reported missing nominal mesh feedback files. The adaptive history, convergence export and normal-completion messages confirm continued refinement and successful completion.

| GHz | S11 OpenMoM | S11 openEMS | S11 HFSS | S21 OpenMoM | S21 openEMS | S21 HFSS | OpenMoM power deficit |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.90 | −10.21 | −8.87 | −7.11 | −8.51 | −8.53 | −8.75 | 4.74% |
| 1.00 | −10.67 | −12.26 | −13.28 | −9.12 | −8.81 | −8.33 | 1.21% |
| 1.10 | −5.28 | −5.77 | −5.75 | −12.27 | −11.80 | −11.53 | 0.36% |

S parameters in the table are magnitudes in dB using each solver’s finest tested mesh. At 1 GHz, HFSS gave S11 = 0.12118 + j0.17976 and S21 = 0.15857 − j0.34884. Absolute complex differences from HFSS were 0.09673 and 0.07009 for OpenMoM and 0.04476 and 0.03421 for openEMS. The largest of the three OpenMoM–HFSS reflection discrepancies, 0.13588, occurred at 0.90 GHz. Port modeling and discretization uncertainty remain material for this antenna.

At 1 GHz the 5,352-unknown OpenMoM system gave S11 = 0.21630 + j0.19732 and S21 = 0.08927 − j0.33832. Compared with the 916,083-cell openEMS run the absolute complex discrepancies were 0.05370 and 0.03621. The coarser 580,635-cell FDTD grid differed from the finer grid by 0.02227 and 0.01286. The cross-solver discrepancies exceed the changes from FDTD refinement. The fine-mesh jump extraction gave S11 = 0.16061 + j0.18139 and S21 = 0.11112 − j0.34517. This illustrates sensitivity to the feed definition. The prescribed reaction extraction remains primary.

The 1 GHz reaction result radiated 7.823 mW versus 7.919 mW accepted. The 1.21% deficit in a lossless model is a numerical discrepancy. The relative system residual was 8.81 × 10⁻¹⁴. Python recomputation from the four time probes agreed with the MATLAB FDTD extraction within 2.7 × 10⁻¹³ across both grids and all 13 frequencies. This checks postprocessing only. The passive incident-wave residual reached 0.60% of the drive on the finer grid.

In-phase equal incident waves produced 3.01 dBi broadside. Opposite-phase drive produced a broadside null and a 5.52 dBi peak along the y axis in the sampled yz cut. The 1 GHz patterns are OpenMoM predictions only.

## Reproduce

Use an empty working directory. Copy printed_caesar.m, printed_modes.m, printed_fdtd.m, printed_hfss.py, hfss_run.cmd, merge_printed.py and LICENSE there. The OpenMoM source package must have its MEX files compiled. Use the complete openEMS binary distribution with MATLAB interfaces and an XML-capable MATLAB JVM. Use separate MATLAB sessions. Substitute absolute installation paths below.

~~~matlab
restoredefaultpath
printed_caesar('C:/path/to/CAESAR-OpenMoM',pwd)
printed_modes(pwd)
~~~

~~~matlab
restoredefaultpath
printed_fdtd('C:/path/to/openEMS',pwd)
~~~

Capture MATLAB output for the FDTD version, cell counts and energy decay. The printed_fdtd function creates grid2 and grid1. Use a fresh folder on each run. Its probe reader evaluates the time integrals directly with exp(−jωt) at the recorded timestamps of each probe, including the staggered current samples. This avoids extensionless file handling differences in MATLAB load.

Run hfss_run.cmd with the ANSYSEM_ROOT251 environment variable pointing to the AEDT installation or AEDT_EXE pointing to ansysedt.exe. This script uses the built-in AEDT IronPython interpreter, creates Printed.aedt and requests adaptive and interpolated CSV files. Non-graphical script execution still requires the hfss_gui license feature.

After the simulations, execute `python merge_printed.py` with Python 3. If the AEDT run was isolated in a different folder, pass that folder as the first argument. The script reads HFSS status from the AEDT script log when present and parses LastAdaptive.csv, Sweep.csv and convergence.txt. The JSON export contains simulation records, two principal cuts and absolute complex differences. No archived fields are silently substituted for a failed solve.

## Geometry and conventions

All dimensions are in mm. Free space surrounds a nonmagnetic, lossless board with relative permittivity 2.2 at x = ±72, y = ±56 and −6 ≤ z ≤ 0. No ground plane. Two zero-thickness PEC strips at z = 0 span x = −60 to −2 and +2 to +60. Their centers lie at y = −36 and +36 with width 8. Both 4 × 8 gap sheets use the same +x orientation. Port 1 lies at y = −36. Port 2 has a matched termination. All S parameters use 50 Ω and zero de-embedding.

OpenMoM uses the experimental BoardEdge formulation adapted to two ports on the top face, with peak exp(+jωt) phasors. Metal and feed panels get independent interior and exterior electric traces. The dielectric supports shared electric and magnetic currents away from the PEC. On each gap the imposed 1 V basis field is x̂/0.004 V/m, giving magnetic current −ŷ/0.004 V/m by −n × E. Each magnetic lift is fitted to RWG fluxes at the gap and extends onto adjacent panels. The reaction model uses two columns of loads B = b + v/2, solves ZX = B and computes Y = Y₀ + BᵀX, where Y₀ includes both lifts. A separate jump extraction uses vᵀX. The reported S is (I − 50Y)(I + 50Y)⁻¹. The two sources are computed together. Reciprocity is largely enforced by the symmetric formulation. The mirror discrepancy between S11 and S22 provides a different check.

Distance thresholds 0.85 and 1.8 times the maximum edge length separate the 64/7/3, 7/7/2 and 3/3/0 observation/source/subtraction rules. Local gap refinement splits the feed and its neighbors. The board refinement increases divisions along the arms and across the inter-element interval. These are sensitivity tests, with no extrapolation to zero cell size.

The OpenMoM pattern uses a 1 V peak incident wave with the second incident wave zero. Net accepted power is (1 − |S11|² − |S21|²)/100 W. The independent radiated power integral uses three points on each triangle and 16 × 32 angular samples over the full sphere. The signed angle is measured from +z toward +x or +y. Gain in dBi is normalized by net accepted power. No independent pattern measurement was made.

openEMS uses a Gaussian pulse centered at 1 GHz, 0.55 GHz bandwidth parameter, eight-cell PML boundaries, two distributed 50 Ω AddLumpedPort sheets, a −60 dB energy target and 35,000-step limit. Mesh labels denote local spacing near the gap. The fine grid also refines dielectric thickness and metal edges. The observable is reflected voltage wave divided by incident voltage wave at the driven port, using (U ± 50I)/2. At port 2 the incoming wave should be small. Its maximum magnitude relative to incident drive across the sweep is recorded as passiveIncident.

## Interpretation

HFSS Driven Modal uses two lumped gap sheets with equal +x integration directions, maximum gap element length 1 mm and an enclosing radiation boundary at x = ±174, y = ±158 and z = −108 to +102 mm. The adaptive solution at 1 GHz targets maximum ΔS below 0.006 for two consecutive passes, up to 14 passes. The interpolating sweep targets 0.002 from 0.85 to 1.15 GHz with 25 MHz output spacing. The 1 GHz comparison uses LastAdaptive directly. The flanking comparisons use the interpolating sweep.

The mode script recombines the saved fine-mesh 1 GHz solution columns with equal-amplitude incident waves at 0° and 180° relative phase. Total incident power is 10 mW in both cases. Active reflection at the lower port is b₁/a₁. Gain uses both ports’ net accepted power. The reported peak is a sampled yz-cut maximum. The odd drive should ideally null broadside by symmetry. Numerical null depth is mesh dependent.

Inspect absolute complex S differences alongside mesh shifts, residuals and power closure. A small algebraic residual alone gives no error bound on the feed. Nominally equal 50 Ω ports differ in how they distribute current and sample voltage. This experiment provides evidence for this geometry and these meshes only.
