# Ten new projects to try

Extract the Examples ZIP in a fresh workspace. Copy one brief and the
delivery request below. Change a parameter to investigate a new design.

> Read AGENTS.md and docs/API.md. Work in a new project folder.
> Produce a PDF showing the geometry, excitation, mesh, numerical results,
> independent checks and limitations. Include the AI product, exact model
> when available, solver versions, hardware and commands. Attach the PDF,
> source and numerical samples. Mark all unexecuted tests explicitly.

## Five feeds, one broadside beam

> At 1 GHz build a five-element array of x-directed half-wave PEC strip dipoles of width λ/100, spaced λ/2 along y at height λ/4 over infinite PEC. With 1 W total accepted power determine maximum +z gain by optimizing the complex feed voltages including coupling. Compare uniform voltages and uniform feed currents. Independently validate the answer.

## A seven-element Yagi-Uda

> Design a seven-element Yagi–Uda at 1 GHz. Optimize lengths and spacings for forward gain while maintaining useful 50 ohm matching and front-to-back ratio. Validate your design and show currents and pattern.

## Radar echoes from a finite plate

> Calculate monostatic radar cross section of a finite rectangular PEC plate through 180 degrees at 1 GHz. Compare with physical optics, show surface currents, check convergence and explain discrepancies near grazing.

## A sphere as a dielectric lens

> Put a driven dipole behind a dielectric sphere and investigate directivity vs separation. Compare to the bare dipole and validate by independent power or mesh checks.

## Two dipoles, two modes

> Place two parallel half-wave strips in free space. Sweep their separation, extract the coupled impedance and scattering matrices, and compare the even and odd excitations. Verify reciprocity, passivity and radiated power.

## Rebuilding a field from a surface

> Surround the radiating strip dipole with an imaginary closed surface, compute equivalent electric and magnetic currents, and reconstruct fields outside and inside. Validate exterior agreement and interior suppression under quadrature refinement.

## An off-axis scan through a sphere

> Illuminate a dielectric sphere with a plane wave. Sample complex fields on an off-axis line through it. Compare the internal and external fields with Mie theory and measure convergence.

## Focus a field in the near zone

> Synthesize a 5 by 5 dipole array for a strong off-axis near-field focus with 1 W accepted. Map the electric field in a plane. Compare optimized feeds with broadside and geometric phase steering.

## Build a Python MoM solver

> Deliver a standalone open-source Python EFIE solver with GPU acceleration and a CPU reference. Package reusable functions, tests and a dipole example. Validate input impedance and gain against Example 1.

## Printed dipoles on a substrate

> Model a printed dipole array on a finite dielectric. Compare with openEMS and HFSS where available. Record software versions, feed definitions, mesh sensitivity and any missing solver results.

# Reference exercises

Use one prompt at a time with the source archive. Record which files were
read, tool versions, fixes, runtime and deviations. These are exercises.
A passing reference script does not guarantee success for generated code.

## 1 • Build a receiver from a transmitter

> Read AGENTS.md and Example1_dipole_antenna.m. Keep the original unchanged.
> Build a separate function that predicts power at a real 50 ohm load
> from the same open-circuit voltage. Return microwatts, matched power
> and mismatch efficiency. Cross-check their ratio against
> 4 Re(Zant) Re(Zload) / abs(Zant+Zload)^2. Compare the matched result
> against the effective aperture. Explain the peak-phasor factor of two.

## 2 • Compare complex fields

> Read Example2_scattering_from_dielectric_sphere.m. Preserve the 1 GHz
> frequency, radius of one free-space wavelength and relative permittivity
> of two. Make a separate sweep for Divisions 6 and 11. Report unknowns,
> peak estimated matrix storage, elapsed time and relative complex L2
> errors in Ex and Hy against Mie. List interface exclusions. Plot real and
> imaginary differences on a common axis. Do not infer a rate from two meshes.

## 3 • Test the box trace

> Reproduce Example3_EFIE_MFIE_CFIE_PEC_test.m. Explain the plus half Gram
> term with outward normals. Vary alpha from 0 to 1 in steps of 0.25
> while reusing the two assembled systems. Scale both magnetic sides
> by eta. Verify the endpoints against the original solutions and
> tabulate interior field RMS. Report residuals separately.

## 4 • Internal patch

> Read Example4_MicrostripPatch.m. Identify the excitation sheet and
> freeze the reference plane. Compare N=4 and N=6 at 5 GHz. Tabulate
> complex differences from the corresponding HFSS port only. Explain
> which measurement would isolate feed discretization effects.

## 5 • Board edge

> Read docs/Example5/Derivation.md and Example5_BoardEdgePatch.m.
> Start with saved data. Compare reaction and current-jump readouts at
> all five frequencies using RMS complex difference in ohms. Label every
> saved curve. If resources permit, independently run SolveFlushPatch
> at 4.815 GHz and report the change from the stored reaction value.
> Keep port accuracy an open question.
