# Reproduce the ten challenges

Each row links the report and numerical record. The full source archive retains the generated implementations for reproduction.
For a fresh attempt, use the [briefs](../prompts/README.md) with the Examples
ZIP first. The five reference examples supply the underlying methods.

Study | Result | Samples
---|---|---
[Five feeds, one broadside beam](challenges/array.pdf) | 14.026 dBi maximum broadside gain | [JSON](challenges/array.json)
[A seven-element Yagi-Uda](challenges/yagi.pdf) | 13.523 dBi realized forward gain | [JSON](challenges/yagi.json)
[Radar echoes from a finite plate](challenges/plate.pdf) | 6.023 dBsm at broadside | [JSON](challenges/plate.json)
[A sphere as a dielectric lens](challenges/lens.pdf) | 7.864 dBi along the lens axis | [JSON](challenges/lens.json)
[Two dipoles, two modes](challenges/coupling.pdf) | -11.33 dB transmission at a quarter wavelength | [JSON](challenges/coupling.json)
[Rebuilding a field from a surface](challenges/huygens.pdf) | Exterior agreement and interior cancellation | [JSON](challenges/huygens.json)

## Four more projects

- [Off-axis dielectric sphere](challenges/mie.pdf) compares the complex electric and magnetic fields on a line with Mie theory. [Samples](challenges/mie.json)
- [Near-field synthesis](challenges/focus.pdf) solves for 25 feeds and maps three excitations on a plane. [Samples](challenges/focus.json)
- [Python EFIE](challenges/pythonmom.pdf) includes a CPU implementation and optional OpenCL assembly. [Installation](../projects/pythonmom/README.md) · [Source ZIP](challenges/pythonmom.zip) · [Samples](challenges/pythonmom.json)
- [Printed array](challenges/printed.pdf) compares CAESAR, openEMS 0.37.0 and HFSS 2025.1.0. This comparison remains experimental. [Solver instructions](../projects/printed/README.md) · [Samples](challenges/printed.json)

## Run the eight MATLAB-only studies

Start at the full repository root with a [configured compiler](../START_HERE.md).
Use a new folder for each run. The Yagi optimizer can resume a trusted
checkpoint if one exists. Select a single study by shortening the cell array.

~~~matlab
restoredefaultpath
root = pwd;
run('src/c/mex/CompileAll.m')
addpath(fullfile(root,'docs','challenges'))
out = tempname;
mkdir(out)
disp(out)
for tag = {'coupling','huygens','lens','plate','array','yagi','mie','focus'}
    name = tag{1};
    d = feval([name '_challenge'],root,fullfile(out,name));
end
~~~

Compare each new JSON file with its linked record above. Check the units,
excitation and normalization first. The report explains which quantities
to compare when platform or mesh changes preclude exact reproduction.
Keep original files for comparison. See [release instructions](RELEASE.md)
to rebuild the figures and reports after review.

## What was checked

For the original six studies, a second run from extracted sources with seven freshly compiled MEX
gateways reproduced every exported physical value in MATLAB R2026b
Update 1 on Windows x64. Only the plate's timing fields changed. Local
elapsed times after compilation ranged from 3.5 s for the equivalent
surface to 233 s for the full Yagi search. These times exclude agent
development and report preparation.

The sphere line and focus studies were repeated against the rebuilt gateways
using a single MATLAB computational thread. Their small floating point
differences left the quoted results unchanged. The Python package also
passed its five tests after wheel installation on CPU and with Intel
OpenCL enabled. The printed project compares three solvers.
The HFSS adaptive run and sweep converged. The comparison covers port
parameters only. The far-field patterns come from CAESAR.

The array optimum applies to one geometry with five freely adjustable
complex drives. The Yagi result is a local design. The lens maximum lies
at the edge of the sampled interval. Physical optics omits finite-edge
effects. The two-port checks test network consistency. The equivalent
surface calculation uses the same source solution for both fields.
Numerical repeatability alone cannot establish experimental accuracy.

The project briefs summarize iterative work with OpenAI Codex
(gpt-6.3-astra). The shared report generator used the recorded MATLAB
samples. A new agent may choose different dimensions or a different feed.
Document those choices before comparing results.
