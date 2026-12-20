# PythonMoM 0.1.0

A standalone planar electric field integral equation (EFIE) solver for perfectly conducting sheets in free space. NumPy runs the reference calculation. The optional OpenCL kernel evaluates every ordered pair of half RWGs in double precision on a GPU. NumPy combines the signed contributions, solves the dense system and evaluates radiation. No MATLAB installation or saved solver data is needed.

## Run the example

Use Python 3.10 or newer. From this directory create a virtual environment and activate it.

```sh
python -m venv .venv
# Windows PowerShell
.venv\Scripts\Activate.ps1
# Linux or macOS instead
source .venv/bin/activate
```

For the CPU path run

```sh
python -m pip install .
python example.py --out cpu.json
python -m unittest -v
```

For GPU assembly install a vendor OpenCL driver supporting cl_khr_fp64, then run

```sh
python -m pip install ".[gpu]"
python example.py --gpu --out comparison.json
```

Set TEST_GPU=1 in the environment to exercise both implementations with the same unittest command. GPU mode raises an error if no suitable device is found. The example uses the first compatible GPU. The included pythonmom.json records one measured comparison.

## Use the API

```python
from pythonmom import C0, dipole, assemble, solve, far_field
from pythonmom.gpu import OpenCL

frequency = 1e9
model, feed = dipole(C0 / frequency)
backend = OpenCL(index=0)  # use None for CPU
Z = assemble(model, frequency, backend)
current, impedance = solve(model, Z, feed, voltage=1)
pattern = far_field(model, current, frequency, [[0, 1, 0], [1, 0, 0]])
print(impedance, pattern)
```

For other sheets use `mesh(vertices, triangles)` with xy coordinates in metres and conforming, counterclockwise, zero-based triangles. The caller must prevent overlapping faces and duplicate vertices. Each row of model.edges identifies the two endpoints of a full RWG. Choose the feed by row index. Its positive side is the first triangle encountered at that edge.

## Numerical model

The example uses a 149.896229 mm by 2.99792458 mm strip along x with staggered arm nodes and a centre square. A 1 V peak delta gap drives the diagonal of that square. The same 22 triangles and 21 unknowns are retained at all 33 frequencies from 800 to 1200 MHz.

For peak exp(+jωt) phasors the Galerkin integrand is

```text
j k η [ f_m · f_n − div(f_m) div(f_n) / k² ] exp(−jkR) / (4πR)
```

Each side carries ±ℓ(r−r_free)/(2A). The implementation cancels triangle areas against the normalized quadrature weights. For each observation point, the source integral of 1/R − k²R/2 and its first moment reduce to edge sums by the planar divergence theorem. The remaining kernel has limit −jk. A degree-five seven-point rule integrates the remainder on the source triangle and the resulting potential on the test triangle. This uniform rule differs from the distance-dependent integration in CAESAR OpenMoM Example 1.

The feed entry is ℓV, the terminal current is ℓ times the feed coefficient and accepted power is Re(V I*)/2. The far field returns r exp(jkr) E in volts. Gain uses accepted power, with a 1° xy cut sampled every 5° in JSON. An independent integration over 16 Gauss direction cosines and 36 azimuths checks radiated power.

## Checks and limitations

At 1 GHz compare with Example 1 at 89.32572 + j41.14850 Ω and 2.184 dBi. The example requires less than 0.5 Ω complex error and 0.01 dB peak gain error. The measured result was 89.19161 + j40.97555 Ω and 2.18315 dBi. The JSON includes residuals, power balance and CPU/GPU relative differences. Timings are the median of five warm assembly calls after one warm-up, including transfers and signed combination. They exclude context creation, compilation, the solve and radiation.

This small-model solver uses quadratic matrix storage and a dense CPU solve. The tolerances apply to this dipole only. For other geometries assess mesh and integration convergence separately. Long, narrow triangles, electrically large panels and severe cancellation can degrade accuracy. The model omits thickness, material loss, substrates and feed hardware.

Released under the MIT license.
