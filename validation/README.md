# What the checks establish

The [full MATLAB record](record.json) includes raw plot samples and SHA-256
digests of the source inputs. Windows x64, MATLAB R2026b Update 1 and
MinGW-w64 GCC 6.2.0 were used. Treat this as a tested local configuration,
without assuming vendor support or portability.

From the extracted root run the following in a fresh MATLAB session.

~~~matlab
restoredefaultpath
run('src/c/mex/CompileAll.m')
verify_reactions
caesar_verify
caesar_verify('full')
verify_receiver
verify_patch_replay
~~~

The independent reaction test uses two separated RWG supports, a complex
wavenumber and impedance, and a direct scalar Green function and gradient.
Tensor Gauss rules at orders 10 and 16 on mapped triangles check reference
refinement. The maximum relative difference across E, H, n-cross E and
n-cross H was 7.13e-13 or less in the Windows run. The acceptance limit
is 1e-8 for this smooth interaction. On a second mesh, edge midpoint
quadrature integrates the local quadratic products. The largest absolute
Frobenius difference across three overlap matrices was 1.62e-16, with a
limit of 1e-12. This test does not exercise singular or touching field pairs.

The quick run checks impedance within 0.05 ohm in the complex plane of
89.3257 + j41.1485 ohm, gain within 0.005 dB of 2.1835 dBi and power
within 0.02 microwatts of 15.693658 microwatts. A solve residual below
1e-9 and relative power consistency below 0.001 are required. The latter
uses peak incident flux times effective aperture, lambda squared times
linear gain divided by 4 pi. It shares the simulated pattern. It is a
normalization check. Gram symmetry, cancellation of the two crossed
overlaps and finite crossed electric entries provide additional checks.

The full run adds a 1,848-RWG PEC box and a 7,260-unknown PMCHWT sphere.
The interior RMS fractions must be below 0.5%, 1.2% and 0.6% for EFIE,
MFIE and CFIE. Each axial complex L2 error against Mie must be below
1.5%. The sphere excludes interface points. These local regression limits
were selected around the supplied baseline. They are not accuracy guarantees
for other models. The field plot displays magnitudes, whereas the error
uses complex samples.

## Optional patch experiments

From src/matlab/projects run Example5_BoardEdgePatch for a saved replay.
For a new calculation run the following in that folder after compilation.

~~~matlab
addpath('BoardEdge')
R = SolveFlushPatch(4.815,3);
disp(R.Zin)
~~~

Run Example4_MicrostripPatch separately for the 5 GHz internal feed.
The default 7,943-unknown calculation returned 84.0428 + j123.0665 ohm,
7.711 dBi broadside gain and radiated to accepted power of 96.81%.
Its supplied HFSS comparison gives 58.655 + j84.536 ohm and 7.924 dBi.
It uses a different reference plane. Neither patch is an acceptance test.
See [the flush-port comparison](../docs/Example5/README.md).

### Optional clean sweep

Make a disposable extraction, rebuild the seven gateways and start a
fresh MATLAB session. In Example5_BoardEdgePatch.m change only RunMode
from 'reference' to 'sweep'. Run from src/matlab/projects after
restoredefaultpath. The helper resolves the C and MATLAB folders from
its own location. Retain the five original frequencies and port level 3.

The clean Windows run took 768.7 seconds for 5,638 unknowns per frequency.
Comparing recomputed and stored complex impedance across all five samples
gave the following absolute differences in ohms.

| Readout | RMS | Maximum |
|---|---:|---:|
| Reaction | 1.054e-12 | 1.594e-12 |
| Current jump | 1.761e-12 | 3.385e-12 |

The largest relative linear residual was 2.058e-13. Both gain cuts and
the sampled complex current at 4.815 GHz reproduced the saved arrays
exactly on this machine. HFSS and openEMS were compared through their
stored reference outputs. The RMS differences between the CAESAR
reaction and those solvers are 18.061 and 5.872 ohm respectively.
The numerical repeatability leaves the physical port discrepancy open.
