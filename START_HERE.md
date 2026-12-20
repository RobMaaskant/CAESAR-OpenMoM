# First solve

## With a coding agent

1. Install a local coding agent such as [Codex](https://developers.openai.com/codex/quickstart/) and sign in.
2. Extract the Examples ZIP. Open the CAESAR-OpenMoM folder containing AGENTS.md.
3. Send this first message, then choose a task from prompts/README.md.

    Read the extracted archive starting with AGENTS.md, START_HERE.md and docs/API.md.
    Check my MATLAB and compiler setup. Build the seven MEX functions.
    Run the unchanged dipole example and compare impedance and gain
    with the reference. Show the commands and report any missing dependencies.

For a Python-only project skip the MATLAB build and use the Python brief.
The worked Python source ZIP in the full lab has separate installation steps.

## Run the MATLAB reference yourself

Use a fresh MATLAB session at the root of an extracted source package.
The tested environment is 64-bit Windows with MATLAB R2026b and MinGW-w64
(C11, complex arithmetic and POSIX threads). Set MW_MINGW64_LOC to the
compiler root containing bin/gcc.exe before starting MATLAB. The scripts use
the separate-complex MEX API. Use a compatible compiler for your release.

~~~matlab
restoredefaultpath
run('src/c/mex/CompileAll.m')
cd src/matlab/projects
Example1_dipole_antenna
~~~

Look for roughly 89.33 + j41.15 ohm, 2.184 dBi peak in the xy cut and
15.69 microwatts at the conjugate load. The two broadside directions
are equivalent. A different feed or mesh changes these values.

With the gateways built, return to the root and run caesar_verify.
Use caesar_verify('full') for the larger box and dielectric sphere tests.
Reserve several GB of memory and allow minutes for the dense sphere solve.

Run verify_receiver for the 50 ohm extension. It should deliver about
13.285 microwatts versus 15.694 at conjugate match. Run verify_patch_replay
to check the stored three-solver comparison without recompiling. For a new
board-edge calculation, see docs/Example5/README.md. The examples-only
archive omits the interactive lab and the release maintenance tools.

## First prompt

> Read AGENTS.md and docs/API.md. Run the unchanged 1 GHz dipole and
> report the input impedance, peak gain and matched received power.
> Derive an independent effective-aperture check from the gain and
> incident flux. Show units and report the discrepancy. If MATLAB is
> unavailable, give me runnable code and label the results unmeasured.

If using a chat upload, attach the generated Context.md and the source
ZIP. Ask which files the assistant can actually read. Extract locally
if the environment cannot access archives. Only the source package
contains the complete build and reference inputs.

## Troubleshooting

- Missing gateway: run CompileAll from the root, then inspect
  which fm_EJ_fn -all from the example session. Remove stale paths.
- Compiler failure: verify the C compiler supports pthreads and complex.h.
  On Windows check getenv('MW_MINGW64_LOC') and the bin directory.
- Unexpected results: restore default paths in a new session, rebuild
  and run the unchanged example. Check the feed index and units first.
- No MATLAB: read docs/main.pdf, view docs/index.html locally and inspect
  the saved comparisons. The browser does not run the solver.
