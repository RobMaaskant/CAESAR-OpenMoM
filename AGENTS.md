# Working with CAESAR OpenMoM

For a fresh challenge, work only from the user's brief, theory, API and
reference examples. Leave the worked challenge scripts, sample data,
reports and site assets unopened until your design and validation are
recorded. For reproduction, run the supplied script in a new output folder.
Deliver source, raw samples and a PDF with the geometry, setup, results,
checks, discrepancies and limitations. Record the AI product and model
if disclosed, MATLAB release, compiler, OS and commands. Mark unknowns.

Read START_HERE.md and docs/API.md before assembling a system. Identify the
nearest reference script in src/matlab/projects and read it in full. Use
docs/main.tex for derivations. Treat disagreements between theory, example
and source as findings to investigate. Record the exact convention used.

1. State geometry, materials, frequency, excitation, observable and reference
   plane. Identify an independent comparison before writing the solver.
2. Keep the reference scripts intact. Develop a named function in a separate
   folder. Resolve paths from its location and specify all dependencies.
3. Keep MATLAB mesh numbering one-based until the gateway boundary. Check
   dimensions, orientation, indices and finite values before entering C.
   Use only known valid inputs with these low-level gateways.
4. Use peak phasors and exp(+j omega t). Preserve each formulation's signs,
   trace and normalization. Keep reaction products bilinear. Power uses
   conjugation. Explain any changes in terms of the governing equation.
5. Run the smallest relevant regression first. Report MATLAB and compiler,
   mesh size, quadrature, measured error, threshold and run command. Vary
   mesh and quadrature separately. Explain skipped tests and mismatches.
6. Never change a baseline to fit an observation. Keep raw solver data,
   derived plots and independent checks distinguishable. Mark saved-data
   replay explicitly. Examples 4 and 5 are experimental.
7. For release work read docs/RELEASE.md. Regenerate the portable context
   with tools/package.py. Keep local machine paths and binaries out of it.

No ACA gateway, CBFM integration or microwave network package is included
in this edition. Do not copy API assumptions from similarly named projects.
