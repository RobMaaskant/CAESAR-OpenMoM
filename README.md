# CAESAR OpenMoM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25453576.svg)](https://doi.org/10.5281/zenodo.25453576)
[![Check distribution](https://github.com/RobMaaskant/CAESAR-OpenMoM/actions/workflows/preview.yml/badge.svg)](https://github.com/RobMaaskant/CAESAR-OpenMoM/actions/workflows/preview.yml)

**Build your own electromagnetic simulator in minutes!**

[Interactive lab](https://robmaaskant.github.io/CAESAR-OpenMoM/) · [Downloads](https://github.com/RobMaaskant/CAESAR-OpenMoM/releases) · [Cite](CITATION.cff) · [MIT software](LICENSE) · [CC BY 4.0 documentation](LICENSE-DOCUMENTATION)

CAESAR OpenMoM gives coding agents a starting point for building custom
Method of Moments (MoM) solvers. Use the MATLAB examples and C kernels to
design an antenna or analyze scattering, then check the predictions
against analytical solutions, independent solvers or mesh refinements.

> Can you maximize the broadside gain of five center-fed half-wave
> dipoles above a ground plane and independently check the answer?

With half-wave spacing and a quarter-wave height, optimizing the five
complex voltages gives **14.026 dBi** for 1 W accepted. Equal voltages
give **13.891 dBi**. See the [array report](docs/challenges/array.pdf)
for the feed weights, mesh study and thin-wire comparison.

[Try a new prompt](prompts/README.md) · [Reproduce a study](docs/CHALLENGES.md)

Choose a picture to read its report. Open **docs/index.html** locally
to rotate the radiation patterns, inspect cuts and copy complete prompts.

[<img src="docs/challenges/array.png" width="31%" alt="Five feeds, one broadside beam">](docs/challenges/array.pdf) [<img src="docs/challenges/yagi.png" width="31%" alt="A seven-element Yagi-Uda">](docs/challenges/yagi.pdf) [<img src="docs/challenges/plate.png" width="31%" alt="Radar echoes from a finite plate">](docs/challenges/plate.pdf)

[<img src="docs/challenges/lens.png" width="31%" alt="A sphere as a dielectric lens">](docs/challenges/lens.pdf) [<img src="docs/challenges/coupling.png" width="31%" alt="Two dipoles, two modes">](docs/challenges/coupling.pdf) [<img src="docs/challenges/huygens.png" width="31%" alt="Rebuilding a field from a surface">](docs/challenges/huygens.pdf)

### Build your own solver

Ask an agent to create a [standalone Python EFIE solver](projects/pythonmom/README.md).
The [GPU report](docs/challenges/pythonmom.pdf) compares its dipole
impedance and gain with Example 1. Download the [Python source](docs/challenges/pythonmom.zip)
to try it without MATLAB. Other projects include [near-field synthesis](docs/challenges/focus.pdf),
[an off-axis Mie scan](docs/challenges/mie.pdf) and [printed dipoles](docs/challenges/printed.pdf).

For an independent attempt give your agent the [Examples ZIP](https://raw.githubusercontent.com/RobMaaskant/CAESAR-OpenMoM/main/docs/Examples.zip) and a
brief. For a worked solution use the full repository. The studies took
multiple iterations. Setup and solve times depend on the problem and machine.

[First solve](START_HERE.md) · [Theory](docs/main.pdf) · [API](docs/API.md) ·
[Agent guide](AGENTS.md) · [Prompts](prompts/README.md) · [Evidence](validation/README.md)

## Local preview

For a fresh calculation, set up a C11 compiler with pthreads and complex
arithmetic. From the repository root in MATLAB use

~~~matlab
run('src/c/mex/CompileAll.m')
verify_reactions
caesar_verify
~~~

The seven C gateways evaluate electric and magnetic reactions and local
RWG overlaps. The MATLAB examples handle meshing, excitation, system
assembly, solution and fields. Read [the gateway contract](docs/API.md)
before changing indices or signs.

| Project in src/matlab/projects | What to check | Status |
|---|---|---|
| [1 · Dipole](src/matlab/projects/Example1_dipole_antenna.m) | Impedance, gain and receive power | Quick test |
| [2 · Dielectric sphere](src/matlab/projects/Example2_scattering_from_dielectric_sphere.m) | Axial fields against Mie theory | Full test |
| [3 · PEC box](src/matlab/projects/Example3_EFIE_MFIE_CFIE_PEC_test.m) | Interior cancellation | Full test |
| [4 · Internal feed](src/matlab/projects/Example4_MicrostripPatch.m) | Feed sensitivity | Experimental |
| [5 · Board edge](docs/Example5/README.md) | Compare three solvers and two port readouts | Experimental, saved data by default |

## Working with an agent

Open the extracted repository as a workspace. Ask the agent to read
AGENTS.md and START_HERE.md explicitly. For chat uploads, use the generated
context plus the source ZIP. Confirm what the agent can access. The
[receiver exercise](prompts/README.md) is a first extension.

Run verify_receiver to check the 50 ohm case. The [interactive
lab](docs/VISUALS.md) uses real and imaginary surface currents, computed
patterns and stored software comparisons. [Download the reading
copy](docs/Context.txt) for an assistant without direct repository access.
The [verification record](validation/README.md) distinguishes fresh solves,
independent references and saved data.

## Credit and scope

Maaskant, R. (2026). *CAESAR OpenMoM* (v0.1.0) [Software]. Zenodo.
[https://doi.org/10.5281/zenodo.25453577](https://doi.org/10.5281/zenodo.25453577)

See [CITATION.cff](CITATION.cff), [MIT software terms](LICENSE) and
[CC BY 4.0 documentation terms](LICENSE-DOCUMENTATION).
Credit Rob Maaskant and cite the version used. See [data sources and AI assistance](PROVENANCE.md).
[Rebuild the distribution](docs/RELEASE.md).
