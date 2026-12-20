# Source and attribution review

OpenAI Codex (gpt-6.3-astra) assisted with the ten challenge studies.
The briefs were edited for reuse. They summarize iterative development
with multiple agents, solver runs and review. A shared Python renderer
turned recorded numerical outputs into the reports and previews. These
studies do not measure one-shot success or typical development times.

This release packages the five-example CAESAR MoM source set
and its seven MATLAB gateways. The theory document credits Rob Maaskant.
The bundled scripts and C source are preserved in their supplied layout.
The examples contain no requirement to install HFSS or openEMS for replay.

Rob Maaskant is the author and copyright holder. The MIT software license
and CC BY 4.0 documentation license cover project-owned works.
MATLAB and compilers are separate dependencies.

The printed array includes newly computed openEMS and HFSS data and scripts
for repeating the comparison. The pattern cuts are from CAESAR. The standalone Python
solver carries its own MIT notice.

Examples 4 and 5 include simulation comparisons. See projects/HFSS,
projects/BoardEdge and docs/Example5 for the comparison data and methods.
No rights to external software or third-party data are implied.

AI assistance was used for development, packaging, documentation and
verification. The validation record describes executed numerical checks.
The maintainers should review generated changes, scientific statements,
attribution and limitations before release. A prompt alone is not evidence
that a simulation ran.
