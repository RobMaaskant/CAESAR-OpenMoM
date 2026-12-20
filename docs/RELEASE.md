# Preparing a candidate

1. Confirm attribution, authors, version, license scope, and rights to
   the code, figures and third-party solver comparisons. See PROVENANCE.md.
2. Build from a fresh copy. Run caesar_verify and caesar_verify('full').
   Inspect the raw record before replacing the reference. Review any change
   in mesh, quadrature or regression limits. Record the compiler separately.
3. For an intentional refresh run python tools/package.py --refresh after
   both checks. Review the changed validation files. Run python tools/package.py
   to package existing evidence without MATLAB. Use Python 3.10+ and ReportLab
   (pip install reportlab). Archives and hashes appear in dist/.
4. Check the source inventory against the intended public tree. Only files
   explicitly listed in tools/public.txt enter the archives. Update that list
   for new files. Do not add scratch data, credentials or binaries.
   For documentation changes alone use python tools/package.py --context.
   Run python tools/check_preview.py to test the resulting distribution.
5. Extract the ZIP into an empty directory. Repeat the quick check there.
   Open docs/index.html locally and compare displayed values to the report.
   Test the standalone Lab.html too. See [visuals](VISUALS.md) to refresh the figures.
6. Before tagging, set the intended version in CITATION.cff, add the actual
   author identifiers, repository URL and date, and update CHANGELOG.md.
   Rebuild the artifacts. Validate CFF and review the exact Git diff.
   Confirm that the downloadable context matches docs/Context.txt.
   Include the extracted scientific examples in a separate clean check.
   The examples ZIP excludes release tools, the website and validation records.
7. For GitHub Pages use the docs directory on the default branch. Enable
   Zenodo before creating a public GitHub release. Check the resulting
   record, license scope, creator list and version DOI. Use the concept DOI
   on the landing page. Keep released snapshots immutable.

The context includes the introductory example and excerpts of the contract.
Share the ZIP for execution. The examples ZIP is a source subset with the
required C and MATLAB helpers. Use the complete archive for documentation
and maintenance.

## Updating the challenge collection

In the full repository see docs/CHALLENGES.md. Review the MATLAB outputs,
model attribution, run date and hard-coded captions before rendering.
Use Python with ReportLab and put Poppler's pdftoppm on PATH. From the
repository root run the following commands.

~~~sh
python tools/bundles.py
python tools/challenges.py
python tools/package.py --context
python tools/check_preview.py
~~~

Inspect the reports and browser charts after any data change. The build
checks the hashes of all ten projects, including source bundles, sample files, previews and PDFs.
Rebuilding the downloads from the checked-in assets needs no Poppler.
