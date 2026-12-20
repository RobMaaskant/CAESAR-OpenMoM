# Rebuild the interactive lab

The offline site uses plain HTML, CSS and JavaScript. No server, analytics,
remote library or solver is contacted. Open docs/index.html after extraction.
Rotate a model with a pointer or the arrow keys. Use the quantity selector
to change formulations. Pause motion before inspecting a phase snapshot.

With the MEX gateways compiled, run these from the root of a fresh MATLAB session.

~~~matlab
caesar_verify
verify_reactions
caesar_verify('full')
export_gallery
export_scattering
verify_patch_replay
verify_receiver
~~~

Use python tools/package.py --refresh after reviewing the numerical checks.
Run python tools/check_preview.py after packaging. These commands refresh
the reference files and distribution. Inspect the changes before committing.

## Interpretation

- For the sphere, the colors depict current-vector magnitude at triangle
  centroids in dB relative to 1 A/m. Mie currents use projected facet
  centroids. Instantaneous magnitude is the norm of the real part of the
  complex current multiplied by exp(j phase). The playback speed is arbitrary.
- Dipole gain comes from electric-field probes at 100 wavelengths on a
  five-degree polar and azimuth grid. Radius scales with linear gain.
  The xy cut is checked against Example 1. A solid-angle quadrature gives
  mean linear gain about 0.999. The inset strip has an independent size.
  The thin-wire comparison uses the [half-wave pattern](https://courses.grainger.illinois.edu/ece477/fa2026/notes/Lect7-after.pdf#page=40)
  cos²(pi u / 2) / (1 - u²), where u is the direction cosine along the
  strip. Normalize by its mean using 10,000 midpoint samples on [0,1]
  and symmetry. The endfire limit is zero. Gain in dB is floored at -40
  for the rectangular cut only.
- For the box, the CFIE centroid current is integrated with outgoing-wave
  far-field phase exp(+j k rhat dot rprime). Remove its longitudinal
  component. The scattering cross section is 4 pi times squared far-field
  magnitude for the 1 V/m illumination. Radius scales with its square root.
  Color uses dB relative to one square metre. A 33-direction check compares
  magnitudes against the gateway field at 200 wavelengths. This check shares
  currents with the plotted solution. It does not validate the currents
  against an independent solver.
- The monochromatic pattern surfaces are angular plots. Their radii do not
  encode physical distances. Inset meshes are drawn over them for clarity.
  The color scale on a pattern belongs to the field. Inset current colors
  use the top 30 dB relative to the respective current maximum.
- The patch gains are two stored principal-plane cuts. A three-dimensional
  pattern cannot be determined from those cuts alone. The plots preserve
  signed angle and the original five frequencies without frequency alignment.
