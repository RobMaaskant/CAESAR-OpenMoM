window.projects=[
  {
    "id": "array",
    "title": "Five feeds, one broadside beam",
    "tag": "Image theory",
    "prompt": "At 1 GHz build a five-element array of x-directed half-wave PEC strip dipoles of width \u03bb/100, spaced \u03bb/2 along y at height \u03bb/4 over infinite PEC. With 1 W total accepted power determine maximum +z gain by optimizing the complex feed voltages including coupling. Compare uniform voltages and uniform feed currents. Independently validate the answer.",
    "heading": "14.026 dBi maximum broadside gain",
    "summary": "Optimizing five complex feeds raises broadside gain by 0.135 dB over equal voltages. Equal currents already come within 0.033 dB of this optimum.",
    "caption": "Upper hemisphere. Radius follows the square root of linear gain. Surface colors give gain relative to the peak. The five strip symbols below are a separate plan view of the feed positions.",
    "bundle": false,
    "sha256": {
      ".pdf": "3b5d02d68c7e0433f2d9ed098d52a79c3435655264943f9ab0681839a4e9dbbb",
      ".png": "2fc8e1fbf6f97c78ec42416202ef29532bb77cfd1ace16e15f8c13ce70cb9105",
      ".json": "dfa0dfe2b261beb8be3ae363c50edd88d318805430e39370c26e650fe53a0237",
      "_challenge.m": "2d12c950cf1fadd9a8a21b8ae6cc3deb4fc96eb2619bb9f90a4f0c195779d4f5"
    }
  },
  {
    "id": "yagi",
    "title": "A seven-element Yagi-Uda",
    "tag": "Parasitic array",
    "prompt": "Design a seven-element Yagi\u2013Uda at 1 GHz. Optimize lengths and spacings for forward gain while maintaining useful 50 ohm matching and front-to-back ratio. Validate your design and show currents and pattern.",
    "heading": "13.523 dBi realized forward gain",
    "summary": "One driven strip, a reflector and five directors give 13.525 dBi along +y before mismatch. With a 50 ohm source, the calculated gain falls to 13.523 dBi.",
    "caption": "Far-field gain normalized to its peak. Radius follows field amplitude. The separate element diagram shows relative positions and lengths. It uses different scales along and across the boom.",
    "bundle": false,
    "sha256": {
      ".pdf": "9b5d8162a471818612b28d1d36e7f81e8cfec181c14ff84cbea2f581c47cb704",
      ".png": "519b0df029a5a6a15ac1230bef209970628c444331dd74988ce787f60fb28c84",
      ".json": "fb36c16696922ca54bd13f0e210eb6e9f3340365a87b225aa6247c22e96c1287",
      "_challenge.m": "d93870a88b856ae62cf4ed402bb1298d94e2c4695d23f984953f5c55d5353230"
    }
  },
  {
    "id": "plate",
    "title": "Radar echoes from a finite plate",
    "tag": "Scattering",
    "prompt": "Calculate monostatic radar cross section of a finite rectangular PEC plate through 180 degrees at 1 GHz. Compare with physical optics, show surface currents, check convergence and explain discrepancies near grazing.",
    "heading": "6.023 dBsm at broadside",
    "summary": "Physical optics predicts zero return at grazing. The finite plate retains edge currents. Its calculated grazing return is about -17.45 dBsm on the finest mesh.",
    "caption": "Centroid currents share a 35 dB scale. Below, radar cross section versus incidence angle compares MoM with physical optics. The display floor is -40 dBsm.",
    "bundle": false,
    "sha256": {
      ".pdf": "8e10444efcd3e81281cecf499bb2c0edb6d6ce160a4810c22320d2c65d59bb39",
      ".png": "2d8b3ee0b4d3403fcc0b4fd4d20cc77e1e4cdd77810a300ac340a15c87ee473b",
      ".json": "f7728967224f2932977c9e4d16d2008d756f66e4cc614145c7c05c4198500aff",
      "_challenge.m": "75bd8393052acfe302ec0bd9beeb03e7c4fc5a1d12d12a9b9ca0d7b69c6f303e"
    }
  },
  {
    "id": "lens",
    "title": "A sphere as a dielectric lens",
    "tag": "Dielectric focusing",
    "prompt": "Put a driven dipole behind a dielectric sphere and investigate directivity vs separation. Compare to the bare dipole and validate by independent power or mesh checks.",
    "heading": "7.864 dBi along the lens axis",
    "summary": "The best sampled clearance was 0.050 wavelengths. With a refined sphere, forward directivity rose from 2.188 to 7.864 dBi. This is a 5.676 dB increase over the isolated dipole.",
    "caption": "Normalized 3D pattern from the refined solution. Radius scales with the square root of directivity. The color scale uses dB relative to the strongest sampled direction.",
    "bundle": false,
    "sha256": {
      ".pdf": "0564657d95ce1917a04dd72831c08e9d75f3173e5fcf313c70105a63568268f8",
      ".png": "57b57b5cc8c47482ea28bc99565712e90cac041d0baf7794687ed6098eb8e240",
      ".json": "f70b64f06604bf82223c4d469b8bfc6c160ab8a3a0c39b48e6bb7b8f1396e55c",
      "_challenge.m": "b685acfab45e5b3dd89e82d638257d1d24cc68daffd1072cdd0e36e6df73ff05"
    }
  },
  {
    "id": "coupling",
    "title": "Two dipoles, two modes",
    "tag": "Multiport analysis",
    "prompt": "Place two parallel half-wave strips in free space. Sweep their separation, extract the coupled impedance and scattering matrices, and compare the even and odd excitations. Verify reciprocity, passivity and radiated power.",
    "heading": "-11.33 dB transmission at a quarter wavelength",
    "summary": "Even and odd drives excite different currents on two identical strips. The odd mode suppresses radiation normal to the array axis and directs the strongest lobes toward the two ends.",
    "caption": "Gains at a quarter-wavelength separation. Radius follows gain in dBi, clipped below -25 dBi. The shared scale permits a direct comparison. The strip colors identify relative voltage polarity.",
    "bundle": false,
    "sha256": {
      ".pdf": "2364024155758e36b0793c3b3fc5ccccc4e94a619e6c341a305fa5ad31aa8d31",
      ".png": "50ec372197d50f362c2e89340fa71491369d2f8db6487fe7b4aa61a4a00dd765",
      ".json": "5fe2147bf3ebb8aacda430cf9e8e029ed49393f5fdb64b3bb989edd421265ecc",
      "_challenge.m": "a2a926de41110afd375922cd89e6913f64ca23478b10be118bc513ba77841995"
    }
  },
  {
    "id": "huygens",
    "title": "Rebuilding a field from a surface",
    "tag": "Surface equivalence",
    "prompt": "Surround the radiating strip dipole with an imaginary closed surface, compute equivalent electric and magnetic currents, and reconstruct fields outside and inside. Validate exterior agreement and interior suppression under quadrature refinement.",
    "heading": "Exterior agreement and interior cancellation",
    "summary": "Sample both tangential fields on a closed sphere and replace the original dipole by two equivalent surface currents. Outside the sphere the field is recovered. Inside it almost vanishes.",
    "caption": "Left: electric sheet current on the sphere, relative to its maximum. Right: magnitude of reconstructed E on the xy plane. The dark annulus omits near-surface samples. Both displays span 40 dB relative to their own peak.",
    "bundle": false,
    "sha256": {
      ".pdf": "61d5f1d141f33d1634398059a9931c3f9c646f01ec9028fb17c9e6450fd49e00",
      ".png": "c06ecfc69e8c0209aef3acace2448943cf1b8cb92648fe82c6b3f0ac4831fa89",
      ".json": "4b7db54cbbb9d94819bb5cca0374ec0068d6a35f2167e74d07e69168c29b758c",
      "_challenge.m": "730d1c6c135529d8b10f9b1fcd51463b02ce86072f25cf2906e19a16129dcdfa"
    }
  },
  {
    "id": "mie",
    "title": "An off-axis scan through a sphere",
    "tag": "Mie scattering",
    "prompt": "Illuminate a dielectric sphere with a plane wave. Sample complex fields on an off-axis line through it. Compare the internal and external fields with Mie theory and measure convergence.",
    "heading": "1.75% electric field error",
    "summary": "A line offset from the symmetry axis reveals a longitudinal electric field as well as the incident polarization. Both components are included in the complex vector error.",
    "caption": "Total |Ex| along the probe line in V/m. Cyan shows PMCHWT. Orange dots show Mie samples. The shaded band marks the interior. Gaps exclude the two interface regions.",
    "bundle": false,
    "sha256": {
      ".pdf": "34088db34702a24324e760b52d9b6d0816f9461a19802c698ff45f7c83a1d4ea",
      ".png": "d2486d65c14f83c17830a64f3c0037d10e5df09532f6047a2cae5a081209a79e",
      ".json": "2009237a842ab256aec381bb8bde3a463281eb59bb3cea6485555b4cc4c84de7",
      "_challenge.m": "7c8555e31a4a9c2c89b5686499b516d054bdf5d11f43dff4f9495ed43dd02d6e"
    }
  },
  {
    "id": "focus",
    "title": "Focus a field in the near zone",
    "tag": "Near-field synthesis",
    "prompt": "Synthesize a 5 by 5 dipole array for a strong off-axis near-field focus with 1 W accepted. Map the electric field in a plane. Compare optimized feeds with broadside and geometric phase steering.",
    "heading": "84.58 V/m at the target",
    "summary": "With the same accepted power, complex feed optimization raises the field at the target by 11.40 dB over equal voltages and 0.89 dB over geometric phase steering.",
    "caption": "Plane at z = 1.35 wavelengths. Each map spans -1.5 to +1.5 wavelengths in x and y. Crosshairs mark the target. Colors share a linear scale in V/m.",
    "bundle": false,
    "sha256": {
      ".pdf": "7257d32919d3164e23d214d295145bdef22a7540b6d201254fbcee0c08b68a25",
      ".png": "810c429f307c660b96178739f7e5c9a7e6fa935dd95885e0646919fa1b806473",
      ".json": "2c016b07aabe215a09726992094f3f879328bed45a4268862989c4a689c396ee",
      "_challenge.m": "65391835c0c09bd296d67eb2f61bf3f6cb98a67ec88099d9a60596c5438b3311"
    }
  },
  {
    "id": "pythonmom",
    "title": "Build a Python MoM solver",
    "tag": "Python and OpenCL",
    "prompt": "Deliver a standalone open-source Python EFIE solver with GPU acceleration and a CPU reference. Package reusable functions, tests and a dipole example. Validate input impedance and gain against Example 1.",
    "heading": "89.19 + j40.98 ohm at 1 GHz",
    "summary": "A standalone Python EFIE implementation reproduces the baseline strip dipole. OpenCL assembles the dense matrix on the GPU. NumPy solves the linear system on the CPU.",
    "caption": "Left, normalized gain in the xy plane at 1 GHz on a linear field scale. Right, input resistance and reactance over 33 frequencies. The strip lies along x.",
    "bundle": true,
    "sha256": {
      ".pdf": "2ff02a95f9f7db7c27d62533b5dfd24b46810620ba358c7044ed64142d8f0c54",
      ".png": "2bc39317b1a04d29e24e31630a345d87414361b5ecbb3f3dff37cb4c87556bcd",
      ".json": "8951e26412aed64ab6854e7ff25a04813fb59f33b248049b31f6dce53d59e5bd",
      ".zip": "6562b59a3aeb361f651fb8bfff39934580015a95c45f9f733ac6131275aeb902"
    }
  },
  {
    "id": "printed",
    "title": "Printed dipoles on a substrate",
    "tag": "Printed array  /  Experimental",
    "prompt": "Model a printed dipole array on a finite dielectric. Compare with openEMS and HFSS where available. Record software versions, feed definitions, mesh sensitivity and any missing solver results.",
    "heading": "-9.12 dB coupling at 1 GHz",
    "summary": "Two center-fed strips share a finite dielectric board. A surface MoM calculation, an openEMS time-domain model and an HFSS finite-element model predict their mutual coupling.",
    "caption": "Board and ports at left. Solid curves show openEMS, dashed curves show HFSS, and circles mark MoM. All scattering parameters use 50 ohms. The values below use the direct HFSS solution at 1 GHz.",
    "bundle": true,
    "sha256": {
      ".pdf": "ebc12894afe1146559d87f63828457d474332304ad539725fed182d8037f724c",
      ".png": "e9da18a21489a3793793deb73e2684fc32924619bf4d403ab151fda95c13ee50",
      ".json": "594de6ecb0e22fed5d7e0ebb49e4fe9196d261671e35cb94be1303b3c2795fdd",
      ".zip": "50bd932de4cd577ed477b46d591e9ad8b5e9b835bf8c7a21049948c798695bdc"
    }
  }
];
