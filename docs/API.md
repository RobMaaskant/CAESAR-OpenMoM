# MATLAB and MEX interface

Use SI units, peak phasors and exp(+j omega t). The outgoing scalar
Green function is exp(-j k R)/(4 pi R). Reactions are bilinear. In MATLAB
use .' for a plain transpose. Use conjugation in time-average power.

## Mesh boundary

Read the array preparation in Example1_dipole_antenna.m. The MATLAB mesher
stores one entity per row with one-based indices. Convert exactly once for C.

| Input | Storage at the gateway |
|---|---|
| Nodes | 3 by Nv real double, metres |
| Tris | 3 by Nt uint32 node IDs |
| Tri_rc, Normals | 3 by Nt real double centroids and consistently oriented unit normals |
| Areas | Nt positive doubles in square metres |
| RWGs | 6 by Nb uint32 |
| RWG_l | Nb positive double shared-edge lengths in metres |
| S, O | uint32 source and observation ID vectors |
| k, eta | complex double scalars in rad/m and ohms |
| plan | real double with four columns |

All IDs at this boundary start at zero. Each RWG column contains the plus
free vertex, first edge vertex, minus free vertex, second edge vertex, plus
triangle and minus triangle. The output has numel(O) rows and numel(S)
columns. Check indices against the relevant vertex, triangle or RWG count.
Reject degenerate triangles and verify common edges. Use nonempty selections
and full arrays. The low-level C code reads raw memory.

~~~matlab
geo = {Nodes,Tris,Tri_rc,Normals,Areas,RWGs,RWG_l,S,O};
local = {Nodes,Normals,Areas,RWGs,RWG_l,S,O};
E = fm_EJ_fn(geo{:},complex(k),complex(eta),plan);
H = fm_HJ_fn(geo{:},complex(k),plan);
nE = n_fm_EJ_fn(geo{:},complex(k),complex(eta),plan);
nH = n_fm_HJ_fn(geo{:},complex(k),plan);
M = fm_fn(local{:});
C = n_fm_fn(local{:});
D = fm_n_fn(local{:});
~~~

Plan rows contain a centroid distance threshold in metres, observation
quadrature count, source count and subtraction depth. Use the nearest
example's tested counts, increasing thresholds and a last threshold of Inf.
Refine integration independently of the mesh. Keep k nonzero.

## From equation to source

Search the LaTeX labels in docs/main.tex. Each gateway is in the matching
src/c/<gateway>.c file. Shared numerical routines live in common.c.

| Theory or identity | Code and evidence |
|---|---|
| Max1, Gfree, nablaG | Fields and kernel gradient. Compare complex fields with the Mie series in Example 2. |
| Reaction1 | Test E or H with an RWG using fm_EJ_fn or fm_HJ_fn. Example 2 combines both media. |
| fmHfn, EqfmHJfn | Magnetic reaction. Check the principal value and trace separately in Example 3. |
| Normal-crossed test | n_fm_EJ_fn and n_fm_HJ_fn use n cross f on the observation side. |
| Local overlap | fm_fn tests f against f. n_fm_fn crosses the test and fm_n_fn crosses the source. Their sum should vanish on the same facets. |

For the dipole use Z = -E, b(port) = edge length times peak voltage,
and feed current = edge length times the port coefficient. A coefficient
alone has units A/m. For the closed PEC box use the outward normals and
the Example 3 MFIE matrix nH + M/2 with its matching excitation. Re-derive
the jump if changing side, testing or normal. Follow the actual dielectric
block equations for Example 2. Avoid transferring the PEC sign recipe.

## Scope of evidence

The dipole checks the feed, radiation and reception chain. The sphere
checks two complex field components along one axis. The box checks
interior cancellation at sample points. None establishes a uniform
operator error bound. The two patch models have different reference
planes. See docs/Example5/Derivation.md for the flush port.
