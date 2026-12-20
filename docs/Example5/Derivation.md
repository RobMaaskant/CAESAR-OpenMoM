# Driven PMCHWT for a flush microstrip port

## Problem and conventions

Use peak phasors with $\exp(+j\omega t)$, $G_r=\exp(-jk_r R)/(4\pi R)$ and one normal $\mathbf n$ pointing from dielectric $i$ into air $o$. Let the closed substrate surface be the union of exposed dielectric $D$, zero-thickness PEC $C$, and the voltage sheet $P$. There is no incident wave. This is a prescribed tangential electric field model. A real connector or a general HFSS modal field may have a different distribution.

At the front face $\mathbf n=-\hat{\mathbf y}$ and $h=1.575$ mm. Use $e=\hat{\mathbf z}/h$ on the $1.6$ mm wide port. On $P$, $E_{it}=E_{ot}=Ve$, on $C$ both vanish, and on $D$ both tangential fields are continuous. These are boundary values of the total field. No independent physical magnetic sheet is inserted.

Use the same normal for both stored traces,

$$
J_r=\mathbf n\times H_r,\qquad M=-\mathbf n\times E_t.
$$

The air representation uses $(J_o,M)$ and the dielectric representation uses $(-J_i,-M)$. The physical electric sheet current is $J_o-J_i$, which vanishes on $D$. The current **delivered to the antenna** for this voltage polarity is

$$
I=\int_P e\cdot(J_i-J_o)\,dS,\qquad Z_{\rm in}=V/I,\qquad P_{\rm in}=\tfrac12\Re(VI^*).
$$

For a uniform field this is the height average of the transverse current. Reversing the definition of the voltage also reverses the positive current direction.

## Operators and limiting values

Write $A_r=-E_r^J$ and $K_r=\mathrm{PV}\,H_r^J$ with tangential projection understood. For a tangential density $a$, with $S_r$ denoting convolution with $G_r$,

$$
A_r a=j k_r\eta_r [S_r a+k_r^{-2}\nabla S_r(\nabla_s\cdot a)]_t,\qquad
K_r a=[\mathrm{PV}\,\nabla\times S_r a]_t.
$$

CAESAR evaluates the Galerkin matrices with `-fm_EJ_fn` and `fm_HJ_fn`. By duality $E^M=-K_r M$ in principal value and $H^M=-A_r M/\eta_r^2$. Put $B_r=A_r/\eta_r^2$ and $R a=\mathbf n\times a$. The exterior trace of $H^J$ is $KJ-RJ/2$, the interior trace is $KJ+RJ/2$. Apply the representation signs only once. The physical tangential fields are

$$
\begin{aligned}
E_o &= -A_oJ_o-K_oM+\tfrac12 RM, &
E_i &= A_iJ_i+K_iM+\tfrac12 RM,\\
H_o &= K_oJ_o-B_oM-\tfrac12 RJ_o, &
H_i &= -K_iJ_i+B_iM-\tfrac12 RJ_i .
\end{aligned}
$$

On $D$ subtraction eliminates the jumps because the traces are shared. On $C\cup P$, use $RM=E_t$, giving

$$
\begin{array}{lll}
D:& A_iJ_i+A_oJ_o+(K_i+K_o)M=0,
& K_iJ_i+K_oJ_o-(B_i+B_o)M=0,\\
C\cup P:& A_iJ_i+K_iM=Ve/2,
& A_oJ_o+K_oM=-Ve/2 .
\end{array}
$$

In the second line $e$ is zero on metal. The $1/2$ appears because $K$ is principal value. Adding an extra full voltage drive would double count the boundary field.

## RWG assembly

Write $M=V m+\eta_0 U a$. On $P$, $m=-Re=\hat{\mathbf x}/h$. On $C$, $m=0$. On $D$ use a conforming extension. For each edge of a port triangle, the coefficient is its flux density $m\cdot\nu$ with outward in-plane conormal $\nu$, multiplied by the RWG support sign. This is exact for a constant vector on the two port triangles. It gives zero flux across the line and ground contacts. The two lateral RWGs continue onto the exposed sidewall. Truncating their support would introduce an artificial discontinuity. $U$ selects the remaining RWGs with both triangles in $D$. Different conforming extensions differing by a vector in the range of $U$ are absorbed by $a$.

$T_i$ and $T_o$ extract the regional electric coefficients from the global vector $j$. They share each RWG touching $D$, and use independent coefficients on edges with both incident triangles in $C\cup P$. Let $w_l=\int_P f_l\cdot e\,dS$ and $v=(T_i^T-T_o^T)w$. With $x=(j,a)$,

$$
Z=\sum_{r=i,o}
\begin{bmatrix}
T_r^T A_r T_r & \eta_0 T_r^T K_r U\\
\eta_0 U^T K_r^T T_r & -\eta_0^2 U^T B_r U
\end{bmatrix},
\quad
g=\begin{bmatrix}v/2\\0\end{bmatrix}
+\sum_{r=i,o}\begin{bmatrix}
-T_r^T K_r m\\
+\eta_0 U^T B_r m
\end{bmatrix},
\quad Zx=Vg.
$$

All products use ordinary transpose for reciprocal reaction. CAESAR symmetrizes $A_r$ and uses the transpose of the tested coupling for the other block. $m$ is in physical units per volt, so no extra $\eta_0$ multiplies the first forcing block. The C functions are unchanged.

## Port reaction and the missing test

The direct coefficient readout is $I_J=v^Tj$. A second estimate follows by testing the magnetic trace with the same extension used for the drive. The definition of $m$ and continuity on $D$ give

$$
I=-\langle m,H_o-H_i\rangle .
$$

Indeed $m\cdot(H_o-H_i)=e\cdot(J_o-J_i)$ on $P$ and the extension contributes zero on $D$ for the exact fields. Insert the one-sided limits. The jump of the electric current contributes **half** of the coefficient readout,

$$
I_H=\tfrac12 v^Tj-\sum_{r=i,o}m^T K_r T_r j+
\sum_{r=i,o}m^T B_r(Vm+\eta_0 U a).
$$

For reciprocal matrices this is the compact port equation

$$
\boxed{I_{\rm reaction}=Y_0 V+g^Tx,\qquad
Y_0=\sum_r m^T B_r m,\qquad
Y_{\rm in}=Y_0+g^T Z^{-1}g.}
$$

The direct term $Y_0$ includes the field of the prescribed magnetic current itself, including its continuation beyond the port. It cannot be dropped. This is equivalent to retaining the prescribed port mode as an additional magnetic test and computing its reaction. Use a linear solve, never an explicit inverse. The source-only case $V=1$ is used in the code.

The weak magnetic equation is tested on $D$ only. The port mode is outside that test space. Consequently equality of $I_J$ and $I_H$ is a consistency condition for the continuous solution, not an identity of the finite RWG discretization. The code reports both. In addition it recomputes $m^T K_r T_r$ by interchanging observation and source sets in the C kernel. This checks quadrature reciprocity for this contraction. It is not an independent EM solution or a bound on the full integration error. The reciprocal matrix formula is the primary estimate. For power, conjugate the current after computing the bilinear reaction.

The old full-voltage drive with no magnetic lift is solved as a control with the same matrix. The old model, the corrected trace readout and the full reaction must be compared to the same **flush** HFSS reference. Do not compare to the line ending 2.15 mm inside the substrate.

## Scope

The calculation assumes pointwise uniform tangential E on a zero-thickness voltage sheet, a finite PEC ground, and no metal connector. It uses standard RWGs because the specified constant magnetic trace can be interpolated exactly without inverting a rotated RWG Gram matrix. This construction does not establish inf-sup stability of a general trace inversion. Agreement with a lumped port based on a different field distribution is a numerical question. Mesh and port-model errors remain distinct from linear-solve error.

For background see the [URSI lectures on PMCHWT](https://www.ursi.org/content/commissions/ComB/ComB_School/1st_EMTS_2013.pdf#page=69) and the [Maxwell boundary element framework of Scroggs et al.](https://www.mscroggs.co.uk/papers/2017-softwareframeworks.pdf#page=6). The port equations above use the conventions of this implementation.

