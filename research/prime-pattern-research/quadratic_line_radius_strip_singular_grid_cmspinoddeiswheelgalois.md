# Exact signed bins for the primitive Fourier layer

## Scope · 2026-12-19

Use one oriented chart of the [dyadic matching equation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md).
The physical coordinates are
\[
 Z=(4a+1,4r+2\epsilon,4c+1,4s+2\delta),\qquad
 u=(a,r,c),\qquad z=(u,s).
\]
For \(P=2^j\) write the graph as \(G_P=\{(u,f(u))\}\)
modulo \(P\). The last parameter is the pivot. The graph
is compatible under reduction and every point of \(G_Q\)
for \(Q\mid P\) has \((P/Q)^3\) lifts. Write
\(\zeta_P=\exp(2\pi i/P)\), and take the **positive** sign
on the graph.
\[
 F_P(h)=P^{-3}\sum_{z\in G_P}\zeta_P^{h\cdot z},\qquad
 1_{G_P}(z)=P^{-1}\sum_{h\bmod P}F_P(h)\zeta_P^{-h\cdot z}.
 \tag{1}
\]
All four frequency coordinates run modulo \(P\). For an
integer mask \(W\) on the parameter box put
\[
 \widehat W(h)=\sum_z W(z)\zeta_P^{-h\cdot z},\qquad
 C_Q=\sum_z W(z)1_{G_Q}(z\bmod Q).
\]
The same mask is used at every precision. If inputs are
not distinct modulo \(P\), first add their integer weights
on coincident residues.

## Lower denominators give exactly the coarser test

The modes of reduced denominator dividing \(Q\) are
\(h=(P/Q)h_0\). Compatibility gives
\(F_P(h)=F_Q(h_0)\). Their total contribution to (1) is
\[
                      (Q/P)\,1_{G_Q}(z\bmod Q).
 \tag{2}
\]
In particular all modes with even coordinates contribute
\(C_{P/2}/2\) to \(C_P\). The rest contribute the signed
difference between the two pivot lifts, divided by two.

At production \(j=d-2=111490644\), \(D=2^d\), and
\(J=(x^2-2y^2-1)/8=-D/8\bmod P\). At fixed physical
height \(y\), both \(x\) and the sampled \(x_0\) are
one modulo four, so \(v_2(x+x_0)=1\). Consequently
the exact graph test is \(x=x_0\bmod 4P\). The final
[requested address](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
already requires \(x=x_0\bmod R'\), where \(4P\mid R'\).
If the mask includes that full request, its own zero
frequency is the unknown total. If instead it keeps the
high part by allowing
\[
           (x-x_0)/4=iR'/4+v,\qquad 0\le v<P ,
\]
the rescaled lower band (2) retains \(v=0,Q,\ldots,P-Q\)
before other cuts. Even \(Q=P/2\) adds one shifted address
per slot. Its parity must be accounted for.

## One trace for all odd scalar multiples

For \(j\ge4\) use the [complete-sum phase](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md).
Every nonzero primitive mode has odd last coordinate
\(\lambda=h_4\). In the slope parameter
\(\alpha=\lambda^{-1}h'\bmod P\) the supported slopes
form the class \(-\nabla f(0)\bmod8\) in three coordinates.
There are \((P/8)^3\) of them. For a supported slope use
the phase at the representative with last coordinate one.
\[
 F_P(\alpha,1)=2^{-3(j-3)/2}\zeta_P^{k_\alpha}.
 \tag{3}
\]
For clarity, let \(\mu\) denote the scalar called
\(\lambda\) in equations (8)–(15) of the complete-sum
calculation. Here \(\lambda\) denotes the orbit multiplier.
With \(h=(\alpha,1)\), use the matrices \(A,B\) and branch
offset \(Z_0\) of that calculation. Put \(\Delta=1-D\)
and compute
\[
 U=\tfrac14 h^tB^{-1}AB^{-1}h,\qquad
 V=\tfrac14 h^tB^{-1}h,\qquad
 \mu^4=(U^2-2V^2)/\Delta^3,\qquad
 \mu=(1+2\delta)^{-1}\bmod4 .
\]
The indicated unit root is obtained by the scalar Newton
lift there. Using the positive sign, set
\[
 \begin{aligned}
 \Phi&=(2\mu\Delta-h^t Z_0)/4,\\
 k_\alpha&=\Phi+
 \begin{cases}
   (2\delta-1)P/8,&j\ {\rm even},\\
   -\mu P/8+[j=5]P/2,&j\ {\rm odd}
 \end{cases}
 \pmod P .
 \end{aligned}
\]
Indeed \((1+i^{-\mu})/\sqrt2\) has angle
\((2\delta-1)/8\) in turns. At odd precision the
exceptional sign at five must be included. Compute
\(\mu\bmod 2^{j+1}\) and \(h^tZ_0\bmod2^{j+2}\)
before the division in \(\Phi\), using the extra bits
for the root lift specified in that calculation.

There is an independent reason the magnitude forces a
phase of this form. The cyclotomic integer
\(A=P^3 F_P(\alpha,1)\) satisfies
\(A\overline A=2^{3j+9}\). The prime two is totally
ramified in \(\mathbb Q(\zeta_P)\), so \(A\) and
\((\sqrt2)^{3j+9}\) generate the same ideal. Their
quotient is a unit whose conjugates all have modulus
one. Kronecker's theorem makes it a root of unity,
hence a power of \(\zeta_P\). This proves existence
of the phase. The stationary formula supplies its value.

Let \(\chi_8\) take values \(+1\) at \(1,7\bmod 8\),
\(-1\) at \(3,5\bmod 8\), and zero at even integers.
The automorphism \(\zeta_P\mapsto\zeta_P^\lambda\)
for odd \(\lambda\) sends \(\sqrt2\) to
\(\chi_8(\lambda)\sqrt2\). Thus (3) is conjugated to
\[
 F_P(\lambda\alpha,\lambda)=
  2^{-3(j-3)/2}\chi_8(\lambda)^{j-3}
                      \zeta_P^{\lambda k_\alpha}.
 \tag{4}
\]
The sign from the magnitude is required at even precision.
For a point \(z=(u,s)\) set \(w=s+\alpha\cdot u\) and
\(t=k_\alpha-w\bmod P\). Summing the odd multiples in
(1) uses the two identities
\[
 \begin{aligned}
 \sum_{\lambda\ {\rm odd}}\zeta_P^{\lambda t}
    &=(P/2)([t=0]-[t=P/2]),\\
 \sum_{\lambda\ {\rm odd}}\chi_8(\lambda)\zeta_P^{\lambda t}
    &=(P/8)\sqrt8\,\chi_8(t/(P/8))\,[P/8\mid t].
 \end{aligned}
\]
The second expression is defined to be zero if the
quotient is nonintegral. It follows by grouping modulo
eight and summing the four remaining eighth roots.

For a supported slope let
\[
 L_\alpha(v)=\sum_{s+\alpha\cdot u=v\bmod P}W(u,s)
\]
and let \(B_\alpha\) denote the following signed sum.

* At odd \(j\) take \(L_\alpha(k_\alpha)-
  L_\alpha(k_\alpha-P/2)\).
* At even \(j\) take
  \(\sum_{h=1,3,5,7}\chi_8(h)L_\alpha(k_\alpha-hP/8)\).

These give the signed bin addresses directly. For a fixed
\(u\), the pivot in each bin of label \(v\) is
\(s=v-\alpha\cdot u\bmod P\). In a physical interval
\([s_-,s_+]\) take the first lift
\(s=s_-+((v-\alpha\cdot u-s_-)\bmod P)\) and add
multiples of \(P\) through \(s_+\). Finding the other
three coordinates and imposing the remaining cuts are
still part of the cost.

### Inversion and binary carries

With \(T_j=\lfloor3(j-2)/2\rfloor\), the contribution of
one orbit is \(2^{-T_j}B_\alpha\). In particular
\[
 \boxed{2^{T_j} C_P=
       2^{T_j-1}C_{P/2}+\sum_{\alpha} B_\alpha.}          \tag{5}
\]
The parity of \(C_P\) is bit \(T_j\) of the integer on
the right. A direct modular evaluation keeps that sum
modulo \(2^{T_j+1}\), including negative terms, and uses
\(C_{P/2}\bmod4\). If recursion continues, each further
descent needs one more bit of the coarser count. The
process can stop at \(j=3\) by summing the small residue
classes with their aggregated weights.

At \(j=111490644\) the terminal \(T_j=167235963\).
Reducing the signed counts modulo two first discards
the carry to the requested bit. In fact the total
right side in (5) is zero modulo \(2^{T_j}\) for
**every** integer mask. The orbit calculation replaces
\(P/2\) frequencies by two or four signed bins per
slope. Visiting one item for each surviving slope
still takes \(2^{334471923}\) visits, more than
\(2^{334471873}\) seconds at \(10^{15}\) per second.
This cost excludes phase evaluation and finding the
members of even one bin.

## Collapsing complete slope blocks at an input

A second exact identity sums all slopes in a residue
class. Write \(0\le k\le j\), \(H=P/2^k\), and fix
\(\alpha=\beta\bmod 2^k\). Include even the slopes
whose Fourier value vanishes. Define
\(\rho_P(t)=[t=0\bmod P]-[t=P/2\bmod P]\). The
contribution to (1) at \((u,s)\) from all these slopes
and all odd \(\lambda\) is
\[
 \frac{1}{2^{3k+1}}\sum_{v\bmod 2^k}
 \rho_P\big(f(u+Hv)-s+H\beta\cdot v\big).                \tag{6}
\]
Here \(v\) has three coordinates. Insert the graph sum
from (1) and sum over \(\alpha=\beta+2^k w\) first.
Orthogonality fixes the graph input modulo \(H\),
leaving \(u+Hv\), and gives the factor \(H^3\).
The odd scalar sum then gives the first trace above.

For \(2k\le j+2\), the quadratic term of the graph
expansion (6) in the complete-sum calculation is a
multiple of \(4H^2\), and higher terms vanish as well.
Thus
\[
 f(u+Hv)=f(u)+H\nabla f(u)\cdot v\bmod P,\qquad
 \nabla f=-J_s^{-1}\nabla_u J
\]
on the graph. If \(\beta+\nabla f(u)\ne0\bmod 2^k\),
its image as a linear form contains \(2^{k-1}\), so
the two counts in (6) cancel. The unique remaining
block with \(\beta=-\nabla f(u)\bmod 2^k\) gives
\(\rho_P(f(u)-s)/2\).

At odd \(j\) there is one more level, \(2k=j+3\).
Here \(4H^2=P/2\), and the quadratic form reduces
modulo two to \(v_1+v_2\) by the fixed diagonal in
the complete-sum calculation. Replace \(\nabla f(u)\)
in the block rule by
\(\nabla f(u)+2^{k-1}(1,1,0)^t\). The terms divisible
by \(16H^3\) still vanish.

For \(3\le k\le\lfloor(j+3)/2\rfloor\) this is exactly
a relabeling of the input triples modulo \(2^{k-3}\).
Indeed \((\nabla f(u)-\nabla f(0))/8=C_0u+2\nabla F_0(u)\)
in the notation of the graph expansion, with \(C_0\)
unimodular and \(\nabla F_0\) congruence-preserving.
This map is bijective at each binary precision by
successive lifting. The added constant at odd \(j\)
does not change this fact. At production the deepest
such choice \(k=55745323\) leaves \(2^{167235960}\)
possible blocks. Formula (6) combines a whole block
without obtaining its individual phases. Applying it
point by point still asks for the original pivot or
an equivalent graph test on the physical support.

## What frequency truncation can certify

Parseval for (1) gives
\(\sum_{\operatorname{den}(h)\mid Q}|F_P(h)|^2=Q\)
by (2). The primitive layer alone has energy \(P/2\).
An ordinary truncation retaining fewer than
\(P^4/2^{11}\) primitive frequencies retains less
than \(P/4\) of primitive energy by (3). Even keeping
all lower modes, its relative squared \(L^2\) error
on the full box is greater than \(1/4\). Its mean
reconstructed indicator over the true graph is below
\(3/4\), since that mean is the retained energy
divided by \(P\). This statement uses the actual
Fourier coefficients without reweighting the modes.

### Absolute tails on a physical mask

Take a nonempty raw zero-one mask \(W\) of size \(V\)
whose coordinate spans are each below \(P/8\).
For each odd \(\lambda\), the allowed first three
frequencies form a single class
\(h'=h'_0(\lambda)+8v\) modulo \(P\). Fix \(u_*\)
with some occupied \((u_*,s_*)\). Invert the three
frequencies on the box modulo \(P/8\). The span
assumption prevents aliases in \(u\), so
\[
 \sum_{v\bmod P/8}|\widehat W(h'_0(\lambda)+8v,\lambda)|
 \ \ge (P/8)^3
       \left|\sum_s W(u_*,s)\zeta_P^{-\lambda s}\right|.
\]
Summing the absolute values on the right over odd
\(\lambda\) costs at least \(P/2\) inside the factor
\((P/8)^3\). Indeed first multiply each inner sum by
\(\zeta_P^{\lambda s_*}\) and use the odd scalar trace.
The occupied pivot contributes \(P/2\) and its opposite
lift is absent. Consequently
\[
       \sum_{\text{supported primitive }h}
                  |\widehat W(h)|\ \ge P^4/2^{10}.
\]
Every term is at most \(V\). Keeping fewer than
\(P^4/(2^{11}V)\) such modes leaves an absolute
triangle bound on the omitted part of (1) greater than
\[
        P^{-1}(P/8)^{-3/2}\, P^4/2^{11}
           =2^{-13/2}P^{3/2}.
\]
This is a lower bound on the sum of absolute magnitudes.
It does not give a lower bound on the signed error.

For the exact physical height the coordinate spans are
below \(P/8\) because the radii are at most \(2y<2^{K+1}\)
and \(K=166490646\). The [integer shell count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md)
at \(y=2^hv\), \(v\) odd, is \(2^{h-1}\sigma_1(v)\).
Since \(\sigma_1(v)\le v(1+\log v)\), even the entire
shell has \(V<2^{K+27}\) points. Thus at least
\(2^{279471892}\) primitive modes would be needed before
this separate absolute-tail estimate could certify
rounding a nonempty raw mask at that height. These
estimates leave algebraic block cancellation, direct
parity algorithms and special identities of the masked
theta product open. They use no new timing run.
