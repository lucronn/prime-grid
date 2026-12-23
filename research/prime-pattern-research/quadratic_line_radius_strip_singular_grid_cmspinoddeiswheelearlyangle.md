# A Gram involution and an all-slot lift from one residue

## Question and scope · 2026-12-19

Can both factors of the [tilted product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
be combined at the actual height and signed address before generating
either factor? Require a constructive pairing on the original terms,
including repeated content and both charts. Then try to decode every
slot in a queried interval from one supplied low angular coordinate.
Charge all possible low inputs and all exceptional branches. A rule
requiring an exponential input scan fails the cost test even if the
decoder for one input is efficient.

The pairing below works over the integers. It recovers the earlier
[square-content criterion](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
by a different route, with an explicit inverse and partner map.
The lattice decoder is exact with a fallback. These are paper bounds.

## A canonical representative on each surviving fiber

Write \(\rho=\sqrt{-3}\), \(\omega=(-1+\rho)/2\) and
\(\mathcal O=\mathbb Z[\omega]\). For a raw term set
\[
 B=(b+g\rho)/2,\quad A=a+f\rho,\quad
 u=\mathrm N B,\quad v=\mathrm N A,\quad
 r=2u-v,\quad z=ag-bf .
\]
Then
\[
 h=2u+v,\qquad B\bar A=\chi=(t+z\rho)/2,\qquad
 N=h^2-2t^2=r^2+6z^2 .
\]
The normalization \(b,g>0\) picks one term from each orbit under
independent sign changes of \((b,a)\) and \((g,f)\). Both \(t\)
and \(h\) are invariant. Each single sign change reverses \(z\).
Use \(b>0,z>0\) temporarily instead, by changing the second sign
when needed. The odd coordinates and the opposite parities of
\(a,f\) force \(z\) odd.

Conversely take a positive pair \((|r|,z)\) representing \(N\).
Here \(N=15\bmod16\), since \(h=\pm1\bmod8\) and \(t\) is odd.
Modulo eight both variables must be odd, and modulo sixteen
\(r^2=9\bmod16\). Exactly one sign has \(h+r=4\bmod8\).
Use that sign and put
\[
                 u=(h+r)/4,\qquad v=(h-r)/2 .
\]
Both are positive odd integers, and \(\mathrm N\chi=uv\).
For the active slots \(N=1\bmod3\). In particular three cannot
divide both \(h,t\).

### The gcd uses no prime factorization

Let \(G\) generate the ideal \((u,\chi)\) in \(\mathcal O\), and set
\(c=\gcd(h,t,z)\). Then
\[
                       \mathrm N G=uc,\qquad c\mid G.             \tag{1}
\]
Indeed write \(\chi=x+z\omega\), \(x=(t+z)/2\). The ideal has
integer lattice generators given by the columns of
\[
             \begin{pmatrix}u&0&x&-z\\0&u&z&x-z\end{pmatrix}.
\]
Its index is the gcd of the two-row minors, hence
\(u\gcd(u,x,z,v)=u\gcd(u,v,t,z)\). The last gcd is \(c\).
One inclusion follows from \(h=2u+v\). Conversely \(c^2\mid r^2\)
by the norm equation, whence \(c\mid r\), and oddness gives
\(c\mid u,v\). Also \(c\mid\chi\), proving (1). A nearest Eisenstein
integer gives Euclidean division, so an ordinary ring gcd suffices.

There is a bijection between the raw terms on this fiber and ideals
\(J\) of norm \(c\). Given a term, \(B\) divides both \(u=B\bar B\)
and \(\chi\), so take \(J=(G/B)\). In reverse every ideal of norm
\(c\) divides \((c)\), since \(J\bar J=(c)\). Thus \(J\mid(G)\).
Choose \(B\) generating \((G)/J\) and put \(A=\overline{\chi/B}\).
Their norms are \(u,v\).

For an explicit associate convention use
\[
                     B\equiv\chi\bmod2,\qquad b>0 .
\]
The six units map two-to-one onto the three nonzero elements of
\(\mathcal O/2=\mathbb F_4\). As \(z\) is odd, \(\chi\bmod2\)
is nonrational. Thus \(b,g\) are odd and the condition \(b>0\)
selects exactly one generator. Now \(A=1\bmod2\), so its coordinates
\(a,f\) are integers of opposite parity. If \(g<0\) negate \((g,f)\)
to return to the physical convention. This also handles \(a=0\)
or \(f=0\). The inverse first restores \(z>0\).

Conjugate only \(J\). In generators this replaces \(B\) by
\[
                      B'_0=G/\overline{(G/B)}
\]
before the associate and physical sign normalizations above. The
choice of generator for \(G\) disappears in normalization. This is
an involution preserving the exact height, signed slot, \(|r|\)
and \(|z|\). Its fixed ideals are precisely \((\sqrt c)\) when
\(c\) is square. Indeed conjugate prime ideals have equal exponents
in an invariant ideal, inert prime ideals are rational, and the only
ramified prime three is excluded by \(3\nmid c\). Thus an invariant
ideal is rational and its norm a square. Conversely the rational
ideal of that norm is fixed. The sole unpaired term then comes from
\(B_0=G/\sqrt c\). No factorization of \(u,v,h,N\) or the two
original energies enters the construction. For parity alone a gcd
and a perfect-square test on \(c\) suffice once the pair is known.
The [local counting proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyjoint.md)
gives a separate description of the integer multiplicities.

As a hand check, \((h,t,r,z)=(49,21,35,7)\) gives \(c=7\).
The physical tuples \((b,g,a,f)=(9,1,2,1),(3,5,2,1)\) pair.
For \((343,-147,245,49)\) the canonical tuple is
\((21,7,-7,0)\). These examples check content outside the production
wheel. They require the sign restoration and include an even zero.

## A simultaneous lift for a supplied low coordinate

Use \(K=166490646,\ T=2^K,\ D=2^{111490646}\), and one actual
[block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
\(t=t_0+Sj,\ S=3Mv_i2^{K-47730},\ 0\le j<180224\), or any of
its queried subintervals. Here \(M\) is odd, \(1\le v_i\le2^{16}\).
For the bounds below take
\(33297000\le\kappa\le55496878\), and set
\[
 L=K-\kappa,\quad R=2^L,\quad Q=R/2,\quad W=2^\kappa,\quad
 J_0=2^{\kappa-18},\quad s=S/R .
\]
For each supplied odd \(0<z_0<R\), find the unique \(0\le r_0<R\)
with
\[
 r_0^2=h^2-2t_0^2-6z_0^2\bmod 2R,\qquad h+r_0=4\bmod8 .
\]
The right side is nine modulo sixteen. Odd square roots modulo
\(2R\) come in two opposite pairs differing by \(R\) within each
pair, and the sign condition selects one pair. All slots share it.
A root can be computed by lifting the equation for
\(r_0=r_*+8x\), with the specified residue \(r_*\bmod8\).
After subtracting \(r_*^2\) and dividing by sixteen, the polynomial
\(r_*x+4x^2\) has odd derivative.

Write \(r=r_0+Rk,\ z=z_0+Rd'\) and
\[
 C=\frac{h^2-2t_0^2-r_0^2-6z_0^2}{2R}.
\]
The exact equation is
\[
 r_0 k+6z_0d'+2t_0sj
          +Q(k^2+6{d'}^2+2s^2j^2)=C.                           \tag{2}
\]
Reduce modulo \(Q\). The resulting affine lattice in
\((k,d',J_0j)\) has origin \((C/r_0,0,0)\) and basis
\[
 (Q,0,0),\quad (-6z_0/r_0,1,0),\quad(-2t_0s/r_0,0,J_0),
\]
where first components with denominators use residues modulo \(Q\).
The exact box has \(|k|,|d'|\le W,\ 0\le J_0j<W\)
because \(h<T\) and \(|r|,z<h\). Every solution has length \(<2W\).

Reduce the basis with exact LLL, \(\delta=3/4\), and write
\(\beta_i\) for its Gram–Schmidt lengths. If both
\(\beta_3,\beta_2>4W\), projection onto the last orthogonal direction
forces the last integer coefficient by nearest rounding against the
negative origin. Subtract that component's full basis vector multiple
and repeat for the second. A tie cannot occur for a valid short point.
The remaining affine integer line intersects the positive definite
quadric (2) in at most two points. Solve its quadratic exactly, check
integrality, the original interval, all signs and the full norm, then
apply the content rule. This one lift covers every requested slot.
It needs neither a table of the two original factors nor a search
over lattice points.

### Exact fallback with one shared reduction

If either length test fails, fix \(j\) and use the first two
unscaled basis vectors in the \((k,d')\) plane. Only the origin
changes with \(j\), replacing \(C\) by \(C-2t_0sj\). Reuse the same
two-dimensional reduction for every slot. In dimension two
\(\beta_1\le\sqrt2\,\beta_2\) and \(\beta_1\beta_2=Q\).
Here \(Q/W^2=2^{K-3\kappa-1}\ge2^{11}\), so \(\beta_2>4W\).
One projection and a quadratic solve per slot suffice unconditionally.
This fallback retains all solutions, including exceptional starts.
If used alone with \(\kappa=55496878\), the fixed-slot procedure
takes \(2^{110993767}\) shared reductions and fewer than
\(2^{110993785}\) slot solves per complete root read.

## Bounding the number of fallback inputs

A failed three-dimensional length test implies two independent
homogeneous vectors of length \(<16W\). Indeed
\(\beta_{i+1}^2\ge\beta_i^2/2\) and size reduction bounds the
coefficient of the first vector in the second by \(1/2\).
Thus \(\beta_1\le8W,\ \beta_2\le4\sqrt2 W\) suffice in either
failure case. Undo the scaling on the last coordinate and cross the
two vectors to obtain \(m\ne0\) with
\[
 |m_1|,|m_2|\le2^{\kappa+27},\qquad |m_3|\le2^{2\kappa+9}.
\]
Each vector has \(|j|\le2^{22}\). Since \(r_0\) is invertible
modulo \(Q\), substituting for the first coordinate in each vector
gives
\[
        r_0m_2=6z_0m_1,\qquad r_0m_3=2t_0s m_1\pmod Q .          \tag{3}
\]
All components have magnitude below \(Q\), so \(m_1\ne0\).
Put \(e=v_2(m_1)\), \(E=v_2(2s)\), \(\sigma=2s/2^E\).
Then \(e\le\kappa+27\) and
\(\kappa-47729\le E\le\kappa-47713\).
Equation (3) gives
\[
   m=(2^e A_1,\ 2^{e+1}A_2,\ 2^{e+E}A_3)
\]
with all \(A_i\) odd, since \(e+E<L-1\).
Divide (3) before squaring. With \(p=L-1-e-E\) this gives
\[
 r_0 A_2=3z_0 A_1,\qquad r_0 A_3=t_0\sigma A_1 \pmod{2^p}.
\]
Since \(3\le p\le99944374<\log_2 D\), the common norm is
\(-1\bmod 2^p\). Eliminating \(r_0,z_0\) now gives
\[
             3A_3^2+(3A_1^2+2A_2^2)(t_0\sigma)^2=0\bmod2^p.     \tag{4}
\]
The coefficient of \(t_0^2\) is odd. Thus for fixed slice and
triple, at most two roots modulo \(2^p\) are one modulo four.

Condition on the signed rectangle, the height branch and allowed
classes modulo \(3M\). The strip length \(S\) is divisible by
\(3MD\), and the height length \(T'/2^{12}\) by \(3M\cdot2D\).
For every \(t_0=1\bmod4\), the four roots of
\(h^2=2t_0^2+D-1\bmod2D\) split evenly between the two allowed
height branches. Complete periods and CRT therefore give uniform
\(t_0\) on \(1\bmod4\) modulo \(2^p\). The conditional chance of
(4) is at most \(2^{3-p}\). This argument counts the exact start
law and does not assume independent slots.

For fixed \(e\), the absolute bounds on \(A_1,A_2,A_3\) are
\(2^{\kappa+27-e},2^{\kappa+26-e},2^{\kappa+47738-e}\).
Including signs there are at most \(2^{3\kappa+47794-3e}\)
triples. Since \(p\ge K-2\kappa+47712-e\), their expected count
passing (4) is at most \(2^{5\kappa-K+85-2e}\).
Summing gives a bound \(2^{5\kappa-K+86}\) on the probability
that even one low input needs fallback, useful for the shorter lifts.
At \(\kappa=33297000\), the union over 90 starts is below
\(2^{-5553}\). This includes all descendants.

For longer lifts count the low inputs per triple as well. The first
relation in (3) actually gives \(r_0 A_2=3z_0 A_1\) modulo
\(2^{L-2-e}\). Hence
\[
 (3A_1^2+2A_2^2)r_0^2=3A_1^2(h^2-2t_0^2)\pmod{2^{L-2-e}}.
\]
There are at most four roots for \(r_0\) modulo this power, each
fixing \(z_0\) by the linear relation. This gives at most
\(2^{e+4}\) possible low \(z_0\)'s in \([0,R)\).
Summing the expected counts over \(e\) bounds the mean number of
fallback inputs per start by \(2^{5\kappa-K+90}\).

## Price and rejection

At \(\kappa=55496863\) a full read requires exactly
\(2^{110993782}\) low roots and three-dimensional reductions
when scanning all odd \(z_0\). The expected number of extra plane
reductions is below \(2^{110993759}\), and the expected number
of individual fallback slot solves is below \(2^{110993777}\).
An adaptively chosen child can reuse its start's root data or be
charged separately. The mean above is per uniformly drawn start,
so it cannot be assigned directly to a start chosen for odd parity.
Each branch includes \(O(K)\)-bit inputs, exact reduction in fixed
dimension, projection, quadratic recovery and checking. A single
known surviving term can be reconstructed by one additional
Eisenstein gcd. There is no training, fitted feature or label query.

Even granting one elementary operation per base reduction, the
exhaustive procedure already exceeds the
[108-read plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
budget of 144,563–163,078 T4 seconds per call after setup, reserve,
proof and independent replay. The projection has no measured
production speedup. Its remaining input is a single odd residue;
a useful next test would have to sum or select those residues
without visiting the entire root graph. Neither a small output count
nor a fast inverse for one supplied residue supplies that step.
