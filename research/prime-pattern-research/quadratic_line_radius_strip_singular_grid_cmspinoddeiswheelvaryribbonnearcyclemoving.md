# Affine families of equations across neighboring dyadic classes

## Protocol · 2026-12-19

Keep the [eight-coefficient construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md).
Take a group \(x=x_*+2^r(U+2^a t)\) with \(r=b-a\),
\(0\le U<2^a\). Test whether one equation
\(F_0+U F_1\) can serve the whole group with
controlled height. Require the congruences on
all positive powers of \(t\) coefficientwise,
so they also apply before the subset is known.
Include \(2^a\) in the height scale of \(F_1\).
Derive the exact index rather than treating
nearby shifts as independent. Test the initial
prediction \(2I_b+11a-7\), with \(I_b\) the
log index at one key, where translated tails
past order four have vanished. Check that the
actual centered targets are polynomial in \(U\)
before their modular reduction. Seek an interval
count using a single pair of floor sums when
the center is affine. Charge every nonlinear
correction and the work of finding the surviving
\(U\)'s as well as any short basis construction.

Use independent ways of computing the congruence
matrix. Compare its Hermite index with the analytic
formula and test the effect of losing a boundary
condition on the last mask coefficient. Test
both the coefficientwise modulus and direct
integer evaluations at all children of small
groups. Compare grouped recovery with the earlier
per-child test at a larger miniature height,
using the anchored masks, signs, gcd and both
parity words. Look for an empty group as well as
planted points. If exact affine centering forces
an equation at the coarser precision, derive
the reduction and price any bits lost in it.
This is a test of mathematical transport, with no
learned ranking or production-size computation.

## Extension fixed before the first replay

Test all degrees \(n\) in \(\sum_{e=0}^n U^e F_e\) by
grouping the four orders \(p\) of each coefficient by
\(e+p\). Let \(\mu=2b-d-1\) and require
\(1\le a,\ 3a\le\mu,\ 5a\le b,\ 2a\le d-b-1,\ 3b\le2d-1\).
With \(I_b=16b-2d-2\), predict log index
\[
 (n+1)I_b+
 \begin{cases}
 8a-6 & n=0,\\
 11a-7 & n=1,\\
 11a-7+\max(0,a-3) & n\ge2 .
 \end{cases}
\]
The stronger question is whether **every** such
solution already supplies an equation in the original
coarser lattice at \(r=b-a\). For the leading nonzero
coefficient \(F_j\), try division by
\(2^{\max(0,(3-j)a-3)}\) and require the full
positive-power conditions, including the terminal
mask constraint. Compare this projected height
with a direct coarse reduction. If it loses uniformly
under the determinant estimates, retire increasing
the degree for that reason alone.

Use a direct series indexed by mask degree and
child power and a separate Hermite computation of
each congruence index. Test degrees zero through
four at several distances, including the endpoint
\(3a=\mu\). Add the proposed coarser requirements
to each matrix to test inclusion on the whole
solution lattice. For degree one also test the
sharper predicted division by
\(2^{\min(3a-3,2a)}\) and deliberately overdivide.
Compare the [two-center index](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclechange.md)
at every possible distance on small panels including
a congruent pair. Use two larger planted controls
with \(k=384,512\), \(a=3,4\), the respective
wheels 3 and 105, and the same labels and seeds
as the compact control. Check both parity words on
all children. No independence assumption is made
about the phases.

## Second replay protocol

The initial 90 indices and 90 inclusions matched.
All 18 attempted extra divisions in degree one failed.
The first four reduced vectors on the planted panels
had \(F_1=0\), so these panels exercised only the
constant branch of the projection. Repeat them using
the first reduced vector with a nonzero upper block,
checking that the two blocks are linearly independent.
This is a correctness control. The usual LLL first-vector
guarantee applies only to the unrestricted choice.

Two independent derivations now predict sharp division
exponents in every degree. Write
\(c=\min(a,2+\max(0,a-3),3a-3)\).
For degrees \(0,1,2,\ge3\), test respectively
\(3a-3,\min(2a,3a-3),c,\min(3,c)\).
Require the projection to pass on the whole lattice
and a further bit of division to fail in every case.

## Full formal calculation

Write \(R=2^r,\ q=4b\) and \(x=x_*+RV\).
Use the [compact labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md) and their signed
root \(Y\) at each formal \(D,H\). Define
\[
  G(U,V)=\sum_{e=0}^n U^e F_e(x_*+RV,Y,D).
\]
The requirement is \(G(U,U+2^at)=G(U,U)\bmod2^q\)
as coefficient arrays in \(U,t,D,H\). This is stronger
than a test only at integer \(U\). The result below
concerns that formal requirement.

For each \(F_e\), use its coefficients \(f_{e,p}\)
of \((x-x_*)^p\) after substituting the root. Take
the complete \(D^i\) coefficient, including the shifts
of the earlier blocks. At \(i=0,1\), respectively, the
[jet calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclechange.md) gives the two vectors
of required exponents at a center,
\[
 E=(3b,2b,b,1),\qquad E_*=(3b,2b,b+\mu+2,1+\mu).
\]
The independent integral coordinates before imposing
these restrictions are \(f_{e,p}/2^{\epsilon_p}\)
with \(\epsilon=(0,0,1,1)\). The diagonal determinant
is \(-A^3/(729Y^{10})\) at \(D=H=0\), a unit.
The triangular changes remain invertible on replacing
the center by \(x_*+RU\) over the integral series in
\(U\). In particular the last two stronger entries in
\(E_*\) enforce the two terminal \(D^2\) conditions.
No upper shift enters these positive-order rows.

One may truncate at \(p=4\) here. For \(s=1,2,3,4\)
the omitted terms in a translated order have at least
\((5-s)r\) bits from translation alone. Respectively
these cover \(3b,2b,3b-d+1,2b-d\) by the stated
inequalities. The constant truncation uses \(5r\ge4b\).
The integral root expansion gives the same bound at
every higher power. For fixed total \(l=e+p\) put
\[
 m=\max(1,l-n),\qquad u=\min(l,4),\qquad
 z_p=f_{l-p,p}.
\]
Each block now requires just
\[
 g_s=\sum_{p=\max(m,s)}^u\binom ps R^{p-s} z_p
                =0\bmod2^{E_s},\qquad 1\le s\le u,          \tag{1}
\]
with \(E_*\) in the terminal block. This follows
by taking the \(U^{l-s}\) coefficient in the translated
order \(s\). Different \(l\)'s have independent jet
coordinates. This step treats the Taylor expansion in
the low coordinate and the expansion in the mask as
two separate operations.

### All index costs

For \(m\le s\le u\) the change from \(z\) to \(g\)
is upper triangular with unit diagonal. Its inverse
replaces \(R\) by \(-R\). Both preserve the inherent
divisibilities \(\epsilon\). These rows therefore cost
\(\sum_{s=m}^u(E_s-\epsilon_s)\) bits of index.
Write \(C(m,u)\) for the additional log index of
the missing rows \(s<m\), with zero for an empty
block. Direct substitution gives this complete table.

| \(m\) | \(u\) | Ordinary \(C\) | Terminal \(C\) |
| ---: | ---: | ---: | ---: |
| 1 | any | 0 | 0 |
| 2 | 2 | \(a-1\) | \(a-1\) |
| 2 | 3 | \(2a\) | \(a-1\) |
| 2 | 4 | \(\max(2a,3a-3)\) | \(a-1\) |
| 3 | 3 | \(2a\) | 0 |
| 3 | 4 | \(4a-2\) | 0 |
| 4 | 4 | \(3a-3\) | \(a-1\) |

For \(m=2\) the missing first row is
\(2Rg_2-3R^2g_3+4R^3g_4\), truncated at \(u\).
After putting \(g_s=2^{E_s}v_s\) with free integral
\(v_s\), the largest denominator exponent gives its
cost. For \(m=4\) the single unknown has multipliers
\(4R^3,6R^2,4R\). For \(m=3\) the two rows are
\(3R^2g_3-8R^3g_4,\ 3Rg_3-6R^2g_4\).
At \(u=4\) the ordinary normalized matrix has
entry denominator exponents \(2a,3a-4,a,2a-2\).
Its determinant before normalization is \(6R^4\).
After normalization the determinant has denominator
exponent \(4a-2\), at least the largest entry
exponent. The Smith exponents thus give \(4a-2\)
in total. In the terminal block every entry is
integral by \(3a\le\mu\). Removing the fourth
column gives the \(u=3\) result.

Each of the \(n+1\) copies of the original four
orders contributes once to the triangular part
in each block. Only \(l=n+2,n+3,n+4\) have
missing rows. Summing proves the predicted index
for **every degree**, including zero. An independent
prime-researcher obtained the same table by inverse
translation.

### Exact projection, including exceptional cases

Take \(j\) to be the highest exponent with
\(F_j\ne0\). One can discard zero higher blocks
before applying (1). For the coordinate of order
\(p\) in \(F_j\), take \(l=j+p,\ m=p,\ u=\min(4,j+p)\).
Project this block onto its first normalized
coordinate \(z_p/2^{\epsilon_p}\). Its image is an
ideal of log index
\[
 E_p(b)-\epsilon_p+C(p,u)-C(p+1,u).                        \tag{2}
\]
Indeed the kernel of this projection sets \(z_p=0\)
and leaves exactly the block beginning with \(p+1\).
Subtract the kernel's index from the whole index
in these coordinates. Each of the four projections
uses a different \(l\). The jet transformation is
the same for the fine and coarse precision at the
common center \(x_*\).

Subtract \(E_p(r)-\epsilon_p\) from (2) in both
blocks, using \(\mu_r=\mu-2a\) in the terminal
one. The least difference is the exact largest
universal division exponent \(\sigma_j\) such that
\[
             F_j/2^{\sigma_j}\in\mathcal L_{x_*}(r).
\]
With \(c=\min(a,2+\max(0,a-3),3a-3)\), the four
answers in order \(j=0,1,2,\ge3\) are
\[
       3a-3,\qquad \min(2a,3a-3),\qquad c,\qquad \min(3,c).
\]
The containment includes integrality of all original
coefficients since the normalized jet transformation
is unimodular at two. Sharpness follows from the
exact image ideals. A choice attaining a minimum
lifts to an integer witness by preserving finitely
many low bits of all coefficients. This is sharpness
for the formal lattice, with no assertion that the
shortest vector has this content.

Thus a family of arbitrary degree supplies an
ordinary equation at \(r\) without enumerating
\(2^a\) children. If the leading block vanishes
at a particular \(D\), take its first live Hasse
coefficient as in the compact construction. The
ordinary bound and all congruences still hold.
For weighted height \(L\) with \(2^{ae}\) per
block \(e\), the projected height is at most
\(L2^{-aj-\sigma_j}\). If this reaches half the
coarser modulus, count every integer lift within
the bound and charge each surviving quartic. A
single centered constant is sufficient below half.

### The affine screen and its precision

For \(n=1\), write \(P(U)=G(U,U)\), of degree
at most five at the working precision. At total
\(l=2,\ldots,5\) put \(v=R^{l-1}f_{1,l-1}\),
\(z=R^lf_{0,l}\), treating a missing term as zero.
Then \(P_l=v+z\) and the first two positive orders
at any fixed mask give
\[
 (l-1)v+lz=0\bmod2^{q-a},\qquad
 \binom{l-1}{2}v+\binom l2 z=0\bmod2^{q-2a}.
\]
Eliminating gives \(\binom l2 P_l=0\bmod2^{q-2a}\).
Here \(\nu_2\binom l2\le1\), and \(U^l-U\) is
even on integers. Hence for \(B=2^{q-2a}\)
\[
       P(U)=P(0)+(P(1)-P(0))U\bmod B .                      \tag{3}
\]
Write \(v_0=P(0),\ v_1=P(1)-P(0)\). For \(2L<B\)
the count of necessary passes is exactly
\[
 \sum_{U=0}^{2^a-1}\left(
 \left\lfloor\frac{v_0+v_1 U+L}{B}\right\rfloor-
 \left\lfloor\frac{v_0+v_1 U-L-1}{B}\right\rfloor\right).
\]
Otherwise all children pass. Two Euclidean floor
sums give the count, with further interval queries
to locate survivors and exact checks at full
precision. The top bits lost in (3) can change
the decision.

### Cost comparison

Let \(H_b\) be the compact rank-eight LLL upper
bound on log height, \(W_8=12k+16272\) the physical
weight log determinant and \(I_b=16b-2d-2\).
Then \(H_r=H_b-2a\). For \(n=1\), rank sixteen,
the unscaled index exponent is \(2I_b+11a-7\)
and the scaling adds \(2W_8+8a\). Thus
\[
 H_{\rm moving}=H_b+(19a+33)/16.
\]
After projection with \(j=1\), the resulting upper
bound exceeds \(H_r\) by \((35a+33)/16-\sigma_1\),
at least \((3a+33)/16\) bits. For \(j=0\) it exceeds
it by \((3a+81)/16\) bits. Even constructing only
the \(n=0\) kernel gives an excess of 2.25 bits
after division. This is a comparison of sufficient
bounds.

For general degree the rank is \(h=8(n+1)\). Add
\((n+1)W_8+4an(n+1)\) to the proved index exponent,
divide by \(h\) and add
\((h-1)/4+\lceil\log_2 h\rceil/2\) for the LLL
bound. The guaranteed projection must allow
\(j=0\), with \(aj+\sigma_j\ge3a-3\) in all cases.
For \(n\ge2\) the weight increase alone adds
\(an/2\ge a\) bits, before the positive index and
rank penalties. This gives a worse uniform bound
than the rank-eight calculation at \(r\).
Selecting a vector with a particular high leading
degree requires a separate shortness guarantee.
For each prescribed \(j\), (2) supplies the full
projected lattice directly in rank eight. After
the sharp division it is a sublattice of the
coarse one. Its determinant cannot improve the
coarse LLL guarantee either.

At physical \(b=103811592\) the affine array alone
at \(4b\) bits per entry occupies 13,287,883,776
bytes, four times the rank-eight array. The direct
coarse spare is \(130.25-2a\) bits. At \(a=64\)
this leaves 2.25 bits and \(2^{103811527}\) odd
keys. Every key still needs mask preparation,
50,331,321 short additions, 16,777,216 interval
tests and all surviving exact checks in the
current scan. The comparison retires a determinant
argument for polynomial motion. It leaves open
whether a different test can avoid supplying so
many keys.

## Replays

Run the [check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclemoving.py) with the following
command, then append `--force-moving` for the
second control.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclemoving.py
~~~

The direct series with seeds 105002 and 105003
matched 255 two-center indices, including 18
unchanged keys and six nearest rank-eight pairs.
All 90 moving indices matched. Of these, 60 were
at \(3a=\mu\) and 30 at \(3b=2d-1\). Appending
the proposed coarse conditions left each index
unchanged. In the second replay one more division
bit increased all 90 indices. Dropping the two
terminal mask rows as a group reduced the index
in every case, counting all their translated
coefficients.

Both planted panels used genuine rounded masks
with primes 67 and 71, numerator one, divisor 64
and seed \(105k+W\). The stated \(a=3,4\) give 16
and 32 reference probes across the two groups at
each height. The unrestricted four reductions all
gave constant equations. At the 192 child and
slot combinations, the floor counts gave 24
necessary passes and six exact centered passes.
The imposed moving branch produced four pairs of
linearly independent coefficient blocks. This
time 16 necessary passes led to two exact passes,
and the full phase differed from the affine line
at 159 of 192 combinations. All floor counts
agreed with literal enumeration.

In each replay the coarser projected equation
needed 16 slot tests and two quartics. Every
record and both parity words matched the full
child scans. There were two empty groups, one
primitive point with reversed sign and one gcd
rejection. The minimum measured fine slack was
27 bits unrestricted and 25 bits with the moving
block forced. The two attempts took 2.83 and 2.99
M4 CPU seconds, 3.03 and 3.17 wall seconds,
with peaks of 91,242,496 and 91,717,632 bytes.
These are arithmetic controls on planted labels.
They supply no prime-density or physical timing
estimate.
