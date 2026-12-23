# Real negacyclic packing for the Gaussian scale grid

## Protocol after a scalar pilot · December 21, 2026

For the [chosen grid](gfn_gaussian_scale.md) let
\(m=2^{22}, n=m/4, \ell=2n, R=\pi^4\). Replace a
coupled transform over n Gaussian coefficients by
one ordinary negacyclic square of length \(\ell\)
using \(i=-\sigma X^n\). The pilot found enough CRT
product in the existing eleven [signed fields](gfn_oriented.md)
under a randomized lift, even though seven lack a
primitive root of order \(2\ell\). The alternative
of fully splitting into scalar terminals lost the
proposed lift certificate. Check the following before
giving this packing any further consideration.

* Recreate the two bounding scales and directions
  from the selected axes. Recheck the eleven-field
  inventory, root orders and a rational span-risk
  bound below \(2\cdot10^{-11}\) against the
  [earlier parity-free standard](gfn_pair_envelope.md).
  Recompute the bound at the widest input using the
  eleven largest available fully split fields too.
* Use the four corners of the actual axes with
  \(m=8,16,32,64\) for small test quotients, both
  signs, four successive square steps with multipliers
  1, 3, 3, 1 and Python Random(20261221631) on
  integer coordinates and fixed 16-bit rounding
  draws. Check the real packed square against direct
  complex convolution and Gaussian evaluation.
  Check the rounded carry with exact integer
  arithmetic and the modular value against independent
  scalar evaluation whenever the modulus is primitive.
  Mutate the wrap sign and require detection at
  every length. Check the incomplete two-term
  splitting rule on the last square of every row
  in all eleven fields, including the odd cofactors.
  Search the separate m=8 controls \(1\le h\le5\),
  \(1\le D\le31,\ 3\nmid D\),
  \(\gamma=2+i,3+2i,4+i\) for a nonprimitive
  modulus and verify any obstruction explicitly.
* Check the one-pair moment calculation by enumerating
  small rounding draws on real and imaginary inputs
  with fractional parts 0, 1/8, 1/2, 7/8, using
  four draws, error radius 1/32, rotations 1, i
  and \((3+4i)/5\), and both tail signs. Include
  all allowed rounding changes. These diagnostics
  test arithmetic independently of prime labels.
  Compare the ordinary three-real-product dense
  carry against the [old paired charge](gfn_packing_floor.md)
  and the .445% nominal mixed-rate leeway. Document
  the missing implementation and timing costs.

## A single real transform

Write \(K=2^9D^2G\), \(\pi=(1+i)^9D\gamma\),
\(R=A+iB=\pi^4\), \(|R|=K^2\),
\(M_\sigma=R^n+\sigma i\) and \(N_\sigma=|M_\sigma|^2\).
The [earlier packing estimate](gfn_gaussian_norm.md#arithmetic-and-cost-limits)
asked for a worst-case coefficient bound and split
the two Gaussian coordinates over a field at each
frequency. For a different schedule, work first in
\[
 \mathbb Z[X]/(X^{2n}+1)
 \ \cong\ \mathbb Z[i][X]/(X^n+\sigma i).
\]
The two maps identify \(i=-\sigma X^n\) and preserve
X. A vector \(a_j+ib_j\) becomes the real vector
\((a_0,\dots,a_{n-1},-\sigma b_0,\dots,-\sigma b_{n-1})\).
One signed negacyclic square now returns both coordinates
using the same \(\ell=2^{21}\) real positions as the
prior generalized Fermat engine. Imposing
\(A-\sigma B X^n-X=0\) gives precisely
\(\mathbb Z[i]/(M_\sigma)\) by evaluation at R.
Thus a Gaussian carry uses the same array size and
couples positions n apart.

This quotient can be used directly as the integers
modulo \(N_\sigma\) exactly when the coordinates
\(a,b\) of \(M_\sigma\) are coprime. An integer t
vanishes iff \(N_\sigma\) divides both ta and tb,
so the characteristic is \(N_\sigma/\gcd(a,b)\).
In the primitive case \(i=-a/b\bmod N_\sigma\).
In the other case the common divisor squared divides
\(N_\sigma\), proving compositeness. A candidate that
would otherwise be certified needs this gcd check and
integer witness verification, or a separate replay
in the original integer ring. A failed Euler identity
still excludes a prime because every prime here has
primitive modulus. Rounding errors require the
separate recovery policy.

## The actual root requirements

Take the eleven primes \(q=1+k\ell\) from the
[signed transform](gfn_oriented.cuh). The paired
[root builder](gfn_pair_transform.cuh) uses order
\(\ell\). With such a root \(\zeta\), the factorization
\[
 X^\ell+1=\prod_{0<j<\ell,\ j\ {\rm odd}} (X^2-\zeta^j)
\]
has pairwise coprime factors. At \(w=\zeta^j\) compute
\((u+vX)^2=(u^2+wv^2)+2uvX\) modulo \(X^2-w\).
This requires no square root of w. The [octet
schedule](gfn_warp_variants.md#eight-term-result-on-the-host)
stops earlier with \(X^8\pm W\) and normalization
\(\ell/8\). The [alternating floor version](gfn_warp_floor.md#range-proof)
keeps that terminal and root convention. A new carry
must honor its field scales and word bounds.

The [checker](gfn_gaussian_scale_radix.py) selected the
largest primes under \(7q<2^{33}\), found nonresidues
g and verified \((g^k)^{\ell/2}=-1\bmod q\). A separate
trial-division scan gave the same two lists.

| Terminal requirement | Descending k |
| --- | --- |
| Order \(\ell\) | 584, 581, 579, 578, 575, 554, 549, 543, 528, 521, 483 |
| Order \(2\ell\) | 584, 578, 554, 528, 476, 470, 450, 446, 438, 428, 420 |

Only four primes on the first list can be used for
complete linear splitting. The second list has less
CRT range and also lacks the field-size envelope for
the existing floor butterflies. Give it free butterfly
adaptation for the following lift comparison.

## A dither bound for both rotated coordinates

Let S shift one Gaussian position with wrap \(-\sigma i\).
Write \(Q=\prod q\), \(L=65536\), \(b=1+1/(2L)\).
Assume the input mathematical residue and planned
multipliers are fixed before drawing a table of
independent uniform coordinates on
\(\{0,\ldots,L-1\}/L\). Use the table through one
attempt. For a clean square c with every real coordinate
below \(.495 Q\) in magnitude and multiplier 1 or 3,
let x be the multiplied square. Emit
\[
 z=\left\lfloor x/R+Sx/R^2+U+e\right\rfloor,\qquad
 d=x-(RI-S)z ,
\]
with componentwise floors and \(|e_j|\le2^{-19}\)
per real coordinate. The residual d always represents
x. This formula specifies the required accuracy of a
future implementation.

The fractional coordinates of \(y=(RI-S)^{-1}x\)
depend only on the quotient residue, since the kernel
of evaluation consists exactly of \((RI-S)k\) for
integral Gaussian vectors k. The geometric tail after
two terms has maximum complex magnitude at most
\(3Q/(|R|^2(|R|-1))\), since
\(3\sqrt 2\cdot .495 Q<3Q\). Together with the allowed
error this is less than \(1/(2L)\) on both grids of
fields and the full scale range. A fixed input admits
an initial small x by subtracting \((RI-S)k\) with
k the nearest coordinatewise integer to y, giving
maximum magnitude at most \((|R|+1)/\sqrt2\).
Initial encoding work needs its own implementation.

For \(W=y-z\), each coordinate is bounded by b and
differs from its ideal value
\(Y=y-\lfloor y+U\rfloor\) only if its own draw puts
the argument within \(1/(2L)\) of an integer. Use the
strict error bound, so at most one draw per coordinate
is ambiguous. Every ideal coordinate has mean in
\([0,1/L)\) and second moment at most \(1/4+L^{-2}\)
by the [scalar proof](gfn_dither.md#bounding-every-true-square).
For a two-component ideal vector the cross moment
is at most \(L^{-2}\) by independence. Hence the
second moment matrix has operator norm at most
\(1/4+2L^{-2}\).

Fix an output position and a real or imaginary tail
direction. First consider \(R^2W^2/|R|^2\), with
squares taken by wrapped convolution. Inputs occur
in disjoint pairs \(j,k-j\bmod n\) apart from at
most two diagonal terms. Each off-diagonal pair
contributes twice a real bilinear projection
\(Z=\Re(\eta W_jW_{k-j})\) for some unit complex
\(\eta\), absorbing wrap, component, sign and rotation.
The bilinear matrix is orthogonal. For ideal inputs,
independence gives \(|E Z|\le2/L^2\) and
\(E Z^2\le2(1/4+2/L^2)^2\) by bounding the trace
of the product of the two second moment matrices
after rotation.

Maximize each signed projection over every locally
allowed rounding choice. These maxima are independent
across disjoint pairs even if the actual errors depend
on all draws. The union of four ambiguity events costs
at most \(4/L\). The possible change in Z is at most
\(4b^2\), and the change in its square at most
\(4b^4\). Thus upper bounds on absolute mean and
second moment are
\[
 \mu=2/L^2+16b^2/L,\qquad
 v=2(1/4+2/L^2)^2+16b^4/L .
\]
Since \(d/R=W-SW/R\), the omitted incoming terms
in a normalized coefficient have magnitude below
\(2nb^2(2/|R|+1/|R|^2)<10^{-10}\). Each diagonal
costs at most \(2b^2\). Use Bernstein with
\[
 V=2nv,\quad A=2(2b^2+\mu),\qquad
 T=.495Q/K_{\max}^4-4b^2-n\mu-10^{-10}.
\]
The variance doubles per pair compared with the
scalar idealization, while the number of pairs halves.
Union over both tails of both components and
\(2^{20}+683\) states before the first clean failure.
Only the frozen mathematical trajectory is used here,
allowing reuse of the same draws within the attempt.
As in the [incident analysis](gfn_pair_envelope.md#recovery-at-the-existing-quotas),
refresh the table on a verified frozen input at each
attempt and charge an incident separately.

| Fields | Minimum / maximum \(Q/K^4\) | T | \(T^2/(2V+2AT/3)\) |
| --- | ---: | ---: | ---: |
| Existing signed | 13,188.501 / 21,213.005 | 6,268.304 | 72.489795 |
| Fully split | 3,213.181 / 5,168.232 | 1,330.520 | 3.347355 |

Here \(V=262656.016602\) and \(A=4.000549326\).
A positive rational Taylor sum through degree 150
at 72.489 bounds the signed-field risk per attempt by
**\(1.453\cdot10^{-19}\)**. This is conditional on
the arithmetic and draw hypotheses. The fully split
alternative fails this sufficient test. Its actual
error rate remains unknown.

## Checks and carry costs

The four corners use D equal to 3,990,142 or 4,154,375
and directions \((7178,6085),(9230,209)\), from
the actual sorted axes. The [replay](gfn_gaussian_scale_radix.py)
passed 393,216 pair/draw checks, 32 shortened rows,
128 connected squares with exact two-term projections
and 2,640 quadratic terminal comparisons. All positive
wrap mutations changed the signed square. The exact
inverse check used
\(y_{n-1}=x(R)/M_\sigma\) and the recurrence
\(Ry_j=x_j+(Sy)_j\). For 31 primitive rows scalar
evaluation also matched. The remaining row required
the Gaussian interpretation.

Of 630 separate small controls, nine had a common
factor. For \(m=8,h=1,D=11,\gamma=2+i,\sigma=-1\),
the modulus has coordinates
\((-1807474084592,-1152393344257)\) with gcd 31.
The integer \(N_\sigma/31\) vanishes in this quotient.
Dropping the primitive condition would therefore make
the integer interpretation invalid.

Using the [matched two-term operation convention](gfn_packing_floor.md#counting-the-fields-and-products),
each scalar position costs 731.5 transform and 317
carry product halves. If two 11-row real quotient
matrices become three real matrices using the ordinary
complex product identity, the extra paired work alone
is \(11\cdot6\cdot2/2=66\) halves per scalar position,
**6.294707%** of the matched total. This holds the
other counts fixed and gives away all extra correction
and movement costs. It exceeds the [nominal .445%
leeway](gfn_gaussian_scale_price.md) under a common
product price. The estimate concerns this direct
substitution. It supplies neither a lower bound on
all possible carries nor a measured time ratio for
the cooperative octet kernel.

One alternative to test uses \(C=2^{18}D^4\),
\(H=-\bar\gamma^4,\ P=CG^4\), so
\(R=-C\gamma^4,\ RH=P,\ |H|=G^2<2^{53}\).
Split \(x/P=u+f\) into integral and small fractional
coordinates. Then
\[
 z=Hu+t,\quad
 t=\lfloor Hf+Sx/R^2+U\rfloor,\qquad
 d=x-Pu-Rt+S(Hu+t).
\]
Only two scalar dense matrices are needed for u.
The additional rotations, short corrections, precision
and storage can consume the advantage. Approximating
each coordinate of f to \(2^{-75}\) would contribute
less than \(2^{-21}\) to the projection error. Test
a complete operation schedule before implementing
the word arithmetic. Full-width profiling, initial
encoding, export, replay, gcd and recovery costs are
open. No timing credit or changes to the [screened
candidate pool](gfn_gaussian_scale_screen.md).

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_scale_radix.py
~~~

The two low-priority M4 scalar pilots used .26 CPU /
1.23 wall seconds in total, peak RSS 16,842,752 bytes.
The full replay used 2.16 CPU / 3.27 wall seconds,
peak RSS 71,680,000 bytes. No GPU, cloud, full-width
modular trajectory or target prime test.
