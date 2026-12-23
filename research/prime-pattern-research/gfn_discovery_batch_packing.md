# How many actual generalized Fermat states fit in a short fraction?

## Protocol · December 21, 2026

A [locally sharp transition](gfn_discovery_batch_frontier.md#a-sharp-three-lane-capacity)
need not occur on the actual base-three trajectories. Test
single state packing directly, allowing different fractions
at every step. Use the same 40-magnitude-bit numerator
and denominator box. Distinguish an existence proof, an
explicitly computable packing and a realizable speed gain.

* Prove any two residues on distinct surviving bases
  admit a short common fraction or an exact compositeness
  witness. Seek the smallest easy rectangular probe by
  restricting the denominator digits to the smaller base.
  Check the guarantee exhaustively for small bases of
  degree two, including composite moduli, and test the
  failure of the unrestricted denominator construction
  on small examples. Count pairs, unit witnesses and
  failures. Reject any zero denominator masquerading as
  a certificate.
* On the real [40-bit list](gfn_shift_four.md#supply-beyond-40-bits)
  find three inputs at a **common** third exponent bit
  with states 81, 243 and 729. Seek three explicit short
  pairwise packings, but prove no allowed fraction packs
  the triple. Use the first x and short y differences.
  Verify membership independently by direct powers and
  repeated squaring, verify prefix bits by two enclosures,
  and check the no-triple argument by exact enumeration of
  the possible scalar carry coefficients. Try a compatible
  triple on the same list as a failure control for a
  universal prohibition. No candidate primality labels.
* After six leading bits every prefix e lies in [32,63].
  Use the norm of the numerator minus the denominator
  times the exact power of three to bound simultaneous
  sharing per exponent. Require fewer than 100 lanes per
  fraction even across different positions in different
  schedules for those designated states. Compare to the
  actual 16 GiB inventory. Optimize the same bound over
  prefix cuts, including variable cuts per lane. Price
  the dense representation against simply generating the
  early scalar powers. Give no credit for a fictitious
  requirement to materialize an early full array.
* Check arithmetic with integer inequalities, a separate
  small exhaustive bound and an independent review if
  available. Report the memory and the maximum possible
  campaign effect. The target powers in this test are all
  tiny. One priority-19 M4 thread, no GPU or cloud.

### Refinement after the first pass

Both physical triples passed, with and without a common
fraction. The independent reviewer suggested first using
the maximum coefficient in a product by \(B-\zeta\),
then using small minors of the resulting quotient vectors.
The first direct calculation gave 54 for the variable cut.
Try reducing this to **40** by proving that at most one
early duplicate or late triple can occur for a given
fraction. Use exact rational constants, with a separate
check of all exponent pairs and the failure of a uniform
small-minor certificate immediately beyond the range.
Keep the wider cuts and the failed extension visible.

## Packing any two residues

Write \(L=2^{23}\), \(\zeta\) a primitive \(2L\)-th root
of unity, \(Q=2^{40}-1\). Put \(G=16\cdot52097788600\)
and \(H=16\cdot56032534376\). The [initial 3.6 million
distinct products](gfn_shift_four.md#supply-beyond-40-bits)
give bases \(G\le B\le H\le Q\) and
\(N_B=B^L+1\). Write \(I_B=(B-\zeta)\). Evaluation at B
identifies the quotient ring with the integers modulo \(N_B\).
The [common screen](gfn_discovery_batch_frontier.md#a-sharp-three-lane-capacity)
makes the ideals pairwise coprime even if two rational
moduli share primes. Every prime divisor exceeds \(2^{40}\)
while every nonzero base difference is smaller.

Use the coefficient maximum norm on integral power-basis
arrays. Multiplication by \(\zeta\) is a signed shift, hence
\[
 \|(B-\zeta)U\|_\infty\ge (B-1)\|U\|_\infty.
\]
A nonzero element of several distinct \(I_B\) therefore has
maximum coefficient at least the product of those \(B-1\).
This replaces a mean-square estimate used in the initial
plan. An independent reviewer supplied this improvement.

For any two bases \(a<b\) and arbitrary target residues
r,s, consider all pairs of polynomials A,C of degree below
L with coefficients in \([0,b]\) and \([0,a-1]\)
respectively. Sort them by the two residues
\[
 (A(a)-rC(a)\bmod N_a,\ A(b)-sC(b)\bmod N_b).
\]
There are \((a(b+1))^L>N_aN_b\) inputs. Indeed
\((1+1/b)^L\ge(1+1/H)^2>(1+1/G^L)^2\).
Subtract two with the same key. If C cancels then the
nonzero difference in A belongs to both ideals, impossible
since \((a-1)(b-1)>b\). Both denominator evaluations of
the difference are nonzero and strictly smaller than
the respective moduli in absolute value, by ordinary
base expansion. The differences give an allowed fraction
on both lanes if both denominators are units. A nonunit
gives a proper divisor and proves that input composite.
In particular **any two prescribed states on prime lanes
admit a common fraction**. Constructing this by enumerating
the entire probe box would cost more than the campaign.

The [small checks](gfn_discovery_batch_packing.py) used
\(L=2\), base pairs (2,3), (3,4), (4,5), (4,6), (5,6).
For these small cases coprimality and the ordinary norm
also exclude cancellation. A nonzero difference with
coefficients bounded by b has norm at most \(2b^2\),
whereas the product of the two ideal norms exceeds it.
For all 2,253 ordered residue pairs the first collision
gave either unit denominators (1,578) or a proper divisor
(675). Allowing C to range through a admits the difference
\(\zeta-3\) at (3,4) with \(A=0,r=1,s=0\), giving a
zero denominator on the first lane and no proper divisor.
At (2,7) the noncoprime ideals admit the collision
\(A=7-\zeta,C=0\). For three small base pairs, 1,872
nonzero signed product tests and 112 nonzero simultaneous
remainders checked the maximum-coefficient inequality.

## An aligned triple that splits and one that packs

Use x=237380. On the [fixed omission schedule](gfn_axis_separation.md#scope-and-maximum-prefixes)
the first three bits of the odd exponent \(d^L/W\)
encode 4, 5 and 6 in this order on each triple below. The
actual residues after the first two updates starting at
three are \(r=(81,243,729)\). Repeated squaring with
outward integer rounding and Arb logarithms agreed on
all 2,400 possible y positions at this x. All six shown
rows are primitive, lie below the product endpoint and
survive every one of 4,882 progression primes. Direct
powers and 23 repeated squarings agreed on all 29,292
evaluations. The deeper screen is unresolved.

For bases \(B_i=16xy_i\) and \(i<j\), take
\[
 K_{ij}=\frac{r_jB_j-r_iB_i}{r_j-r_i},
 \qquad A_{ij}=r_i(K_{ij}-B_i),\qquad
 \alpha_{ij}=\frac{A_{ij}}{K_{ij}-\zeta}.
\]
These K are integral since the scale includes 16.
Each listed numerator and denominator fits the box,
and both evaluated denominators have magnitude between
one and Q, hence are units. Substitution gives the
desired powers at both inputs.

| y triple | Pair | A | K |
| --- | --- | ---: | ---: |
| 219490, 219526, 219995 | 1,2 | 16612801920 | 833845675520 |
| Same | 1,3 | 174780520200 | 835798363400 |
| Same | 2,3 | 649283675040 | 836449259360 |
| 219505, 219895, 220025 | All three pairs | 179972020800 | 835919427200 |

To rule out **every** fraction on the first triple,
suppose \(A-r_i C=(B_i-\zeta)U_i\) for all i. The same
relations hold for any fixed integral representative of
a shared fraction, since on each lane one can cross-multiply
by a valid representative with unit denominator. The
maximum-coefficient bound gives \(\|U_i\|_\infty\le
(108,321,960)_i\). Take weights \((-3,4,-1)\) annihilating
both 1 and r. The weighted sum of the \(U_i\) is zero
modulo \(16x\), since \(\zeta\) is a unit. The size bound
forces it to vanish exactly. The weighted sum of \(y_i U_i\)
therefore vanishes too. Each coefficient triple \((u,v,w)\)
must satisfy
\[
 -3u+4v-w=0,\qquad -3y_1u+4y_2v-y_3w=0.
\]
For the first triple \(469\mid3u\), since 469 and 505
are coprime. The bound forces \(u=v=w=0\). This makes
\(A=C=0\), impossible. Enumeration gave one scalar solution
on that triple and 213 on the compatible control. The
explicit fraction on the latter shows why a blanket
three-state exclusion would fail.

## A cut through the actual early powers

For an integer e represented by a leading exponent word,
the true state is \(3^e\bmod N_B\). At the first prefix
with \(e\ge26\) the word lies in [26,51]. Every lane
reaches one such word, since all exponents are long.
For a shared fraction \(A/C\), at every using base
\(A-3^e C\in I_B\). This difference cannot vanish
globally, since \(3^e>Q\) and C is nonzero. Thus the
number of these bases at each e is at most
\[
 c_e=\left\lfloor
 \log_{G-1}\big((1+3^e)Q\big)\right\rfloor .
\]
For smaller e a constant \(3^e/1\) can serve every lane
at that word. Among complete binary prefix cuts using
only this bound, stopping on first reaching 26 minimizes
the sum. Replacing an allowed leaf by both children at
least doubles its positive cost. This comparison allows
every binary continuation, including some that may never
occur on this grid.

At exactly six bits the original mean-square numerator
bound \(\sqrt L(1+3^e)Q\) with ideal norms gave 85 by
summing over 32 through 63. The maximum-coefficient
version gives 78 (18 doubles and 14 triples). The
variable cut reduces 61 to 54 (24 doubles and two
triples). These are union bounds on the number of lanes
per fraction, allowing use at different physical times.

### Why several multiplicities are incompatible

The sharper review tests fifteen events for one fraction.
For \(26\le e\le38\) take m=2 matching lanes and for
e=50,51 take m=3. Write
\[
 P_e=\prod_{i=1}^m(B_i-\zeta),\quad p_e=\prod_i B_i,
 \qquad A-3^e C=P_e U_e,\qquad
 \|U_e\|_\infty\le M_e=\left\lfloor
 \frac{(1+3^e)Q}{(G-1)^m}\right\rfloor.
\]
The respective largest bounds are 2,137,612 and 4.
If events e and f occur with \(e<f\), **all two-row
minors of their coefficient vectors vanish**.

For equal m let \(\lambda=3^{e-f}p_f/p_e\).
Multiplication by \((1-\zeta/B)^{-1}\) has induced
maximum norm at most \(B/(B-1)\) by the geometric
series. Thus each paired normalized factor ratio
\((1-\zeta/B_f)/(1-\zeta/B_e)\) differs from the
identity by at most
\(\delta=(H-G)/(H(G-1))\). Subtract the two
relations, canceling C. This gives
\[
 \|U_e-\lambda U_f\|_\infty\le
 E=\frac{Q}{(G-1)^m}
 +\frac{H^m}{3^{f-e}G^m}\big((1+\delta)^m-1\big)M_f.
\]
The absolute minors are at most \(2M_f E\). For unequal
degrees instead use
\[
 \|U_e+3^e C/p_e\|_\infty\le
 D_e=\frac Q{G^m}+M_e\big((1+1/G)^m-1\big).
\]
Expand the minor around the common vector C. Its absolute
value is at most \(2(D_e M_f+D_f M_e+D_eD_f)\).
Over all 105 event pairs the rational checks give maxima
below .594, .000103 and \(3.36\cdot10^{-12}\) for
degrees (2,2), (2,3), (3,3). Each integer minor is zero.
For doubles at 38 and 39 the same ceiling exceeds 5.34.
This check cannot extend the range by another bit value.

Write \(U_e=aV,\ U_f=bV\) with primitive integral V.
Then \((aP_e-bP_f)V=0\bmod 3^e\). Any nonzero
polynomial of degree at most three modulo 3 is a unit in
the quotient by \(X^L+1\). Otherwise a common root
has order \(2L\), exceeding \(3^3-1\) for any root of
a factor of degree at most three. Removing the highest
common power of three from the polynomial coefficients
thus shows that all are divisible by \(3^e\), since V
is primitive. Compare the leading coefficient. The check
\(|a|+|b|\le M_e+M_f<3^e\) forces equal degrees and
\(a=b\). Now \(U_e=U_f\ne0\), impossible since
\(\lambda+E<1\) for all equal-degree pairs.

At most one of the fifteen events can hold. The original
54 charges included one extra slot for each such event.
The improved ceiling is **40 lanes per fraction**.
This gives a bound on distinct entries even with cache
reuse, arbitrary pauses and differing starts if all
designated states must appear in the prescribed format.

## Costs and replay

| Jobs | Distinct fractions at the cut, minimum | Dense bytes, one copy each | One write at 320 GB/s |
| ---: | ---: | ---: | ---: |
| 1,562,424 | 39,061 | 3,358,591,025,152 | 10.496 s |
| 1,578,221 | 39,456 | 3,392,554,401,792 | 10.602 s |

A full numerator-denominator pair takes 85,983,232 bytes.
Only 199 fit in 16 GiB. The table counts a union over
the cut. The fixed sixth bit alone requires 20,032 /
20,234 entries if synchronized. Scalar values at these
cuts need at most 100 bits apiece and can be produced
directly. A compact implementation need never store dense
arrays there. Even making five full steps per job free
at a borrowed 6.480089 ms saves just .001604 / .001620
T4-years (roughly .00000143%) on a first pass charging
those steps. The [existing prefix generation](gfn_grid_t4.py)
already treats the early bits separately.

Retain the [full campaign](gfn_skip_weave.md#campaign-sensitivity)
at 112,524.879600 / 113,642.206628 T4-years for modeled
50.008836246% / 50.008867697% discovery and proof.
All preparation, screens, retries, recovery, certificates,
independent replay and audit stay charged. No change in
the 3,129,803 measured 46-bit survivors, projected wider
supply, hazard or delivery assumptions. Credit 0%, 1×.
The next useful test is whether an obstruction persists
for long stretches after scalar initialization, with
repeated use of cached entries priced explicitly.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_batch_packing.py
~~~

The first and revised passes took .39 / .40 and .40 / .49
M4 CPU / elapsed seconds, respectively. Peak 46,333,952
bytes. The independent coefficient and minor calculations
used .07 CPU / .11 elapsed, peak 17,645,568 bytes. The
reviewer supplied the critical normalized pair estimate.
No device or cloud use, training or new primality labels.
