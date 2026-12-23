# Lattice tests for the scale and for complete digit pairs

## Protocol · 2026-12-16

Continue the [adaptive numerator test](root_adaptive.md)
at \(m=2^{20},n=332192807,N=k2^n-1\) on the
7,766,338 TF28 positions. Retain the 128-bit
digit bound, the shared weighted probes above
\(2^{159}\) through \(2^{192}\), the public
irreducibility conditions and the price of
2.156382 seconds per reached request including
checking and fallback. A failed restricted
construction supplies no candidate exclusion.

1. For a primitive direction \((a,b)\) satisfying
   \(a+bW=0\bmod\ell\), put \(x=s^2\) for the
   common multiplier \(s\). Solve the simultaneous
   congruences \(H_j=c_jx\bmod\ell\) for all
   \(2h\) carries, with the earlier uniform or
   a stronger position-specific bound. Use an
   integer lattice, exact reduction and bounded
   enumeration. Count every visited node, every
   output before testing squares, and incomplete
   instances. Accept an absence result only with
   a complete integer certificate. Seek a rigorous
   lower bound on the points before the square
   condition, especially at \(h=1\).
2. Test the analogous lift \(X=a^2,Y=ab,Z=b^2\)
   using \(Y+WZ=0\bmod\ell\) and
   \(X+2WY+W^2Z=0\bmod\ell^2\).
   Retain \(XZ=Y^2\), perfect squares, ratio,
   carries, exact denominator and unit checks.
   Compare a direct lattice in \(X,Y,Z\) with
   first recovering \(X\bmod\ell\) alone from
   any nonzero carry. Exploit the fact that the
   digit bound is below \(\ell/2\). Try a single
   lattice of normalized consecutive carries to
   cover many starts and multipliers at once.
3. Compare scale and full-pair outputs with direct
   enumeration on small primes one modulo four
   through 97, powers of two in the grid, both
   seams and zero coordinates. Include the two
   degree-four examples at \(2^{31}-1\), carrying
   all possible multipliers through eight and
   denominator boxes through four and eight. Test
   exact boundary equality and a forced early stop.
   Check reduction independently by determinant,
   modular constraints and literal solution sets.
4. Use seed 20261216 and the first 32 weighted
   probes. At \(t=\lfloor m/3\rfloor\) take the
   first eligible probe per \(k=1,46,2^{28}-3,2^{28}\)
   and \(h=1,2,3,4\). Charge construction, reduction,
   search and verification, compare all multipliers
   through 1,024 directly, and try the full scale
   range where the linear box is small. Do not
   materialize huge lists. Use at most 20,000
   nodes per full enumeration, skipping any with
   a certified output count already above that.
   On one eligible short probe try eliminating
   every direction simultaneously for a long
   run of 24 through 32 entries. Test transfer to
   other probes only if the first reduction is
   inexpensive. Use no new ranking labels or
   target-sized arithmetic.
5. Retire materialized relaxations that exceed the
   request price. Even a working scale test must
   supply the correct direction and the exact
   denominator. If that bottleneck remains, choose
   a distinct candidate family or proof strategy
   with a defensible chance of a large improvement.

### Refinement · 2026-12-17

The first run certified zero at 24 ordinary entries
and nine entries starting at the seam on each of
four probes. Try the exact folded weights and parity
at seven entries starting at zero. Compare the
weights with direct pair sums on smaller grids.
Keep the first four probes one modulo four. Also
run both complete digit relaxations on the four
cases where their count floors were zero, at
\(k=1,46\) and \(h=3,4\). Check all recovered
pairs by the compressed square and local test.
Any local pass still requires an exact denominator
and a unit check before use. Retain the 20,000
node cap for each enumeration.

## Linear boxes and square tests

Write \(D=2^{128},\ p=\ell,\ s_i=\lfloor in/m\rfloor\).
Let \(W=k^{\lfloor(t+h)/m\rfloor}2^{s_{t+h}-s_t}\).
The [binomial identity](root_adaptive.md) forces
\(a+bW=0\bmod p\) and \(H_{2t+j\bmod m}=c_j a^2\bmod p\), where
\[
 c_j=\pm2k\,k^{-\lfloor(2t+j)/m\rfloor}2^{2s_t-s_{2t+j}}.
\]
Take the plus sign through \(j=h\) and minus thereafter.
All \(2h\) carries are nonzero and uniquely centered.
The global carry cap is
\(B=\lfloor 2kmD^2(1+p)/(2^{316}-1)\rfloor<p/2047\).
At index \(1\le i\le m\) the preceding slot has \(i\)
unwrapped pairs and \(m-i\) wrapped pairs. Hence
\[
  |H_i|\le
  \left\lfloor\frac{2(ik+m-i)D^2(1+p)+B}
                      {2^{s_i-s_{i-1}}}\right\rfloor,
  \quad H_m=kH_0 .
\]
Denote the resulting bounds at the requested slots by \(B_j\).

At a fixed primitive \((a,b)\), enumerate the lattice
\((x,c_1a^2x+p z_1,\ldots,c_{2h}a^2x+p z_{2h})\)
with \(|x|\le L^2,\ L=\lfloor D/\max(|a|,|b|)\rfloor\)
and carries through \(B_j\). Keep positive squares \(x\).
For the full digit search, use the symmetric square
of the Gauss basis of the ratio lattice. If the two
rows are \(u,v\), take the coefficient triples of
\((u_0 S+v_0 T)^2,(u_0 S+v_0 T)(u_1 S+v_1 T)\)
and \((u_1 S+v_1 T)^2\) as columns in the basis
\(S^2,ST,T^2\). The determinant has magnitude \(p^3\),
which equals the index of the two linear constraints
in the protocol by solving for \(Y\bmod p\) then
\(X\bmod p^2\). Append \(c_j X\bmod p\) and the
corresponding free \(p\)-diagonal rows. Bound the
first three entries by \(D^2\) and recover digits from
positive squares \(X,Z\) with \(XZ=Y^2\), using the
sign of \(Y\) for \(b\).

Alternatively use only the graph of \(c_j/c_1\bmod p\)
on the first carry. It gives \(a^2\bmod p\). For a
prime probe recover \(a>0\) by a short square root
and centering up to sign, then \(b\) by the ratio.
The bounds \(2D<p\) guarantee uniqueness, and a zero
word gives zero digits. A hit needs the exact lifted
denominator and a unit check, as in the
[filtered solver](root_adaptive_filter.py).

### Rigorous output floors

Put \(J=\prod_j\lceil p/(B_j+1)\rceil\). For
\(x=0,\ldots,L^2\), group the residue vectors into
\(J\) buckets of side at most \(B_j+1\). In the
largest bucket subtract the least \(x\) and its
residues from every other entry. This proves at
least \(\lfloor L^2/J\rfloor\) distinct **positive**
linear hits. For the triple search group the
\((D^2+1)^3\) nonnegative triples by the two
congruences and the same carry buckets. Subtract one
fixed triple in the largest bucket. This guarantees
at least
\[
 \left\lfloor\frac{(D^2+1)^3-1}{p^3 J}\right\rfloor
\]
nonzero signed hits before the nonlinear conditions.
For carries alone take the \(p\) possible values of
\(X\bmod p\) to get at least \(\lfloor(p-1)/J\rfloor\)
nonzero words. Distinct differences in \(X\) give
distinct words since \(c_1\) is a unit.

The prime-researcher agent pointed out a low-rank
exception. If the feasible triples span a rational
plane through zero, a nonzero annihilator gives
a quadratic in \(a/b\), leaving at most two
directions. Equivalently three distinct directions
have a nonzero Veronese determinant, the product of
their three pairwise cross products up to sign.
This argument needs a certificate of the subspace.

## One lattice for every start on a probe

Within a piece of the word avoiding the seam,
negate the second plateau and let \(a\) now denote
the starting index. Set \(\delta_i=s_{a+i}-s_a-s_i\)
and \(w_i=\pm 2^{\delta_i}H_{a+i}\). The signs give
\[
       w_i=2^{-s_i}w_0\bmod p,\qquad \delta_i\in\{0,1\}.
\]
The original outgoing bound and
\(\delta_i-(s_{a+i}-s_{a+i-1})=\delta_{i-1}-(s_i-s_{i-1})\)
bound \(|w_i|\) by \(p/2047\) at zero and at gaps
317, and by \(p/1023\) otherwise. These bounds
cover every start, direction and \(k\) simultaneously.

At the seam the next piece starts at \(H_0\).
For \(r=(j-1)\bmod m\), write \(R_i=in\bmod m\).
The ordered pair starting at \(i\) has dyadic weight
\(1+[R_i\le R_r]\) by the floor identity. The \(R_i\)
permute all residues. Summing the weights gives
\(m+R_r+1\). Exactly \(0\le i\le r\) have the extra
factor \(k\). For \(j=0\) divide through by \(k\)
since every pair is unwrapped. Thus use
\[
 W_j=m+R_r+1+
 [j>0](2^{28}-1)\left(j+\#\{0\le i\le r:R_i\le R_r\}\right).
\]
The radius for \(H_j\) is at most
\(\lfloor(W_jD^2(1+p)+\lfloor p/2047\rfloor)/2^{s_{r+1}-s_r}\rfloor\).
Odd \(j\) have no diagonal contribution at slot \(j\),
so \(H_j\) is even by the [carry recurrence](root_radix.md).
Halve each such radius and its modular slope. The
agent derived this refinement and checked the dual
recurrence independently.

### Exact enumeration

The [lattice implementation](root_scale_lattice.py)
uses integer size reductions, adjacent swaps and
recomputed leading Gram minors. The primal search
rescales each coordinate by a power of two, encloses
the box in a sphere and intersects the last line
with every box constraint. A cap discards partial
results. For slopes \(v_0=1,v_1,\ldots\) the dual
lattice has rows \(pe_0,e_i-v_i e_0\), determinant
\(p\). Use Lovász parameter 0.97. For every reduced
row \(b_i\) require \(b_i\cdot w=pq_i\). Bound
\(|q_i|\) by \(\lfloor\sum_j |b_{ij}|B_j/p\rfloor\).
If all vanish, full rank forces \(w=0\).

Otherwise let \(D_i\) be the leading Gram determinant
on \(i\) rows with \(D_0=1\), \(f_i=D_i b_i^*\)
for the orthogonalized row, \(P_i=D_i\operatorname{proj}_i w\)
and \(S_i=D_i(\sum B_j^2-\|\operatorname{proj}_i w\|^2)\).
Each step chooses every allowed integer \(q_i\) with
\(e=pq_iD_i-P_i\cdot b_i,\ e^2\le S_iD_{i+1}\).
Update
\[
 P_{i+1}=(D_{i+1}P_i+ef_i)/D_i,\qquad
 S_{i+1}=(D_{i+1}S_i-e^2)/D_i .
\]
This follows from \(\|f_i\|^2=D_iD_{i+1}\).
The Gram adjugate clears denominators and the final
vector is integral by the dual determinant. The
implementation checks every division and the final
box and modular conditions.

## Measurements and decision · 2026-12-17

Run on Apple M4 with Python 3.14.6 and NumPy.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_scale_check.py
/usr/bin/time -l nice -n 15 python3 -B root_scale.py
~~~

The [independent checks](root_scale_check.py)
matched 161 literal boxes with 566 nonzero points,
including zero slopes. Both searches included
boundary equality and reported forced stops as
unresolved. On 99 profiles over primes one modulo
four through 97, both pair methods matched all
77 pairs and the scale test matched 549 multipliers.
Rational determinants, modular checks and 2,040
literal folded weights agreed. Among 90,082
denominators for the degree-four controls the only
solutions at multipliers through eight were both
signs at three and one respectively. Of 16 compressed
requests seven failed at the probe and seven at
other primes. Both survivors passed the exact
square and unit checks.

The [diagnostic](root_scale.py) used 17,772
proposals and 2,513 strong tests to obtain the
prescribed 32 probable primes, 16 one modulo four.
Indices below are zero-based. The four raw \(k\)
values are arithmetic diagnostics with no target
labels. The first eligible probes were 4, 0, 0, 4.

* All 16,384 direct scale tests and all 16 matching
  lattice boxes gave zero positive square hits.
  The latter required 96 nodes. The 12 completed
  full searches covered ranges of 5,961,938,779
  through 19,509,866,174 possible scales each,
  used 190 nodes and yielded one positive linear
  point, a nonsquare at \(k=46,h=1\).
* At \(k=2^{28}-3,2^{28}\), the skipped linear
  searches have at least 20,166,761,511,028 and
  6,808,653,304,341 positive hits for \(h=1\),
  and 125,639 and 49,888 for \(h=2\). Even one
  bit per hit at 320 GB/s costs at least 7.87
  and 2.65 seconds respectively for the two
  \(h=1\) boxes. The price is 2.156382 seconds
  for a complete request. These floors concern
  materialization before the square test.
* At \(k=1,46\) and \(h=3,4\) the full lift visited
  1,950 nodes and 470 box points. All four projected
  tests forced zero immediately. Neither method
  found a pair. At \(h=1\) even the smallest
  carry-only floor exceeds \(6.96\cdot10^{33}\)
  words and the triple floor exceeds
  \(3.44\cdot10^{34}\). At both large \(k\)
  the carry-only floor still exceeds \(5.59\cdot10^{27}\)
  at \(h=4\).
* On probes 0, 2, 3 and 4 the 24-entry tests
  used 26, 26, 24 and 24 nodes, yielding only
  zero. All four seven-entry seam tests forced
  zero immediately. On these probes, subject to
  the earlier binomial hypotheses, \(2h\le23\)
  without a seam and \(2h\le23+6\) with one.
  Thus **\(h\le11\)** or **\(h\le14\)** respectively.
  These are per-probe certificates covering every
  TF28 multiplier for which the probe is eligible.

Setup took 0.137 s, literal checks 0.009 s,
short lattice 0.091 s, full scales 0.163 s,
triples 0.800 s and projected pairs 0.013 s.
Shared 24-entry certificates took 0.100 to 0.111 s
each and seam certificates 0.003 to 0.004 s.
Final programs used 2.17 CPU seconds and 2.21
summed wall seconds, below 36 MiB peak RSS.
Two earlier complete diagnostics used 3.21 CPU
seconds plus exploratory reductions and small
agent checks. No GPU, Colab, target powers or
ranking holdouts were used.

These results eliminate restricted constructions.
The small separations still require finding the
direction and an exact denominator. Retire
materialized linear relaxations for those cases.
The [uniform TF28 estimate](eta.md) remains 325,150
T4-years through proof and replay before overhead.
Next test a distinct prime family using elliptic
division by three and a shared residue class at
every factor of a composite.
