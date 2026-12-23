# Can smaller late masks conserve octet screening exposure?

## Scope and checks · December 21, 2026

Use the [5,300-key five-factor grid](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
and its 4,301,440 distinct shallow survivors. The first exploratory
calculation found a near equality between the full edge density and
the best smaller rectangle. Test the claimed maximum by integer
cross-products at every pair of sizes and exhibit an attaining
subgrid. Check whether the bound survives reallocating a product
to another decomposition. Separately, use the same sampled sign
mass and [fourth-moment pricing](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
to assess actually omitting candidates. Test the first whole
32-key output issue from either axis at both density settings.

Before examining new high primes, fix 128 draws with replacement
using Python 3.12 Random(20261221992). Draw k uniformly from
\([K/2,K)\), with \(K=985067364020125696\), and retain
\(q=1+2^{22}k\) on FLINT primality. Check for an axis key with
zero quadratic-sign-compatible neighbors among the full shallow
survivors. One such key rejects the no-isolation prediction.
Reuse these positions for a stronger follow-up on products with
only one decomposition. No prime labels for the large candidates
enter these tests.

## The densest subgrid

A left key represents a triple X and a right key represents a pair
Y. A cell represents the base \(512XY\). Initially count a live
five-set just at its canonical cell. Let \(L=4{,}301{,}440\).
For \(i=3350-a,\ j=1950-b\), write \(A_i,B_j\) for the sums
of the i and j smallest degrees on the respective axes. With
a and b keys left, the number e of covered distinct live cells
satisfies
\[
 e\le\min\{ab,\ L-A_i,\ L-B_j,\ L-A_i-B_j+ij\}.
\]
Indeed, each discarded side loses at least its degree sum and
the overlap has at most ij cells.

To permit arbitrary changes of ownership, count degrees using
**only** the products having a single representation among the
selected keys. The same inequality holds with the original L,
since removing any endpoint of such a product certainly loses it.
All other products receive the benefit of any possible reassignment.
The \(ab\) bound still holds since a key pair covers only one product.

The [driver](gfn_aligned_octet_masks.py) identifies sole owners
by requiring the earliest eligible pair to also be the last.
It checks independently by exchanging factors between a triple
and a pair. Two different Y decompositions of the same five-set
must share a factor, since
\(\min X>(\max_{p\in X\ {\rm pool}}p)\max Y\) rules out
a selected triple containing any selected pair. Group triples
by their common two-element faces. For each pair of completions
a,b of one face, a triple completed by a can switch to b exactly
on pair rows \(\{b,c\}\) with \(\{a,c\}\) also selected.
These exchanges preserve the five-set, clipping and earlier sieve
result. Union the switch masks and compare every transposed
live column against the sole-owner calculation.

| Degrees | Products counted | X range | Y range |
| --- | ---: | ---: | ---: |
| Canonical | 4,301,440 | 1,036–1,481 | 811–2,686 |
| Sole ownership | 3,773,997 | 918–1,390 | 811–2,493 |

On **both** counts all 6,532,500 positive size pairs satisfy
\[
 5299\,e\le4300629(a+b).
\]
Equality in the upper bound occurs only at \((3350,1949)\).
The Y row of canonical degree 811 has exactly 811 sole-owner
cells. Removing it alone attains the bound, so the exact maximum
density is \(D=4300629/5299\). The full density is \(L/5300\).

### Fixed raw harmonic exposure

Order the eligible prime positions by increasing k. Suppose each
distinct candidate-position visit receives the **same** weight
\(1/k\) at a fixed position, counted once. Let the reference visit
every one of the L candidates at the first W positions. W here
counts progression primes, distinct from a count of raw GPU windows.
For any pattern of masks denote by \(e_t\) the count of distinct
cells visited at position t and by \(c_t\) the keys used there.
Even allocating cells afresh at each position,
\(e_t\le\min(L,Dc_t)\). To match the reference harmonic sum
one needs \(\sum_t e_t\ge LW\). For a fixed total count,
moving visits to the earliest available positions up to L per
position maximizes the sum, by decreasing weights. This also
holds pathwise for adaptive masks that meet the same requirement,
and for expectations by applying the argument to \(E e_t\).

Therefore the fraction of key visits saved is at most
\[
 1-\frac{L}{5300D}=\frac{157}{1139666685}
 =1.377596\cdot10^{-7}\quad\text{(rounded up)} .
\]
The argument requires a key pair for every covered cell and
common weights at each position. It compares the same ordered
progression primes and the same shallow population. It gives
no bound on a faster implementation of a key, a different choice
of axes, or the savings from a separate way to screen a cell.
Counting only active survivors after further verified strikes,
using actual sign-dependent weights, or changing the required
list changes the optimization. For example on a complete two by
two graph with left signs \(+,+\), right signs \(+,-\) and
target positive, three keys cover both compatible cells. Four
keys would be needed at that position to preserve all raw visits.

Under the [late-price sensitivity](gfn_aligned_octet_screen.md#matched-carry-check-and-sensitivity)
the late charge is \(0.62\cdot2590.840402893=1606.321050\)
T4-years. If this entire charge scaled linearly with the number
of key visits at true primes, the raw-exposure ceiling would be
.00022129 T4-years, about 1.94 T4-hours. The actual pipeline also
pays for progression generation, composite gates, seed powers,
hash operations, synchronization and recovery. This conversion
is a sensitivity to a hypothetical tariff.

## Fixed candidate omissions and full quotas

Now allow a smaller, fixed population chosen after the 32-bit
census and before revealing any subsequent higher lifts. Keep
the earlier [simultaneous sign-mass allowance](gfn_aligned_octet_axes.md#conditional-means-and-uncertainty)
with combined sampling risk below \(10^{-10}\). The bound on
the sum of negative log survival probabilities over the full
population is \(hL\), where \(h=51\cdot79584\cdot1024/(2^{22}
\cdot1023)\). The individual summands are nonnegative. If w
shallow cells are omitted, Jensen's inequality on the retained
\(z=L-w\) gives the conditional mean lower bound
\[
 \mu(z)=z\exp(-hL/z).
\]
This bound works for any such fixed subset without fresh
sampling. It charges the entire previous exposure to the
remaining cells. A stronger estimate for a particular subset
could allow further cuts.

Use the [same fourth moment](gfn_aligned_octet_moment.md#counting-exceptions-without-enumerating-the-grid)
\(M(z)=z(3z+1)/16+4652z^2/(2\cdot1023^2)\)
and expected shortage \(U=27M(z)/[256(\mu(z)-m)^3]\)
at quota m below the mean floor. U decreases in z since
\(M'/M\le2/z\) and \(\mu'/(\mu-m)>1/z\). The recovery
score before the final debit is proportional to fill because
the fill chord dominates every alternate suffix bound at these
rates. If full fill gives pre-debit score F and the target
including the debit is T, require \(U\le m(1-T/F)\).
This gives .38184541178 and .40478630205 allowed shortages
respectively, rounded for display. The comparison keeps
the 1,600,003 and 1,616,166 quotas and their retry caps.
The allowable omitted count is unchanged when the computed
shortage allowance is perturbed by \(10^{-12}\) either way.

For each permitted w enumerate i and j with
\(\max(A_i,B_j,A_i+B_j-ij)\le w\). The upper bounds on
key counts below are necessary conditions within this certificate.
They need not be attained simultaneously by any actual subgrid.

| Density | Requirement | Maximum w | Fixed ownership keys saved at most | With reassignment at most |
| --- | --- | ---: | ---: | ---: |
| 1 | Mean only | 44,035 | 44 | 47 |
| 1 | Full score | 30,798 | 31 | 33 |
| .99 | Mean only | 22,326 | 23 | 24 |
| .99 | Full score | 9,332 | 10 | 10 |

With linear pricing of all late work by final key count, the
two full-score ceilings with reassignment are 10.001622 and
3.030794 T4-years. Against the matched forward totals these
are .008929% and .002679%, or 1.0000893× and 1.0000268×.
This comparison allows alternate pairs only within the same
3,350 by 1,950 menu. A candidate omitted by this rule remains
unresolved. Its status has no guaranteed compositeness.

### First rounded issue

The original axis counts require 105 and 61 output issues of
32 lanes. Omit either the 22 lowest canonical degree X keys
or the 30 lowest canonical degree Y keys, breaking ties by
original index, with the original ownership on the remaining
cells. Both cuts pass the nominal target .500088250031.
The .99-density full-score bound allows fewer keys than either
cut needs, even under reassignment.

| Omit | Cells lost | Mean floor | Expected shortage upper | Score |
| --- | ---: | ---: | ---: | ---: |
| 22 X | 23,412 | 1,615,356.60 | .10118112 | .50008833828267 |
| 30 Y | 29,436 | 1,610,868.15 | .28470756 | .50008828057489 |

Keep the original fixed fees, setup allowance, screening depth,
proof, recovery, audit and all 164 independent replays. Assume
the same conditional prime floor on this reduced list and
unchanged arithmetic rates. Applying only the linear late-key
sensitivity to the nominal forward projection of 112,015.436393
T4-years gives 112,008.768646 and 112,006.344010. The savings
are 6.667748 and 9.092383 years, .005953% and .008117% or
1.000060× and 1.000081×. If instead all late charges scaled
with the 166 rounded output issues, one issue would be worth
9.676633 years. Scaling with all 292 arithmetic issues would
give 5.501099 years for one issue. These alternatives describe
different prices for the same cut. None measures native timing.

## Whole-key tests using the signs

A genuine divisor q on this progression requires
\((XY/q)=(-1)^k\) because \(512\) is a square modulo q.
For each draw form all parity signs from the 115 field values
by quadratic reciprocity. Intersect each live Y row with the
required X sign mask and accumulate the union of used X keys.
Check one compatible candidate per position directly by Euler's
criterion. Among 3,135 proposals the 128 primes had 275,307,150
compatible shallow cells in total and at least 2,148,507 each.
All **678,400** key visits had a compatible neighbor. The
follow-up test on the same positions found a compatible
sole-owner neighbor at every key. The SHA-256 digest of the k
sequence, unsigned 64-bit little-endian in draw order, is

~~~text
c71c943c41e4de9e4d8a0ae976aa95dda56b21f5ebc83ba3359d0e2641161d5b
~~~

For a separate sensitivity, suppose that the individual odd-field
signs at q are independent and fair. Fix one key of degree d.
Each incident row is the fixed key support together with w other
fields, where \(w=2\) at X and \(w=3\) at Y. Let r be the rank
over \(\mathbb F_2\) of these incidence vectors. Choose independent
columns starting with a field of the fixed key. This column is
all ones, so other fixed fields contribute no further pivots.
The projection to these r coordinates separates the d different
rows and has at most w ones beyond the first coordinate. Thus
\[
 d\le\sum_{j=0}^w {r-1\choose j}.
\]
Simultaneous incompatibility has probability zero or \(2^{-r}\)
by solving the affine sign equations. Using each degree separately
gives minimum rank bounds 46 and 18 on the two axes. Summing the
probabilities gives at most \(15605/2^{53}+18317/2^{27}<
.000136473\) expected isolated keys per prime. This auxiliary
random-sign law differs from the prescribed actual signs in
the quota calculation. Neither test addresses later sparser
graphs after the higher lifts have been exposed.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_masks.py
~~~

All 32,768 deletion tests on three by three binary graphs passed.
Packed row degrees and bit-sliced column counts agreed with
unpacked sums. An exploratory array slice for deleted Y counts
was one entry off, giving an impossible bound below the full
density. Correcting the zero-deletion index restored the full
count. The saved driver checks the attaining size and verifies
both representations of every private bit. The final local
low-priority M4 run used 1.73 CPU / 1.80 wall seconds, peak RSS
91,308,032 bytes. Including pilots and the first sign replay
gives 8.75 CPU / 10.07 wall seconds. No GPU, cloud use or new
prime labels. A test of adaptive pruning after later strikes
would require a fresh graph or conditional law for the revealed
survivors, a new exposure calculation and complete screen timing.
