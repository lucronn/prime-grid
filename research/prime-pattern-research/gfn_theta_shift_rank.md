# Local rank after removing the common power of two

## Protocol before the controls · December 21, 2026

At the fixed multiplier \(2^{44}\), write
\(L=2^{22},\ S=44L\) and \(D=xy\) on the
[physical board](gfn_rectangle.md#census-and-proof).
Try reusing a short constant-coefficient recurrence
across a small neighborhood of the normalized index.
Permit a different recurrence per mandatory odd-sized
[opening query](gfn_theta_odd_root.md). Work over the
binary field. Test both the normalized address
\((D^L-1)/2^{24}\) and parameters retaining a power
\(m=2^u\), by translating \(D^{L/m}\) before raising
it to m. Keep the shift valuation fixed, all indices
within the original bit budget and at least 100 million
decimal digits. Aim for relative perturbations below
\(2^{-128}\), even at the corners.

* Conditional on a single physical ordinary mark, try to
  certify a triangular translation minor of order \(2^d\)
  at that cell by using distinct primes once each and
  indexing rows and columns by subsets. At \(u=0\) use
  inert primes, for \(u>0\) use simple strikes and the
  negative Pell height bound. Require at least 100,000
  binary choices after fixing 100 million more low bits
  of the normalized address, at least 50,000 at the
  square parameter, and 128 at \(u=12\). Check also
  \(u=8,16,20,22\), retaining any failures. Limit the
  guard sieve to \(2^{23}\) and small checks of progressions
  beyond that if needed. Do not read any new physical
  prime labels.
* Translate all terms of each query by the same parameter.
  Try to transfer rank to at least 1/15 and 1/25 of
  the two types of first questions at corresponding rank
  losses of 15 and 25. Use random odd lists of prescribed
  slices whose xor is a distinguished singleton, with
  uniform marginals. Verify both the inclusion and
  exclusion cases and brute-force the distributions on
  small boards. Require a failure for even slices.
* Use literal two-square coefficients on small shifts
  and a separate factor count on ordinary power controls.
  Compare exact binary elimination with the expected
  minor. Require failures for dropping the simple-lift
  or height hypothesis. Reject any cost claim for a
  method that only supplies lower bounds. Budget two
  M4 CPU seconds for the initial parent tests. No target
  powers, accelerator or cloud.

## A finite minor at the fixed multiplier

Let \(O(N)\) count positive odd-even square representations
modulo two, so \(O(N)=[z^N]\Delta T^4\).
For every product D put
\[
 b_D=D^{L/m},\qquad
 f_D(w)=O(1+2^S(b_D+Cw)^m),\qquad
 C=2^a W .
\]
Here W is the product of the squares of the 44 progression
primes below \(2^{32}\) when the wheel is retained, and
one otherwise. At zero every family gives the required
ordinary bit. For \(m=1\) this amounts to translating the
[normalized address](gfn_theta_normal_products.md)
by \(2^{a-24}Ww\). For \(m>1\) all auxiliary indices are
one plus even squares, and preserve the indicated power.

**Suppose one physical entry has ordinary bit one.**
Fix this D. Choose d distinct odd guard primes \(p_i\)
coprime to C. Write \(Q=\prod_i p_i^2\) and take
\(r_i\) modulo Q, zero modulo every other guard square.
At its own guard require
\[
 p_i\parallel 1+2^S(b_D+Cr_i)^m,\qquad p_i\nmid r_i.
\]

* When \(m=1\) use \(p_i=3\bmod4\). The physical
  value is one plus a square, hence a unit at this
  prime. Prescribe the translated norm to be \(p_i\)
  modulo its square. At a simple inert strike there
  is no representation as two squares, because such
  a prime dividing a sum of squares must divide both
  coordinates.
* When \(m>1\) use \(p_i=1\bmod 2m\). There are m
  roots of \(-1\) to exponent m, and \(2^S\) is an
  mth power. Choose a root for \(b_D+Cr_i\) different
  from \(b_D\) modulo the prime. Its derivative is a
  unit, so all but one lift give a simple strike.
  Any positive bit would force the norm to be
  \(p_iY^2\), since its prime factors are split,
  it is a nonsquare and its divisor count is two
  modulo four. Then \(p_i=1\bmod8\) by reduction
  modulo eight. The [negative Pell valuation and
  elementary regulator bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
  would require
  \[
  S/2\le\log_2\epsilon_{p_i}
    <2^{15}(31+2/\log 2)<1,146,880 .
  \]
  Here the odd input fixes \(S/2=92,274,688\) and
  all guards are below \(2^{31}\), a contradiction.

Take the least nonnegative representative \(r_I\) of
each subset sum modulo Q. These \(2^d\) values are
distinct by projection on the guard coordinates. Form
\[
                 H_D[I,J]=f_D(r_I-r_J).
\]
Each diagonal entry is the physical one. If there is
an \(i\in I\setminus J\), the difference equals \(r_i\)
modulo \(p_i^2\), forcing a zero. Increasing binary subset
order therefore gives an upper triangular matrix with
rank \(2^d\). No assumption is needed about the other
triangle. Reducing subset sums modulo Q before taking
the signed difference keeps all tested shifts inside
\([-Q+1,Q-1]\).

This is a minor of the Hankel matrix indexed by
\(0\le u,v<Q\) with entries \(f_D(-Q+1+u+v)\).
Use \(u=r_I,\ v=Q-1-r_J\). On this **finite** interval
a homogeneous forward recurrence of order r over the
binary field makes every column beyond the first r
a linear combination of earlier columns. Its order
is at least the rank. This also applies to a separable
representation in the two translation indices. It does
not give a running time lower bound for an isolated
evaluation, an arbitrary nonlinear algorithm or a
reader that only accepts exact physical D.

## Certified sizes

Use \(D>2^{35}\). For every positive d in the table
the check ensures
\[
       C Q \le 2^{35L/m-130-u},\qquad m=2^u .
\]
The relative norm change is less than \(2^{-128}\):
for relative input error e the growth is at most
\(\exp(m|e|)-1\), with \(m|e|<2^{-130}\).
The [physical endpoints](gfn_rectangle.md#census-and-proof)
give 100,000,020 digits or more and at most 333,192,697
bits. Even one bit of slack on either side suffices
for the prize size and 333,192,839-bit design cap.
Retaining W preserves every one of the 44 physical
sieve residues modulo the prime squares.

| u | a | Wheel | Primes available | d | Upper bits charged for Q |
| ---: | ---: | :---: | ---: | ---: | ---: |
| 0 | 100,000,024 | yes | 282,251 | 282,251 | 12,983,546 |
| 1 | 50,000,024 | yes | 281,911 | 281,911 | 12,967,906 |
| 8 | 250,024 | yes | 2,220 | 2,220 | 102,120 |
| 12 | 16,024 | yes | 501 | 365 | 16,942 |
| 16 | 24 | no | 1,586 | 42 | 2,022 |
| 20 | 24 | no | 99 | 0 | 0 |
| 22 | 24 | no | 19 | 0 | 0 |

The first three rows use all indicated primes below
\(2^{23}\), charging 46 bits per prime. Subsequent
rows use the progression sieve below \(2^{25}\)
at u equal to 12 and \(2^{31}\) thereafter, charging
actual bit lengths of each square until the next
one would overflow. The wheel itself costs 2,715
bits. In the final two rows the perturbation and
low-bit requirements alone exhaust the available
space. In particular the high rank on partial powers
does not settle the original full power problem.

## Transferring the rank to actual opening masks

Fix the same shifts for every cell. The opening
query has a matrix equal to the binary sum of its
cell matrices. The conclusion applies to both the
full grid and to freezing every known removed entry
at zero throughout the auxiliary interval. The
physical witness survives the early screen by the
[ordinary zero census](gfn_theta_slice_power.md).

For \(n=2766\), desired slice size s and odd k, build
k subsets of that size, each marginally uniform, whose
xor is the singleton of the distinguished coordinate.
Work with the **omitted** sets. Let \(h=n-s\). Omit the
distinguished coordinate twice with probability
\(kh/(2n)\) and zero times otherwise. Call this number
of omissions c. Among the other \(n-1\) coordinates,
omit \((kh-c-n+1)/2\) of them three times and the
rest once. These counts are feasible in both cases
for each pair below.

| s | k | Probability of two omissions |
| ---: | ---: | ---: |
| 1,743 | 3 | 1,023/1,844 |
| 2,193 | 5 | 955/1,844 |
| 1,847 | 5 | 4,595/5,532 |
| 2,069 | 5 | 3,485/5,532 |

Give each coordinate consecutive slots on a cyclic
list of k rows, continuing from the previous position.
No coordinate repeats within a row. Every row omits h
coordinates. Randomly permute the rows and separately
permute all nondistinguished coordinates. Each row has
distinguished omission probability \(h/n\), and
conditional on that status its remainder is uniform.
The selected masks xor to the desired singleton since
k is odd. Apply independently to the two axes.

The Cartesian products give K equally distributed
opening masks whose xor isolates the distinguished
entry. Their ranks sum to at least \(2^d\) by rank
subadditivity. Consequently a random opening mask has
rank at least \(\lceil2^d/K\rceil\) with probability
at least \(1/K\), where K is 15 or 25 for the two
designs. The same bound holds after fair transpose.
The argument permits arbitrary cancellations at other
cells and a different recurrence for each query.

## Controls and cost

The [checker](gfn_theta_shift_rank.py) sieved only the
small guards and verified 24 root/lift cases including
centers at both signs of a root. Direct enumeration of
positive square coordinates gave rank 8 with 16 ones
at the additive center 108,241 and rank 4 with four
ones at square center 8,455. All square-panel entries
also matched trial division. The smaller first panel
has nonzero entries above the diagonal, so requiring
a diagonal matrix would lose valid witnesses.
At \(X=32\) the positive bit survives a factor \(5^2\).
At \(X=16\) the simple prime 257 itself gives one.
These check the need for the lift and height conditions.
All marginal probabilities were equal under explicit
permutations of the 3-of-4, 3-of-6 and 5-of-6 controls.
The even 2-subsets of four span dimension
three and miss the singleton.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_shift_rank.py
~~~

Two M4 runs took .40 CPU / .45 elapsed seconds, peak
40,140,800 bytes. The second run followed removal of a
redundant test variable. No physical labels, accelerator
or cloud use. Credit zero saving against the matched
124,636.58 T4-year projection with proof and replay.
A construction specific to the actual m equal to L,
or an isolated query at zero, remains open.

### Stronger transfer

The [independent rank audit](gfn_theta_shift_audit.md)
strengthens the two opening probabilities at the same
rank thresholds. It counts simultaneous large ranks on
coupled slots, bounds the two-slice transition on each
degree, and rounds a near-linear extremizer for the
first geometry. The guaranteed fractions rise to
\(586179/7650756=.0766171343067\ldots\) and
\(390625/5004501=.0780547351274\ldots\). The former
is sharp over arbitrary binary matrices at the cells.
This assertion of sharpness need not hold for the
specific circle coefficients. The second design's
scalar upper example gives .0837228373248.

## Extension protocol for the deeper row census

The [new 40-bit plan](gfn_theta_row.md) queries **all**
2,766 columns at once on 921 random x rows. An individual
cell minor alone does not address that distribution. Try
translating only the x power, leaving every y power fixed.
Assume one full row of odd ordinary parity, necessary for
any odd block in the row policy. At u equal to zero and
one, allocate one guard per y per binary choice above
104,803 and below \(2^{23}\). Include every squared prime
from the new 40-bit census in C. Require 100 independent
choices while preserving at least 60 million low x bits
in the additive case and 24 million in the square case.
Test whether the fraction \(921/2766\) of first questions
must have rank at least \(2^{100}/3\). Seek sharpness for
arbitrary row matrices. Check a finite exact full-row
minor and all three-subset swaps on a smaller instance.
Reject if this needs new physical labels or changes
the y progression. Price only an actual evaluator.

### Full-row result at 40 bits

For \(m=1,2\), translate only the first coordinate
and take the complete y interval filtered by coprimality
to six, as in every first-stage probe. Use
\[
 F_x(w)=\bigoplus_{y}O\left(
    1+2^S y^L(x^{L/m}+Cw)^m\right).
\]
Take W to be the product of all 9,748 squared primes
of the new census in \(C=2^a W\). Suppose some
**whole row** has \(F_x(0)=1\). This is necessary
for any odd first-stage block, including the last
implicit block. It is a stronger condition than a
single marked cell.

Allocate disjoint guards \(p_{i,y}\) for 100 coordinates
i and all 2,766 values of y. Above 104,803 and below
\(2^{23}\) there are 277,232 primes three modulo four,
and 276,923 one modulo four. Each class suffices
separately for the required 276,600 primes. All y
are units at every guard and the new wheel is coprime
to all of them. For each i prescribe its digit at
**every** guard in group i to give the corresponding
cell a simple strike, zero at all other guard squares.
The earlier root proof applies, since \(y^L\) is a
unit and a square. Any subset difference with bit i
entering forces the entire translated row to zero.
Hence the row minor has rank \(r=2^{100}\).

With \(x>2^{18}\), charge 80 bits per wheel prime
and 46 per guard. At \(a=60000024\) for the additive
case and \(a=24000024\) for the square case, at least
1,994,008 and 245,272 bits respectively remain between
the displacement bound and the input scale. The
whole y progression, 40-bit residues and allowed
width of every cell are preserved. The translated x
powers need not correspond to other prime x values.

For odd \(s=921\) take three s-subsets whose xor
is the distinguished row alone. Include it only in
the first. Put \((s+1)/2\) other rows in subsets
two and three, and \((s-1)/2\) in each of the other
two pairs, all disjoint. Uniformly permute the other
rows. Conditional on containing the distinguished row
the first subset is uniform; each remaining subset
is uniform conditional on avoiding it. Let \(p_1,p_0\)
be the chances that the sum has rank at least r/3 in
these two cases. Then \(p_1+2p_0\ge1\) by subadditivity.
Since \(3s\le n\), an unconditional uniform first
question has this rank with probability at least
\[
  (s/n)p_1+(1-s/n)p_0\ \ge\ s/n=921/2766 .
\]
This is sharp for arbitrary row matrices supported on
a single row. In particular the use of every column
does not save short constant-coefficient recurrences
for this family of nearby translations. A fixed-input
identity can bypass the bound.

The added replay found a rank-four full-row minor at
the square center 38,576,521 with \(y=1,5\), directly
counting all representations. It checked the 921-row
design and all 1,515 distinct placements on the two
smaller instances. The full extended checker took
.40 M4 CPU / .42 elapsed seconds, peak 44,138,496
bytes. No target labels or device work. The price
of a single isolated complete-row sum remains open.
