# Reading the transposed character by intervals and digit blocks

## Protocol · 2026-12-20

Continue the [shifted-window experiment](prime_norm_window_middle_lanes.md).
Apply the coefficient functional in the reverse order
to just one operand before the final contraction.
Test both orientations, all shifts, negative quotients,
both bin counts, small ordinary and twisted products.
Merge all identical energies over the binary field.
Check whether the resulting sequence on the omitted
energy \(e\) is exactly the XOR of unary witnesses
at \(t+u\Delta-e\). Use arbitrary masks, one empty
after cancellation and several queries at once.

Try two ways of evaluating this sequence.

1. Count a whole consecutive interval of \(e\)
   by two cumulative square-root counts. On the
   interior test whether a fixed translate and shift
   can include all ranks with just a bounded number
   of crossings of each endpoint. Use an arbitrary
   mask via prefix parity, charge its construction,
   and include rank zero and equality at both ends.
   Compare to explicit rank loops and square counts.
   Try the boundary near the top target, where
   multiple roots can cross. Require an exact
   fallback. Measure the number of such queries
   still needed to pair against the other unary.
2. Try to share the full answer by a low-rank
   separation of the high and low binary digits
   of \(e\), a sparse correction to such a separation,
   a short homogeneous recurrence, or a real
   approximation of small relative squared error.
   For arbitrary nonempty binary masks of at most
   \(2^{31}\) distinct shifted levels test a rank
   above \(2^{166096300}\) at the central split.
   Seek bounds across a range of splits on a common
   rectangular submatrix, including both orientations.
   Use private coefficients and control rows and
   columns **after** all cancellations. Test induced
   support, square-root multiplicity, adversarial
   bit flips, both exact and approximate rank bounds.
   As a separate test allow arbitrary lags but a
   small total number of polynomial taps.

Compare each positive identity with direct enumeration.
Require a broken endpoint, a broken phase or omitted
weight, a wrong sign, and dropping the dyadic parity
restriction to fail in the relevant controls. Use
one low-priority M4 thread, offline. No candidate
search, GPU, Colab, training or confirmation set.
Use the previous physical prices, award terms and
discovery floors only when the same exact decisions
are recovered. Price preprocessing and access to
the other unary rather than giving it for free.


### Extension after the first replay

The interval reader passed both orientations and
all controls. For arbitrary **dense** feedback,
use the independent researcher's gap argument.
On \([128P,1250P)\) break the surviving support
into components at gaps longer than \(D=\lfloor
T/(8m)\rfloor\), with \(m\) surviving mask terms.
Test the predicted maximum of \(m\) positions per
component and the persistence of both extreme
coefficients after arbitrary taps in \([0,D]\).
Include input errors and output errors. Check both
orientations and compare with exhaustive tiny
binary words for the minimum number of intervals
representing a fixed scalar functional on unrestricted
input. Keep the latter restriction explicit. Check
the stable-rank pricing and the sharp integer bounds
on representative physical splits.


### Prefix and full contraction refinement

Since \(R(2j)=C(2j+1)+C(2j)\) for the binary
prefix \(C\), test whether its central matrix inherits
the same rank at every dyadic split, with no loss.
Include sparse corruption of the prefix and check
the exact binary row ranks on the previous rectangles.
For the scalar, pair the interval reader first with
\(f(x)<2048P\), then with \(b(v)<1600P\) on the
remaining \(f(x)\ge2048P\) suffix of ranks. Both
halves should avoid the fallback. Test the split
at equality and verify all masks against full counts,
including an incorrect overlap control. Charge both
central sweeps and all prefix initialization.


## Result

The transposed functional has an exact interval
reader. A rank mask of length 32,768 needs a prefix
table once. Then four integer square roots and at
most four boundary crossings handle a full interior
interval for one translated start, even with every
rank selected. The scalar can use two such sweeps.
It still takes over \(2^{166096400}\) point reads
in the first sweep alone.

The binary word returned by individual energy
queries, and even its cumulative parity, have
matrix rank above \(2^{166096300}\) across 116
consecutive binary splits. This holds for both
orientations, for every nonempty mask in the
specified range, even after a bounded number of
adversarial changes. These unconditional bounds
concern representations of a whole operand. The
interval reader itself avoids those representations.

## Reversing the linear functional

Keep \(r=166096404,\ T=2^r,\ P=T^2/2^{18}\),
\(f(x)=2x^2+x,\ b(v)=9v^2-2v\) and \(K=AWJ\)
from the [draw](prime_norm_window_strips.md).
After merging repeats take the set \(M\) of levels
\(t+u\Delta\) in one query or a binary sum of
queries. Each level is even in \([3636P,3648P)\).
Let \(m=|M|\). All schedules considered here
have \(m\le 56\cdot256\cdot4\cdot32768<2^{31}\).
If \(m=0\) the reply is zero.

Let \(p\) be the unary polynomial still summed,
and \(o\) the other one. Fix the omitted energy
\(e\in[0,3648P)\). Before applying the character's
relative trace and binary projection, its term
for an unshifted target \(t\) at a surviving
residue is
\[
 \alpha(f)\zeta^{(e+p(j)-t)/\Delta-u}.
\]
Here the horizontal weight depends on \(e\)
if \(o=f\), and on \(p(j)\) otherwise. The
[bin identity](prime_norm_window_middle_lanes.md)
applies to every integer \(e\) in this clip,
including energies absent from the omitted unary.
It reduces this term to \([e+p(j)=t+u\Delta]\).
Summing after transposing therefore gives
\[
 R_p(e)=\bigoplus_{t'\in M}\#\{j:p(j)=t'-e\}\bmod2,
 \qquad Y=\bigoplus_{i:\ o(i)<3648P} R_p(o(i)).
\]
Both unaries are injective on integers. The
following reader also works on integer counts
before reducing modulo two, retaining repeats
of the original mask if desired.

## A bounded number of crossings across the ranks

For one fixed quartet, translate and displacement
write the levels as \(t_i=s+iK,\ 0\le i<n=32768\).
Build an ordinary prefix of the chosen rank weights.
For a half-open interval \([a,b')\) of omitted
energy use the difference at \(a,b'\) of the sums
\[
 \sum_i w_i\#\{j:p(j)\le t_i-a\}.
\]
This charges the upper end strictly. To count
through \(y\ge0\) use the integer endpoints below.
For \(y<0\) use the empty range \([0,-1]\).
\[
\begin{aligned}
 h&=\lfloor\sqrt{8y+1}\rfloor,\quad
    -\lfloor(h+1)/4\rfloor\le x\le\lfloor(h-1)/4\rfloor,\\
 l&=\lfloor\sqrt{9y+1}\rfloor,\quad
    -\lfloor(l-1)/9\rfloor\le v\le\lfloor(l+1)/9\rfloor .
\end{aligned}
\]
Compute the initial and final intervals. Every
initial index contributes the whole mass. Each
new \(j\) contributes just the suffix starting
at \(\lceil(p(j)+a-s)/K\rceil\). The same
calculation works starting at any given rank
by using the prefix differences.

If \(0\le a,b'\le2048P\), each threshold
lies above \(1588P-1\). On both branches at
that height, the absolute derivatives
\(\sqrt{8y+1}\) and \(2\sqrt{9y+1}\) exceed
\(T/8\). The rank span \((n-1)K<2^{159847034}\)
is less than \(T/16\). Thus each endpoint
adds at most one index on each branch. For
a range near the apex with more changes, the
replay falls back to exact counts for each
selected rank. This costs at most \(2n\)
additional square roots per interval.

For the scalar, visit every \(f(x)<2048P\),
using one point interval of length one each.
For the other cases visit \(b(v)<1600P\) and
start its point query on the suffix
\[
 i\ge\max(0,\lceil(2048P+b(v)-s)/K\rceil).
\]
Skip an empty suffix. Each representation with
\(f(x)\ge2048P\) belongs to just this second
part, including equality. Neither sweep calls
the fallback. Preprocessing an arbitrary mask
costs \(n\) additions per distinct length-\(n\)
row. Even with unlimited sharing of these prefixes,
the first sweep includes every \(|x|<T/24\),
hence more than \(T/16\) point reads.

For an unrestricted input word, an exact binary
linear functional using interval parities requires
at least as many intervals as one-runs in its
coefficient mask. Extend by zeros at both ends.
Each interval changes the first difference in
two places. Using the maximal runs attains the
bound. Even an adaptive exact algorithm on arbitrary
words must span the requested mask along its
all-zero path, since any word annihilated by
those queries follows that path. Both physical
unaries have isolated values on the large positive
part of their support. This argument applies
to a universal interval oracle, and leaves room
to exploit the special form of \(R_p\).

## High and low digit separation

Use the rectangular array of \(R_p(e)\) for
\(0\le e<2048P\) with row \(\lfloor e/B\rfloor\)
and column \(e\bmod B\), \(B\) a power of two
in \([T2^{-59},T2^{56}]\). Keep only even
columns. The proofs below include every shift
and all cancellations already present in \(M\).

### Private entries and degrees

For each level take the even integers in both
signs of the following ranges,
\[
       T/16\le|x|<T/14,\qquad T/32\le|v|<T/28
\]
for \(p=f,b\), respectively. In each case
\(1600P<p(j)<3636P\), so \(e=t'-p(j)\) lies
in the rectangle. These intervals supply at least
\(T/112-O(1)\) or \(T/224-O(1)\) choices.
A collision with another level requires
\[
 (x-x')(2(x+x')+1)=t'-t'',\qquad\text{or}\qquad
 (v-v')(9(v+v')-2)=t'-t'' .
\]
Every nonzero difference has at most
\(2\tau(|t'-t''|)\le2^{17}\sqrt{T}\)
ordered solutions by the [elementary divisor estimate](prime_norm_window_bilateral.md).
Even across all rivals more than \(T/256\)
choices per level are private. They give
\(S>mT/256\) distinct ones in this rectangle.

Put \(z=B/T\). A row has at most
\(R_*=2m(1+8z)\) ones by the derivative bound
on the two branches. A column has at most
\(C_*=4m(1+1/z)\). Indeed \(f\) permutes
the residues modulo \(B\), and for \(b\) the
square \((9v-1)^2=9(t'-e)+1\bmod B\) is odd
and has at most four roots. Nine is invertible,
and both index ranges lie in intervals shorter
than \(T\). If odd \(e\) are admitted the latter
root bound can fail on singular columns.

### Exact, corrupted and approximate rank

Over any field a basis of rows must cover every
nonzero column. The rank is therefore at least
\(S/(R_*C_*)\). Allow \(E\le mT/2048\)
arbitrary changes of entries, including dense
additions in a few rows or columns. Remove rows
with more than \(R_*\) changed entries and columns
with more than \(C_*\) changed entries. Each
removal discards at most \(E\) original ones in
total. At most another \(E\) are lost on the
remaining rectangle. Both degrees at most double.
Consequently after binary flips the rank exceeds
\[
 \frac{5mT}{8192R_*C_*}
 =\frac{5T}{8192\cdot 8m(9+8z+1/z)}
 >2^{166096300}.
\]
The row-basis argument also allows arbitrary new
field values. Check both endpoints by convexity
of \(9+8z+1/z\). At \(B=T\) the bound exceeds
\(2^{166096355}\).

On the pruned binary rectangle the same lower bound
holds for real stable rank. The squared operator
norm is at most the product of the two maximum
degrees by row-wise Cauchy, and the squared
Frobenius norm counts ones. Thus a real or complex
rank-\(d\) approximation with relative squared
Frobenius error \(\epsilon\) on this rectangle
requires \(d\) at least \(1-\epsilon\) times that
bound, by summing the largest squared singular
values. This prices approximation of the array,
without assuming a small scalar error requires
small absolute error on all sites.

Let \(C(e)=\bigoplus_{j<e}R_p(j)\). For even
columns \(R_p(e)=C(e)+C(e+1)\) over the binary
field. The two columns used are in the same row.
Right multiplication by this fixed column map
cannot increase rank, and a corrupted prefix bit
changes at most one output bit. Thus the binary
rank lower bound survives taking the prefix too.
This is compatible with the cheap random access
to any one prefix.


## Polynomial feedback

Two different restrictions on a linear recurrence
lead to complementary bounds.

### Few taps at arbitrary lags

First take the entire Laurent product before restricting
\(e\) to the query clip. Multiply the reflected clipped
unary by the level polynomial \(\sum_{t'\in M}q^{t'}\)
and a nonzero binary polynomial \(Q\) with at most
\(2^{80000000}\) taps at arbitrary integral lags.
After combining the last two polynomials let \(m'\)
be the number of nonzero terms. Their least exponents
add without cancellation, so \(1\le m'\le m2^{80000000}\).
For a fixed resulting shift the only rivals that
can collide have difference below \(3648P<T^2\).
The same divisor estimate removes at most
\(m'2^{17}\sqrt T<T/2^{16}\) unary entries.
Both clips contain more than \(T/32\) entries.
The entire product has more than \(m'T/64\) private
coefficients. The claim here uses the full output
including lags outside the original clip.

### Any number of taps of bounded span

The independent researcher gave an interior
alternative. Normalize the first lag to zero.
On \(J=[128P,1250P)\) every single level stream
\(t'-p(j)\) has successive gaps above \(T/8\).
Indeed \(8f+1\) is the square of an odd absolute
root exceeding \(T/4\), and \(9b+1\) is the
square of an absolute root exceeding \(9T/32\).
The latter roots are \(1\) or \(-1\bmod9\).
Distinct roots on either axis differ by at least
two. Use \(p(j)\ge2386P\) for these estimates.

Use both signs of
\[
  9T/128\le|x|<10T/128,\qquad
  33T/1024\le|v|<39T/1024
\]
respectively, with all parities. Their omitted
energies fall between \(200P\) and \(1201P\).
The counts per level are \(T/64+O(1)\) and
\(3T/256+O(1)\), so after the exact collisions
there are more than \(mT/128\) private points
in this interior core.

Break the surviving binary support in \(J\) into
components at gaps longer than \(D=\lfloor T/(8m)\rfloor\).
A component has at most \(m\) points. Otherwise
\(m+1\) consecutive ones within \(mD\le T/8\)
would repeat a level stream, violating its spacing.
Thus more than \(T/128\) components meet the core.
Their endpoints have ample margin inside \(J\)
since a whole component spans at most \(T/8\).

Let \(Q\) have any coefficients in the binary field
and support in \([0,D]\) with constant term one.
The first position of each such component survives
the filtered output. Its preceding \(D\) input bits
vanish, and the windows for different components are
disjoint. At positive degree the last position plus
the degree also survives. These second windows are
separately disjoint, with distinct output positions
from the first ones. With \(E\) arbitrary input
errors and \(F_0\) further output errors there are
still more than \(2(T/128-E)-F_0\) nonzero outputs
for positive degree. At degree zero use
\(T/128-E-F_0\). At \(m\le2^{23}\), covering
the original first mask, this excludes an exact
homogeneous constant-coefficient recurrence of
order through \(2^{166096378}\) on the interior.
The argument applies even with dense feedback
and makes no conjecture about prime density.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_radix.py
~~~

The [offline replay](prime_norm_window_radix.py)
used exact integer and binary calculations.

* The 25,200 transposed entries and 60 full
  contractions passed, with 18 odd answers.
  Dropping the weight changed 2,603 entries and
  reversing the displacement changed 32 words.
* There were 1,030 inverse checks and 1,080
  interval comparisons, including 936 interior
  queries. Treating the upper endpoint as included
  changed 441 counts. There were 216 fallback
  endpoint calls. The first full two-sweep run
  at scale 4,096 failed to exercise an odd overlap.
  The replay at 16,384 used starts planted at
  both the split and in the overlap. It matched
  all 69 full masked counts with 200,037 point
  reads, 6,342 boundary changes and zero fallbacks.
  Four hits landed on the split and dropping the
  rank suffix changed 24 parities.
* Digit checks included 2,530 private entries,
  eight cancellations, 80 rank checks, 48 attacks,
  32 prefix checks and three singular controls.
  The minimum binary rank across the small tested
  rectangles was 14. All 30 polynomial comparisons
  passed with 32 merged taps removed. There were
  1,034 interior components, 12,408 extreme
  coefficient checks and 36 output-error checks.
  Breadth-first enumeration reproduced the exact
  interval cost for 2,046 binary masks.
* Four low-priority M4 runs, including the missing
  control, used 6.07 CPU seconds, 6.34 summed wall
  seconds and 83,230,720 bytes peak RSS. Independent
  reviews checked the degree, corruption and gap
  bounds. No candidate tests, GPU, Colab, inference,
  training or holdout use.

The [calendar](prime_norm_window_middle_lanes.md)
still requires acquisition of 23 answers in
19,018,314.47 seconds for the original 56-quartet
plan, or 75 in 5,766,536.54 seconds for 14 quartets
and 54 shifts. Each allowance also covers decoding,
input and remaining overhead after the proof and
independent replay. Conditional on timely answers
and Dirichlet GRH their net probabilities exceed
.50002740 and .50047482, respectively, with the
same wheel, candidate supply, execution and false
charges. Even transporting one bit per point
of the first sweep exceeds the annual \(2^{67}\)
bit allowance at 320 GB/s. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for .50 on a T4 with
one concurrent M4 thread.

A further test should act directly on the paired
quantity \(\bigoplus_i R_p(o(i))\). Try matched
finite differences on the two quadratic index
sequences, measuring cancellation of whole index
intervals before preparing any individual samples.
Count the cost of finding all exceptional boundaries.
