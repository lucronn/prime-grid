# Interleaving two column blocks on an all-even path

## Protocol · December 21, 2026

For the [balanced arms](gfn_theta_balanced.md) try an
interleaved sequence of three rectangle queries on an
odd 1,383 by 1,383 block. The separate strips in the
[compact tree](gfn_theta_compact_tree.md) might leave
excess visits because the remaining rectangle keeps
one entire axis after the strip is consumed. Instead
separate the columns into 871 and 512. Use the first
1,097 rows of the wider block, the first 871 rows of
the narrower one, then the last 286 rows of the wider
one. Leave the last 512 rows of the narrower one
implicit. Require an odd arm to yield an actual mark,
at most 21 replies and at most 1,912,688 position
visits on every path, counting repeated probes.

The preliminary depth table gives 1,152 and 288 as
maximum opposing heights on width 871 for 20 and 18
calls. The first block still needs a certificate within
1,715 extra visits and the third within its unused
depth capacity. Try explicit binary and three-way cuts
inside each. Reject if any path exceeds either limit.
Audit all leaves by a separate geometric walk and
exercise the interleaving on small complete odd
supports. Keep the original sieve, recovery and proof
costs. No physical labels or accelerator work. This
can save at most 655 of the earlier 7,651,410 visits
and cannot replace an actual parity evaluator.

## Protocol before counting separated pairs

An even outer fallback can still reveal an odd answer
on the remaining all-even path. Count the disjoint
rectangles on that path including the last singleton.
With independent uniform axis permutations and a fair
transpose, require a strictly greater pair recovery
chance than the three balanced arms alone. Compare
direct enumeration of every unordered pair on each
small grid to counts from the rectangle dimensions.
Retain the original lower bound on larger even counts
and the same error debits. Treat all-even pairs without
a proved positive reply as failures.

As a countercheck, upper-bound uniform adjacent-pair
recovery over all 23-call strategies guaranteeing
every singleton with at most 7,650,755 visits. Use
the geometric mean of the sides and a convex size
relaxation, checking the extremal fill on tiny binary
capacity lists. Require a ceiling below one half
on unrestricted supports. The 32-bit strike set
removes some supports, so this particular bound
must stay separate from the calibrated campaign.

## All cells retained at both lower bounds

Let \(m=1383\). In a known odd \(m\times m\) square,
partition the columns into widths 871 and 512. Cut the
first block horizontally after 1,097 rows and the
second after 871. Ask in the order below, stopping
at the first odd response. If the first three are
even, the remaining square is odd. Each answer
is the parity on a single Cartesian product.

| Piece | Width by height | Size | Calls left | Maximum further visits |
| --- | --- | ---: | ---: | ---: |
| Wide top | 871 by 1,097 | 955,487 | 20 | 955,496 |
| Narrow top | 512 by 871 | 445,952 | 19 | 445,951 |
| Wide bottom | 871 by 286 | 249,106 | 18 | 249,115 |
| Narrow bottom | 512 by 512 | 262,144 | 18 | 262,143 |

The first two queries **cross the two column blocks**
before either block is finished. This escapes a
recursion that completes the chosen strip before
moving to the other one. After the first odd reply
we retain its rectangle and use the usual odd-child
invariant. The measured probe charges preceding
each descent are respectively 955,487, 1,401,439,
1,650,545 and 1,650,545. Adding the final column
proves the **1,912,688** maximum.

Here is a constructive proof independent of the
capacity table. A binary split queries the smaller
part and takes the implicit remainder when even.
If both subtrees cost at most their area minus
one plus E, the parent does too. An ordinary
axis search needs no excess and uses at most
the sum of the two ceiling logarithms. This
suffices for both narrow pieces. In the wide top
halve the height six times. In the wide bottom
halve it four times. Either way this leaves 17
or 18 rows and 14 calls. Halve the height once
and the width four times to fit 55 by 9 in nine
calls. The following table gives compact descendants.
Smaller dimensions can be obtained by truncation,
skipping empty probes. The [explicit tree](gfn_theta_nonstrip.py)
uses ordinary axis cuts as soon as they fit.

| Width by height | Depth | Children in order |
| --- | ---: | --- |
| 55 by 9 | 9 | 42 by 6, 42 by 3, 13 by 9 |
| 42 by 6 | 8 | two 42 by 3 |
| 42 by 3 | 7 | two 21 by 3 |
| 21 by 3 | 6 | 16 by 2, 16 by 1, 5 by 3 |
| 13 by 9 | 7 | 10 by 6, 10 by 3, 3 by 9 |
| 10 by 6 | 6 | two 10 by 3 |
| 10 by 3 | 5 | two 5 by 3 |
| 3 by 9 | 5 | 3 by 4, 3 by 5 |
| 5 by 3 | 4 | 4 by 2, 4 by 1, 1 by 3 |

Three-piece rows query the first two children in
order until an odd answer, with the third implied.
The transposed 5 by 3 entry handles 3 by 5. All
untabulated leaves fit ordinary axis cuts. At d
remaining calls each explicit query of this tree
has size at most \(2^{d-1}\), by the binary capacity
of the odd branch. Thus 14 remaining calls cost
at most 16,383 visits. The excess over area minus
one at width 871 and height at least 17 is at most
1,577, below the 1,715 allowed on the first branch.
On the third branch the 18 remaining calls cost
at most 262,143 visits. This alone suffices even
without the exact maxima in the table.

The first balanced arm of 1,383 by 2,766 splits into
two equal squares in one query. The other two arms
already are squares. This yields **23 queries** and
**7,650,755 visits** over the entire grid, counting
every repetition and omitting nothing. Among strategies
recovering every singleton, both are optimal. The
number of potential leaves forces 23 binary answers,
and at most one cell can remain unseen on the all-even
path. Against the 655 excess visits of the restricted
[strip search](gfn_theta_balanced.md), this saves
.0085605% of position visits at equal depth, a
1.0000856× ratio. The baseline for that count treats
every position as a possible singleton, even those
with [proved early zeros](gfn_theta_rectangle_square.md).

## Counting the implicit path

After an even reply, continue to the next child.
After all explicit children have replied even,
continue inside the last child. These probes are
disjoint on the all-even path. Append the final
unqueried singleton to obtain a partition into
24 rectangles. Even when all three balanced arms
have even counts, a subsequent odd answer identifies
a nonempty odd rectangle and guarantees recovery.
If the support is a pair, this happens exactly when
its two entries lie in distinct pieces of the
24-part partition. A pair in one piece gives the
same all-even replies as the implicit singleton,
which lies outside that piece.

Write \(n=2766\) and \((w_i,h_i)\) for each piece.
Under independent uniform permutations of both axes,
the probabilities of missing a pair in a common row,
a common column, or with both indices different are
\[
 \frac{\sum_i w_ih_i(w_i-1)}{n^2(n-1)},\qquad
 \frac{\sum_i w_ih_i(h_i-1)}{n^2(n-1)},\qquad
 \frac{\sum_i w_ih_i(w_i-1)(h_i-1)}{n^2(n-1)^2}.
\]
The exact recovery probabilities are respectively
\(141714011/251837385,\ 524488829/1762861695,\)
and \(9756796147526/14622937760025\). Here the
512 by 512 implicit square halves width first until
singleton width, then height. A fair transpose gives
minimum pair recovery
\(a=758243453/1762861695=.430120783241591\ldots\).
Counting only the three outer arms gives .375135623869801.

With the [balanced masks](gfn_theta_balanced.md),
retain \(c=((n-2)/(2(n-1)))^2\) on every nonempty
even support and success one on odd supports. Use
the [third moment bound](gfn_theta_compact_mass.md#charging-the-missing-mass)
\(H_3=1.2^3/(1-4U)\) with \(U=.000154190\), and the
[same G and P](gfn_theta_rectangle_arms.md#matched-thresholds)
under the signed gates, independent terminals and
conditional expected count between the specified
floor and 1.2. Then a lower bound before execution,
sampling and false marks is
\[
 P+a(G-P)-(a-c)H_3/24.
\]
This gives a on exactly two primes and charges
the difference for every count of four or more.
Subtract .0040042001, the marginal square penalty
\(6664809\cdot1.919270195\cdot10^{-11}\) on the
32-bit survivors, and \((n(n+1)-2)/2^{128}\)
for the two bounded Fisher–Yates permutations.

| Density | Three arms only | All 24 pieces |
| ---: | ---: | ---: |
| 1 | .522090759369 | .530856778333 |
| .99 | .519978274657 | .528607523160 |

Floors round down. These figures improve the
guarantee for a fixed schedule without changing
its measured cost. The two fixed fees including
the base-three proof, eight retries, independent
verification and mask overhead round up to
5,193,105.156 and 5,482,862.615 seconds. With
31,557,600 seconds available, the remaining
allowance is 1,146,282.384 or 1,133,684.234 seconds
per call at equal pricing, or 3.445999 or 3.408126
seconds per position at entirely linear pricing.
Both fixed and marginal charges must fit a single
budget. No physical aggregate evaluation is known.
Credit 0% time saving and 1.0000× against the
[matched 124,636.58 T4-year model](gfn_rectangle.md#matched-cost-results).

## Ceiling for arbitrary adjacent pairs

Fix all randomness of any adaptive rectangle strategy
with the same limits that recovers every singleton.
The all-even path must leave exactly one possible
singleton, since covering every position costs at
least \(n^2\). Its \(n^2-1\) probes counted by area
must therefore be disjoint. For each query i let
\(s_i=w_ih_i\). Pad an early termination with empty
queries. Each \(s_i\le 2^{23-i}\) since all these
singleton possibilities take the same branch and
have \(23-i\) binary replies left.

Pick a uniformly random pair in a common row or
column with a fair choice of axis. The collision
probability within a piece is bounded using
\((w_i+h_i)/2\ge\sqrt{s_i}\). Summing, the total
miss probability is at least
\[
 \frac{\sum_i s_i(\sqrt{s_i}-1)}{n^2(n-1)}.
\]
Include the last singleton in this sum. The smallest
possible first piece is \(n^2-2^{22}=3456452\), already
larger than the capacity of every later piece. By
convexity, moving mass from the first piece to fill
each later capacity minimizes the relaxed sum.
The resulting areas are 3,456,452 followed by powers
of two from \(2^{21}\) down through 1 and one last 1.
Rounding each root down in units of \(10^{-10}\)
gives recovery below **.474509**. Averaging over
the strategy's coins shows some adjacent pair has
success below that ceiling. This obstruction assumes
all singleton positions and arbitrary pairs. It
leaves open designs using the actual early zeros
or a stronger distributional law for true supports.

## Controls and resources

The geometric walk verified disjoint coverage, path
costs and depths at 119 distinct cached states.
Literal parity tests on all 18,432 odd supports of
3 by 4 and 5 by 3 grids found a mark and attained
the visit bound. Direct pair tests matched the
dimension counts on 66 and 105 cases. All 642
eligible small capacity vectors through depth five
passed the prefix dominance check.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_nonstrip.py
~~~

Final low-priority Apple M4 run .06 CPU / .07 elapsed
seconds, peak RSS 18,759,680 bytes. With three planning
runs and previous checks the total was .32 CPU / .44
elapsed seconds, same peak. No physical labels, cloud
or GPU work. The explicit geometry is independent of
the earlier capacity solver. A separate implementation
of the new tree and a cheap aggregate remain open.
