# How much stock can the individual class counts guarantee?

## Protocol after the crowding study, before computing tails · December 24, 2026

Use exactly the 16 [released gates and 32-bit list](gfn_family_four_crowd24.md).
The variance upper bound on distinct stock allows SD near
915 despite an SD near 183 for strikes counting repeats.
One-sided variance control at failure probability $10^{-10}$
then gives no useful guarantee. Compute the entire distribution
of **strikes counting repeats** by a product of integer
generating polynomials. Each compatible class contributes one
monomial with its occupancy as exponent, including empty
classes. Use mutually independent uniform class draws. Compare
against the exact adjacent thresholds, the maximum possible
number of strikes and the actual distinct count.

A row hit several times is lost only once. The upper tail
of total hits therefore bounds the upper tail of rows lost.
Seek the largest uniform lower stock guarantee based only
on the individual occupancy histograms and list size. Bound
how much it can improve by constructing alternative panels
with identical histograms and large losses. First use the
[rotated interval construction](gfn_family_four_ring24.md).
Then reserve disjoint parts of the list for the highest
counts at each gate and use a common circle for the rest.
Choose classes by a positive exponential tilt matched to
the tail of the total. Compare increasing reserved fractions
up to the capacity limit. Each proposed arrangement must
have a separately certified exact probability lower bound.
Seek a gap no larger than five rows. Test sharpness by
exhaustive small controls. A hypothetical rearrangement
need only satisfy the stated histogram information. The
arithmetic classes themselves remain fixed in the original
model. No assumption of independent rows, further screens,
new labels, GPU work or change to the discovery estimate.

## The sharp lower stock guarantee is 5,016,943

For **these 16 gates only**, every arrangement of the measured
class sizes on 5,051,947 rows leaves at least **5,016,943**
distinct rows with probability at least $1-10^{-10}$. There
is an arrangement with those same sizes for which increasing
the guarantee to 5,016,944 fails. This is an extremal result
under independent uniform draws. The real modular classes
have additional structure and fixed targets. Their 33,873
distinct strikes left **5,018,074** products, 1,131 above the
floor. All 289 gates together gave 4,542,689 at 36 bits.

Let $a_{ic}$ count class c at gate i on the common input,
$b_i=\max_c a_{ic}$, $B=\sum_i b_i=36,093$ and $K=\prod_i k_i$.
Let S count strikes with repeats and D count struck rows.
The number of draw tuples giving $S\ge h$ is

$$
A_h=\sum_{u=0}^{B-h}[x^u]\prod_i P_i(x),\qquad
P_i(x)=\sum_c x^{b_i-a_{ic}}.
$$

In particular $D\le S$ holds for every tuple. Using just B
would guarantee 5,015,854 rows with certainty. Allowing
risk $10^{-10}$ raises this by 1,089 under the stated law.

| h | $\Pr(S\ge h)$ | Lower bound on worst $\Pr(D\ge h)$ by rotation |
| ---: | ---: | ---: |
| 35,005 | $9.78644605848\cdot10^{-11}$ | $8.81738517012\cdot10^{-11}$ |
| 35,004 | $1.01755496016\cdot10^{-10}$ | $9.16798681305\cdot10^{-11}$ |
| 35,003 | $1.05796593056\cdot10^{-10}$ | $9.53211087340\cdot10^{-11}$ |
| 35,002 | $1.09993352549\cdot10^{-10}$ | $9.91026210144\cdot10^{-11}$ |
| 35,001 | $1.14351577110\cdot10^{-10}$ | $1.03029634327\cdot10^{-10}$ |

The single circle leaves a three-row gap. The first
[private allocations](gfn_family_four_ring24.md#giving-the-largest-classes-private-space)
ranked classes of size a by their tilted probability times
$(14a+35004)/a$. The fitted exponential parameter .03819046
makes the tilted mean 35,004. Reserve zero through ten
tenths of the rows in excess of the largest gate mass.
At nine tenths, 2,786,280 rows remain shared. The bound
at 35,003 becomes $1.02819731802\cdot10^{-10}$ but that
at 35,004 reaches only $9.88998611513\cdot10^{-11}$.
This leaves one unresolved row.

## A fixed arrangement for the last row

After the circle trials, search directly for a witness
with **few overlapping pairs in the upper tail**. Any
one valid witness suffices. The construction may use
arbitrary tuning because the final inequality is checked
on its full distribution by exact integer arithmetic.

1. Give each class an integer priority by normalizing
   $(1043/1000)^a$ within its gate, multiplying by
   $10^{14}$ and rounding down. Each gate uses a row
   spacing of $460\lceil b_i/460\rceil$. Make 15 passes
   in increasing gate order. Price each slot by the
   sum of priorities of all intersecting occupied slots
   in the other gates. Place classes from largest to
   smallest into the cheapest slots, breaking ties by
   smaller starting row. Start at the slot's left edge.
2. Remove padding. Make eight passes, moving alternating
   even and odd intervals in start order within each gate.
   Consider the current start, the two endpoints of the
   allowed range between neighbors, and its integer
   midpoint. Minimize the sum of priorities of intersecting
   classes in other gates. Consecutive intervals of one
   gate never move together. Verify disjointness in every
   gate after the last move.
3. Count every overlapping pair from distinct gates. For
   each pair $(i,c),(j,d)$ multiply its single monomial
   of exponent $b_i-a_{ic}+b_j-a_{jd}$ by all $P_r$
   with $r\ne i,j$. Sum coefficients through $B-h$.
   This charges the pair once for each tuple in the tail
   containing both classes. Sum all such charges to L.
   Every tail tuple with any overlap costs at least one.
   All uncharged tuples satisfy $D=S\ge h$.

The final arrangement has 232,911 intersecting pairs.
At $h=35,004$ the count $A_h-L$ retains 98.28093556%
of the tail. The exact comparison is

~~~
K         5172415570260173582664248283701195639011066848000000
A_35005   506195659703843075829589604449826066310928
A_35004   526321711950583351232838038153500797454984
L           9047809391978100007052687006921034699428
A_35004-L 517273902558605251225785351146579762755556
~~~

Thus $10^{10}A_{35005}\le K<10^{10}(A_{35004}-L)$.
The witness gives $\Pr(D\ge35004)\ge1.00006253467485\cdot10^{-10}$.
The stock threshold is sharp to one row, although the
exact worst probability at that threshold is still unknown.

## Verification, cost and limits

The [driver](gfn_family_four_stocktail24.py) reproduces
the real class counts, convolves FLINT integer polynomials
and counts overlaps by binary searches. Its [independent
verifier](gfn_family_four_stocktail24_check.py) receives
only the interval layout. It checks the histogram digest,
bounds and within-gate disjointness, merges sorted endpoints
and recomputes each tail with packed 192-bit coefficients.
Every digit before the outer sum is at most K, so no carry
can enter a neighboring coefficient. Both methods agree
on all integers above. The histogram and layout digests
are respectively

~~~
60b571865c93a9c8bc59dd06fbd23ded8e487009e2362c3abca2dd6d5818efcb
0620686b4bb78d392989b0b3481cc95b11ffc7c1a4eccebf85902aeeaf9ab1ab
~~~

The [ring controls](gfn_family_four_ring24.py) covered
1,519 vectors, 893 small margins and 75 banked tuples.
The independent verifier passed 19 thresholds on 36 tiny
tuples and rejected six malformed cases. Early fixed-slot
diagnostics overran a sentinel and then used a reversed
deficit index. Those pilots were discarded. The final
calculation uses actual endpoints and remaining deficits.

Use the [crowding environment](gfn_family_four_crowd24.md#replay-and-cost)
and one low-priority M4 thread.

~~~sh
nice -n 19 python -B gfn_family_four_bucket_variance24.py
nice -n 19 python -B gfn_family_four_ring24.py
nice -n 19 python -B gfn_family_four_stocktail24.py
~~~

Full replay 7.43 CPU / 7.87 wall seconds, peak 592,543,744
bytes. After the class counts, construction and checking
took .861 and .276 CPU seconds. Including histogram replay,
exploration, failures and the final run, the parent used
30.33 CPU / 31.27 summed wall seconds beyond the first
ranking test. Independent variance, ring and verifier
development added .73 CPU seconds. No accelerator or
cloud allocation. The risk bound describes a finite
randomization model of a released panel. It has no
extrapolation to prime yield or the cost of a proof.
Further tightening requires joint information or other
constraints on the possible assignments.
