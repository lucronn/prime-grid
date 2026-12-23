# Robust terminal capacity with three parity questions

## Protocol · 2026-12-19

Start with the [shared 26-call schedule](quadratic_line_radius_strip_singular_grid_cmfour.md).
Move its last ordinary split into the adaptive terminal
decoder. In the merged bin try to retain any seven survivors,
falling back to four in each immediate child if both have
at least four. Compare position by position against the old
four-per-child policy. Require every odd mark pattern on
the retained list to decode correctly. Seek a counterexample
at eight and verify all odd patterns on compact signed lists.

Keep the previous prime moment, false-mark and answer error
budgets. Test the same sequence of lags first. For a second
check try lags 22,22,22,21,20,20 or truncate after the first
four and one lag-21 group. Price the new omission charge by
an eighth factorial moment with exact small primes and an
upper bound on remaining overlaps, first for TF26, then for
TF45 if needed. Verify it against exact small local factors.
Report the largest allowable omission charge and which
part of the transfer to the actual primes is still needed.
Reject a 26-call alternative if the probability floor falls
below one half under either false-mark rule, or if it needs
a stronger omitted-prime assumption than the shared plan.
Include all additional sieve costs. No prime powers at
production size, new full sieve, fitted models or cloud.

## Decoder and coupling

Use the previous population, full dyadic residue queries
and start distribution. On group \(i\) of \(m\), one-based,
make \(b_i=23-\min(i,m-1)\) ordinary splits after the
root questions, taking the last group by default. The
chosen bin is the union of two former terminal bins. Sieve
its admitted positions once. The signed raw index within
this bin gives an ordinary binary trie read low bit first.
Give every slot an independent continuous priority, revealed
only in the reached bin. If both children have at least four
survivors, retain the first four per child and query the
child split, then use the old two-query decoder. Otherwise
retain all of the smaller child and fill to seven if possible
from the larger child, in increasing priority order.

For five to seven retained leaves, descend the larger
branch in the trie until reaching at most four. The last
branch had at least five, so the descendant has three or
four leaves. The complement has at most four as well.
Query its full residue and decode the odd part with at
most two more questions. If the complement was selected,
a later residue meeting it is disjoint from the discarded
branch or contains that entire branch, whose parity was
even. Thus ordinary full-residue answers suffice even for
multiple marks on the retained list. The final single-leaf
query always isolates one position in the original list.
This reasoning assumes all marks are retained. At eight
leaves the set \(0,2,4,1,5,9,3,7\) has no four-versus-four
dyadic split. Even with exactly one mark, no three-question
binary search using these residues can then guarantee recovery.

At equal or deeper screening, every genuine prime previously
retained by the four-per-child scheme stays retained,
pointwise under the priority coupling. In a child with at
most four survivors all are kept, and in every larger child
at least the first four survive. This includes deeper TF45
because no production prime can be struck. For \(R\) total
survivors the number omitted is at most \((R-7)_+\) and
also at most the sum of the two former child overflows
at the new cutoff. In the analysis sample all priorities
in advance, even for unreached bins.

## A sufficient condition implied by the old hypothesis

Let \(Z_i\) count genuine primes, let \(p_i\) be the old
lower bound on \(\mathbb E[Z_i(2-Z_i)]\), and let \(f_i\)
be the same fixed or scaled false-mark cap. Write \(L_i\)
for the **probability of a group with no composite marks,
exactly one prime, and that prime omitted**. For a
continuation value \(0\le V\le3/4\) and every integer
\(z\ge0\),
\[
 [z=1]+[z\ {\rm even}]V\ \ge\ V+(1-V)z(2-z).
\]
Equality holds through two, and the right side is
nonpositive from three on. This allows loss of every
odd multi-prime group for free in the bound. The actual
success floor is at least \(p_i-f_i-L_i+(1-p_i)V\),
since a false-mark group costs at most one and only a
clean singleton needs an omission debit. The same argument
uses \(V=0\) on the last group. All continuation floors
with zero omission charge are below .75 in the schedules
here, by direct recursion. A negative floor may be replaced
by zero.

Set \(w_i=\prod_{h<i}(1-p_h)\). With independent starts
and the same .002 answer-error debit, the shared plan
\(22,22,22,21,21,21\) has fixed and scaled floors
\[
 .5682344064-\sum_i w_iL_i,\qquad
 .5505908010-\sum_i w_iL_i,
\]
rounded down. Thus **one aggregate upper bound of .05059080**
on the weighted clean singleton loss suffices. The old
six per-group assumptions imply at most .037967986 by
coupling, leaving over 33% slack even on their original
allowance. This weaker condition needs neither a wheel
model nor an assumption about losses on multiple-prime
groups. The first group has zero loss deterministically.

## Transferring sieve moments to the actual starts

The following calculation estimates how demanding the
remaining prime concentration condition would be. For
\(s\le8\) specified positions, let \(F_s\) be their
simultaneous survival over a complete wheel through TF26
or TF45. For a uniform 2037-bit start \(v\), their actual
joint survival is at most
\[
                  1.02 F_s+2^{-116}.
\]
Indeed, the slope \(90\cdot2^{d-1}\) of the translation
in \(v\) is invertible at all active primes. Each prime
excludes at most 16 residues. Treat the active primes
through 31 exactly. In the next three intervals ending at
\(2^8,2^{16},2^{45}\), truncated at the actual cutoff,
use even Bonferroni polynomials of orders 14, 22 and 34.
These are pointwise nonnegative upper bounds, so their
product with the exact first factor is an upper bound.

On the complete period the factors average independently.
With \(M=\sum_p\nu_p/p\) in one block, order \(k\),
and all block primes at least \(h\), its relative
overestimate is at most
\[
 \frac{M^{k+1}}{(k+1)!}\exp\!\left(\frac{M}{1-16/h}\right).
\]
This bounds the first omitted symmetric sum and uses
\(\log(1-x)\ge-x/(1-x)\) on the block survival. Exact
prefix sums and the [mass bound](quadratic_line_radius_strip_singular_grid_shortscan.md)
\(\sum_{p\le2^{45}}2/p<2.77\) on active primes give
\(M<2.985,5.424,9.314\). With \(h=41,257,65537\)
the three relative errors are below .00137, .00098 and
.00895. Their combined multiplier is below 1.02.

Every term in the expansion counts CRT classes, each
with absolute rounding error at most \(2^{-2037}\)
in its interval frequency. Counting even the small-prime
factor by all its classes, the total number with multiplicity
is at most
\[
 (7\cdot17\cdot23\cdot31)
 \prod_{(t,k)=(8,14),(16,22),(45,34)}
 \sum_{j=0}^k\binom{2^{t-2}}j16^j < 2^{1921}.
\]
Here the two active classes mod eight give the bound on
the number of possible primes. These estimates use no
distribution assumption on prime labels.

## Eighth factorial bound on the complete wheel

Let \(P\) be the exact single-position survival under the
complete wheel and \(g=a-b\). When \(g\le2\), use
\((R-7)_+\le\binom R8\). For any eight normalized offsets
\(S\), use the [same two-root geometry](quadratic_line_radius_strip_singular_grid_cmfour.md)
with \(\rho_p^2=2^{2g+7}\bmod p\). Above that threshold
there is no overlap and the normalized factor is at most
one. Through 23 sum the complete translations exactly by
counting surviving eight-subsets. For larger active primes
through the threshold put
\[
 h_p(d)=2[p\mid d]+[d=\rho_p\bmod p]+[d=-\rho_p\bmod p].
\]
The union bound with the pair intersections subtracted
gives
\[
 \frac{1-\nu_p/p}{(1-2/p)^8}
 \le \frac{1-16/p}{(1-2/p)^8}
 \prod_{i<j\in S}\left(1+\frac{h_p(j-i)}{p-16}\right).
\]
Assign each edge the product of its parenthesized weights
over these primes. At each slot in the whole bin multiply
its seven largest incident weights. Multiply the eight
largest such vertex products and take the square root.
Every eight-subset edge product is bounded by this number
because its edges count twice. The implementation rounds
the root up to a multiple of \(2^{-40}\). All other wheel
operations use rational arithmetic.

Divide the summed eighth moment by \(P\), leaving a factor
\(P^7\). Compare with the old pair and triple bounds
on the two child overflows at the same cutoff, normalized
by \(P\) as well. Use the smaller bound on the sum, or
just the children at \(g=3\). Call the result \(J_i\).
The normalized cap \(n-4\) on a child of size \(n\ge4\)
follows from \((R-4)_+\le R(n-4)/n\) and the first
wheel moment \(nP\). Use the one-slot transfer for
this bound on the finite starts.
The previous upper density bounds .115274 and .0666197
apply to the remaining positive powers of \(P\).
After summing the finite-start errors over at most
\(2^{23}\) bins and \(\binom{28}8\) tuples per bin,
and dividing by \(P>.0665848\), the normalized expected
omitted slot count is at most \(1.02J_i+2^{-65}\).
The same error allowance covers the child pair and triple
bounds. This is a bound on **slots**. It supplies no
unconditional upper bound on the prime fraction in them.

## Conditional estimates and price

For an illustrative sufficient model, let \(U_i\) be the
expected number of omitted slots in a group over finite
starts and priorities. Suppose only that
\(\sum_i w_i L_i\le c(A_+/P)\sum_iw_iU_i\), where
\(A_+=3.7003/(99999999\log10)\). This still assumes
an upper bound on the concentration of genuine singleton
primes among omitted survivors. With
\(D=A_+\sum_i w_iJ_i\) the loss debit is at most
\(1.02cD+c\,2^{-85}\) for these plans. The table uses
\(c=1.05\) for the probability columns and gives a
sufficient value of \(c\) at half odds, rounded down.
For plan A the preceding aggregate condition is available
directly, even if this illustrative model fails.

| Plan | Sieve | \(D\) | Fixed floor | Scaled floor | Sufficient \(c\) |
| --- | --- | ---: | ---: | ---: | ---: |
| A, 22 22 22 21 21 21 | TF26 | .03420767 | .531597 | .513954 | 1.449 |
| A | TF45 | .00800373 | .559662 | .542018 | 6.196 |
| B, 22 22 22 21 20 20 | TF26 | .01366564 | .504846 | .497987 | .905 |
| B | TF45 | .00037345 | .519082 | .512223 | 33.139 |
| C, 22 22 22 21 21 | TF26 | .01379062 | .511904 | .489844 | .328 |
| C | TF45 | .00037686 | .526270 | .504210 | 12.004 |

Both alternate TF26 schedules fail the scaled rule at
\(c=1.05\). The two TF45 alternatives use different
weighted charges. Their prime placement conditions do
not follow from the previous per-group assumptions. Plan A
alone gives the logical relaxation at the original lags
and cutoff. These calculations are deterministic comparisons
of three preselected schedules. There are no fitted
parameters, holdout labels or measured enrichment.

At most one terminal bin is sieved, with at most 91 raw
positions and 55 admitted. At TF26 use the previous
allowances of 5 microseconds per check, 10 microseconds
setup per active prime, 10 ns per odd integer scanned
and one second of list work. The 1,978,665 active
primes then cost less than 570 seconds. At TF45 allow
2 microseconds per active prime for the two progression
roots including the change of stride, versus .85106
microseconds in the [different short-scan pilot](quadratic_line_radius_strip_singular_grid_shortscan.md).
At \(5.83356\cdot10^{11}\) projected active primes,
10 ns per odd integer and 50 ns per strike, this is
16.215 serialized M4 days. The strike count is bounded
by \(2\#\{p\}+91\sum 2/p\). The new implementation has
no production timing. Charge these sieve days separately
from the 75 reserve days and 51.45–59.14 T4-days of
proof and independent replay. A 365-day budget allows
8.8789–9.1747 T4-days per parity answer with TF26, or
8.2555–8.5513 with TF45, including acquisition and
decoding. The parity price and the prime moment and
concentration hypotheses remain unresolved.

## Replay

The [standard-library replay](quadratic_line_radius_strip_singular_grid_cmcapacity.py)
tested 23,892 odd patterns on signed lists of size at most
seven or balanced eights. Twenty eight-element sets among
ten consecutive positions had no balanced query. On the
first ten slots of every applicable shape it compared
the eighth-moment bound with direct local products over
721 eight-subsets. The finite-start transfer used an
integer count below \(2^{1915}\) and a computed block
ratio below 1.01127 before outward relaxation. A small
mass pilot used .03 M4 CPU and .04 wall seconds. The
full replay used 1.03 CPU and 1.05 wall seconds. Total
1.06 CPU and 1.09 wall seconds, peak RSS 18,743,296
bytes. No proof chains, cloud or accelerators.
An independent bit-parallel decoder checked the same
23,892 patterns and 20 unbalanced eights. A separate
calculation using modular interval counts, prime mask
intersections and direct pair and triple enumeration
reproduced all six floors and concentration thresholds.
The block ratio was 1.01126695884, the term count used
1,915 bits and the normalized rounding error was below
\(2^{-67.52}\). The old weighted cap was .03796798559
against the .05059080106 budget. The largest uncharged
continuation was below .571. These two replays added
.11 M4 CPU seconds and .14 wall, peak RSS 16,908,288
bytes. Including the audit gives **1.17 CPU seconds**
and 1.23 summed wall. A further test would need an
independent bound on the weighted frequency of clean
singletons in overloaded bins.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcapacity.py
~~~
