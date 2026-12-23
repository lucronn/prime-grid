# Interval counts modulo three

## Protocol · 2026-12-18

Use the [deep screen](quadratic_line_deep.md) with
the [refined supply bracket](quadratic_line_parity_tree.md).
Choose a sign and fix all labels, including any false marks,
before drawing independent uniform starts and odd strides.
Compare the broad prime mean \(1.11\) to \(1.30\) and
the narrower \(1.1489\) to \(1.2169\) per \(W=2^{26}\)
raw slots. Require a floor above 50% with a single guess
after capacity, strike and false-stop losses.

1. Use the actual three lengths 22,213,033, 11,022,630
   and 11,022,630 with capacities \(2^{21},2^{20},2^{20}\).
   Query an unweighted count modulo three for an interval.
   Try to inherit the first-mark bound by recovering the
   first of one or two marks. Compare false masses
   0, 0.04 and 0.05 and the 95% retention control. Test
   whether even exact unweighted counts could beat 22
   calls for arbitrary placements by planting one last
   uniformly hidden positive after all others.
2. For a different oracle allow the difference of two
   interval counts modulo three in one call. Try 15 calls
   using a first block of two equal halves of capacity
   \(3^{13}\) each, then three singleton attempts of
   capacities \(3^{13},3^{12},3^{12}\). In each piece
   of capacity \(H\) take \(\lfloor fH/0.092728\rfloor\)
   positions for \(f=0.95,0.97,0.98,0.99\). Charge
   the 165 million strike cap. Use false means 0, 0.005
   and 0.01. Charge an unsplit pair on the first attempt
   as failure. Test a backward lower bound on each
   possible count and use the second factorial moments
   for a block and each raw half separately.
3. Test a 14-call obstruction for arbitrary linear
   ternary measurements, including adaptive coefficients.
   Use a sparse independent prior with expected raw mean
   at least 1.111. Count missed singletons and pairs
   grouped by the first nonzero digit. Also charge half
   the triples with two equal nonzero first digits and one
   zero. Allow repeated guesses and take account of the
   probability of leaving the broad mean band. Check the
   narrower band separately. Compare against a mere
   leaf count.
4. On a period of eight exhaust all three-state placements
   and uniform odd affine scans of lengths 1, 2, 4 and 8.
   Compare the count search on every marked subset of lists
   of lengths through eight, emphasizing zero, two and
   three marks. Try the fixed-step and coin-dependent
   controls. Test signed recovery on the complete small
   ternary splits and an independent finite tree search
   with repeated outputs. Include a negative control
   for discarding duplicate or singleton costs. Use exact
   integer or rational inequalities and a single low-priority
   core. No new prime labels, target powers, GPU or Colab.

Charge every response and both proof paths. Count a
signed answer as two unweighted calls when implemented
by subtraction. An unbuilt acquisition oracle receives
no throughput credit.

**Refinement before the replay.** The half-triple
charge in preliminary arithmetic separates the broad
band only. In a second proof also count triples with
all three first digits equal and nonzero. Condition
on flags outside distinct outputs, so a duplicate
leaf reduces the number of Bernoulli trials and has
a different cost from a missed singleton. Check the
new piecewise bound at both breakpoints and zero
for both bands. Use a single whole-band endpoint
bound on the 15-call success floor.

## Scope and common controls

Fix one sign and a screened set of \(S\) labels among
\(R=2^{252}\) raw positions. Use
\(0.09034256\le S/R\le\rho=0.092728\) from the deep
sieve through \(2^{36}\) and both gcd screens. The
global prime mean \(\mu\) per \(W\) raw inputs is a
hypothesis. A mark is either a retained prime or
a false positive. Write \(\phi\) for the false mean
per \(W\) and use the retained mean in place of
\(\mu\) when specified. All marks lie in the screened
set. The location of every mark may be arbitrary,
fixed before drawing the scans. A correct output is
one actual prime. The lower bounds on numbers of
queries give an adversary for this placement model,
even with perfect marks and a known screened pool.

On an independent uniform odd affine scan of length
\(L\), any label has inclusion probability \(L/R\)
and two distinct labels have joint inclusion probability
at most \((L/R)^2\) by the [difference count](quadratic_line_stride.md).
These bounds also hold on a contiguous piece of the
scan. Thus for an expected count \(x\), the second
factorial moment is at most \(x^2\). For the screened
size, variance is at most \(v=L\rho(1-\rho)\), using
\(\rho<1/2\). Skip a piece exceeding capacity \(H\)
and bound its probability by Cantelli's inequality,
\[
 \delta(L,H)=v/[v+(H-L\rho)^2],\qquad H>L\rho.
\]
Sum the strike counts across all independent draws
and subtract the [deep strike risk](quadratic_line_deep.md)
once. This charges termination on a resource overrun.
All interval boundaries below use ranks in the
screened scan, implemented by cutting raw intervals
at those ranks. Rejected positions have zero weight.

## Exact minimum of 22 unweighted counts

Test the first two block totals modulo three until
one is nonzero. Otherwise assume the last one. Within
the chosen list ask the left half count modulo three.
Take the left half on a nonzero reply and the right
half otherwise, continuing to a single guess. Nonzero
total implies a marked output by induction. With one
or two marks, the first mark is always returned.
Three marks can disappear at the root. The last
block can fail on an incorrect assumption. At the
declared capacities the deepest paths cost
\(1+21,2+20,2+20\) calls respectively.

Let \(T,F\) count true and false marks and \(M=T+F\),
with \(x=L\mu/W,\ y=L\phi/W\). Reversal of the scan
preserves the counts and exchanges first and last.
At \(M=1,2\) the conditional probability of a true
first mark is therefore \(T/M\). Giving zero credit
to larger counts dominates \(T(3-M)/2\) in conditional
expectation. Since \(E[T(M-1)]\le x(x+y)\), this
gives a true-stop floor \(p=x(1-(x+y)/2)-\delta\).
The probability of a false stop on a queried block
is at most \(y\). Starting at terminal failure \(D=1\),
update backwards by \(D\gets y+(1-p-y)D\).
This also charges any incorrect last assumption.
Independent starts and strides give fresh continuation
odds even for a fixed clustered placement. The floors
increase with retained mean, since \(1-x-y/2>0\).
The backward calculation agreed exactly with the
independent forward recurrence for the nonempty oracle.

| Mean band | Retained | \(\phi=0\) | 0.04 | 0.05 |
| --- | ---: | ---: | ---: | ---: |
| Broad | 100% | .51022043 | .50309252 | .50131832 |
| Broad | 95% | .49301377 | .48614769 | .48443870 |
| Narrow | 100% | .52186157 | .51455494 | .51273623 |
| Narrow | 95% | .50455005 | .49750872 | .49575609 |

For the converse choose \(P-1\) positives uniformly
without replacement from the screened pool, then
plant \(J\) uniformly among the remaining labels.
Fix the first \(P-1\) and all algorithm coins.
Each exact unweighted subset count has only two
possible answers, according as it contains \(J\).
Thus at most \(2^d\) labels can be returned after
\(d\) queries. Given the completed placement, \(J\)
is uniform among its \(P\) positives. An algorithm
using only these answers therefore has average success
at most \(2^dP/(S-P+1)\). At 21 queries, even using
the largest broad mean and smallest screened supply,
this is below **0.449678**. Reduction modulo any
integer or changing the subset adaptively preserves
the obstruction. With signed trits, the corresponding
\(3^{13}\) bound is below 0.341860.

## Fifteen signed interval differences suffice

One call may instead take the difference of two
adjacent interval counts modulo three. Allow empty
intervals. On a singleton list of size at most
\(3^j\), split into thirds with coefficients
\(+1,-1,0\). The answer specifies the occupied
third. A singleton costs at most \(j\) calls.
For a false assumption, allow an empty or wrong
answer and charge failure.

Take independent blocks of lengths \(2A,A,B,B\).
The first block has two adjacent raw halves of
length \(A\). Check capacity \(3^{13}\) on each
half and on the second block, and \(3^{12}\) on
each shorter block. Skip the entire first block if
either half is oversized.

* Ask the first total. On zero, continue. Otherwise
  ask the left half count. On total one, use the
  left half if its answer is nonzero, the right
  otherwise. On total two and left answer one,
  use the left half. Charge other splits of total
  two as failure. Locate an assumed singleton in
  the chosen half with up to 13 further trits.
* Ask each of the next two totals until one gives
  residue one. Then locate an assumed singleton.
  If neither qualifies assume the final block
  contains a singleton and descend without a root.

The longest paths use two ordinary counts and
13 signed differences, or three ordinary counts
and 12 differences. All paths consume at most 15
trits and make at most one final guess.

For the tail, initialize the continuation floor
\(V=0\) and process lengths \(B,B,A\) backwards.
With \(n\) true marks and no false marks the
pointwise payoff dominates
\(V+(1-V)n(2-n)\). At zero and two it is at
least the continuation, at one it is one, at three
it continues, and from four on the polynomial is
nonpositive for \(V\le8/9\). Skipping an oversized
block costs at most \(1-V\). Consequently
\[
 V\gets V+(1-V)(x-x^2-\delta),\qquad x=L\mu/W.
\]
All these \(x<1/2\), so use the band's low endpoint.
For the first block let \(n=l+r\) count the two
halves. A pointwise minorant before capacity loss is
\[
 V+(1-V)\left(n-\binom n2\right)-\binom l2-\binom r2.
\]
It gives one at a singleton or separated pair,
zero at an unseparated pair, at most \(V\) at
three, and is nonpositive thereafter. Apply the
factorial moment bound to the total and each half
separately. The halves may be dependent. For
\(x=2A\mu/W\) this gives
\[
 V+(1-V)(x-x^2/2)-x^2/4-2\delta(A,3^{13}).
\]
The expression increases in \(V\) and is concave
in \(x\), so check both endpoints at the same
lower \(V\). Subtract the strike risk and, by a
union bound over the entire planned draw, at most
\((3A+2B)\phi/W\) for any false mark.

| Sizing | Raw draws | Broad 0 | Broad .005 | Broad .01 | Narrow 0 | Narrow .005 | Narrow .01 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 95% | 59,890,845 | .51487339 | .51041118 | .50594896 | .52094264 | .51648043 | .51201821 |
| 97% | 61,151,706 | .51441300 | .50985684 | .50530068 | .52116279 | .51660664 | .51205048 |
| 98% | 61,782,133 | .51121588 | .50661276 | .50200963 | .51828108 | .51367795 | .50907482 |
| 99% | 62,412,565 | .49106806 | .48641796 | .48176786 | .49826023 | .49361013 | .48896004 |

These are deterministic lower bounds rounded down.
All four designs were specified in advance. The 99%
design loses the certificate even with perfect marks.

## Fourteen adaptive linear trits cannot guarantee half

Allow arbitrary adaptive affine measurements over
\(\mathbb F_3\) and repeated outputs. Fix the coins
and pad to a full depth-\(d\) tree with \(n=3^d\)
leaves, \(m=n/3\). Use independent Bernoulli flags
of probability \(p\) on the screened pool, writing
\(z=1-p,\ u=p/z\). Replace abstentions by any
screened guess. If there are \(h=n-r\) distinct
outputs, condition on all flags outside those \(h\)
labels. Their contributions are constants at each
node. Permute each node's three child names to
subtract the constant. Singleton and pair paths
can then be compared by linearity at every common
prefix.

Let \(s\) of the \(h\) singleton inputs fail to name
their unique mark. Designate the distinct correct
leaves of the other \(h-s\) singleton inputs.
There are \(r+s\) undesignated leaves, but at most
\(r\) leaves can repeat a designated answer.

**Pairs.** Group designated paths by position \(j\)
of their first nonzero digit. Two paths in one
group share the initial zero prefix. At \(j\) their
sum differs from both digits. Their pair therefore
misses both designated leaves. In the full tree
there are
\[
 A_2=\sum_{j=1}^d\binom{2n/3^j}{2}=(n-1)^2/4
\]
such pairs. Deleting a leaf removes at most \(2m\).
A duplicate output can rescue at most \(m\)
additional pairs. Its named label fixes \(j\)
and one digit, and the duplicate path's digit
fixes the other, leaving at most \(3^{d-j}\)
partners. Thus at least \(A_2-2ms-3mr\) pairs fail.

**Triples.** At the root take two equal nonzero
digits with a zero, or three equal nonzero digits.
The sum selects a child containing none of those
designated leaves. The full tree has
\[
 A_3=2\left[m\binom m2+\binom m3\right]
\]
such triples. Deleting a zero-digit leaf loses
at most \(2\binom m2\). A nonzero leaf loses at
most \(m(m-1)+\binom{m-1}2\), giving the common
ceiling \(3m^2/2\). A duplicate can rescue at
most \(m^2\). For a zero-digit named label the
duplicate branch fixes the other two equal digits.
For a nonzero named label the duplicate branch
chooses between another equal plus a zero, or two
other equal digits. These two cases go to different
branches. The missed count is at least
\(A_3-(3s+5r)m^2/2\).

The empty, singleton, pair and triple inputs have
probability per configuration \(z^hu^k\) for
\(k=0,1,2,3\). The \(s\) term pays for both
deletions since \(2mu+3m^2u^2/2<1\) at the priors
below. Write \([b]_+=\max(0,b)\). Failure is at
least
\[
 z^{n-r}\{1+[A_2-3mr]_+u^2+
               [A_3-5m^2r/2]_+u^3\}.
\]
Between breakpoints the logarithm is concave
(linear plus log of a positive affine function).
Past the last breakpoint the bound increases.
It suffices to check \(r=0,2A_3/(5m^2),A_2/(3m)\)
even though these need not be integers.

The initial weaker control pads to \(n\) flags,
charges \(s+r\) missed singletons uniformly,
and uses half the two-equal-plus-zero triples.
Deletion and rescue together cost at most \(3m\)
pairs and \(2m^2\) such triples per missing singleton.
Since \(nu+m^2u^2<1\), this gives failure at
least \(z^n(1+A_2u^2+m\binom m2u^3)\).
That control alone leaves the narrow case open.

For \(d=14\) use \(p=c/(0.09034256W)\).
The expected raw mean varies from \(c\) to
\(c\rho/0.09034256\). Its variance is bounded by
\(\mu_{\max}W/R\), where \(\mu_{\max}\) is the
band's upper endpoint. Chebyshev at the smaller
margin puts the outside probability below
\(1.21\cdot10^{-62}\) for \(c=1.111\) and
\(1.13\cdot10^{-60}\) for \(c=1.149\).
Divide the unconditional success ceiling by the
lower probability of being inside the band.

| Band | Leaf ceiling alone | Half-triple ceiling | Improved at 0 | Triple break | Pair break |
| --- | ---: | ---: | ---: | ---: | ---: |
| Broad | .58375228 | .49862100 | .48997083 | .48657938 | .48178037 |
| Narrow | .59604555 | .50749600 | .49821012 | .49724793 | .49330192 |

The bounds hold averaged over coins and given the
band, so there is an allowed fixed placement below
half for any randomized 14-query algorithm. Together
with the construction this sets the minimum at
**15 signed trits** for either band. Actual primes
could obey a stronger promise than their total count.

## Replay, cost and open dependency

Run [the replay](quadratic_line_trits.py) with the
[one-core command](quadratic_line_supply.md).
All 510 list and mark-set combinations through size eight,
including 126 triple subsets, passed the descent
checks. All 839,808 placement and scan combinations
passed. At length four, true mark 1 and false mark
0 with unit stride give 1/8 success against a 1/4
floor. With all odd strides \(d\), allowing the
false mark to depend on the draw as \(1-d\bmod8\)
again gives 1/8. The fixed-label and random-stride
conditions are material.

All 378 singleton positions through size 27 and
2,048 subsets of the four-block toy schedule passed.
An independent path enumeration checked all 729
one-level linear trees on three labels and 7,131
two-level trees on nine labels (three adaptive
mask choices and up to two changed outputs).
Dropping the duplicate charge broke the pair bound
in 189 and 4,339 cases respectively. The finite
controls check the combinatorics. External replication
of the target acquisition and the prime means remains
open. The replay used 0.49 CPU seconds, 0.54 wall
seconds and 60,276,736 bytes peak RSS on the M4.
There was no fitting, candidate classification,
holdout consumption, accelerator or cloud expense.

Charge 75 reserve days, ten days for the deep
screen, one millisecond per raw draw including
discards, and two 25.721604-day full paths for a
guess and independent proof replay. Unweighted
counts use 44,258,293 raw inputs and the earlier
145-million strike cap, with strike loss
below \(2.09\cdot10^{-7}\), leaving 228.04454
days or 10.36566 per call. Signed counts at 95%
sizing use \(A=16{,}333{,}867,\ B=5{,}444{,}622\)
with strike loss below \(8.14\cdot10^{-7}\).
This leaves 227.86361 days or 15.19090 per
signed call. Computing the signed replies by
subtraction needs up to **28 ordinary calls**,
allowing only 8.13798 days each. The 22 and 15
trits occupy at most 44 and 30 fixed binary bits,
respectively. These prices must cover acquiring,
processing and checking the answers. A wrong guess
or an overrun counts as a failed year.

The direct projection remains **252,934–253,125
T4-years**. The decisive test is an exact method
to acquire one trit on a screened progression
without generating all individual labels. For the
signed schedule, test whether both adjacent intervals
can share enough work to fit one 15.19090-day call.
Any actual prime still requires a rigorous proof
and independent verification.
