# Fourteen geometric endpoints with mixed widths

## Protocol · December 21, 2026

Use the [geometric endpoint](gfn_theta_line_circle_endpoints.md)
on the [25-bit progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
The empirical question is how few scalar extractions
and returned bits suffice without any terminal upgrade.
Predict that all leaves touching low precision on
either end can be made singletons, with wider leaves
elsewhere still affordable in the mixed sieve. Compare
14 midpoint extractions to 23 parity reads and the
15-endpoint variant that can upgrade one old value.

The numerical pilots suggest two layouts on all
\(2^{23}\) slots. First, take ten parity levels and
four higher levels, the first two returning 11 bits
and the last two returning 12. Keep the original .34
concentration bound. Then take eleven parity levels
and three 12-bit levels. Test balancing the all-even
groups in proportions \(a/(1+za/2048)\) over their
block counts a at \(z=0,1,3/2\), both with the .34
assumption and the actual squared fractions plus .005.
Check a failing uniform 11-level control. Charge
all possible nonzero companions in the selected leaf,
including those at local address zero.

Verify every path including the implicit last rank,
both signs and every address at the widths in use.
Test arbitrary old prefix residues, shortened words,
missing transport factors and nonzero contaminants.
Compare worst local and literal cumulative visits.
Reject any layout with a wrong clean address or
either density floor below .500087571661 under its
stated assumptions. Use a small, one-thread M4
replay, without fitting physical labels or using a GPU.

## Two endpoint values identify the rank

Write \(t_i=H(1+3i)/16,\ R=3H/16\). The
[signed product](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read)
\(F(q)=E(q)\sum_{j\in\mathbb Z}q^{12j^2+j}\)
has coefficient \(J_i\) at \(t_i\). Its sign
can vary even at primes. Define
\[
 T(x)=[q^{t_{x-1}}]\frac{F(q)}{1-5q^R}
     =\sum_{i=0}^{x-1}5^{x-1-i}J_i,\qquad T(0)=0 .
\]
The sum starts exactly at rank zero since
\(t_0<R\). Every T value supplies prefix parity.
In a leaf \([a,b)\) of width w with a single
nonzero value \(J_i=\pm1\),
\[
       T(b)-5^w T(a)=\pm5^{b-1-i}.
\]
At precision k use the smaller of the available
endpoint precisions. The order of five modulo
\(2^k\) is \(2^{k-2}\) for \(k\ge3\), since
\(v_2(5^{2^j}-1)=j+2\) by repeated squaring.
Negatives and positives are disjoint modulo four.
For \(w\le2^{k-2}\), a table of these signed
symbols therefore gives the exponent and i. Reject
an even difference or an exponent outside the leaf.
A single table through k equal to 12 needs at most
1,024 small positive powers and their signs.

Partition the n slots into \(2^{14}\) consecutive
leaves. Bisect the **number of leaves** 14 times.
At a cut m query one T at the corresponding slot
boundary, retaining the specified bits. Subtract
the left boundary parity to decide whether to take
the left half. Choose it if odd and the right half
otherwise. The right boundary at n may be unknown.
From the first odd reply onward one of the two
halves must be odd. The [usual group argument](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies)
also covers the path where every reply is even
and the last unqueried leaf is odd.

Every boundary incident to a chosen leaf is either
an ancestor cut, zero or n. Every leaf touching n
or a parity-only endpoint has width one. Nominate
that slot directly, even at the implicit last leaf.
A singleton at zero is also convenient. Every other
leaf has both geometric endpoints to the required
precision, so no lift or extra terminal read occurs.
No high precision information about a different
leaf is used in the parity walk.

## Keeping the original concentration bound

Use \(n=2^{23}\) as before. The first ten cuts
give one bit each. The next two give 11 bits each
and the last two give 12 bits each, **56 bits** in
all. Repeat the following 16 widths 1,024 times.

~~~text
1  639  640  512  512  640  640  512  512  640  640  512  512  640  639  1
~~~

Each copy sums to 8,192. At the interior cuts after
4, 8 and 12 leaves the 11 bits support both adjacent
widths of 512. All other interior cuts carry 12 bits.
This leaves 5,118 slots per copy for the eight
interior leaves with both endpoints at 12 bits.
Equalizing them to 639 or 640 minimizes their
ordered-pair count at that total, by convexity.
For the same reason at fixed total one should fill
the smaller 512-capacity leaves before allocating
more than 512 to any others. This argument is
specific to the stated cuts and singleton edges.

The [long start interval](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
has \(W>2^{171700000}\) choices, \(Y=2^{25}\)
and shift 112,000,000. The \(nW\) distinct inputs
have at least 100 million decimal digits and all
prime factors above Y. Keep the .000291 debit
for every relevant nonsquarefree hit. For the
remaining inputs a nonzero signed companion must
have all factors one modulo eight. The [discounted
mixed sieve](gfn_theta_line_circle_prefix.md#discount-from-the-forbidden-log-mass)
with \(L=1+2^{-128},\ D=.0224\cdot85849936\)
and \(C_*=31.086458513828\) gives pair loss at most
\[
        p_{\rm pair}=\frac{2LC_*}{D^2}
                           \sum_{\rm leaves}w(w-1).
\]
This charges all prime-companion pairs in every
possible selected leaf. A prime-bearing leaf
outside the charges has exactly one nonzero term,
which must be that prime. Other leaves may contain
arbitrarily many nonzero even terms since their
contributions cancel in the endpoint subtraction.

The all-even groups have sizes \(2^{22},2^{21},
\ldots,2^{13}\) then 4,096, 2,304, 1,152, 639
and 1. Their squared fractions sum to .333333354
rounded up. Under the [fresh-column and independent
terminal model](gfn_theta_line_circle_local.md#fifteen-sequential-calls-and-prices)
assume no prior exclusions and mean T between
\(t=np_{25}\) and 1.2. Here T denotes the mean
with no endpoint argument. Assume group means
have squared sum at most \(cT^2\), here \(c=.34\).
The net floor is
\[
 1-\exp(-t+ct^2/2)-.0040042001-
 \frac{1.2^2}{Y-1}-2^{-127}-.000291-p_{\rm pair}.
\]
With the 56-bit layout the pair debit is
.083305427175, giving **.50834397 / .50552429**
nominal / .99. This is a conditional model of
discovery and proof given affordable exact endpoint
acquisition. The arithmetic pair bound alone makes
no assumption about which leaf is read.

## A 47-bit alternative with unequal group sizes

Use eleven parity levels and three levels of
12-bit endpoints. Each of the 2,048 resulting
blocks has eight leaves. Take one slot at each
outer edge, then divide the rest as evenly as
possible among six interior leaves. At uniform
block sizes this forces an average interior
width above 682. The resulting loss misses the
target under .34 even with the best such equal
allocation within blocks.

For the all-even path through eleven levels let
\(a=1024,512,\ldots,1,1\) be the number of
blocks in each group. Assign slots in proportion
to \(a/(1+za/2048)\), rounding by largest
remainders, earlier groups first on ties. Equalize
the sizes of the blocks within each group. Put
smaller blocks first and smaller interior leaves
first. Replace the final one-block group by its
four actual all-even subgroups when computing the
sum of squared fractions. For \(z=3/2\) the final
15 group sizes are

~~~text
3470725  2208643  1278688  694145  362613  185459  93804  47175
23656    11846    5927     2962    1976    988     1
~~~

Use the [stronger concentration assumption](gfn_theta_line_circle_prefix.md#redistributing-the-parity-groups)
that c is at most the actual sum of squared slot
fractions plus .005. The last column instead uses
the original .34 bound for the same layouts.

| z | Max width | c ceiling | Pair debit upper | Nominal lower | .99 lower | .99 at .34 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 683 | .338334 | .096042375 | .49602850 | .49320332 | .49278734 |
| 1 | 893 | .292706 | .098000562 | .50543995 | .50246969 | .49082915 |
| 1.5 | 988 | .278113 | .099742356 | .50726648 | .50425201 | .48908736 |

Scores use the unrounded fractions. The improved
concentration has to offset the larger companion
loss. No measured label distribution establishes
the stronger assumption on the target progression.

## Prices, controls and next step

Against 23 single parity coefficients these plans
cut the endpoint count by 39.13% (1.6429×). Against
15 they save 6.67% (1.0714×). For prices \(P,G_{11},
G_{12}\) per scalar read at each precision and E
for all excess work, the respective one-year limits
in seconds are
\[
 E+10P+2G_{11}+2G_{12}\le10295930.931,\qquad
 E+11P+3G_{12}\le10295930.931 .
\]
The [reserve and proof price](gfn_theta_line_circle_cofactor.md#price-and-validation)
includes 75 days of setup, retries, checkpointing
and handoff, and 7,390,834.534344016 seconds apiece
for one deterministic base-three certificate and
independent replay. Charge all mask, sampling,
table, extraction and verification overruns. With
equal other costs and a common high price G the
plans improve on 23P for \(G/P<3.25,4\) respectively,
and on \(13P+2G\) for \(G/P<1.5,2\). Linear pricing
by bits alone loses both comparisons.

| Layout | Local parity visits | Literal low prefix visits | Literal 11-bit visits | Literal 12-bit visits |
| --- | ---: | ---: | ---: | ---: |
| 56 bits | 8,388,608 | 75,505,664 | 16,771,328 | 16,776,575 |
| 47 bits at z = 1.5 | 8,388,607 | 81,735,109 | 0 | 25,161,869 |

The local column takes the maximum sum of queried
left-half sizes over all paths. Literal prefixes
start at zero for every query, so the rightmost
path attains each maximum simultaneously. If a
single traversal exposes individual ranks, the
1 MiB parity bitmap already serves the full tree.
The [literal unary series](gfn_theta_line_circle_euler.md#acquisition-and-controls)
is far beyond the budget even for one endpoint.
Campaign credit remains 0% and 1.0000× against
the [matched model](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_geometric.py
~~~

The [checker](gfn_theta_line_circle_geometric.py)
walked all 16,384 leaves for each of four layouts.
It tested 291,808 signed cases over 44 distinct
width and precision pairs, every address and four
prior residues against an iterated lookup. Dropping
the old-prefix multiplier caused 215,784 errors.
One less bit gave 14,204 repeated positive symbols
within the same leaf. Adding a companion of weight
two at another address caused 72,908 erroneous
or rejected decodes outside the promise.

Final M4 replay .15 CPU / .17 elapsed seconds,
peak 25,346,048 bytes. Including exploratory,
shorter-panel and endpoint controls, .98 CPU /
1.14 elapsed seconds. Minor arithmetic unmetered.
No GPU, cloud or physical search. The next test
is the actual cost of lifting a geometric endpoint
on the same series as parity, including how far
work at two different cut positions can be shared.
