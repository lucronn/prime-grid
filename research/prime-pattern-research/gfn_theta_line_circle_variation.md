# What moving a search window with the full start can cover

## Protocol before the checks · December 21, 2026

Try following the true changing level of the
[positive rectangle](gfn_theta_line_circle_rectangle.md)
with the center of an interval in either coordinate.
Allow the center to be computed from the entire
start. Grant the [existing selector](gfn_theta_line_circle_sparse.md)
the first 292,992 auxiliary prime residues and
65,536 extra adaptive bits even for choosing the
functions. Before success the free prime-hit
oracle replies are all negative. Bound coverage
over actual starts without using a prime-density
model. Include all orders and all ranks. Price
the number of distinct moving functions and
the total variation of their **clipped** trajectories
on the relevant classes. Charge information used
to choose later queries. An unbounded function of
the full start may fall outside these variation
budgets.

Use \(X=2^{166096418},\ T=2^{126990000}\).
Try the coordinates \(u/\sqrt d,\ v/d^{1/4}\)
for \(2u^2-v^2=dN\). Count how many cells of
radius T can follow a path. Price each translated
cell by the [two-dimensional majorant](gfn_theta_line_circle_sparse.md#the-dual-box-and-its-edges)
with \(L=2^{112000000-2\omega(d)}PQ\).
Start with a prescribed affine function of w or
an affine function of a square root of an affine
function of w. Include the square-root vertex,
endpoints, sign changes, integer rounding, jumps,
singular auxiliary targets, and degrees with
many slopes. Require probability below
\(2^{-20000}\) over all ranks for \(2^{39000000}\)
such paths per rank at radius \(2^{87880000}\).

Then allow arbitrary monotone functions and
piecewise jumps in either coordinate. Try the
larger radius \(T/4\). At the vertex use a
square-root modulus of continuity with the
additional vertical restriction \(v\le 2X/\sqrt d\).
Aim below \(2^{-20000}\) with \(2^{14500000}\)
paths per rank. Verify a bound in terms of total
variation even when the path oscillates many times.
Keep selection on interleaved subsets of starts if
it can be charged without assuming uniformity on
the chosen subset. Compare with the earlier
fixed-location bound.

On small step-six panels, require coverage of every
selected primitive point for all intermediate
orders and directly compare a moving-interval
scan with a fixed-range enumeration. Include a
nonmonotone residual of a monotone prediction,
a decreasing path, large endpoint jumps, adjacent
classes with no hit, nonunits at an auxiliary
prime, an exact square-root endpoint and a larger
held-out prime and order. Check the cell counts
with independent widths and the large inequalities
by integer arithmetic. Drop the square-root error
and the variation charge separately as negative
controls. Reject a coverage or probability
assertion on a single disagreement. One M4 thread,
low priority, target one CPU second. No fitting,
production integers, GPU or cloud.

### Stronger broad check before its replay

The first two grids matched both cell covers. For
the broad u path use \(v/\sqrt d\) in place of
\(v/d^{1/4}\), retaining the actual size clipping
at \(2X/\sqrt d\) in physical coordinates. For
\(\omega(d)<14000\) pay the full number of slopes
on every cell but keep the original modulus. At
higher multiplicity charge each **whole** degree
once. Bound the sum over all high-multiplicity
degrees with an eighth power of the slope count
and a reciprocal moment. Aim for \(2^{19400000}\)
broad queries or equivalent variation budget at
the same probability ceiling. Test the revised
cells and the degree-tail inequality. Verify that
paying the main term of the whole box repeatedly
can destroy this conclusion. Count direct candidate
intervals independently of the broad and narrow
covers, including all empty lookups.

## Variation over a disclosed class

Use the [positive progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
and its [exact rectangle](gfn_theta_line_circle_rectangle.md#counting-the-conjugate-pairs-directly).
Each \(N=1+2^{112000000}Pw(1+3i)\) is between
\(2^{332192808}\) and \(X^2,\ X=2^{166096418}\).
The \(2^{23}W\) inputs are distinct, coprime to every
prime through \(Y=2^{25}\) and free of proper powers.
Use zero prior exclusions. Put \(Q\) equal to the
first 292,992 primes above Y multiplied together,
\(M=PQ,\ K=\omega(M)=2356679,\ L_0=2^{112000000}M\).
The [rounded product](gfn_theta_line_circle_rectangle.py)
gives \(7355404<\log_2 Q<7355405\), so
\[
 167758320<\log_2 L_0<167758324,\qquad
 W>2^{171789859}.
\]
The second bound follows from
\(W\ge2^{332192808-26}/(6\cdot2^{112000000}P)-1\).
Every class of w modulo Q has more than
\(2^{164434453}\) starts.

Fix a class and independent random coins, and
allow 65,536 additional binary answers, chosen
adaptively. Follow each possible path with negative
replies to the free oracle asking whether a primitive
prime point is present. The first success lies on
one such path. A path can prescribe **functions**
of the whole start as centers. For each rank and
degree d group a query's defined starts in increasing
order, even if they form only an interleaved subset.
Variation is the sum of absolute successive changes
on this ordered subset. A variable degree may be
split into separate paths at each d, charging the
sum of their budgets. Information used to change
the functions outside this description must be
paid for by the answer bits. The union below
charges all \(2^{65536}\) paths and all \(2^{23}\)
ranks against the original class size.

## The cost of a cell

A prime point has \(2u^2-v^2=dN,\ (u,v)=1\)
and \(d<2N\). All possible rectangle orders satisfy
\(u\le X\sqrt d,\ v\le X,\ v\le2X/\sqrt d\).
Use
\[
 x=u/\sqrt d,\qquad y=v/d^{1/4},\qquad
 T=2^{126990000},\quad Z=X/T=2^{39106418}.
\]
In these coordinates \(0\le x\le X\),
\(0\le y\le Y_d=\min(X,2X/d^{3/4})\).
For a given rank, d and point, there is at most
one w. If the rank is a nonunit modulo M the
whole class cannot have a prime at that rank.

A cell of radius T on each normalized axis,
intersected with the allowed region, fits in a
translated physical rectangle of half widths
\(A=T\sqrt d,\ V=\min(Td^{1/4},2X/\sqrt d)\).
Set \(j=\omega(d),\ L=L_0/2^{2j}\). Here
\(j<16000000\) by charging 25 bits for each
prime above Y. The [unit-class box estimate](gfn_theta_line_circle_sparse.md#translated-strips-at-every-order)
applies including all binary and odd slope choices.
Indeed \(2^{5000}V<L\) since \(2^{2j}/\sqrt d\le2^{12}\)
by the six primes below 16. Multiplying by at most
\(2^j\) slopes gives an upper bound
\[
 2^{40}\left(
 \frac{T^2}{L_0}\frac{2^{3j}}{d^{1/4}}+
 2^K\sqrt{L_0}+
 \frac{2^{K+5000}T}{\sqrt{L_0}}\frac{2^{2j}}{\sqrt d}
 \right)<2^{86235890}.
\]
Only primes below \(2^{12}\) can increase the
first quotient in d. The three exponents before
the outside factor are at most 86,223,372,
86,235,841 and 45,472,531. All locations and the
two partial edges are covered by the box estimate.

## Following both normalized coordinates

For a proposed u center f, clip \(f/\sqrt d\) to
\([0,X]\) to get \(\hat x\), then clip
\[
 \hat y=d^{1/4}\sqrt{(2\hat x^2-N)_+}
\]
to \([0,Y_d]\). For a v center clip \(f/d^{1/4}\)
to \([0,Y_d]\) to get \(\hat y\), then take
\(\hat x=\sqrt{(N+\hat y^2/\sqrt d)/2}\), clipped
to \([0,X]\). On a hit of physical radius
\(J=2^{87880000}\) allow another unit for rounding.
In the first case
\[
 |x-\hat x|\le(J+1)/\sqrt d,\qquad
 |y-\hat y|\le 2\sqrt{X(J+1)}<T/4 .
\]
Use \(|\sqrt{a_+}-\sqrt{b_+}|\le\sqrt{|a-b|}\).
The v case follows from the Lipschitz bound on a
Euclidean norm, giving errors at most \(J+1<T/4\).
These estimates include equality at the vertex.

Let \(P_f=1+(\operatorname{Var}\hat x+
\operatorname{Var}\hat y)/X\).
Partition the ordered starts whenever the accumulated
sum of coordinate changes would exceed \(T/4\).
The change at a cut is charged to making that cut.
There are at most \(1+4Z(P_f-1)\le4Z P_f\) pieces,
and each fits one cell around its first predicted
position after accounting for the hit error.
For \(\sum_f P_f\le 2^{39000000+6}\) per rank on
each path, the probability of any hit is below
\[
 2^{86235890+39106418+8+39000000+23+65536-164434453}
       =2^{-26578}.
\]

This includes \(2^{39000000}\) forecasts per rank
of either \(a w+b\) or \(a\sqrt{b w+c}+e\) where
defined, and their roundings. Use the real forecast
for the variation estimate. It is monotone before
clipping. For v the inferred x has variation at
most \(2X\) since \(\sqrt N\) is increasing. For
u, between the two clipping transitions the
quantity \(2\hat x^2-N\) is quadratic or affine
plus a constant times one radical. Its derivative
has at most one zero unless constant. On each
clipped end it is decreasing. Taking the positive
part, square root and final clip preserves the
monotonicity of each piece. Thus \(P_f\le6\)
suffices for these functions. Even more complicated
paths qualify if their summed variation fits.

## When only the predicted coordinate has bounded variation

Now allow a physical radius \(T/4\). Let \(t_f\)
be the predicted coordinate after normalization and
clipping, and \(C_f=1+\operatorname{Var}(t_f)/X\).
Partition on \((t_f,\sqrt N)\) with the same \(T/4\)
rule. There are at most \(1+4ZC_f\) pieces. For a
v prediction the y span of true hits in one piece
is at most \(3T/4\) and the x span at most \(T/\sqrt2\).
For a u prediction, x has span at most \(3T/4\).
Between two actual hits,
\[
 |y-y'|\le d^{1/4}\sqrt{2|x^2-x'^2|+|N-N'|}
       \le 2d^{1/4}\sqrt{XT}.
\]
Clip by \(Y_d\) as well. The y span divided by T
is at most \(2\min(d^{1/4}\sqrt Z,Z/d^{3/4})\le2Z^{5/8}\).
Thus at most \(1+2Z^{5/8}\) cells suffice per
piece. For \(\sum C_f\le 2^{14500000+5}\) the
exponent after the path union is below or equal to
\(86235890+39106418+10+14500000+24441512+23+65536
 -164434453=-85064\).

### Paying once for heavily repeated degrees

A sharper split allows \(\sum C_f\le2^{19400000+5}\).
For \(j<14000\) normalize both coordinates by
\(\sqrt d\) instead. For a v prediction one can
keep the previous partition, since the new vertical
changes are smaller. For u the new vertical span
divided by T is at most \(2\sqrt Z\). Each cell
has half widths \(T\sqrt d,\ \min(T\sqrt d,2X/\sqrt d)\).
Use \(L=L_0\), paying \(2^j\) possible slopes in
full. The three per-slope terms are now bounded
by \(T^2/L_0,\ 2^K\sqrt{L_0},\ 2^{K+5000}T/\sqrt{L_0}\).
The total low-j probability is below \(2^{-59367}\).

For \(j\ge14000\) count the **whole** rectangle
\(A=X\sqrt d,\ V=2X/\sqrt d\) once at each distinct
queried degree with \(L=L_0\). Over all such degrees
the main term uses
\[
  \sum_{j\ge14000}\frac{2^{\omega(d)}}d
  \le 2^{-7\cdot14000}\sum_{d\le2X^2}\frac{\tau_{256}(d)}d
  <2^{-98000+28\cdot256}.
\]
Here the left sum runs over d with \(\omega(d)\ge14000\).
Use \(2^{8\omega(d)}\le\tau_{256}(d)\) and
\(1+\ln(2X^2)<2^{28}\). Multiplication by
\(2^{41}X^2/L_0\) and the leaf and rank charges
gives exponent \(-25169\). The error terms cost
at most \(2^{42+K+83879162+16000000+19400000+5}\)
before that union, since \(2^{5000}X<L_0\) and
there are at most \(2^{19400000+5}\) distinct
degrees. Even the sum of all three probabilities
is below \(2^{-25167}\). This includes arbitrary
monotone forecasts at \(2^{19400000}\) queries
per rank, with jumps, without a monotonicity
assumption on their inferred second coordinate.

## Controls and implication

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_variation.py
~~~

The [replay](gfn_theta_line_circle_variation.py)
tested 1,470 boxes at shifts three and four, odd
wheels 5 and 35, auxiliary primes 7 and 11 and
orders through four and seven. There were 28 singular
levels, 31 clipped occurrences and 2,128 paths.
For a fixed u and level the first possible order
is \(1+\lfloor\sqrt{(u^2-1)/N}\rfloor\). V decreases
with order, so one check there suffices. The direct
interval scan agreed on 14,896 queries including
14,631 misses. All 265 narrow and 1,746 broad
occurrences fit their cells. Replacing the root
error by the coordinate radius failed 225 times.
On a monotone u sequence the full trajectory
required 100 blocks versus 15 on u alone. Nine
high-multiplicity moment controls passed.

The [fixed strips](gfn_theta_line_circle_sparse.md#translated-strips-at-every-order)
allowed more queries at a smaller radius. Here
the start enters each center directly. These are
coverage bounds even if a center, the full search
of its interval, all unsuccessful proposals and
feedback within the information budget are free.
An affine center with fixed rational coefficients
needs a product and division, a radical center adds
a square root at the required precision. The direct
integer procedure pays for every coordinate in the
window plus these evaluations. Neither cost can
improve the free-oracle bound. The results leave
unrestricted high-variation choices open.

Final M4 run .42 CPU / .50 elapsed seconds. Including
the product check and initial grid .95 CPU / 1.10
elapsed, peak 27,295,744 bytes. Independent controls
used .11 CPU / .15 elapsed, 17,235,968 bytes peak.
They covered 133 levels, 314 primitive points and
2,736 paths with 320 narrow and 1,332 broad
occurrences. The linear-error control failed 260
times. No production labels, GPU, cloud or training.

Keep [112,704.968230 / 113,828.111210 T4-years](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
at .50008825 / .50008846 nominal / .99 density
including proof. No measured time saving, 0% and
1.0000×. The [proof and replay budget](gfn_theta_line_circle_rectangle.md#controls-and-campaign-price)
leaves 10,295,930.931 seconds after 75 days of
generation and reserves and two charges of
7,390,834.534344016 seconds. Next reverse the map
by constructing an input with a known point. Test
the bias from repeated composite representations
before crediting any enrichment.
