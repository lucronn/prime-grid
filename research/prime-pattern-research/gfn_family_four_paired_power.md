# Sharing full Euler tests between two signs

## Protocol · December 23, 2026

The [two-curve grid](gfn_family_four_dual_norm.md) reuses small
powers when screening. Examine the full base-three Euler
powers on exactly the same signed candidates. A preliminary
derivation suggests that opposite signs share roughly one
quarter of the exponent bits, far beyond the common prefix
in the [earlier grid](gfn_shared_head.md). A small independent
calculation found that using base −3 permits a two-plane
calculation even after the exponent bits diverge.

* Rebuild both sign masks through the existing 36-bit
  cutoff. Count sign pairs and repeated heights H, before
  and after the integral basis limit. Bound the common
  leading work at a fixed H. Exclude long common binary
  heads across distinct H by certified log intervals.
  Count each internal shared head at a single ordinary
  job's price, allowing all projections for free. Price
  the best possible paired saving on a mixed list under
  the preceding 85 to 86 bit scenario. Report the price
  required for a 1% gain at equal gross odds.
* Compare a single power modulo the product with two
  separate powers on exactly that common head. Include
  building the product and projecting both residues.
  Fix the input coordinates at (924000,5000), m at
  16,32,64,128. Check both complete continuations against
  direct powers. Warm both arms and run six alternating
  pairs per size on one low-priority M4 thread. Require
  the joint calculation to win at the largest two sizes
  before advancing this implementation.
* In a separate representation, derive an integral mixed
  multiplier and exact carry in the shared quadratic
  ring. Test nine pilot pairs, plus fresh cases at each
  of m = 8,16,32 on the first four positive even first
  coordinates starting at 30, second coordinate one.
  Compare all intermediate states with scalar powering,
  including noncyclic reductions. Damage the mixed
  multiplier and check for rejection. Bound the number
  of nonlinear channels after splitting and the number
  of terms needed in the integral multiplier, allowing
  independent signed rotations.
* Check the [centered redraw guarantee](gfn_family_four_guard.md)
  on one input with both plane coordinates at a midpoint.
  A variance estimate suggests over twice the scalar
  range in the first plane. Derive a necessary constant
  using independent sign sums and a bound on pairwise
  tails. Count exactly how many sign pairs can still fit
  a period twice the product of the eleven fields. This
  check applies to a specified checkpoint interface.
  Give the remaining arithmetic free projection and
  certification. Keep setup, timing and campaign sensitivities
  separate. Use no accelerator or new target verdicts.

### Follow-up after the first precision count

The original basis left 24,216 possible pairs. Change the
second generator from S to $T=S/W$ where $W=J^j-J^{3j}$
and $W^2=2$. Thus $T^2=1$. Before counting the enlarged
set, require a **sufficient** precision rule using one
table of independent 16-bit midpoints, 1,049,259 states
per attempt, correct raw coefficient parity, and loss
below $2\cdot10^{-11}$. Use the two-term reciprocal with
absolute coordinate error at most $2^{-19}$ beyond its
truncation. Count every pair from the same integral pool
passing this stronger guarantee, then reprice the full
paired operation. Test the integral recurrence at reduced
lengths with target-size radix coefficients on the stated
timing input, including a wrong-sign control, two field
projections, and exact scalar powers. Do not infer device
times from these comparisons.

### Follow-up after the first sufficient bound

The triangle inequality on three shifted outputs qualifies
32,194 pairs. Test a joint tail using independent groups
with indices equal modulo $j$ in both planes. Retain the
16-bit midpoint accuracy and the same per-attempt budget.
Use the sum of squares of the three weights for the variance,
their absolute sum for the range, and explicitly charge every
shared endpoint and ambiguous draw. Check the decomposition
against direct integer convolution at small lengths, then
recount on the same mask. Keep the union of sufficient
criteria if neither contains the other.

### Refinement before the last count

The joint bound admitted 92,797 pairs and 93,202 in
union with the separate test. A nonfixed group appears
to split by plane XOR quarter parity. Check both classes
and every shared edge on the small replay. If they split,
halve the Bernstein summand bound and remove products on
disjoint edges from the variance estimate. Repeat the
count on the identical sign mask. Also compare the
paired radix matrix with two individual ones under signed
permutations, including its reciprocal numerator and
both square evaluations over each transform field at
short lengths.

### Gaussian comparison

At 7,959 the split variance bound gives 111,158 pairs.
Test a simpler joint exponential moment of the original
eight-by-eight block. Charge each ambiguous input once
by comparing the maximum to the average of its two possible
choices. Then apply Hoeffding's lemma separately on both
sides. An analytic pilot gives width 7,695 at argument .0144.
Verify the nearest two thresholds by interval arithmetic,
check containment of earlier sufficient sets and recount
the same candidates. Use an independent integer census.

## Result

A power shared modulo the product lost all 24 CPU comparisons.
Both signs can instead stay in one quadratic ring through the
whole Euler test. Changing the second coordinate gives a
rigorous sufficient range on **125,683 surviving pairs**,
including 101,467 that fail a necessary condition for the
original representation. The new encoding still needs two
nonlinear outputs per split scalar position. In the optimistic
scenario using these pairs alone as a supplement, the
combined operation must cost at most 1.90095 single jobs
to save 1% overall. No device saving has been established.

## How long can the common power run?

Use the [previous notation](gfn_family_four_dual_norm.md#the-integer-and-its-progression).
Write $m=2^{22}$, $\alpha=x+y\sqrt2$, $r=\alpha$ in the
positive embedding, $v=|x-y\sqrt2|$, $H=rv$, $K=H^m$ and
$t=\sigma(r^m-v^m)/\sqrt2$. For each sign,

$$
E=(P-1)/2=K^2/2+t(1-K)+t^2 .
$$

On the spectral grid, $r<951426$, $H\ge833544587590$,
$v\ge v_0=\lfloor833544587590/951426\rfloor$.
The displacement from $K^2/2$ divided by that center is
less than $2v_0^{-m}$. Set
$h=\lfloor m\log_2 v_0\rfloor-3=82,798,645$.
At a given H the exponents all have length L, as checked
below. Set $k=L-h$, take the smallest E in that group
and put $a=\lfloor E/2^k\rfloor$ for that minimum.
The whole span is below $2^k$, so each exponent is
$a2^k+b$ with $0\le b<2^{k+1}$. Share the power at a,
then allow a single extra tripling before k ordinary
steps per member. This handles a carry across the chosen
boundary. It gives at least 24.8502% of the steps as a
common instruction sequence.

### What can differ across groups?

For each of 492,369 distinct H truncate the fractional
part of $2m\log_2H$ to 64 bits using Arb. The smallest
distance to an endpoint is 3,455,487,773,426 ticks and
the minimum circular gap is 40,177,556 ticks. The
perturbation in $\log_2 E$ is below a tick, fixing
$L=\lfloor2m\log_2 H\rfloor$. Two normalized mantissas
with l identical initial bits differ on the log scale by
less than $2^{1-l}/.69$. Allowing three ticks for both
perturbations and truncation gives **at most 40 common
leading bits** between distinct heights.

At fixed H, two different positive r differ by at least
$1/(2\cdot951426)$ because their difference has nonzero
integral norm. For equal signs differentiate
$(r^m-(H/r)^m)/\sqrt2$ at $r\ge\sqrt H$. For opposite
signs use $r-v\ge2$ and the same derivative from
$\sqrt H$. In either case $|t_1-t_2|>\sqrt K/2^{20}$.
The exponent separation is therefore greater than
$K^{3/2}/2^{21}$ since $|1-K+t_1+t_2|>K/2$.
Equal binary prefixes give a gap below $2^{L-l}$.
As $2^L\le K^2$, this bounds l by
$(\log_2 K)/2+22$ and its fraction of the $L-1$ steps
by .250001. The bound concerns ordinary literal prefixes.
The construction with a final tripling uses a bounded edit.

| Grid | Signed entries | Complete pairs | Isolated signs | H groups | Largest group |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full spectral | 1,001,974 | 500,987 | 0 | 492,369 | 6 |
| Spectral at 36 bits | 712,997 | 251,768 | 209,461 | 453,945 | 4 |
| Integral at 36 bits | 522,062 | 184,305 | 153,452 | 333,801 | 4 |
| S necessary, pairs only | 48,432 | 24,216 | 0 | 24,094 | 4 |
| T sufficient, pairs only | 251,366 | 125,683 | 0 | 124,773 | 4 |

### Product-modulus measurement

One power modulo $P_-P_+$ projects to the two required
powers even when there is a common divisor. The
[replay](gfn_family_four_paired_power.py) compared this
method against two individual GMP powers on the identical
head. The continued powers all matched direct evaluation.
Times are medians per pair on one M4 thread. Each of the
six samples included 64, 8, 1 or 1 repetitions respectively.

| Exponent bits | Head bits | Direct CPU ms | Joint CPU ms | Direct wall ms | Joint wall ms | CPU cost ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,268 | 312 | .170594 | .318984 | .170596 | .319702 | 1.870 |
| 2,536 | 628 | 1.243125 | 2.071687 | 1.246690 | 2.075219 | 1.667 |
| 5,073 | 1,260 | 8.023500 | 12.023000 | 8.043167 | 12.061104 | 1.498 |
| 10,146 | 2,523 | 47.889000 | 72.202500 | 47.985438 | 72.307271 | 1.508 |

The larger operand outweighed the shared instructions
at all four lengths. Retire this implementation.

## Keeping the signs together

Let $j=m/8$, $n=4j$, $J^n=-1$, $W=J^j-J^{3j}$, so
$W^2=2$. Start with $S^2=2$ and $\Delta=\alpha^8=A+BS$.
Further imposing $J=\Delta$ gives the quotient by
$\alpha^{4m}+1$ over the real quadratic integers. It has
odd order $P_-P_+$, so 2 and W are units. The factors
$S-W,S+W$ multiply to zero and are comaximal. In the
minus sign quotient $S=W$, in the plus quotient $S=-W$.
Indeed $J^j=X=\alpha^m$, and $W=X+X^{-1}$ there.
Each component has generator $X^2+\sigma SX+1$.

For a generator $u+vS$ of norm P the equality check on
$c+dS$ is divisibility by P of both $uc-2vd$ and
$ud-vc$. The characteristic is $P/\gcd(u,v)$, using odd P.
At a prime the projection is ordinary modular arithmetic.
A failed projected Euler identity excludes a prime.
Any apparent success still needs the independent integer
and [point checks](gfn_family_four_dual_norm.md#certificate).

### Two choices of basis

Squaring $u+vS$ gives $a=u^2+2v^2$, $b=2uv$ as plane
coefficients, using negacyclic convolution. Both Euler
exponents are even. Use base −3, so the endpoints are
identical to base 3. With different bits, set
$d=b_- - b_+$ for the two requested bits. Multiplication
by $-1-dSW$ gives

$$
(-a-2dWb,\;-b-dWa).
$$

For equal bits take 1 or −3. A mixed integral multiplier
in this basis needs at least three monomials even if
either lane can additionally use any signed rotation.
Indeed for outputs $3U,V$ with signed monomials U,V,
the constant plane is $(3U+V)/2$. Integrality forces
the same index. In the S plane $(3U-V)/(2W)$ is integral
only for opposite signs, giving two monomials because
$2/W=W$. Thus the formula attains the bound.

Now use $T=S/W$. Equivalently start with $T^2=1$ and
$\Delta=A+BWT$. The new quotient has odd order as
$J-\Delta$ is a unit modulo 2, and substitution gives
the inverse map $S=WT$. Square to $a=u^2+v^2$, $b=2uv$.
Use ordinary 3. The multiplier is
$1+b_-+b_++(b_--b_+)T$. On a mixed step two monomials
suffice, and one would force equal magnitudes. A and B
act across three terms in each carry row instead of two.

The base −3 replay checked 12,406 intermediate projections,
42 endpoints and 2,404 switched-bit faults, including five
noncyclic sign quotients. The independent pilot reproduced
the first 3,392 projections in .22 CPU / .22 wall seconds.
Using T and target-size radix coefficients, the replay
verified 8,876 projections, six full endpoints and 1,673
switched-bit faults. The checks used reduced lengths.

### The cost still present in each square

Over a splitting field of odd characteristic the square in
either basis decomposes into $2n$ scalar squares. The output
quadratics are independent, as evaluation at each standard
basis vector shows. Any ordinary straight-line program
starting with affine forms needs at least $2n$ nonlinear
scalar products, since a product adds at most one function
to the linear span. This also applies to two generic
individual inputs. It leaves fixed-trajectory tricks and
linear transform costs open.

For T, swap the planes at positions in the odd quarters.
Multiplication by W takes each quarter to its two
opposite-parity neighbors, so this permutation turns WT
into two copies of W. Alternating quarter signs conjugate
W to $-W$. Thus both the paired radix and the numerator
of its reciprocal are signed permutations of the individual
operators. A predecessor shift can switch lanes at quarter
boundaries. The short replay checked 2,688 entries of
these actions and 616 split square evaluations on all
eleven fields. A saving would have to come from actual
scheduling, data movement or structure specific to the
trajectory.

## How many pairs fit the carry?

Let Q be the product of the eleven fields, $R=A+2B$,
$c=A^2+2B^2$, $d=2AB$. Use the integral grid with
$5450R^2\le Q$. Assume correct parity for each raw square
coefficient. This gives a centered interval of period
$2Q$. Parity follows from the input diagonals in
characteristic two. For every replayed digit vector the
second raw plane is even.

### A necessary bound for S

Take a checkpoint with every digit $\Delta(1+S)/2$,
integral since A and B are even. The same redraw as in
the [scalar lower bound](gfn_family_four_guard.md)
leaves ideal digits $\Delta(\epsilon_i+S\eta_i)/2$
plus a shifted predecessor of magnitude at most one
in each coordinate. All signs are independent and fair.
In the constant plane the normalized perturbation after
squaring is below $n(3R+3)/c<2^{-100}$.

Let $l=n/2$. For output k group distinct indices
adding to k modulo n, retaining wrap signs. Let U and
V denote the sums of the products of signs in each
plane over these unordered pairs. Each is a sum of l
or $l-1$ independent fair signs. At even k the two
self terms in each plane cancel. The ideal constant
output divided by c is $(U+2V)/2$ plus a cross term.
Flipping the entire first plane preserves the first
part and reverses the cross term at all positions.
The probability of exceeding a threshold anywhere is
at least half the probability for the first part alone.

For each of the two independent matchings use the
[pairwise cycle argument](gfn_family_four_guard.md#probability-of-exceeding-the-guard-anywhere)
at arguments t and $2t$ respectively. At $t=h/(5l)$
the probability of two distinct positions both having
$|U+2V|\ge h$ is at most

$$
4\exp(-2th+5lt^2+17lt^4/2).
$$

The replay sums downward-rounded dyadic masses over
$U+2V\ge h$, multiplying by l for each parity. The
other tail cancels the flip debit of one half. Subtract
half the sum of the pair bounds. At $h=19461$ this
gives **at least $2.00420835\cdot10^{-11}$** on one
state, after the pair debit below $1.87\cdot10^{-19}$.
Thus the required test $Q>(9730.5-2^{-100})c$ admits
at most **24,216** of the integral pairs. This uses
the general checkpoint contract and centered recovery.
An adaptive decoder or a different input contract
requires its own analysis.

### A sufficient bound for T

At a fixed initial residue, use one independent uniform
16-bit midpoint per coordinate. Reuse the same table
within an attempt of at most $2^{20}+683$ states. For
each uncarried product x after multiplication by its bit
multiplier, set

$$
z=\lfloor\Delta^{-1}x+\Delta^{-2}Jx+U+e\rfloor,\qquad
y=x-(\Delta-J)z .
$$

Here $|e_i|\le2^{-19}$ and the output is exact given z.
If raw coefficients are below $.995Q$, then
$\|x\|_\infty\le3Q$ in either mixed or equal steps.
The reciprocal is $(A-BWT)/H^8$. Its norm is bounded by
$L=R/H^8$. The omitted series is bounded by
$3QL^3/(1-L)<2^{-100}$. Total error is below half the
midpoint spacing. Initial input 1 admits the same redraw.

For a fixed true trajectory the fractional coordinates of
$(\Delta-J)^{-1}x$ at each step are fixed independently of
the table. Changing x within its residue class changes
that vector by integers. Thus for each state we can bound
a hypothetical first failure by considering all choices at
ambiguous draws, then sum probabilities across states.
No independence in time is required.

Write $Y$ for the fractional coordinate minus its rounded
integer, so $y=(\Delta-J)Y$. Each ideal variable takes two
values one unit apart with $|E Y|\le p/2$, $E Y^2\le
1/4+p^2/4$ at $p=2^{-16}$. The only possible departures
arise for at most one midpoint per coordinate. Even then
the same two values cover all choices. All satisfy
$|Y|\le1$. Replacing the square by its leading part
$\Delta^2Y^2$ costs at most $n(4R+2)$ per coefficient.
The leading multiplier is $c+dWT$.

### Joint exponential moment

Normalize the three shifted weights $c,d,-d$ by
$D=\sqrt{c^2+2d^2}$. For each chosen output group the
indices by their residues modulo j. Reflection at the
target k sends residue a to $k-a\bmod j$. At most two
groups are fixed, costing at most $16\sqrt3$ in total.
Each other orbit pairs two independent eight-coordinate
vectors (two planes, four quarters). Its contribution is
$x^\top F y$ where F is a sum of three signed permutation
matrices with disjoint supports, weighted by the normalized
weights and doubled. Hence

$$
\|F\|_F^2=32,\qquad
\max(\|F\|_1,\|F\|_\infty)\le K_*=2\sqrt3 .
$$

There are at most $n/8$ such independent orbits. One
ambiguous vertex choice changes the bilinear form by at
most $K_*$. At moment argument t, the larger of the two
exponentials is at most $B_*=2/(1+\exp(-tK_*))$ times
their average. Replacing maxima by averages sequentially
charges a factor $B_*$ for each ambiguous coordinate.
Tilt each independent draw by that factor on its own
ambiguity event and choose the two alternatives fairly
there. Normalization costs at most $2np(B_*-1)$ in the
log moment. The new mean magnitude is at most $pB_*$,
by adding at most $p/2$ for averaging and $p(B_*-1)$
for reweighting to the original $p/2$.

Condition on y. Hoeffding's lemma for variables in a
unit interval bounds the moment by replacing x with
independent Gaussians of the same means and variance
$1/4$. Condition on the Gaussian x to do the same for y.
With $C$ the symmetric block matrix having F and its
transpose off diagonal, the Gaussian log moment is

$$
-\tfrac12\log\det(I-tC/4)+
\tfrac t2\mu^\top C(I-tC/4)^{-1}\mu .
$$

Use the paired eigenvalues of C, $\sum s_i(F)^2=32$,
$\|C\|_2\le K_*$ and $\|\mu\|^2\le16(pB_*)^2$ to
bound this by

$$
G(t)=\frac{t^2}{1-3t^2/4}
+\frac{8K_* t(pB_*)^2}{1-tK_*/4}.
$$

For a normalized threshold h the total loss bound is

$$
4n(2^{20}+683)\exp\{t(16\sqrt3-h)+2np(B_*-1)+(n/8)G(t)\}.
$$

At $t=.0144$ the crossing is 7694.64730664. With
$h=7695$ the upper bound is $1.989869\cdot10^{-11}$.
The sufficient test is therefore

$$
7695D+n(4R+2)<.995Q .
$$

It admits **125,683** pairs. An independent 64-digit
decimal evaluation reproduced the threshold. A separate
enumeration using intervals in the second coordinate and
a separate 36-bit screen gave the same count in 3.21 CPU /
3.26 wall seconds, peak RSS 113,164,288 bytes.

### Intermediate bounds and controls

The replay also evaluates the following Bernstein bounds.
The threshold is the first passing integer for that bound.
Use both signs of both output planes throughout.

| Treatment | Threshold | Scale | Sufficient pairs |
| --- | ---: | --- | ---: |
| Separate shifted outputs | 7,854 | $c+2d$ | 32,194 |
| Three matchings jointly | 8,258 | D | 92,797 |
| Split matchings | 7,959 | D | 111,158 |
| Gaussian comparison | 7,695 | D | 125,683 |

For separate outputs before shifting, there are at most n
disjoint products counted twice and at most four diagonals.
Maximize each signed product over its possible roundings.
The mean is at most $p^2/4+4p$, the second moment at most
$(1/4+p^2/4)^2+2p$ by the union bound on ambiguity. Call
these bounds $a_0,b_0$. Subtract $4+2na_0$ from the
threshold and use variance $4nb_0$ and centered range
$2(1+a_0)$.

For the two joint Bernstein rows let $e=p(1+p)+p^2$.
This bounds mean absolute change in one product by
expansion in the two perturbations, using
$E|Y|\le(1+p)/2$. Use $a_1=p^2/4+e$,
$b_1=(1/4+p^2/4)^2+2e$ and cross moment
$b_2=p^2/4+2e$ since distinct edges share at most one
vertex. Subtract $16\sqrt3+2n\sqrt3 a_1$. For an
orbit before doubling the squared weights sum to 8.
The sum of absolute ordered cross weights is at most
$192-8=184$. Thus use variance
$4(n/8)(8b_1+184b_2)$ and range $16\sqrt3(1+a_1)$.

The graph splits by plane XOR quarter parity. For the
right endpoint this bit differs by a fixed bit depending
on the target and the two residues. Each component has
twelve edges, so halve the range. Disjoint edges have
independent local maxima. Adjacent ordered cross weights
sum in absolute value to at most $2\cdot8(3-1)=32$ by
row and column sums. Use $32(b_2+a_1^2)$ in place of
$184b_2$. The structural checks matched 248 direct outputs
with 248 fixed and 1,240 paired orbits. All pairs in the
earlier sufficient sets passed the last test.

## Price at matched gross odds

Adopt the [previous scenario](gfn_family_four_dual_norm.md#matched-gross-odds).
Use $J_0=1540626$ jobs, an 85 to 86 change in log rate
units and equal single-job prices. Give every 36-bit
survivor free passage through all later screens. If b
new jobs enter, the job count falls by $\lfloor b/85\rfloor$.
For k complete pairs let g be the cost of shared work
in units of the corresponding single-job work. At fraction
f shared the further saving is $(2-g)kf$ jobs. Use
$f=.250001$ for the optimistic literal head and $f=1$
for a coupled full test. For a 1% saving this requires

$$
g\le2-\frac{.01J_0-\lfloor b/85\rfloor}{kf}.
$$

| Scenario | New jobs | Pairs | Head cost limit | Full cost limit | Saving if head costs one |
| --- | ---: | ---: | ---: | ---: | ---: |
| Spectral ceiling | 712,997 | 251,768 | 1.88850 | 1.97212 | 4.6300% |
| Integral ceiling | 522,062 | 184,305 | 1.79892 | 1.94973 | 3.3894% |
| Integral with S necessary | 522,062 | 24,216 | .46957 | 1.61739 | .7916% |
| Integral with T sufficient | 522,062 | 125,683 | 1.70512 | 1.92628 | 2.4381% |
| T sufficient pairs alone | 251,366 | 125,683 | 1.60379 | 1.90095 | 2.2314% |

Charging one lane per distinct H with the same fraction
would give at most 4.7482% on the spectral ceiling and
3.4536% on the integral one. The extra gain from grouping
different pairs at one height is small. The S and T rows
with 522,062 jobs assume all unpaired work has an individual
implementation at the reference cost. The last row removes
that grant for other new jobs. The final target there is
4.95% cheaper per pair than two ordinary jobs.

The paired computation currently has a precision argument
and reduced correctness checks. Actual terminal yield,
pair retention, transforms, carry, screening, retries,
proof and independent replay still need joint pricing.
Keep **93,490.705158 conditional T4-years** at modeled
delivery .500089126765061. The next meaningful comparison
is a matched pair of independent sign kernels versus the
T representation including all movement and conversions.
The [campaign rank result](gfn_family_four_seed_rank.md)
limits the separate opportunity to reuse more screening
powers on the current grid.

## Reproduction

Use the [one-thread host prefix](gfn_family_four_flags.md#reproduction).
All inputs are regenerated.

~~~sh
probe gfn_family_four_paired_power.py
~~~

The full replay used 7.17 CPU / 7.23 wall seconds on a
low-priority M4 thread, peak RSS 187,088,896 bytes.
Pilots and independent checks extra. No GPU or cloud job.
