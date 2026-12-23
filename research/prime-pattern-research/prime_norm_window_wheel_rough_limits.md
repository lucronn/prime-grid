# What the complete rough mask can predict

## Protocol · December 20, 2026

Use the [long independent draws](prime_norm_window_wheel_buchstab.md)
at 192 and 256 panels, 43,690 and 32,768 ranks
respectively, \(2^{25}\) wheel, no extra exclusions,
up to eight nominations, every previous physical
charge and the same directed prime rates. Try to
prove a necessary cutoff at equal odds **even with
free complete rough masks**. For these ceilings grant
all eight attempts, perfect tests and zero execution
loss. Do not use a lower probability certificate
as an upper bound.

* On \(10381026\le b\le18000000\) test the lower
  rough rate \(.559(H+1)p_-/(b-1)\). Use inner
  smoothing, weight by the log after principal
  extraction and compare the reciprocal simplex
  from below. A separate analytic review suggested
  using the chord on \([2,2.5]\) to prove
  \(B(u)\ge.5593u\) after three. Include all
  repetitions, the endpoint cost and the two slope
  orientations.
* For a fixed panel order and fixed rank order,
  take the first qualifying rank in each nonempty
  panel, continuing on failed proof until quota.
  Bound hit probability from below by Bonferroni,
  clean outcome from above by prime supply and
  propagate the stopping recurrence. Test whether
  a samplewise monotonicity argument excludes all
  smaller cutoffs as well. Admit different orders
  in different panels and mixtures independent of
  the draws.
* For arbitrary adaptive nominations using the
  complete vector of masks and earlier binary proof
  outcomes, grant every prime in panels with at
  least two hits for free. Bound the conditional prime
  rate at each remaining singleton using only its
  own panel. Price using up to eight of these
  singletons even after arbitrary failures. Test
  an improvement crediting the finite number of
  available singletons. Prove the direction of
  each inequality. Compare with one fixed cutoff
  per schedule. A conclusion for a richer input
  requires a separate argument.
* Check the adjacent .50 crossings and the analytic
  range over which the ceilings are increasing. Use
  exact small ternary panels up to length four,
  independent replicas and an intentional shared
  variable. Test singletons at both ends, multiple
  primes, one rough composite followed by a prime,
  order changes and a policy that skips a panel
  based on its mask. Test a false independence
  assumption. Check the delay argument independently
  with monotone integral bounds. Single low-priority
  M4 thread, no holdouts or production inputs.

### Finite-count refinement before the first replay

Let \(d\) bound one panel's chance of containing
a prime in a multiple-hit outcome and \(h\) bound
its expected hits. For an actual multi-prime-event
probability \(d'\le d\) allow singleton mass up
to \(h-2d'\). Grant a prime on any such multi-hit
event. If the singleton success ceiling \(\rho<1/2\),
test whether moving \(d'\) up to \(d\) is worst.
Conditional on no such event, use
\({\rm Binomial}(g,(h-2d)/(1-d))\) for the
pessimistic available count. Compare to giving all
eight singletons for free. For a whole interval
of bit lengths combine the largest allowed \(d,h\)
at its lower end with the largest \(\rho\) at its
upper end. Subdivide when this bound fails. Require
contiguous coverage from 10,381,026 through the
last rejected cutoff even if the joint function has
an interior extremum. Independently check with a
short recurrence on the failure probability.

## Result

For 256 independent panels and at most eight
attempts, taking the first qualifying position per
nonempty panel in any fixed order requires a cutoff
of **at least 15,116,463 bits** for .50 under
Dirichlet GRH. This holds even with free acquisition,
perfect proof tests and zero execution loss. The
[priced sufficient cutoff](prime_norm_window_wheel_buchstab.md)
on the same draws is 17,040,602 bits conditional on
timely acquisition. Closing that entire gap could
save at most 11.30% of the bit length for this rule.

Even a selector given every roughness flag and all
earlier binary proof outcomes, with arbitrary adaptive
choices, stays below .50 from 10,381,026 through
13,074,520 bits on those panels with the
[prime-mass refinement](#prime-mass-shared-by-both-classes). This second
calculation requires a fixed cutoff in the stated
range. A selector may exploit a disappearing
composite to change its decisions in either direction,
so this interval has a genuine lower endpoint.

### Lower density with repeated prime factors

Keep \(H=332192808,\ X=2^H,\ z=2^b\), the
[long panel law](prime_norm_window_wheel_buchstab.md)
and its \(p_-,p_+\). Set \(u=(H+1)/(b-1)\) for
\(10381026\le b\le18000000\). On every interval
used for the marginal and mixed rates the **actual**
rough rate is between
\[
      A=.559u p_-,\qquad B=.568u p_+ + 2^{-1000}.
\]
For the upper bound add the error for a prime
square above \(z\) using \(1/z+2^{r+1}/R\), even
on the shorter slope interval. For the lower
bound use the same ordered products with weights
\(1/k!\) through 32. At a rough label with prime
multiplicities \(e_p\), all orderings total at
most \(1/\prod e_p!\le1\). This permits a lower
bound without subtracting any repetition.

Replace the two outer weights by inner ones. The
prime band in logarithmic coordinates rises linearly
from zero at \(z\) to one at \(2z\), stays one through
\(2X\) and decreases to zero at \(4X\). Give products
weight zero outside the label window and one except
for the two inner ramps of length \(\ell 2^{-70}\)
in units of \(X\). The same transform bounds hold
and the nonprincipal normalized error is below
\(2^{-1000}\).

On the principal term multiply by
\(\log(\text{product})/\log(2X)\), which is at most
one. Free one log-weighted prime and restrict the
other primes to \([2z,2X]\), with product
\(d\le X/(4z)\). The freed prime then lies inside
the full-height band on the inner interval and its
log sum is at least \((1-2^{-68})\ell X/d\) by
the same RH endpoint estimate. In coordinates
\(\log p/\log(2z)\) a sufficient simplex is
\(\sum t_i\le U-1,\ U=(H-1)/(b+1)\). Here
\(18<U<32\). The cumulative reciprocal prime
measure is at least \((\log t-\eta)_+\) on the
needed range, \(\eta=10^{-10}\). This is the
measure \(dt/t\) starting at \(e^\eta\). Use
decreasing sections of the simplex and scale by
\(e^\eta\). Thus the remaining integral including
the factorials is at least
\[
        \mathcal B(1+(U-1)e^{-\eta}),
\]
where \(\mathcal B\) is the reciprocal simplex
function called \(B\) in the preceding study.
Every nonzero term is included at this \(U\).

A direct lower line suffices. Set \(c=.5593\) and
\(\omega(v)=\mathcal B(v)/v\). For \(2\le v\le3\)
we have \(\omega(v)=(1+\log(v-1))/v\).
Its derivative has numerator \(1/(v-1)-\log(v-1)\)
over \(v^2\). The numerator is decreasing and
positive through 2.5. Hence \(\omega\) is concave
through 2.5, then has its minimum on \([2.5,3]\)
at an endpoint. Both endpoint values exceed \(c\).
On \([2,2.5]\) use the chord from .5 to \(c\).
Consequently
\[
  \int_2^3(c-\omega(v))_+\,dv\le(c-.5)/4
        <1+\log 2-3c .
\]
Since \((\mathcal B(v)-cv)'=\omega(v-1)-c\),
the surplus at three covers the entire possible
deficit through four. Interval induction gives
\(\mathcal B(v)\ge cv\) for all \(v\ge3\).
The inner argument exceeds \(Ue^{-\eta}\) and
\(U/u>.99999979\). Thus the factor after endpoint
costs exceeds .55901 before the nonprincipal error.
Use the lower wheel constant with divisor \(\log(2X)\)
to obtain \(A\). A separate analytic derivation
checked the chord, scaling and repeated-prime weights.

### Fixed panel and rank order

Write \(g\) for the panel count, \(l=\lfloor2^{23}/g\rfloor\),
\(\lambda=1+2^{-59}\). The joint probability of
two rough ranks is at most \(\lambda B^2\).
The joint probability of a prime at one specified
rank and a rough hit at another is at most
\(\lambda p_+B\). Both follow by translating the
earlier lift, enlarging the intercept interval and
keeping all uniform slopes, as in the forward proof.
Bonferroni gives a chance of nonempty panel at least
\[
          h_0=l A-\binom l2\lambda B^2.
\]
The probability its first rough rank is prime is
at most \(s_0=lp_+\), by the union bound on all
primes. The [stopping recursion](prime_norm_window_wheel_buchstab.md)
increases with clean probability and decreases
with any-hit probability. Substitution of \(s_0,h_0\)
gives an upper bound, even for different predetermined
rank permutations on different panels. A mixture
independent of panel outcomes obeys the same bound.

Increasing the cutoff removes only composites.
A clean first hit persists. A miss stays a miss.
An unsuccessful nomination can become a miss or
a success. Hence the event of winning within
eight attempts is increasing on every realization
for this fixed rule. This extends each rejection
down to every smaller nonnegative cutoff including
those outside the density calculation. If a separate
order was chosen in advance at another cutoff, hold
that order fixed while applying the same argument.
It also covers a within-panel order whose only
observations before the first hit are preceding
misses. The order on the all-miss path is fixed.

### Complete masks and adaptive nominations

Now grant the exact subset of qualifying indices
in **every** panel. Allow any eight guesses with
the masks and earlier yes/no outcomes, using private
randomness independent of the draws. Actual label
digits, seeds, partial test residues, witness values
and additional arithmetic features supply different
information. For a singleton at rank \(i\), the
probability of precisely that mask is at least
\(A-(l-1)\lambda B^2\). Thus its conditional prime
probability is at most
\[
       \rho=\frac{p_+}{A-(l-1)\lambda B^2}.
\]
Grant instant success whenever any panel has both
a prime and another hit. Its per-panel probability
is at most \(d=l(l-1)\lambda p_+B\). This avoids
any posterior assumption about rare multi-hit masks.

Condition on all masks and on the absence of this
free success. The conditioning is a product of
panel events, so singleton trials on different panels
remain independent, each with rate at most \(\rho\).
A repeat after a failure cannot succeed. For a
randomized policy fix its coins and use the list
along the all-failure path. With \(J\) singleton
panels the conditional failure probability is at
least \((1-\rho)^{\min(8,J)}\). Giving all eight
singleton trials regardless of availability yields
success at most \(1-(1-d)^g(1-\rho)^8\).

For a stronger calculation put \(h=lB\), an upper
bound on expected rough hits per panel. If the
actual multi-hit success probability is \(d'\),
the singleton probability \(a'\) is at most
\(h-2d'\). Freeze all other panel types with no
free success and \(j\) singletons. Relative to their
failure factor, averaging the last panel gives
\[
       1-d'-\rho a'\,1_{\{j<8\}} .
\]
It is smallest at \(a'=h-2d'\), then at \(d'=d\)
because \(2\rho<1\). Apply this replacement one
panel at a time. With \(J_*\) binomial with parameters
\(g,(h-2d)/(1-d)\) the resulting upper bound is
\[
       1-(1-d)^g E[(1-\rho)^{\min(8,J_*)}].
\]
This includes arbitrary skip decisions and nominations
on the whole vector of masks.

For interval checking, \(h,d\) decrease with \(b\).
The replay verifies \(A>2(l-1)\lambda B^2\) at
the low end. The ratio \(B^2/A\) decreases over
this range since \(B\) has the form \(c_1u+2^{-1000}\)
with \(c_1u>2^{-1000}\). Direct differentiation
therefore shows that \(h_0\) decreases with \(b\)
and \(\rho\) increases. Bound each subinterval
using \(h,d\) on its left and \(\rho\) on its right.
The same one-panel calculation justifies simultaneous
upper caps, even when the extrema occur at different
cutoffs. Subdivide until the enclosure excludes
the whole subinterval or a single integer remains.
Use 65 decimal digits, adding \(10^{-35}\) to each
upper bound. No extrapolation from a few sampled
bit lengths enters these exclusions.

### Boundaries and controls

Each row reports the last rejected exponent in
the contiguous range and the ceiling there and
one bit later. A ceiling above .50 grants no
positive discovery probability guarantee.

| Panels | Policy | Last rejected | Ceiling | Next ceiling |
|---:|---|---:|---:|---:|
| 192 | Eight singleton chances supplied | 11,943,418 | .499999991396 | .500000009976 |
| 192 | Finite complete masks | 11,952,163 | .499999988465 | .500000006867 |
| 192 | Fixed order | 14,960,444 | .499999991310 | .500000012908 |
| 256 | Eight singleton chances supplied | 12,975,773 | .499999982531 | .500000002932 |
| 256 | Finite complete masks | 12,999,624 | .499999990630 | .500000010596 |
| 256 | Fixed order | 15,116,462 | .499999985853 | .500000007413 |

At 192 panels the fixed-order sufficient bit length
is 17,187,220. The fixed-order ceiling leaves
at most 12.96% possible savings in this bit length.
For the complete masks, a strategy that takes only
singletons can first see two composites in one
panel and a prime alone in the next. Removing just
one composite spends its only try too early. Thus
the extension to all smaller cutoffs by pointwise
monotonicity is specific to the stated fixed rule.

The [replay](prime_norm_window_wheel_rough_limits.py)
checked 120 ternary panels, 32,478 subset and order
tests, 2,500 quota paths and 26 finite probability
laws. It compared the binomial expression to a
failure recursion on the endpoints and both
adjacent integers in every row. Opposite prime
outcomes on two singleton panels give certainty
with two attempts, versus .75 under independence.
The diagnostic delay integral lower envelope at
mesh \(1/1024\) exceeded .56054 from 3 through 33.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_rough_limits.py
~~~

One low-priority M4 run used .06 CPU and .07 wall
seconds, peak RSS 20,987,904 bytes. No GPU, cloud,
production labels or training. For a physical
comparison retain the [prior calendar](prime_norm_window_wheel_buchstab.md)
including 75 reserve days, 9,400 setup seconds per
panel, .0010003 seconds per original slot, one CPU
second per attempt, eight full primary powers and
independent verification of the first success.
This leaves 1,155,987.73 seconds on 192 panels and
554,387.73 on 256. The upper bounds already give
the reader free answers. A timing claim still
requires computing the masks or a more informative
signal cheaply enough.

### Extra test after the first independent check

The independent 58-digit computation reproduced
all six boundaries and both adjacent failures
using a direct sum of the first eight binomial
probabilities and a greedy interval cover. It used
.04 CPU and .06 wall seconds, peak RSS 16,580,608
bytes. The reviewer proposed a stronger finite cap.
A prime granted on a multi-hit event already consumes
at least one prime from the per-panel mean.
Independently randomize each singleton posterior
to zero or the upper endpoint \(\rho\) with its
mean fixed, then reveal the randomization. Test
whether the positive singleton mass can now be
bounded by \((lp_+-d')/\rho\), using the same
ordered interval search, with \(d'\) the actual
multi-hit success probability. Require exact
convexity checks for three different singleton
rates, a quota of two and every ordered triple
of rates in \(\{0,1/8,2/8,3/8\}\). Recheck the
quota recurrence and report the improvement
against both finite-mask boundaries.

### Prime mass shared by both classes

For an exact singleton mask let its prime probability
be \(r_i\le\rho\). Reveal an extra binary mark that is
always set at a prime and, at a composite, is set
independently with probability
\[
          \frac{r_i/\rho-r_i}{1-r_i}.
\]
This lies in \([0,1]\), has unconditional marking
probability \(r_i/\rho\) given the singleton mask,
and gives posterior \(\rho\) on a marked singleton
and zero on an unmarked one. The expanded predictor
can always ignore the mark, so this is an upper
bound. Equivalently the best quota-limited success
is a maximum over position subsets of functions
affine in each posterior separately. The endpoint
mixture raises that maximum in expectation.

The total marked singleton probability per panel
is at most
\[
    a_*=\min\left(h-2d',\,\frac{lp_+-d'}{\rho}\right).
\]
Indeed the second term subtracts the expected
prime mass already granted for free. With fewer
than eight other singleton opportunities the
conditional failure multiplier \(1-d'-\rho a_*\)
now has slopes \(2\rho-1\) and zero, both
nonpositive. Otherwise the slope stays at minus
one. Thus set \(d'=d\), substitute \(a_*/(1-d)\)
in the binomial calculation and use the upper
\(\rho\) of each interval **to define the mark**
before bounding \(d,h\).

This extends the 192-panel exclusion by 71,537
bits to **12,023,700**, with adjacent ceilings
.499999987871 and .500000005491 rounded up.
At 256 the extension is 74,896 bits to **13,074,520**,
with ceilings .499999994687 and .500000013823.
The intervals required 16 and 14 pieces. The
independent alternative calculation obtained the
same boundaries in nine and eight pieces. The
replay matched all 64 posterior triples, with
20 strict improvements for the revealed mark.
The added parent run used .10 CPU and .17 wall
seconds, peak 20,873,216 bytes. The extra independent
check used .06 CPU and .09 wall seconds, peak
16,744,448 bytes.




