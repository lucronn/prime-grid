# Fitting a field value after summing every slot

## What the approximation has to reproduce

Use the [registered progression and controls](prime_scalar_intervals.md).
At a smaller coordinate \(n\), all slots active in the ranges below,
define the two endpoint values in characteristic two by
\[
 C_e(n)=\sum_{0\le i<l} T^i
             \left\lfloor\frac{A-e+is}{n}\right\rfloor,
 \qquad e=0,1,\quad T=\beta,\beta^3.
\]
Both roots have order \(l=2^{21}-1\).
On a contiguous interval, predict one endpoint by
\[
 B(n)+\sum_{i<l}T^i\lfloor a+b r+(c+d r)i\rfloor.             \tag{1}
\]
Here \(r\) is the coordinate or its rank after the \(ms\) unit
filter. The fixed additive field term \(B(n)\) may depend on the
slope and endpoint but is specified before the fresh anchor.
All four real parameters, interval cuts and exceptions may adapt
to the entire realization. Only the final field value has to agree.

For each endpoint and phase, with joint failure probability below
\(2^{-69090}\) on the four-read schedule, more than \(2^{69120}\)
disjoint short intervals each force **at least three cuts plus
exceptions in total** for fits in the original coordinate. In
filtered rank each forces at least one cut or six exceptions.
This is a bound on separate endpoint representations. Computing
the paired difference directly evades it.

## Many usable tuples for the actual sampling law

Let \(q=24,\ h=\prod_{p\le24}p\). Take the first \(2^{70000}\)
consecutive \(j\) such that
\(n_r=1+h(24j+r)\ge2^{3000000}\) for \(0\le r<24\). They
all lie below \(2^{3000001}\). Keep every tuple whose coordinates
avoid every prime through \(2^{100}\), so in particular they are
coprime to \(7m\). Within each tuple they are pairwise coprime.

For primes from 29 to \(2^{100}\) the excluded mass is
\(S=\sum 24/p <24\log(124/6)<73\) by the
[Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md).
The correction to \(-\log\prod(1-24/p)\) beyond \(S\) is at most
\[
 (29/10)24^2\sum_{k\ge0}(29+2k)^{-2}
 \le (29/10)24^2(29^{-2}+1/58)<31 .
\]
Thus the product \(D>2^{-151}\). Bonferroni orders 510 and 511
give density errors below \(2^{-511}\) and \(2^{-512}\) respectively,
and each endpoint count loses at most \(E=512\cdot2^{105\cdot511}\).
There are \(N>2^{69820}\) rough tuples. For each larger prime \(p\)
the number \(N_p\) containing a multiple of \(p\) satisfies
\[
 N_p\le24\big((2^{70000}/p+1)(D+2^{-511})+E\big)<2^{-94}N .
\]
Each extra progression is a unit progression at the small primes.
Also \(\sum N_p\le24\cdot30001 N<2^{20}N\).

For any distinct tuples, each individual coordinate shares with
the product of the other tuple a gcd below \(2^{24\cdot70005}\).
Indeed \(h\) is a unit and each of the 24 differences after
division by \(h\) is nonzero and smaller in magnitude than
\(2^{70005}\). On a joint period, condition on the residue modulo
the gcd of the two products. The remaining grids are independent
between tuples and between the coordinates of each tuple by CRT.
Each coordinate grid has spacing below \(2^{-1300000}\) in units
of its modulus. The [step-seven slope](prime_shared_scalar.md)
has \(2^{H/2+365}\) positions and the anchor has \(2^{H/2+400}\).
The pair period is below \(2^{48\cdot3000001}\) in either variable.
Replacing a whole-period probability by the actual progression
therefore costs less than \(2^{-1300000}\) in absolute error.

Use the narrow slope event
\[
          1/(4l)\le (s\bmod n)/n<9/(32l)
\]
at all 24 coordinates. Its continuous probability is
\(\theta=(32l)^{-24}>2^{-624}\), with \(\mu=N\theta>2^{69196}\).
For any predetermined subcollection of \(M\) tuples the mean count
differs from \(M\theta\) by at most \(M2^{-1200000}\), and variance
is below \(2M\theta\) for \(M>0\). This follows by the grid bound,
summing the individual errors and at most \(M^2\) pair errors,
with \(M\le2^{70000}\). Thus the probability of fewer than
\(\mu/2\) hits is at most \(8/\mu\), using the second moment about
\(\mu\) with the same upper bound.

Apply the subcollection bound at each \(p>2^{100}\). Except on
an event of probability at most \(2^{73}/\mu\), their hit counts
are simultaneously at most \(2^{-93}\mu+2^{-26}\mu\). Indeed
sum the variances divided by \((2^{-26}\mu)^2\) and use the
bound on \(\sum N_p\). Each realized \(s\) contains fewer than
\(2^{22}\) such distinct primes. Removing every tuple sharing
any of them costs less than \(\mu/8\). Retain more than
\(2^{69194}\) tuples of units at the fixed good slope.

## How many contracted words can one fit?

For fixed slope use the rectangle
\[
                  7/8\le ((A-e)\bmod n)/n<1
\]
in each of the 24 positions. Put \(b_n=s\bmod n\).
The progression wraps exactly once, first at
\(j=\lceil(n-((A-e)\bmod n))/b_n\rceil\), between 1 and \(l-1\).
The constant integer quotient vanishes under the phase sum, and
\[
 C_e(n)=\frac{(\lfloor s/n\rfloor\bmod 2)+1+T^j}{1+T}.
\]
Distinct wrap locations therefore give distinct values. Each atom
uses at most \(b_n\) consecutive residues. Conditional on the
rectangle, its probability is at most \(\alpha=2.26/l\), even
on the refined grids above. These 24 coordinates are independent
on a complete product or conditional grid.

On a consecutive subtuple of length \(m_0\), absorb the start and
spacing into (1) and number the entries from zero. Reduce \(a,b\)
modulo one since integer shifts independent of \(i\) vanish. Reduce
\(c,d\) modulo two. Partition the four ranges into widths
\(1/4,1/(4m_0),1/(4l),1/(4m_0l)\), using \(1024m_0^2l^2\)
boxes. Each argument varies by less than one on a box, so there
are at most \(m_0l\) integer-crossing hyperplanes. Their complement
has at most \(\sum_{k=0}^4\binom{m_0l}k<(m_0l)^4/16\) regions.
An arbitrarily small positive change of \(a\) realizes the floor
values on boundaries within the same half-open box. This gives
fewer than \(64m_0^6l^6\) output patterns.

For \(p\) pieces and \(t\) matching positions the union bound,
using the arithmetic-geometric mean on the piece sizes, is
\[
 \binom{23}{p-1}\binom{24}t
       \big(64(24/p)^6 l^6\big)^p\alpha^t .
\]
At \((p,t)=(1,10),(2,18),(3,24)\) these bounds are
\(4.311\cdot10^{-6},3.144\cdot10^{-9},4.427\cdot10^{-6}\),
rounded up. For a single fit in filtered rank, translate the
first rank to zero. The remaining ranks are below \(24h<2^{33}\).
With all parameters in \([0,2)\) there are fewer than
\(24\cdot2^{33}l(l+1)<2^{80}\) hyperplanes, hence fewer than
\(2^{320}\) patterns. Its chance of matching 19 positions is
below \(3.76\cdot10^{-13}\). These tests together cost less
than \(1/32\) of the rectangle. If none succeeds, zero, one
or two ordinary cuts require at least 15, seven or one exceptional
coordinates respectively. Each tuple has its own disjoint span.

## Combining the probabilities

At each retained tuple, all 24 rectangle conditions and failure
of the four pattern tests together have probability above
\(2^{-73}\). This event depends only on which suffix interval
or outside region each residue occupies. Each coordinate has at
most \(l+1\) such intervals. Replacing the continuous probability
by any conditional grid changes it by at most
\(24(l+1)2^{-1300000}\), by summing the interval errors.
This holds even if some intervals are cut at the rectangle edge.
The same two-tuple argument therefore gives a second moment about
the continuous mean \(\nu>2^{69121}\) below \(2\nu\), and fewer
than \(\nu/2\) successful obstructions cost at most \(8/\nu\).
Condition once per read on guard acceptance above .803 and union
over four reads, two endpoints and both phases. Include the earlier
slope failure only once. Total failure is below \(2^{-69090}\).

Across the **entire** short window from the first to last coordinate,
its length is below \(2^{70033}\). A low hit anywhere in this
window has probability below \(2^{-2929900}\) per read by summing
\(1/n+1/K\) over slots and conditioning on acceptance. Hence a
constant zero generally suffices there for the paired difference.
These separate endpoint obstructions give no cost for predicting
or evaluating that joint difference.

The [replay](prime_scalar_contracted.py) checked 9,468 strip cases
including 1,519 in the narrower strip, 752 atom bounds, 3,416
two-wrap counterexamples and 768 parameter-grid choices producing
528 distinct words summed over panels. It checked order at both
physical phases. [Commands and timing](prime_scalar_intervals.md).
