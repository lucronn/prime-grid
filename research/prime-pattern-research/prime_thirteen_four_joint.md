# How much could the entire grid add to zero-symbol screening?

## Protocol before the joint calculation · December 24, 2026

Give one candidate the [neighbor flags](prime_thirteen_four_images.md)
at **every** offset $0<|h|\le2^{29}$. This covers all differences
within the [original grid](prime_squares.md) of 536,838,145
consecutive numbers, even if the candidate changes position. Include
the spacing 30,030, either orientation and all overlapping strips.
Also give the rule complete information about center strikes at
primes responsible for [dyadic zeros](gfn_family_four_dyadic_cap.md).
Look for an advantage that appears only when combining these inputs.

Use the proposed 84.375-bit fourth-power screen. For any finite
extension, use the same primes for observations and for scoring
further screen survival. Within a single prescribed sign sequence
take independent coordinates, uniform within each sign. Also
consider uniform units. Compare to uniform selection at the same
expected fraction. Give all observations and selection for free.
Check the earlier illustrative fraction $1548532/4093353$, every
fraction at least 5%, and the cost of ignoring rare center strikes.
The fractions are examples for a single-row law. The 40-bit
inventory has yet to be screened to this depth.

Use exact rational bounds, including the infinite tail of the
variance sum. Compare to the existing wheel bound. Check a small
case independently by direct enumeration at $N=2$, with primes
97, 193 and 353, the offset $-2$ and a zero at $3^8+1$. Evaluate
all nonempty deterministic policies under each law and check
the conditional variance and joint bound. Pursue further ranking
experiments on this information only if the bound allows at least
0.1% improvement in modeled survival at the illustrative fraction.
Keep new primality outcomes and deeper candidate cuts sealed.

## Separate the exceptional primes

Let $P=(4z^4)^N+1$, $N=2^{21}$ and $A=8N$. The earlier
[order argument](gfn_family_four_dyadic_cap.md#which-events-are-covered)
shows that every possible center divisor has $q=1+At$. For a
dyadic zero resulting from such a divisor the order of three
modulo q must be a power of two. Call this set of primes E.
Allow the selector to see every local coordinate at E, even if
no zero test would reveal it. At the other primes it sees all
the binary flags $q\mid P+h$ for the specified offsets. Include
only nonzero shifts, all smaller than q in absolute value.
The conclusion covers adaptive functions of this information.

Write U for passing every prime in E in the extension, B for
passing all the other primes and $p$ for the upper bound on
$\Pr(U^c)$ from the [finite sum](gfn_family_four_dyadic_cap.py).
At each active prime the center probability is at most $1/t$,
as required there. Conditional on U the observations at E have
exactly the same law before and after conditioning further on B.
They are independent of the other coordinates. This conditioning
handles overlaps between a neighbor flag and a possible zero at
the same prime without assuming independence between those flags.

## What the other coordinates can change

For each remaining active prime the output has n equally likely
values with $n=t$ for fixed signs or $n=2t$ for units. At most
$H=2^{30}$ of them can produce a neighbor flag. If m values
are occupied, the [likelihood calculation](prime_thirteen_four_images.md#beyond-the-finite-census)
gives variance $m/((n-1)^2(n-m))$ for the likelihood ratio of
observations after requiring a center pass. An inactive prime
contributes zero. Since $t\ge T=2^{60}$, a bound using **every**
integer index, including composite progressions, is

$$
\sum_q v_q \le \sum_{t\ge T}\frac{H}{(t-H)^3}
\le \int_{T-1}^\infty \frac{H\,dx}{(x-H)^3}
= V=\frac{H}{2(T-1-H)^2}.
$$

The likelihood ratio L for B on observations conditional on U
has mean one and variance at most $V/(1-V)$, by expanding the
product of the independent second moments. For an arbitrary
selection probability $0\le S\le1$ of mean $f>0$, put
$s=E[S\mid U]\le f/(1-p)$. Then

$$
\frac{\Pr(U\cap B\mid\text{selected})}{\Pr(U\cap B)}-1
=\frac{E[SL\mid U]}{f}-1
\le \frac{p}{1-p}+\frac{1}{2f}\sqrt{\frac{V}{1-V}}.
$$

This uses Cauchy–Schwarz and $\mathrm{Var}(S\mid U)\le1/4$.
With neighbors alone take U certain and apply the variance
bound to all coordinates. The bound gives each method access
to all its observations at once. It applies to arbitrary scoring,
interactions, ties, missing hits and randomized retention.

### Increment from adding the grid

If U itself is observed, a rule with no grid inputs can select
with probability $s$ on U and $E[S\mid U^c]$ elsewhere, ignoring
an empty class. This matches the same overall fraction f and
attains relative survival $s/f$. Hence the grid can improve on
the best U-only rule by at most the **second term** above in
units of uniform survival. This sharper comparison uses complete
detection of U. With a partial zero detector use the full bound
against uniform selection.

Uniform units permit $p$ to be halved since the strike chance is
$1/(2t)$. With $d=2$ in this model and $d=1$ at fixed signs,
integrating $H/(dt-H)^3$ gives $V=H/[2d(d(T-1)-H)^2]$.

## Results

For **any retention of at least 5%**, even observing every
specified offset and all exceptional primes together improves
modeled screen survival by less than **.889 parts per million**
over uniform selection. The grid alone gives less than
$2.02\cdot10^{-13}$ as a fraction. The same small term bounds
the incremental gain over complete detection of U. The table
uses all t, with upper estimates rounded up. The separate
[wheel calculation](prime_thirteen_four_images.py) tightened
each variance bound.

| Law | Expected selection | Grid term as a fraction | Joint gain in ppm |
| --- | ---: | ---: | ---: |
| Fixed signs | 1,548,532 / 4,093,353 | 2.657 × 10⁻¹⁴ | .888742 |
| Fixed signs | 5% | 2.010 × 10⁻¹³ | .888742 |
| Units | 1,548,532 / 4,093,353 | 9.392 × 10⁻¹⁵ | .444371 |
| Units | 5% | 7.106 × 10⁻¹⁴ | .444371 |

The [verifier](prime_thirteen_four_joint.py) enumerates residues
modulo each small prime and combines their counts by the Chinese
remainder theorem. Only 193 has a power-of-two order for three
among these primes, and $193\mid3^8+1$. Its zero flag identifies
a center strike there. Three more flags record divisibility
of the same neighbor $P-2$ at each prime. Together these give
twelve observable cells under each law. All 4,095 nonempty
deterministic selections passed per law. The observed conditional
likelihood variances were exactly 7349/9620347 on units and
149/18375 at fixed signs, matching the independent products.

The projected depth and quota come from the [fourth-power
comparison](gfn_family_four_roots.md). This model concerns one
row after screening and any finite continuation with the same
prime range for its flags. It leaves the actual finite inventory,
comparisons across different prescribed sign sequences, joint
signals across related rows, nonzero Jacobi signs and ultimate
primality open. Retire this combination of local flags as a
ranking input under the model. The calculation changes no jobs
or discovery price.

Run in the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe prime_thirteen_four_joint.py
~~~

One low-priority M4 thread took .13 CPU seconds and .15
elapsed seconds with 45,039,616 bytes peak resident memory.
No accelerator or cloud use.
