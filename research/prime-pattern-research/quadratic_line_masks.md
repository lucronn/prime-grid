# Finding a prime from masked parity on the short line

## Protocol · 2026-12-18

Use an unconditional sliding window from
[the finite supply calculation](quadratic_line_window.md),
both primitive gcds and the full \(2^{26}\) wheel.
Use every window for the selection calculation.
Define \(K_*\) to be its actual number of primes.
Test the sensitivity hypothesis \(1.11\le E K_*\le1.30\)
and \(E[K_*(K_*-1)]\le1.1(EK_*)^2\).
These are proposed moments, not measured. Check
the numerical link from the local-density scenario
and the accepted slot bounds. Account for sampling
endpoints. Retire a bound below one half.

Allow an oracle for the parity of all prime bits
in an interval of raw indices, optionally masked
by a binary polynomial of degree two in the 26
index digits. Use one total parity, up to five
uniform independent quadratic masks and halving
by the number of screened candidates, always
taking the smaller side when either parity works.
Target 30 oracle calls for the 50% lower bound
and test four masks as a control. Check the
needed primitive parity over the real field,
all label counts including four elements in an
affine plane, all error outcomes and adaptive
branching. Compare with linear masks.

Use every subset of size at most five in four
bits for mask distinguishability, exhaustive
smaller masks on three bits, and deterministic
seeded placement on sparse non-power-of-two
lists. Compare with true primes on the same tiny
line as the supply replay. Include empty windows,
nonempty failures and boundary ranks. Test the
oracle with exact small factorizations only.
Price individual acquisition, recovery and both
proof paths. State the residual work needed to
convert the oracle to an algorithm and how much
extra failure fits. No large powers or holdouts.

### Refinement before measurement

On the all-zero mask path, try assuming the
last mask has odd parity and verify the final
candidate deterministically even when this
assumption fails. Target 29 calls. Try 28 by
charging the probability of more than \(2^{24}\)
survivors via an upper polynomial on just the
wheel through \(2^{16}\). Use even orders 6,
8 and 10 if the endpoint charges fit. Check the
small-prefix shifted Gram bounds independently.
Make all missed blocks and primeness assumptions
explicit and price each strategy separately.

### Extra mask controls before measurement

Also check the prime-researcher variants. Try three
linear and two full quadratic masks, then two linear
and three masks of the form \(\ell+uv\) for three
fresh linear forms. Exhaust the two-dimensional
linear restrictions of \(u,v\), including dependent
ones. Check both schedules on the same sparse lists.
Use fixed seed 20261218. Test all upper-polynomial
orders against shifted sums over complete small
periods. A separate agent computed the target
matrix by bivariate logarithms before the integer
replay.

## Exact bit and permitted queries

Write \(\xi=A+td,\ t=\sqrt2\). A query returns the
sum modulo two of primitive [real cone counts](quadratic_real_companion.md)
at the selected labels. For a representative
\(u=a+tb,\ v=i+(t-1)j\), require
\(\gcd(N,da-Ab)=1\) on the screened line.
Indeed \(d\) is invertible at each \(p\mid N\)
and \(t=-A/d\). Either coordinate vanishing
modulo that prime ideal forces the other to
vanish by \(u^2-(2+t)v^2=\xi\).
The cheap gcds on the **input** certify the line
witness. Each other representation needs its
own primitivity check or an equivalent count.

All prime divisors of a screened \(N\) split in
the real field. Each has two primitive allocations
regardless of multiplicity. As in the [ideal proof](quadratic_one_direction.md),
normalization pairs them under conjugation, giving
\(2^{\omega(N)-1}\) representatives. A square is
impossible since the primitive ideal would be a
square, and a totally positive square generator
would give \(A=x^2+2y^2\), impossible modulo eight.
If \(N=p^e\) with odd \(e\), exponentiation by
\(e\) permutes units modulo \(2^{2(k-j)+3}\).
Thus \(p=1\) modulo this power of two and
\(p^3>N\) at target size. The parity is exactly
the prime bit. The [stride extension](quadratic_line_stride.md)
also handles inputs failing the gcds.

A query may restrict the raw offset to an interval
and apply one polynomial mask. Compute the total
parity. If odd, halve by survivor rank, querying
the left interval. Its parity determines which
side has odd count. When the total is even and
a mask is odd, its complement is odd too. Choose
the side with fewer survivors. Every further
split is still one interval intersected with
the chosen mask or its complement. A nonempty
list of size \(s\) needs at most
\(\lceil\log_2 s\rceil\) further calls.

On four zero mask answers, enter the fifth
descent assuming the mask is odd. Charge a loss
if this fails, including an empty selected list.
In every nonempty case verify the final guess
by the [deterministic power](quadratic_line_power.md).
If it succeeds, reproduce the entire proof
independently. No guessed parity can certify a
prime or justify permanent exclusion.

## Separation and moments

A uniform quadratic is a uniform bit vector of
coefficients on \(1,x_i,x_ix_j\), \(i<j\).
On a pair, some linear coefficient separates
the offsets. On a four-set the same holds unless
their XOR is zero. Then they form an affine plane.
Choose a pair of coordinates on which its two
directions have rank two. Their product is one at
exactly one of the four projected points. Hence
one quadratic test is fair on either size. An
affine mask alone always fails on such a plane.

Five independent trials give \(q=31/32\) on
two and four. Set \(a=q-1/3,\ b=q/2-1/3\).
The success indicator averaged over masks has
lower bound
\[
             g(n)=an-bn(n-1).
\]
It equals zero at zero, \(q\) at two and one
at three. It is below one at one and five,
equals \(35/48\) at four and is nonpositive
from six. Thus three linear tests followed by
two quadratics also suffice, since \(3/4>35/48\).
Another prime-researcher variant uses two linear
tests then three of the form \(\ell+uv\), with
independent random linear forms. On a plane the
product contributes the determinant of a uniform
binary two-by-two matrix, one with probability
\(6/16\). The last three tests thus succeed with
probability \(387/512>35/48\). The fresh linear
terms give fairness on pairs and nonplanes.

Let \(\mu=E[K_*]\). Multiplying the finite bounds
on survivor fraction by the projected per-survivor
rates gives about 1.11244 to 1.29539 primes per
window. A uniform offset from a sliding start
changes the inclusion expectation by at most
\(2W^2/2^{252}\) compared with cyclic sampling.
The local rate and the second factorial moment
are unverified. Under the protocol hypotheses,
\[
 E[g(K_*)]\ge a\mu-1.1 b\mu^2\ge0.50060421875
\]
by evaluating both ends of a concave quadratic.
Using four or six full masks gives 0.4870934375
or 0.507359609375. For the four-mask bound, put
mass \((1.1\mu^2-\mu)/3\) at three, then enough
at two to give mean \(\mu=1.11\), the rest at
zero. This attains that floor when credit is
limited to a demonstrated odd group. The algorithm
can sometimes succeed even after a false assumption.

## A 28-call cap

The [uniform cap](quadratic_line_supply.md) through
the small wheel puts fewer than \(2^{25}\)
survivors in every window. This gives at most
30 calls, or 29 by guessing the fifth parity.
For 28, charge every window above \(2^{24}\)
survivors as lost. Work **without conditioning**
on passing any lower size threshold. The upper
Bonferroni polynomial \(B_r(S)\) through \(2^{16}\)
dominates every survivor for \(r\) even. Apply
the [complete variance and endpoint proof](quadratic_line_window.md)
with 1,633 active primes, 6,526 forbidden classes,
\(C=\sum_{i\le r}\binom{6526}i\), \(J=2^{252}-W+1\).
With \(m=G_{r0}\) and the unsharpened Gram,
\[
 v=(G_{rr}-m^2)/W+C^2/J,\qquad
 h=1/4-m-C/J,\qquad \Pr(\text{lost})\le v/(v+h^2).
\]
The integer replay rounds outwards before division.

| Order | Mean (approx.) | Gram diagonal (approx.) | Loss below |
|---|---:|---:|---:|
| 6 | 0.20676205 | 38.683495 | 0.00030790 |
| 8 | 0.20544658 | 23.280630 | 0.00017442 |
| 10 | 0.20542124 | 15.100508 | 0.00011290 |

The 28-call version therefore exceeds **0.50049131**
under both moment hypotheses. The remaining failure
allowance is under 0.000492 at this floor. A separate
72-digit prime-researcher check used trial division
and bivariate logarithms in \(x+y,xy\). It obtained
0.000112899425069 at order ten, including
\(2.038\cdot10^{-13}\) from the second moment
endpoint term.

## Controls and price

The [replay](quadratic_line_masks.py) covered 6,885
subsets, 140 planes, 32,768 small mask answers and
24 complete cyclic upper-sieve checks. Among 900
seeded paths there were 162 empty cases, 730 hits
and eight nonempty misses. On the earlier 1,406
survivors with 222 primes, exact factorization gave
zero prime-power exceptions. The 264 paths produced
247 hits, 12 empty cases and five nonempty misses.
These are repeated controls on fixed labels. The
single-core M4 replay used 2.79 CPU seconds, 3.19 wall
seconds and 64,618,496 bytes peak. The independent
Gram calculation used 0.10 CPU seconds and
16,220,160 bytes peak.

As in the [supply price](quadratic_line_supply.md),
allow 1 ms per raw input for listing, screening and
indexing, 75 days reserve and two 25.721604-day
proof paths. This leaves 237.780069 days, or
7.9260, 8.1993 and 8.4921 days per call at 30,
29 and 28 calls respectively, including all
coefficient acquisition and recovery. Recomputing
the entire first query by individual proof tests
costs millions of paths. The group counts have no
known affordable implementation. The next design
removes the masks and the local pair hypothesis.
