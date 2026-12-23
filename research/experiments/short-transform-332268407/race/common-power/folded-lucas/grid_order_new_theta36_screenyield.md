# Exact half-chance threshold after screening through 150 million

For a fresh affine draw, **4,759,883 screened candidates** suffice
for a 50% chance of returning a certified 100,000,001-digit prime.
One fewer falls short for this sampling rule. The calculation includes
failed seed chains and a budget for **one** final order proof. With
27 distinct certified factors its bound is **509,757,333 modular
products**, down from [961,141,200](grid_order_new_theta36_certfamily.md).
The wider factors bring considerable setup work.

The [thin grid](grid_order_new_theta36_chunks.md) gave 4,759,904 by
a heuristic. Here a random affine progression replaces the quadratic
labels, so the prime count comes from a different distribution. The
earlier [compact reciprocal sampler](grid_reciprocal_flat.md) gave a
4,785,000-position sufficient bound and used much less randomness.
The present rule needs independent shifts, about 332 million squares
per screened label and expensive step generation. The proof improvement
applies once at the end of the search.
[Interval checks and reduced replay](grid_order_new_theta36_screenyield.py)

Two [shared random starts](grid_order_new_theta36_rowgain.md) permit
deeper screening with a smaller budget of long tests. A [sparse scan](grid_order_new_theta36_rowjump.md)
of the trial primes uses a restricted range of slopes to skip empty rows.

Under [explicit operand transfers](grid_order_new_theta36_chaincost.md)
even arbitrary regrouping of the Euler powers can complete at most
3,587,387 of these tests in a T4-year outside the stated rare draws.
The [four-direction count](grid_order_new_theta36_affinecount.md)
can identify a prime from a complete overlap sum. With the sum
truncated to the viewer's range, all 4,759,883 decisions are still
necessary to reach 50% using the specified selection rule.

## Choosing the progression

Put \(N=332192810,\ X=2^N,\ H=2^{N+44}\).
Generate F independently certified b-bit primes by the capped rule
below, aborting on equality. Form q by multiplying all of them and
multiplying the first R a second time.

| b | F | R | Bound for one proof | Residue slots |
|---:|---:|---:|---:|---:|
| 989,000 | 79 | 33 | 580,747,378 | 267 |
| 2,913,974 | 27 | 11 | 509,757,333 | 262 |

Both plans satisfy \(q^3>H,\ q<2^{110948864}\).
For \(K=\lceil X/q\rceil\), draw h uniformly over \(K\le h<2K\)
subject to \(n=1+qh\) having no divisor among the primes through
\(Y=150000000\). Repeat independently with replacement given q.
This distribution can be sampled by rejection with the primorial
gcd before performing a long power. It also permits exact independent
sampling by uniform allowed CRT residues and uniform lifts to a common
covering interval, rejecting draws outside the target interval.
Each label lies in \((X,3X)\).

On each screened label, check
\[
 2^{(n-1)/2}=(-1)^{(n^2-1)/8}\pmod n .
\]
Stop at the first pass. Use one new uniform base in \([1,n-1]\)
for the [order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime),
with the [odd-window schedule](grid_order_new_theta36_certfamily.md).
The proof uses the radical in its initial exponent and the full q for
the final discriminant. Any failed proof ends the draw unsuccessfully.
The threshold counts screened candidates offered, allowing earlier
stopping. The number of small-screen proposals may vary.

## A bounded number of auxiliary prime tests

Build each factor independently through the following widths,
stopping at the desired b.
\[
 4096,\ 12284,\ 36849,\ 110544,\ 331629,\ 989000,\ 2913974 .
\]
For a width w, write \(T=2^{w-1}\). Let r be the preceding certified
prime, or 1 at the base. Draw independently and uniformly among
\(T\le m<2T,\ m=1\bmod r\) passing the screen through 2,048.
At the base use an exact primality test. At a linked level take a
uniform base a in \([1,m-1]\), form \(x=a^{(m-1)/r}\bmod m\),
require \(x^r=1\bmod m\) and \(\gcd(x-1,m)=1\), and apply the
[discriminant check](grid_circle_certified.md#an-order-test-from-the-spacing).
Here \(r^3>m\), so the certificate is deterministic. A prime is missed
with probability \(1/r\). Stop at the first success, aborting after
\(2w\) screened attempts at this level.

Let \(P_0\) be the primorial through 2,048, \(C_0=P_0/\varphi(P_0)\).
Every linked r exceeds 2,048. Counting complete periods gives
\[
 J_w=\frac{T}{r C_0}(1\pm2^{-100})
\]
choices, because the absolute error is at most \(P_0<2^{3000}\)
and \(T/r>2^{4000}\). This estimate includes \(r=1\).
Write c for the child bit width, or zero at the base. In particular
\(J_w>2^{w-c-6}\).

Suppose a specified child prime has mass at most \(2^{-c+l}\)
before abort. A specified successful m can have at most two different
children dividing \(m-1\), since even the product of three exceeds m.
Multiplying by \(2w/J_w\) gives the new point bound with
\(l'=l+8+\operatorname{bits}(w)\). At the base use the same inequality
starting at zero. The final losses are 147 and 177 bits.

For a linked level apply the [single-scale character estimate](grid_circle_recursive.md#bound-the-bias-of-a-recursively-chosen-q)
with fixed modulus 120 and \(D=2^{c-1}\). The mean of
\[
 T^{-1}\max_{(s,120r)=1}\sup_{y\le3T}
 |\varphi(120r)\theta(y;120r,s)-32\theta(y;120,s)|
\]
over surviving child draws, assigning zero on abort, is at most
\[
 2^{l+5+12+2-\lfloor(w-1)/24\rfloor}(2+\log(4T))^6+
 32 T^{-0.65}\log T < 2^{-300}.
\]
Each of the four conductor terms is at most \(T^{-1/24}\) at these
widths. Charge an exceptional draw whenever the discrepancy exceeds
\(2^{-100}\). On the remaining draws, subtract the endpoints and sum
over the 32 reduced classes modulo 120 with \(s=1\bmod r\). Using
the [modulus-120 estimate](grid_circle_vaughan.md) gives at least
\[
 \frac{T}{\varphi(r)}
 \left(1-\frac{96}{840\log T}-2\cdot2^{-100}\right)
\]
in prime log weight. The base case uses the same lower bound directly.
Every prime survives the small screen. Dividing by \(w\log2\)
and \(J_w\), and allowing a missed witness, gives success probability
greater than \(0.99 C_0/(w\log2)>19/w\).
So each level costs at most \(2^{-200}+e^{-38}\) in failure
probability, or below \(2^{-42}\) over all chains together.

At the linked levels a binary calculation of both powers costs at most
\(2w\) modular products per attempted m. The table counts every allowed
attempt, even if success comes early. In the last column each modular
product is weighted by its modulus width. The denominator is
\(4759883 N^2\), the comparable nominal count for the full top-level
Euler pass. This arithmetic comparison excludes screens, generation
of random integers, gcds, base-level primality costs and verification.

| Distinct factors | Maximum 4,096-bit tests | Maximum linked tests | Linked weighted ratio below |
|---:|---:|---:|---:|
| 79 | 647,168 | 233,888,348 | 0.06048% |
| 27 | 221,184 | 237,291,120 | 0.52942% |

## Main prime probability

Each factor has pre-abort point mass below \(2^{200-b}\).
For either plan \(F2^{200-b}<2^{-(b-220)}\). Thus the
[repeated-prime discrepancy calculation](grid_order_new_theta36_reuse.md#distribution-after-repeating-factors)
applies with inclusion parameter \(b-220\), accounting for repeated
prime factors only once in the inclusion charge. The replay checks
both substitutions. The mean discrepancy is below \(2^{-221}\),
and exceeding \(2^{-160}\), duplicates and a missed final witness
together cost less than \(2^{-60}\).

For good q the [small-modulus estimate](grid_radial_smooth_pnt.md)
at modulus two and the q discrepancy give a prime log weight over h
of \((qK/\varphi(q))(1\pm2^{-59})\).
Indeed the endpoints \(1+q(K-1),1+q(2K-1)\) differ by \(qK\ge X\).
Their summed small-modulus error divided by \(qK\) is at most
\(3\cdot2^{-143}\), and the added discrepancy costs
\(2^{45-160}\). Divide individual weights by the log bounds
\(N\log2,\ (N+2)\log2\).

Put \(P=\prod_{p\le Y}p,\ C=P/\varphi(P)\).
The [primorial size bound](grid_reciprocal_wide.md) implies
\(P<2^{216442000}\). The allowed count is \(K/C\) to relative
error \(2^{-100}\) by complete periods. The replay counts 8,444,396
primes through Y and bounds
\[
 33.53087395208 < C <33.53087395218 .
\]
It uses the exact ratio through 65,536 and the first three terms
of \(-\log(1-1/p)\) above that point, rounding each down at scale
\(2^{63}\) with allowance one for each term. The higher terms over
all remaining primes cost at most \(1/(4\cdot65536^3)\).

Thus bounds on the conditional prime probability per screened draw are
\[
 p_-=\frac{C(1-2^{-26})}{N\log2},
 \qquad p_+=\frac{C(1+2^{-58})}{N\log2}.
\]
Every prime passes the Euler screen. The
[base-two false-pass proof](grid_sphere_liftorder.md#uniform-error-bound-for-a-fresh-draw)
applies with the unscreened interval length K replacing W and at most
79 distinct primes of q, each at least \(2^{988999}\). The shared-order
case uses the prime divisors of q and is unaffected by their repetitions.
Multiply the per-position bound by 35 for conditioning on the screen,
then by the number of draws. The probability of any false pass is
below \(2^{-450}\).

Combining all charges in \(2^{-41}\), the independent draws obey
\[
 1-(1-p_+)^{4759882}+2^{-41}<0.49999995272,\qquad
 1-(1-p_-)^{4759883}-2^{-41}>0.50000002035 .
\]
These bounds concern the mathematical sampler before drawing q.
They supply no estimate of elapsed search time.

## Reduced replay

Using 6-bit children and 15-bit parents, the replay checked all 1,030
visited link positions against FLINT with the same witness condition.
Four groups of four different parents each repeated the first two
factors of q. Across 4,096 screened 251-bit positions the Euler test
passed 137 labels. All 137 received proofs. The replay compared each
complementary power to direct exponentiation and every final decision
to FLINT with the witness condition. Full-size work covered the prime
product bounds, arithmetic budgets and interval estimates.
