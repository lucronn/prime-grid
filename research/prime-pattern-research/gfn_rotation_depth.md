# Can candidate-specific rotated powers cut the GFN proof depth?

## Protocol · December 21, 2026

The [global identity limit](gfn_cyclotomic_power.md)
left open candidate-specific comparisons. For a
prime in the [doubled grid](gfn_doubled_order.md)
allow adaptively chosen powers and rotations.
Ask how soon two distinct witness exponents can
coincide up to a power of B. Give both a
deterministic bound and a conditional tail under
the uniform nonsquare model for the full index
of the witness order. The latter is a stronger
assumption for three than the earlier few side
conditions. Charge the earlier slowest phase
price for every potentially saved step. Reject
this shortcut for a reduction of one T4-year
if even an oracle selecting the best exponents
under that model saves less at a prime miss
allowance of \(10^{-10}\). Cover isolated
prime-required comparisons separately from
schemes which find composites in other ways.

* Use only \(B=256D,\ 3\nmid D\), the doubled
  endpoints and factors of B. Prove the
  necessary exponent difference. Bound the
  upper tail of the full odd index by convolving
  geometric valuations. Check the first integer
  threshold clearing \(10^{-10}\), the prior
  threshold, and a separate geometric moment
  bound. Cross-check finite composite group
  orders by complete enumeration of odd
  exponents. Test the fixed-exponent formula
  on the same groups.
* For an independent small range use odd D in
  [73,729,81,921) coprime to three at powers
  L = 4 and 8. Prove all prime labels with FLINT
  and compute the exact order index of three
  using only the known factors of B. Verify
  membership at the predicted first exponent
  and minimality by the prime divisors of that
  exponent. Compare observed index tails at
  32 and 256 against exact finite-group
  predictions. Reject transfer on a two-sided
  Bernstein deviation with combined risk .05
  over the four tests. Report the strongest
  observed reduction and the limits of extrapolation.
  No full-sized powers or device work.

## An obstruction even with adaptive choices

Put \(M=N-1,\ J=2L,\ F=2^{v_2(B)L}\).
At a prime N, let w be a nonsquare, in
particular three. Its order O contains F,
so the index \(I=M/O\) is odd. The order
of B is J, a divisor of O. In this cyclic
group there is a unique subgroup of order J.
Consequently
\[
 w^a B^b=w^c B^d,\quad a\ne c
 \quad\Longrightarrow\quad
 \frac{M}{JI}\mid(a-c).
\]
Conversely this divisibility permits some
rotation. It holds simultaneously for every
choice, even after seeing all intermediate
residues, selecting the exponents separately
for each N and allowing every rotation for
free. It does not require an independence
assumption between comparisons.

On the physical grid \(J=2^{24}\). A nontrivial
comparison at a prime needs an exponent gap
at least \(F/J\ge2^{67108840}\) unconditionally.
For any prime passing the [one-axis proof](gfn_doubled_order.md)
we have \(I<2^{16L}\), raising that gap to
more than \(2^{197975054}\). These bounds
concern a required equality on a prime. They
place no lower bound on the cost of a separate
way to eliminate composites.

For a single fixed positive exponent a and a
uniform nonsquare, put \(A=M/F\). The chance
that \(w^a\) is a rotation is zero unless
\(F/J\mid a\), and otherwise equals
\(\gcd(a,A)/A\). In a generator representation,
the exponent of w is uniform among odd residues
modulo M, so its reduction modulo A is uniform.
The test is divisibility of its product with
a by \(M/J\). The index argument above does
not need a union bound over adaptive exponents.

## Tail of the order index

Assume the distribution of the full odd index
at a prime is that for a uniform nonsquare.
For fixed witness three this is stronger than
the previous side-test assumption. For an
actually random nonsquare the index is the
gcd of the random odd exponent and M. Thus
\(v_p(I)\) for odd primes dividing M are
independent with
\(\Pr(v_p(I)\ge k)=p^{-k}\) through
\(k=v_p(M)\), then zero. Dropping the upper
cutoffs gives a dominating sum of independent
geometric multiples in log coordinates.

For one or more of these factors let X be
the log base two of their product and define
\(F_X(t)=2^t\Pr(X\ge t)\) for nonnegative t.
One factor gives \(F_X(t)\le1\) by rounding
the threshold up to a multiple of its step.
Suppose \(G(t)\) bounds \(F_X(t)\), with
nonnegative polynomial coefficients and
constant at least one. Add a prime p, writing
\(\ell=\log_2p,\ c=1-1/p,\ a_p=c/\ell,\)
\(m=\lceil t/\ell\rceil\). Conditioning on
the new geometric valuation gives the bound
\[
 c\sum_{k=0}^{m-1}G(t-k\ell)+2^{t-m\ell}.
\]
The constant-one part satisfies
\(cm+2^{t-m\ell}\le1+a_pt\) by convexity
between successive step endpoints. For
\(G-1\), bound the first term by its value
at t, then the remaining sum by the integral
of the decreasing sequence's interpolant.
This yields the polynomial update
\[
 G_{\rm new}(t)=G(t)+a_p\int_0^tG(u)\,du.
\]
The coefficient \(a_p\) decreases with p,
so for each possible number of primes start
with the smallest allowed prime and add the
remaining smallest primes in increasing order.

At most eight distinct odd primes can divide D.
Using 5 through 29 gives a bound below
\(5.785\cdot10^{-11}\) at 51 bits. At 50
the unrestricted polynomial is still above
\(1.049\cdot10^{-10}\). For eight primes
their product is at least 1,078,282,205.
No odd prime may repeat and only one extra
factor two fits. Exactly 21 increasing
supports have a product or twice their product
in the strip, even before checking x and y.
Their worst upper bound at 50 is below
\(9.716\cdot10^{-11}\) at D = 3,495,121,630.

The independent audit suggested a tighter
update on these 21 supports. Write
\(G(t)=\sum_j g_j t^j\). Each positive-degree
term at the center of a cell is at most the
average of the convex function
\(\max(u,0)^j\) over that cell. The cells of
width \(\ell\) are contiguous and end at
\(t+\ell/2\). Carry the possibly enlarged
constant through the previous endpoint bound.
This gives
\[
 G_{\rm new}(t)=g_0(1+a_p t)+
 a_p\sum_{j\ge1}g_j\frac{(t+\ell/2)^{j+1}}{j+1}.
\]
Apply this only to the enumerated eight-prime
supports. Use the simpler recurrence through
seven factors. The [driver](gfn_rotation_depth.py)
brackets each log via the integer bit length
of \(p^{4096}\), using the favorable reciprocal
and half-cell endpoints separately and exact
rational polynomial operations.

| Index threshold | At most seven, upper | Eight in strip, centered upper |
| --- | ---: | ---: |
| \(2^{48}\) | \(1.2020\cdot10^{-10}\) | \(1.2158\cdot10^{-10}\) |
| \(2^{49}\) | \(6.5716\cdot10^{-11}\) | \(6.7712\cdot10^{-11}\) |

The lower arithmetic bracket for the simpler
seven-factor polynomial already exceeds
\(10^{-10}\) at 48. Hence 49 is the first
integer clearing this particular combined
bound. This threshold describes the bound,
not an estimate of the actual tail. A second
calculation uses the moment at \(s=4/5\).
Each factor contributes at most
\((1-1/p)/(1-p^{s-1})\), decreasing with p.
Markov at 53 and 54 bits gives \(1.370\cdot
10^{-10}\) and \(7.867\cdot10^{-11}\) rounded
up. Conditioning on successful side tests
only truncates the affected independent
valuations further in this model.


## Resolving the borderline bit

A further refinement from the independent audit
establishes 48 bits on the shallow population.
With seven primes and largest at least 73,
use the simple update with the first six and
73. If the largest is 29 through 71, use the
simple update for the first six and the cell
update for the last, checking each possibility.
The latter update is monotone in the polynomial
coefficients when p is fixed. At 23 there is
only the first seven, so apply the cell update
throughout. This also covers fewer primes via
the simple six-prime bound. The maximum upper
bound is \(9.9780\cdot10^{-11}\) rounded up.

Every eight-prime support contains 5 and 7.
For these two factors alone take
\(G(t)=1.22+t/6\) for \(0\le t\le48\).
Between values \(t=\log_2(5^i7^j)\) the excess
of the scaled tail over this line is convex,
and at each drop the value including the atom
is larger. Check all 197 endpoints including
48 using exact mass counts and a lower bracket
on t from the bit length of \((5^i7^j)^{256}\).
Truncating valuations at 24 cannot change any
of these tail events. Six cell updates now
give at most \(9.2346\cdot10^{-11}\). They
only use the majorant inequality at arguments
up to 48. The polynomial's own convexity holds
throughout each integration cell.

For D = 3,495,121,630 both (67,210, 52,003)
and (67,298, 51,935) work. Its odd part is
squarefree and all 24 shallow positions miss
it. Exact multiplication of the independent
valuation masses gives the following floors
of the tail times \(10^{22}\), also obtained
independently by recursion.

| Bits | Floor |
| ---: | ---: |
| 47 | 1,105,664,623,041 |
| 48 | 617,209,395,680 |

Thus 47 fails for the unconditioned prior on
at least one shallow input. Its primality and
survival at depth 79 remain unresolved.

## Checks and interpretation

For eleven group orders \(64A\) with eight
rotations, exhaust odd generator exponents.
The fixed-exponent formula agreed in 3,307,392
comparisons and the index distribution agreed
at seven thresholds per group. The initial
check exposed the empty-product case A = 1
at threshold one. The below-threshold count
now starts empty there.

Each of the two new small ranges had 2,731
inputs. Strip odd prime factors from the
candidate order as long as the corresponding
power is one. At a proven prime check that the
gap times J works and that dividing the gap by
any one of its prime divisors fails. An independent
FLINT implementation and separate rotation and
totient counts agreed.

| L | Primes | Maximum I and D | Stages saved | Tail at 32, observed / mean ± radius | Tail at 256 |
| ---: | ---: | --- | ---: | --- | --- |
| 4 | 211 | 25 at 75,235 | 6 | 0 / 2.939 ± 7.331 | 0 / .613 ± 4.700 |
| 8 | 93 | 43 at 81,313 | 7 | 1 / 1.398 ± 5.763 | 0 / .269 ± 4.053 |

Use \(t=\ln(8/.05)\) and Bernstein radius
\(t/3+\sqrt{(t/3)^2+2tV}\) with V the sum
of the finite Bernoulli variances under the
independent null. All four comparisons pass.
They have little power to check a tiny tail.
The maximum exponent ratio was \(LI=344\),
about 8.43 bits. Unsigned stage savings compare
\(\lfloor\log_2(M/2)\rfloor\) with the ceiling
of the binary log of the first gap.

In a multiplicative circuit with free inversions
and rotations, exponents at multiplication depth
h have magnitude at most \(2^h\), so their
difference is at most \(2^{h+1}\). When
\(I<2^{48}\), the gap exceeds \(M/2^{72}\).
Allow 72 saved stages relative to the Euler
exponent depth even with an oracle choosing
the comparison. At 6.067557409 ms each this
is .43686413 seconds per job. At the nominal
and stressed quotas of 1,660,976 and 1,678,004
jobs the depth credit is at most .022994 and
.023230 T4-years, under .00002079% or 1.000000208×.
Reject this route for a one-year saving. This
prices only a uniform depth reduction for a
prime-required equality. It gives no limit on
other early composite exits, parallelism or
the cost of a stage. No change to either
[projected search bill](gfn_doubled_order.md).

For an actually uniform nonsquare X, a related
bound allows addition and subtraction in a
fixed arithmetic circuit with X-independent
constants, multiplication depth h, and at most
Q adaptive equality tests. Follow the path that
accepts exactly the formally zero differences
over the prime field. Each remaining polynomial
has degree at most \(2^h\). The first deviation
must be a root of one along that path, so its
probability is at most \(2Q2^h/(N-1)\). For
\(Q\le2^{40}\) and h at most the bit length
of N minus 76, the probability is at most
\(2^{-34}\). This argument excludes coefficients
chosen from numerical witness values and gives
no bound for fixed three or for formal identities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rotation_depth.py
~~~

The group and threshold runs including the
borderline refinement took 3.68 CPU / 3.82
wall seconds on one low-priority M4 core,
peak RSS 124,239,872 bytes. The independent
small-prime check took .28 CPU / .33 wall
seconds, peak RSS 30,785,536 bytes. No target
prime label or accelerator use.
