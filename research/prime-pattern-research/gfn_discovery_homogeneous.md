# Two independent bases at degree 2²⁴

## Test plan · December 22, 2026

The three [single-input dyadic families](gfn_discovery_trace_density.md#three-dyadic-fields-and-the-high-degree-supply)
run out of distinct values at this degree. Test
\(P=a^D+b^D\) with \(D=2^{24}\), using 2,675 values on each axis.
The height pilot selected the smallest even a at least 912,988
with all prime divisors at most 211 and none equal to 3. For b
use the smallest products of two different members of the first
74 primes above 211. Freeze both axes before screening. Use the
full rectangle, increasing a then increasing b. Every entry is
odd, coprime on the two axes and 5 modulo 12. Thus witness 3
must give Euler sign −1 for every prime. Check digit limits,
distinctness and the complete survivor masks through 32, 36 and
38 bits independently. Use no earlier grid's reserved labels.

An odd prime divisor must be 1 modulo 2D. At the current number of
progression positions this buys three more bits of screening.
Try sharing seed powers on each axis and joining opposite values.
Count scalar products against the 8,928 in the [current implementation](gfn_discovery_grid_t4.md#device-computation-and-checks).
Stress an unmeasured doubling of time per window. At equal
gross discovery probability test if a 1% cut in primary work
could survive under the old depth-proportional rate with a height
correction. Report the rate and timing headroom needed. These
are estimates conditional on supply. Do not transfer an existing
full proof or retry guarantee.

Check whether the known factors of ab or the entire set of
primes up to 4,096 can supply enough of a group order for
a fast proof. Test P−1, P+1 and the four possible j=1728
ordinary elliptic group orders if P is prime. For each order,
exclude a supported part reaching even a third of the input
bit length by exact prime-power tests over the whole rectangle.
Validate the tests against direct small integers, force positive
cases and compare the witness rule with proved prime labels on
two disjoint small grids. Check reduced D=8 and 16 with the
first 64 even a above 2,000 and 4,000 respectively, excluding
multiples of 3. Use odd b in [5,100] and [101,200] respectively,
excluding multiples of 3 and nonprimitive pairs. Count any prime
lost and every composite passing the Euler sign. An economical
independent proof and a competitive primary implementation are both
necessary before a device trial could establish a saving.

## Additional test before checking carry coefficients

The preliminary census passed. The power test would have only
2.8155% extra time per step on the nominal power budget. Try to
reuse the [current division-free carry](gfn_discovery_direct_gain.md#rotation-and-change-of-scale)
by choosing any root of \(X^{2^{21}}=-1\) if P is prime, including
nonstandard embeddings. Allow an arbitrary integer polynomial
relation of degree below \(2^{21}\) with every coefficient bounded
by the old \(\mathrm{HIGH}\). Look for any nonzero coefficient
divisible by five of the 64 eligible transform primes. Predict that
the only possible absolute values are \(a^8,b^8,a^8+b^8,a^8-b^8\).
Test the larger 255-prime field list as well. Keep every shared
hit. Check the relation lattice and the necessity of the size
cutoff by exhaustive enumeration at degrees two and four, including
other choices of root. In parallel check whether the current exact
order-based proof survives the change of representation.

## Census and common work

The [shared computation](gfn_discovery_homogeneous.py) and the
[independent calculation](gfn_discovery_homogeneous_check.py)
give **7,155,625 distinct candidates**. The selected a range is
913,000–992,960 and b ranges from 50,621 to 404,207. The inputs have
disjoint prime supports. For fixed a the value increases strictly
with b. Consecutive a give disjoint rows since
\((1+1/a)^D\ge1+D/a>2\) and \(a^D<P<2a^D\). Directed logarithms
bound the sizes by 100,000,106–100,611,820 decimal digits and
332,193,161–334,225,231 bits. The separate integer check verifies
the prize threshold even at 912,988 and the bit limit at 1,260,512.

For any prime divisor q, the unit a/b has order exactly 2D since
its Dth power is −1 and D is dyadic. Thus only \(q=1+2^{25}k\)
can divide P. Compute the Dth powers of 120 primes. For each
composite axis value, recursively divide its prime multiset into
two products by multiplying the smaller partial product by the
largest remaining prime. Store identical products once. This costs
120 × 24 + 5,965 = **8,845 scalar modular products** per accepted q
before the lookup, against 8,928 on the original geometry. Group
all b whose powers coincide and remove every matching position
for each a with opposite power. The independent program enumerates
the axes by prime powers, proves the progression primes with FLINT
and computes all 5,350 powers directly with GMP.

| Cutoff bits | Primes checked | Distinct survivors | Eliminated cumulatively |
| ---: | ---: | ---: | ---: |
| 32 | 15 | 5,645,285 | 1,510,340 |
| 36 | 167 | 5,075,454 | 2,080,171 |
| 38 | 628 | 4,817,632 | 2,337,993 |

The complete bitset digests agreed at every cutoff. These eliminations
belong to this new grid. The existing campaign uses different inputs.
The reduced grids checked the Euler rule by exact primality labels.
All 146 primes among 1,857 at D=8 and 105 among 2,005 at D=16
gave the required sign. The other 3,611 values failed the sign.
The implication used here is one-way by quadratic reciprocity and
Euler's criterion. The test still needs essentially a full power.

## Price sensitivity at equal gross probability

Keeping the same progression positions changes the limiting depth
from \(d=82.2324316186\) to \(d+3\). Use the earlier model with
per-test parameter \(p=1.781072417990198\,d/333192839\) for the
reference and \(p'=1.781072417990198\,(d+3)/334225231\) here.
The factor of eight changes the eligible progression, while the
density model only credits the logarithmic increase in depth.

For gross odds \(1-(1-p)^{1591069}\), the first matching quota
\(\lceil1591069\log(1-p)/\log(1-p')\rceil\) is **1,539,824**,
51,245 fewer tests at a rate of one in 2,201,673. This requires
31.9623% of the 38-bit survivors. Scaling by \(38/(d+3)\) would
give 2,147,892 available. Neither the retention nor the rate is
observed at this depth. Charging the new maximum bit count per
power against the previous minimum of 332,192,429 binary steps
gives 2.628565% fewer steps. A 1% reduction permits at most
1,565,577 tests, tolerating only a 1.645008% relative shortfall
in \(p'\). Independent floating point log1p arithmetic gave the
same quota as 60-digit Decimal powers.

At the [mixed rate](gfn_discovery_height_blocks.py) of 5.386190571 ms
per step the proposed powers would cost 87,839.138 T4-years. The
old primary allowance is 90,312.198 T4-years. That leaves 2.815442%
extra per step before other charges. At equal window cost, holding
the other allowances fixed would leave 2,473.060 T4-years to absorb
additional costs. Doubling the 1,440.097-year late window and setup
charge leaves 1,032.963. A pure product-count transfer would leave
2,486.448. Memory traffic, larger operands, proof, recovery and
independent verification for this family still need pricing.
The [current screen](gfn_discovery_grid_t4.md#device-computation-and-checks)
was timed below \(2^{83}\). The new cutoff exceeds that range.
These comparisons give **zero credit** toward delivered discovery
and proof until the arithmetic and proof gaps are resolved.

## Order information available for a proof

For odd \(\ell\mid a\), put \(t=2^{v_2(\ell-1)}\).
Then \(v_\ell(b^D-1)=v_\ell(b^t-1)\). A hit requires the order
modulo \(\ell\) to divide t and subsequent squarings multiply the
difference by a unit. The same formula applies with a,b exchanged.
At two the valuation is \(v_2(b^2-1)+23\). All these valuations
are strictly below D, so adding the other Dth power preserves them.
Maximizing each valuation independently over the opposite axis and
multiplying gives at most **143 bits** of P−1 supported by primes
dividing ab. No such odd prime can divide P+1, since its predecessor
is below 2D. The two-part of P+1 is exactly 2.

Now write \(u=a^{D/2}, v=b^{D/2}\). If P is prime, the Gaussian
integer representation of \(P=u^2+v^2\) is unique up to signs and
exchange. The Frobenius of an ordinary j=1728 curve lies in
\(\mathbb Z[i]\) and has norm P, so its possible traces are
\(\pm2u,\pm2v\). Test the four corresponding orders as well as
P±1. For each prime \(\ell\le4096\), start with the first
\(M=\ell^r\ge2^{42}\). Test disjointness of the two sets in each
row below modulo M, using every a and b.

| Order | Left set | Right set |
| --- | --- | --- |
| \(P\pm1\) | \(u^2\pm1\) | \(-v^2\) |
| \(P+1\pm2u\) | \((u\pm1)^2\) | \(-v^2\) |
| \(P+1\pm2v\) | \(u^2\) | \(-(v\pm1)^2\) |

If a match occurs, multiply M by \(\ell\) and repeat that test.
At the first disjoint sets, every order in that row has
\(\ell\)-part at most \(M/\ell\). Multiply the bounds over all 564
primes for each order. Only \(P+1-2v\) required higher powers,
all at two. At \(b=196607\), \(v_2(b+1)=16\) and \(v_2(b-1)=1\),
so \(v_2((v-1)^2)=78\). The largest 4,096-smooth part has at most
**20,347 bits** in that row and at most **20,310 bits** in each of
the other five. A separate direct GMP replay confirmed the six
bounds. Direct integer enumeration on the smaller grids checked
all 900 yes/no queries, covering both outcomes for each order.

Even a third of the minimum input length exceeds 110 million bits.
This excludes meeting the usual large known-divisor thresholds
from these small primes. The [current order argument](gfn_order_remainders.md#a-deterministic-order-bound)
uses a nearly complete known part of P−1. A different proof or
additional large certified divisors would be needed here.

## A restriction on every root used for the carry

Let \(n=2^{21}, A=a^8, B=b^8\), so \(P=A^n+B^n\). In
\(R=\mathbb Z[X]/(X^n+1)\) write J for multiplication by X.
Evaluation at \(x=A/B\bmod P\) is onto because it contains
the constants. Its kernel has index P and contains \((A-BJ)R\).
Since \(\det(AI-BJ)=A^n+B^n=P\), the two lattices agree.
If P is prime, x has order 2n and all roots of \(X^n=-1\)
are its odd powers. Substitution of each odd power of X is
a signed coefficient permutation. Thus every integer relation
at any of these roots is a signed permutation of

\[
                 c=(AI-BJ)h,\qquad h\in\mathbb Z^n.
\]

By the reverse triangle inequality,
\(\|c\|_\infty\ge(A-B)\|h\|_\infty\). Over the whole rectangle
the old height cutoff \(H=(256\cdot3536515888)^4\) satisfies
\(H/(A-B)<1.394\). Thus \(|h_i|\le1\) and the nonzero absolute
coefficients belong to \(\{A,B,A+B,A-B\}\). All 255 transform
primes exceed both a and b. Joining the two eighth powers with
each sign gives five hits on the 64 current primes, two within
height. All 255 give 145 hits, 64 within height. **Every hit is
at a different cell**, even before imposing the height cutoff.
No coefficient can have the five transform primes needed for the
existing carry. Independent joins gave the same counts.

In fact every nonzero relation in this range has some nonzero
coefficient divisible by **none** of these primes. If h contains
both zero and nonzero entries, a transition gives A or B in
absolute value. Otherwise its entries are all signs. The product
of the n successive relative signs, including the negated wrap,
is −1. Since n is even, both relative signs must occur. That
requires both \(A+B\) and \(A-B\), which never have simultaneous
hits. This argument concerns the specified coefficient size and
transform. Other representations can have different costs.

Direct enumeration of 117,850 polynomial/root pairs at
\((n,A,B)=(2,7,2),(4,4,1),(4,5,2)\) agreed with the lattice at
height \(2(A-B)-1\). The doubled relation \(2(A-BX)\) gives
a coefficient exceeding \(A+B\) when the height limit is removed.

## Decision and reproduction

The two-axis grid passes the shallow supply test. Retire reuse of
the present proof and carry on this grid. Reopening it requires
both a cheaper proof source and a timed way to work with the
two-base modulus within the small price margin. Leave the 42-bit
campaign budget at 95,750.485438 conditional T4-years.

Run in the [offline one-thread environment](gfn_discovery_prefix42.md#reproduction).

~~~sh
python -B gfn_discovery_homogeneous.py
python -B gfn_discovery_homogeneous_check.py
~~~

The final primary replay used 4.26 M4 user seconds, 4.58 elapsed
seconds and 88,178,688 peak resident bytes. The first census,
added carry check and combined development replay took 4.27, 1.13
and 4.24 user seconds respectively. The independent census used
1.08 M4 user seconds and 53,477,376
peak resident bytes. The independent group order and transform
checks from standard input used 2.06 CPU seconds and 55,132,160
peak bytes. All work was local. No full target powers were built.
