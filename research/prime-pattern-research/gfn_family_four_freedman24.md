# Can shared gate outcomes concentrate enough survivors to justify selective screening?

## Protocol before sampling signs · December 24, 2026

The [selective price bound](gfn_family_four_selective24.md#a-necessary-concentration-of-survivors)
leaves a gap when a timed screen costs exactly the fraction
of row and column keys used. A 0.1% saving through 85 bits
requires a rectangle with more than $R s$ distinct base
survivors, with $R=1545090/.692427$ and $s=(r+c)/5350$.
This is the least restrictive of eight combinations of
trial, yield and lookup rule. Upper-bound every base count
by counting just the progression primes $q=1+2^{24}t$
with $2^{18}\le t<2^{60}$ after the released 40-bit cut.
The omitted initial and final gates only delete products.

Use the [primitive odd-part model](gfn_family_four_even.md)
with fixed two-part and quadratic signs and independent
uniform higher coordinates across input primes and q.
Keep all dependence between products induced by shared
coordinates. Prove a one-sided tail by revealing one q
at a time. Include the off-diagonal covariance from
two-row minors. Union over all rectangles, including any
chosen using the outcomes. Require a combined failure
bound below $10^{-10}$, including sign sampling.

For marginal means use 32,768 uniform independent addresses
with replacement from the full 2,675-square grid, including
ineligible and already struck addresses. On each, count how
often the necessary sign holds in one common harmonic sample
of $2^{20}$ proposals. Choose one of 42 dyadic bands uniformly,
then t uniformly in the band, then accept with probability
$2^{\lfloor\log_2 t\rfloor}/t$. Count only primes verified by
FLINT. A strike requires $(z/q)2^{(q-1)/4}=(-1)^t\bmod q$.
Require at least 16,100 compatible draws on **each** address.
Use this to test a .55 upper marginal survival limit with
at most 10,000 exceptional addresses. The two replications
use independent integer seeds 20261224501 and 20261224502
for proposals and 20261224511 and 20261224512 for addresses.
Require both to pass. Compare packed quadratic symbols with
direct modular powers and an intentionally untwisted control.
Use the same fixed sign rule on both trials.

Independently check the martingale variance, integer key
thresholds and exponents on one low-priority CPU thread.
Challenge the proof on exact small cases with simultaneous
hits. No deep divisibility observations, primality labels,
reserved cut outcomes, GPU or cloud work. In case of
success retire the selective extension for the 0.1% target
under the stated model. The other hypotheses of the
pricing comparison remain necessary.

### Repricing plan after both sampling checks passed

Keep .692427 as the common minimum fraction of keys per
unit of quota in the proof. Reprice all eight cases with
this same conservative fraction. Use both pure proportional
charges and the fixed share from the two M4 trims. Compare
the largest percentage of the matched campaign fee with
the earlier .052% bound. Use the prior Decimal price upper
bound including setup, grant slope and integer sign jumps.
No optimization over the harmonic samples or the exceptions.

## Result

The new ceiling under the M4 trim fit is **21.574 conditional
T4-years**, below **.0235%** or 1.000235× in all eight cases.
Even with every timed charge proportional to used keys the
ceiling stays below .1%. These are upper bounds at matched
gross odds on each eligible inventory. The assumed random
coordinates and the measured shallow stock are different
kinds of evidence. No executable search has saved any work.

## Sign coverage without observing higher coordinates

For any fixed address let $H$ sum $1/t$ over compatible
primes in the stated band. A live primitive product at this
address survives all these gates with probability
$\prod(1-1/t)\le e^{-H}$, conditional on signs in the
[shared-coordinate model](gfn_family_four_twist.md#inventory-and-independence-checks).
For ineligible addresses define H by the same sign test,
without assigning any survival probability.

Under independent proposal draws the sign count has mean
at most $2^{20}H/42$. Sampling counts repeats. Counting
only proven primes permits any omitted primes. If
$H<\log(20/11)$ the mean is below $\mu=14925.656$.
A count of at least $h=16100$ then has probability at most
$\exp[-h\log(h/\mu)+h-\mu]<e^{-45}$. This is the exponential
moment bound for Bernoulli counts. A union over 32,768
addresses is valid even though they share one sample of
primes. If more than 10,000 addresses have insufficient H,
the chance of missing all of them is at most
$\exp(-32768\cdot10000/2675^2)<e^{-45}$. Thus over both
replications the probability of a false certification is
below $2(32768+1)e^{-45}<1.877\cdot10^{-15}$ under ideal
independent draws. Fixed seeds give replayable simulations.

The [sample replay](gfn_family_four_freedman24.py) packs
the signs of all 82 seed primes. It uses Jacobi symbols in
the first run and quadratic reciprocity with tables of
squares in the second. Every q is 1 modulo 8. XOR of the
axis masks and the required sign counts mismatches, even
for products with repeated primes or even factors. Across
the two runs 65,536 direct modular powers agreed.
Omitting the twist changed 16,452 and 16,551 decisions.

| Proposal seed | Accepted t | Prime draws | Distinct q | Minimum compatible | Mean | Maximum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20261224501 | 726,778 | 34,638 | 34,562 | 16,945 | 17,319.443 | 17,669 |
| 20261224502 | 726,386 | 34,192 | 34,126 | 16,739 | 17,095.600 | 17,452 |

The respective SHA-256 digests of ordered 8-byte products
followed by 4-byte counts, all little endian, are
7c0336da43fdffa61608ba9b3cd0b9613d3da14b96793a4a43a7ba2f6e4ff085
and 728d49704e247eb79c942608d74ec900ecaf7e2d80d7514b8f3e5fb52eb0ebb3.

## A one-sided bound for a shared strike

Fix a rectangle and take the D **distinct** live products
it can address at 40 bits. Write S for the number surviving
the retained gates. Repeated addresses do not create extra
trials. At most 10,000 exceptional addresses imply at most
that many exceptional distinct products, hence
$E[S]\le .55D+4500$ on the certified sign condition.

Adapt the [earlier fixed-list argument](gfn_discovery_rational_supply.md#choosing-a-formula-after-the-screen)
to a rectangle of distinct fourth-power products.
Reveal the independent gate vectors one q at a time and
take the conditional expectation of S after each reveal.
For product i still alive just before a gate, let $I_i$
be the strike indicator, $p_i$ its current probability
(zero or $1/t$), and $a_i$ its probability of surviving
all later gates. Its contribution to the martingale
increment is $a_i(p_i-I_i)$. With $T=2^{18}$ the entire
increment is at most $D/T$. Large simultaneous losses can
violate an absolute jump bound. Only the upper bound
enters this tail.

The sum of conditional variances on every path has diagonal
terms bounded by $D/2$. Indeed dropping all earlier survival
indicators increases the diagonal sum, and
$2a_i^2p_i(1-p_i)\le a_i^2-[a_i(1-p_i)]^2$ telescopes
over the gates of each row. For an ordered pair use the
[minor bound](gfn_family_four_even.md#arithmetic-and-inventory)
with determinant gcd $\Delta$. The positive covariance
is at most $(\gcd(t,\Delta)-1)/t^2$ for compatible rows
and zero if either is incompatible. The future weights
are at most one. Summing the positive bounds, counting all
multiples of each $e\mid\Delta$, costs at most
$1/[e(T-e)]$ per totient term before multiplication by
the number of alternatives. The existing seven-strip
count gives .156006639 per product rounded up. Thus take
$V=(1/2+5/32)D$ for the whole predictable variance.

For upper jump b and deviation x the one-sided
[Freedman inequality](https://doi.org/10.1214/aop/1176996452)
gives

$$
 \Pr\{S-E[S]\ge x\}\le
 \exp\{-x^2/[2(V+bx/3)]\}.
$$

For completeness the conditional exponential moment
of a centered increment X is at most
$\exp(\lambda^2 E[X^2\mid\text{past}]/[2(1-\lambda b/3)])$
for $0<\lambda b<3$. The exponential series proves the
quadratic majorant for $0\le X\le b$ using
$j!\ge2\cdot3^{j-2}$ for $j\ge2$. For $X\le0$ its
quadratic Taylor polynomial is already an upper bound.
Iterate after subtracting the conditional variance term
in the exponent, then choose $\lambda=x/(V+bx/3)$.

## From one rectangle to every adaptive choice

Put $\delta=.692427$, $R=1545090/\delta$ and
$L(s)=4442222s+585447$. For any quota $K\ge1545090$
and any $m\le K$ charged tests, a violation of
$s\ge\delta m/K$ requires $s<\delta$ and $S>Rs$.
Only $s>s_0=R/2675^2$ can qualify by raw area.
The [address bound](gfn_family_four_selective24.md#how-many-keys-must-a-selective-screen-use)
gives $D\le sL(s)$. Hence the deviation needed is at least
$sg$ with $g=R-.55L(\delta)-4500/s_0>203232$. Substituting
$b=D/T$ and using that $s/L(s)$ increases, the tail exponent
is at least

$$
 \frac{s_0g^2}{2L(s_0)(.65625+\delta g/(3T))}>3912.
$$

There are at most $2^{5350}$ choices of the two sets.
Their joint failure probability is below $3.56\cdot10^{-89}$.
Including the sign-sampling error gives less than
$2\cdot10^{-15}$ for a false certificate or a violating
rectangle under these models. This is a bound for the
frozen grid and all later choices of keys. It does not
establish that the actual prime-coordinate sequence is
random. No restriction to independent product outcomes
was used.

The [independent check](gfn_family_four_freedman24_check.py)
bounds each of the seven root intervals separately using
the raw axis endpoints. The ordered excess falls to
.084065894 rounded up. With $V=.6D$ a sweep over all
1,722 feasible key totals puts the smallest exponent at
5,374.86 or greater, at 3,704 keys and at least 1,544,888
survivors among at most 2,534,615 addresses. Relaxing the
marginal limit to .56 still gives 3,837.12. An exact
five-product tree with three shared gates checked all
41 internal nodes and 1,296 terminal paths. Covariances
of both signs and zero occur. The smallest increment
is $-25/6$ against a proposed two-sided cap of $5/2$.

## Cost and reproduction

The [prior exchange proof](gfn_family_four_selective24.md#bounding-a-mixture-of-arbitrary-depths)
now permits .692427 in place of the deterministic key
fraction. The M4 linear fit gives an effective timed
fraction .8586743664 or higher. Using the archived rates,
the same setup groups, largest class charge, warmed fees,
retry slope and rounding, the upper bounds in T4-years
are as follows. Each displayed bound rounds up.

| Lookup | Panel | Base bits | Quota | Key cost only | M4 fit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Immediate | 8 | 84.4375 | 1,547,383 | 85.021 | 16.117 |
| Immediate | 8 | 84.4375 | 1,563,021 | 90.572 | 18.472 |
| Immediate | 9 | 84.4375 | 1,547,383 | 84.173 | 15.517 |
| Immediate | 9 | 84.4375 | 1,563,021 | 89.685 | 17.838 |
| Deferred | 8 | 84.5625 | 1,545,090 | 91.898976 | 21.574 |
| Deferred | 8 | 84.625 | 1,559,549 | 75.449 | 14.022 |
| Deferred | 9 | 84.5625 | 1,545,090 | 80.881 | 15.045 |
| Deferred | 9 | 84.5625 | 1,560,705 | 85.635 | 17.397 |

The most favorable proportional saving is below 91.899
on a quote above 91,899. The .1% test passes narrowly.
The largest M4-fit percentage is .02347511% rounded up.
These are incremental bounds for later windows through
85 bits, with no credit toward full delivery. The price
model assumes sufficient stock, field GRH, the stated
conditional terminal law and transfer of device costs.
Deterministic proof and independent confirmation are common
fees. No funded job count or observed prime yield changes.

In the [offline environment](gfn_family_four_crowd24.md#replay-and-cost)
run separately with one low-priority thread.

~~~sh
nice -n 19 python -B gfn_family_four_freedman24.py
nice -n 19 python -B gfn_family_four_freedman24_check.py
~~~

On the M4 the full replay used 4.00 CPU / 4.01 wall seconds
and 120,832,000 bytes peak resident memory. The independent
check used .11 / .12 seconds and 17,924,096 bytes. The first
sampling pass before repricing used 4.07 / 4.30 seconds.
Combined CPU time was 8.18 seconds, with no GPU or cloud
allocation.
