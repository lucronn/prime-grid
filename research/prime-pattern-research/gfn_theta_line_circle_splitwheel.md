# A split-only wheel for primitive real norm records

## Protocol before the finite calculation · December 21, 2026

Use rank one of the [positive progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Replace the odd product of primes from five through
\(2^{25}\) by the longest consecutive prefix of split
primes \(p\ge5,\ \chi_8(p)=1\) fitting the same bit
length. Check also the stricter cap of the original
product itself. Require the next split prime to exceed
the cap. Keep the binary shift 112,000,000 and N equal
to two modulo three. Reject a real norm record when
the coordinates share a prime. Check prime multiplicity
and the mean record count over the actual starts by
Möbius removal and the real Dirichlet character.

Predict that the apparent gain in the prime rate over
raw w is almost entirely reproducible by sieving those
same starts at the omitted inert primes. Compare
primitive records directly with ordinary survivors
on the **same** supply through the last split prime.
Require the residual ratio to be within .001 of one.
Use the product cancellation to certify its sign if
the endpoint control permits. Test whether one more
ordinary sieve band reverses a gain. Include prime
generation, CRT dimensions, discarded common factors,
ordinary progression marks, endpoint fragments and
proof plus independent replay. No independence on
the labels is required for the one-draw ratio.

Before accepting a finite constant, compare two
integer counts and bracket the product by outward
integer rounding. Check all tiny powers and
mixed products on the relevant congruence class.
Compare equal-start direct enumeration of ordinary
and primitive points with the two divisor formulas,
the conditional count at inert primes and the
cancellation of all finite Euler terms. Hold out a
larger shift and cutoff. Omit the common-factor test
and the inert-prime correction as negative controls.
Reject any identity on a counterexample. Use one
low-priority M4 thread, aim under 1.5 CPU seconds,
no physical candidate, GPU, cloud or training.

### Refinement after the first segment

The native prefix gave 1,978,875 split primes through
67,116,601 with a first excluded prime of 67,116,649.
The partial products put the residual change near 7.4
parts per million. Use the maximal numeric cutoff just
before that excluded prime. Compare the next 496 and
497 direct primes including the first excluded split
one. Try bounding the omitted square product by all
integers coprime to 2,310, and refine if necessary.
Compute both proof quotas at the original two density
settings including padded generator and random-draw
failure charges. Hold prime rates fixed across the
direct and record populations by counting their
identical prime numerator.

### Extension after the matched quota check

The first 497 consecutive primes beyond the cutoff
more than offset the small change in expected density,
with the same integer quota. Now use only the next
496 and 497 **inert** primes. Every primitive record
already avoids every such prime, so both sides then
exclude the identical additional factors. Recompute
the two extended quotas and verify every logarithmic
threshold independently with rational series bounds.

## The matched populations

Use one-based rank one. Let \(S\) be the product of
the primes \(p\ge5,\ \chi(p)=(2/p)=1\) through Z.
Let I denote the product with \(\chi(p)=-1\) over
the same interval. Extend the character by zero
at even integers. The [native prefix](gfn_theta_line_circle_splitwheel.c)
gives the following integer counts.

| Product | Prime count | Bit length |
| --- | ---: | ---: |
| All primes from five through \(2^{25}\) | 2,063,687 | 48,402,918 |
| S through 67,116,601 | 1,978,875 | 48,402,897 |
| S with 67,116,649 included | 1,978,876 | 48,402,923 |
| I through \(Z=67116648\) | 1,979,363 | 48,413,877 |

Thus the same S is maximal for either cap. Choose Z
one less than the next split prime. Set
\(F=2^{112000000}S\) and take \(N=1+Fw\), with w
uniform on the same odd step-six progression satisfying
\(Fw=1\bmod3\) and
\(2^{332192808}\le Fw<2^{332192808}(1+2^{-26})\).
There are
\[
 W\ge \frac{2^{332192808-26}}{6F}-1>2^{171700000}
\]
different starts and different N of at least 100
million decimal digits, with zero prior exclusions.
As in the [original supply](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts),
the residue two modulo three excludes squares and
the binary valuation excludes odd powers using
\(2N<2^{3\cdot112000000}\). Here a raw candidate
can have inert factors.

Use the [real norm count](gfn_theta_line_circle_edges.md#after-subtracting-adjacent-values)
\(R(N)\) of \(x^2-2y^2=N,\ 0<2y<x\).
Write \(C(N)\) for its restriction to \((x,y)=1\).
Every prime contributes one record. At a prime
divisor of a primitive norm, y must be invertible
and \(2=(x/y)^2\), so every odd prime divisor
is split. Every primitive record therefore passes
the direct sieve at I, as well as **any additional
inert primes**. A composite can have multiple
primitive records. The direct population is the
actual same set of starts after rejecting
\((N,I)>1\), with one slot per survivor.

### Mean primitive count on these starts

Let \(X=2^{166096418}\) and
\(L=L(1,\chi)=\sum_{k\ge0}1/((2k+1)2^{k+1})\).
For \(A\in\{S,I\}\) put \(A_\pm=\prod_{p\mid A}(1\pm 1/p)\).
Write \(\mu_0,\mu,D\) for the mean ordinary count,
mean primitive count and direct surviving fraction.
Up to absolute error below \(2^{-5600000}\) in each,
\[
 \mu_0=\tfrac43 L S_-,\qquad
 \mu=\tfrac43 L S_- I_- I_+
             \prod_{p>Z}(1-p^{-2}),\qquad D=I_- .           \tag{1}
\]

To see the second identity, Möbius inversion on
the common coordinate divisor gives
\[
 C(N)=\sum_{r^2\mid N}\operatorname{mobius}(r)
        \sum_{\substack{d\mid N/r^2\\ d<\sqrt N/r}}\chi(d).
\]
All inner levels remain nonsquares congruent to one
modulo eight. For \((rd,6S)=1\) the condition
\(r^2 d\mid N\) specifies one class of the start
index modulo \(r^2 d\). The strict inequality
\(r^2 d^2<N\) cuts out a suffix. Noncoprime rd give
no hits. Replacing each count by suffix length over
\(r^2d\) costs at most \(X(1+\ln X)/W\) in the mean.

The character restricted to \((d,6S)=1\) has partial
sums bounded by \(2^{1978878}\) by inclusion-exclusion
and the ordinary character bound two. Its infinite
reciprocal sum is \((4/3)L S_-\). Summation by parts
at \(\sqrt N/r\) and summation over r with weight
\(1/r^2\) cost at most
\(2^{1978880}(1+\ln X)/2^{166096404}\). Extending
the outer sum to infinity adds at most
\(2/(2^{166096404}-1)\). Its Euler product now has
\(1-p^{-2}\) at every prime outside \(6S\), as
in (1). Using just \(r=1\) recovers \(\mu_0\).
The direct sieve removes one class at every prime
of I, giving \(|D-I_-|\le I/W\) by complete periods.

If P is the number of actual primes among the W
starts, independent draws of slots with replacement
give success rates \(P/(W\mu)\) and \(P/(WD)\).
The numerator is identical without any independence
assumption on the candidate labels. Thus the primitive
to direct success multiplier when there is a prime
is \(D/\mu\). In particular
\[
 \frac{\mu}{D}
 =L\prod_{3\le p\le Z}(1-\chi(p)/p)
                \prod_{p>Z}(1-p^{-2})+O(2^{-5600000}).
\]
The omitted inert-prime factor accounts for the large
apparent gain over sampling the raw progression.

### Finite bounds and reversal

The native pass uses an odd segmented sieve. For
each product keep an interval of integers times
a common binary power, multiplying by the next
factor and then shifting out bits below the leading
96 with downward and upward rounding. The upper
endpoint before a step is at most \(2^{96}\), and
each factor is below \(2^{27}\). The 128-bit
intermediate including the upward correction fits.
This proves containment inductively. A separate
[quotient count](gfn_aligned_supply.py) checks the
prime counts at Z, at the 497th further prime
and at 70 million. Bound L after 100 terms with
error \(2^{-100}\). For the residual square product
use
\[
 1-\frac{480}{2310(Z-2310)}
 \le \prod_{p>Z}(1-p^{-2})\le1 .
\]
Indeed there are 480 reduced classes modulo 2,310.
On each, sum reciprocal squares by the integral
from one full period before the first integer above Z.
The [checker](gfn_theta_line_circle_splitwheel.py)
adds \(2^{-200}\) at both sides of (1) for the much
smaller progression errors.

| Quantity | Bounds rounded outward |
| --- | --- |
| Raw CRT factor \(S_-\) | .3460282778228–.3460282778230 |
| D | .2700994474958–.2700994474960 |
| Ordinary \(\mu_0\) | .2875380753886–.2875380753888 |
| Primitive \(\mu\) | .2700974479685–.2700974488049 |
| \(\mu/D\) | .9999925970697–.9999926001659 |
| \(D/\mu\) | 1.00000739988–1.00000740299 |

Uniform primitive records have about 3.70236745
times the raw prime rate. The direct sieve already
gives 3.70234004 times that rate. Discarding common
content removes about 6.0655% of ordinary records.

The next 496 consecutive primes multiply the direct
population by .9999926104491, and the next 497
through 67,126,219 give .9999925955519. For a fully
matched correction, use the next 496 or 497 **inert**
primes alone. Their multipliers are .9999926108834
and .9999925959880 respectively, through 67,134,341
for 497. These four values are rounded to 13 decimal
places. The whole-period error for the enlarged wheel
is still below \(2^{-200}\) since the additional
product has fewer than 13,419 bits. With consecutive
inert additions, 497 is the first count for which
the direct prime rate exceeds the primitive one.
The record population loses zero slots under the
same additional sieve. Beyond Z, the matched inert
comparison leaves all newly encountered split factors
available on both sides.

## Equal odds and work

Use independent uniform slot draws with replacement.
Use the [existing rate](gfn_theta_line_linear.py)
\(p_{25}(\rho)\) at \(\rho=1,.99\) as a model for
the labels conditional on the first 25 bits of sieve
depth. Extrapolate to the same Z-screened supply by
\[
 p_D=p_{25}(\rho)/\prod_{2^{25}<p\le Z}(1-1/p),
 \qquad p_C=p_D D/\mu .
\]
The intervening survival product is .9615386078836
to 13 places. For the additional inert sieve divide
\(p_D\) by its own population multiplier. This rate
calibration is a projection, while the relative rates
at fixed P follow by counting. Keep the [original
debits and price](gfn_theta_line_circle_cofactor.py)
for the common comparison. With
\[
 \delta=.0040042001+1.2^2/(2^{25}-1)+2^{-127},\qquad
 t=\left\lceil\frac{\log(1-.500087571661-\delta)}
                        {\log(1-p)}\right\rceil ,
\]
the two population endpoints give the same integer t
in each row. The checker inflates the rate denominators
by \(2^{-180}\) in both directions and verifies the
rounding with rational logarithm bounds independently
of Decimal evaluation. For \(f=1-.500087571661-\delta\)
use \(z=(1-f)/(1+f)\) and
\[
 2\sum_{j=0}^{29}z^{2j+1}/(2j+1)\le-\log f
 \le 2\sum_{j=0}^{29}z^{2j+1}/(2j+1)
       +2z^{61}/(61(1-z^2)).
\]
For \(-\log(1-p)\) use \(p+p^2/2\) and
\(p+p^2/(2(1-p))\).

| Supply | Nominal tests | .99 tests | Nominal T4-years | .99 T4-years |
| --- | ---: | ---: | ---: | ---: |
| Direct through Z | 5,055,056 | 5,106,117 | 1,183,901.701292 | 1,195,860.259679 |
| Primitive records | 5,055,019 | 5,106,080 | 1,183,893.035839 | 1,195,851.594226 |
| Direct plus 496 inert or 497 inert | 5,055,019 | 5,106,080 | 1,183,893.035839 | 1,195,851.594226 |

The same rounded quotas also held at both consecutive
extensions. The price is 75 days plus \(t+1\) times
7,390,834.534344016 seconds, retaining the whole-panel
width cap, one deterministic [base-three proof with
discriminator](gfn_theta_line_linear.md#certificate)
on each attempted input and an independent replay
on the winner. The comparison assumes generation and
reserves fit their fixed allowance. At Z the record
arm saves 37 attempts at either density, 8.665453
T4-years each, .000731940% / .000724621% or
1.000007319× / 1.000007246×. On the matched inert
extension the rounded test saving is 0%, 1.0000×.

### Direct acquisition

At each inert p exactly one residue of the start
index j is forbidden, \(-N_0/(6F)\bmod p\), with
\(N_0\) the first candidate. A length-n block can be
marked in at most
\(1.274460234781n+1979363\) strikes, plus setup
and scanning. The [native pass](gfn_theta_line_circle_splitwheel.c)
sums \(\lfloor2^{60}/p\rfloor\) and adds one per
prime for the upper bound. Another 497 inert primes
add at most \(497+497n/Z\) strikes. A contiguous
block needs its own dependence model.

For the independent draw comparison generate one
of the \(p-1\) allowed index residues at each
prime, then use one CRT reconstruction modulo I.
Append a uniform multiple of I with multiplier in
\([0,\lceil W/I\rceil)\). Reject if the index reaches
W. All direct survivors occur once, with failure
probability at most \(I/W\). The larger inert wheel
uses the corresponding extended product. Even at
the extended size, after setup the direct comparison
needs one CRT output with 1,979,860 prime components
per proposal. This includes all rejected slots if
the run aborts on the first out-of-range index, a
risk below \(2^{-200}\) across the campaign.

### Record acquisition

Use the [uniform padded sampler](gfn_theta_line_circle_plant.md)
for the single rank, with \(M=6F\), first and last
levels \(N_0,N_1\). The local counts are \(2^{s+2}\)
at \(2^{s+1}\) for \(s=112000000\), four at three,
and \(p-1\) at each split p. For example use any
\(a\ne0\bmod p\) with
\(x=(a+a^{-1})/2,\ y=(a-a^{-1})/(2\sqrt2)\).
For \(p=7\bmod8\) a root is \(2^{(p+1)/4}\).
For \(p=1\bmod8\) take a random nonzero element
to the power \((p-1)/8\). With probability one half
the resulting z has order eight, detected by
\(z^4=-1\), and \(z+z^{-1}\) is a root. At most
192 trials at each such prime give failure risk
below \(2^{-171}\) over the full setup.

Each CRT pair has
\[
 b_y=\left\lceil\lfloor\sqrt{(N_1-1)/2}\rfloor/M\right\rceil,
 \quad
 b_x=1+\left\lfloor(W-1)/(2\sqrt{N_0})\right\rfloor
\]
possible slot counts on the two axes. Lift y to
the selected positive representative. Lift x from
\(\lceil\sqrt{N_0+2y^2}\rceil\) through the selected
position in its class. Check the upper endpoint,
strict cone and gcd. Every primitive record has
one slot. Both unrounded slot ranges exceed \(2^{100}\)
by the W and M bounds. Thus padded volume divided
by W is at most
\[
 \frac{8}{3} S_-\,\frac{1+2^{-24}}{2\sqrt2}
       <.326238710 ,
\]
including the square-root spread of the endpoints.
The acceptance fraction exceeds .8279135. For the
two densities take \(\lceil t/.824\rceil\) proposals,
6,134,732 / 6,196,700 respectively. Hoeffding bounds
shortage by \(\exp(-2\lceil t/.824\rceil(.003)^2)
<2^{-128}\). Each local configuration and the two
slots together can be drawn by one mixed-radix
integer. With 256 extra fair bits, reject at the
largest complete multiple of the range. Even including
all root setup draws, fewer than \(2^{30}\) such
calls give total random-integer failure below
\(2^{-226}\). Together the shortages and aborts fit
the \(2^{-127}\) allowance for either arm.

Each record proposal uses two CRT outputs with
1,978,875 split components each, the binary and
ternary components, lifting, square-root, strict
cone, range and gcd checks and reconstruction of N.
At the nominal cap this is up to 24,279,735,573,000
split-component positions versus 10,005,790,809,328
inert-component positions for direct sampling at Z
or 10,008,229,917,340 for the extended direct sieve.
These counts allow shared product-tree preparation
and make no assumption of equal time per component.
At Z only 44.575847 / 44.130082 seconds per padded
record proposal of **additional** work over total
direct generation could fit the modeled test saving.
The extended direct arm leaves no such time allowance.

## Reproduction and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_splitwheel.py
~~~

The [checker](gfn_theta_line_circle_splitwheel.py)
builds the native helper with the local C11 compiler
in a temporary directory. The three small cutoffs
5, 13 and 17 used shifts 3, 4 and 5. The first
65 starts produced 52 direct survivors, 50 primitive
records and 28 primes. The next 79 produced 52, 48
and 32. The transfer run of 45 gave 28, 23 and 13.
All 189 candidate counts matched direct real points
and Möbius inversion. Dropping common-content
removal added 11 records. There were 24 candidates
with multiple primitive records. Omitting the inert
square correction failed all three product checks.
The independent short segmented sieve reproduced
the last 497 inert primes and their exact product
ratios lay inside both outward intervals.

The final M4 run used .44 CPU / .61 wall seconds
including compilation. With the two pilots, 1.09
CPU / 1.81 wall seconds, peak 55,640,064 bytes.
No full candidates, training, cloud or GPU work.
No measured elapsed saving. Retain the [matched
projection](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
of 112,704.968230 / 113,828.111210 T4-years
for just over 50% modeled discovery with proof.
Further work would need enrichment surviving the
same additional inert sieve, or a cheaper way of
acquiring and certifying the records.
