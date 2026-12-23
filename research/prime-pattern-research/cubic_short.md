# Small arguments for the cubic parity

## Protocol · 2026-12-16

The [uniform-argument obstruction](cubic_factorial.md)
leaves open small arguments. Try a distribution proposed
by the prime-researcher agent. Choose primes \(\ell<X\)
independently with mass proportional to
\(\log\ell\cdot w(\ell/X)\), where \(w(t)=t-t^3\)
and \(X=2^{192}\). Then \(b,ab,a^2b\) each fit in
576 bits, including unreduced products. Use the one-anchor
and 20-round [twist rule](cubic_unit.md). Under GRH
for the needed cubic Dirichlet characters, try proving
a uniform bias below \(10^{-15}\) for every product of
up to four target-size moduli, including characters
on single prime factors. Explicitly allow nonunits
and finite precision in sampling. Try to remove the
hypothesis or the prime generation cost.

Retain the four-moment supply assumption on TF28.
Use any fixed pair of distinct prime factors of each
eligible composite to dominate the call count.
A mixed pair of first answers costs three calls, two
zeros cost only two, and successful rounds force
alignment at the chosen prime pair. Find a bounded
cost envelope using only two factors per candidate,
then price the covariance between two such envelopes
on the shared draws. Require a stop after three calls
per position on average, at most one full proof and
full replay, 76 days reserved and a conditional chance
of at least 50%. Report the cap and rate sensitivity
and the cost of producing, preprocessing and reading
these small words. An argument reduction alone gives
no target speedup unless the unit parity can also be
computed in time.

Check the envelope against exhaustive ternary labels
up to six factors. On all split primes through 127
and their distinct pairs compare the character
expression for alignment and the actual residue law
of the weighted prime draw at \(X=2^8,2^{12}\).
Verify the explicit constants by rational bounds.
Use a separate direct check of the weight sampler or
an exact sampler avoiding the logarithmic weights,
and preserve the reserved candidate sets. No ranking
benefit will be inferred from these controls.

### Unconditional translated variant before testing

The agent also proposed a single random origin \(R\)
as anchor, with 20 challenges \(R+s_j\) using independent
uniform 192-bit offsets, shared across TF28. Use a word
of \(4(n+28)+128\) bits for \(R\). Reject zero challenges
and charge the prime loss. Split any chosen prime pair
\(p,q\) at \(pq=2^{200}\). For small product try a
completed character sum on each random offset, and for
large product use a pattern bound at the larger prime
with fixed offsets. For the cost bound condition on all
offsets, charge repeats as failure, and pay in full for
every position containing a prime that divides a nonzero
difference among the 21 shifts. Bound their number by
the bit length of the product of differences and the
pairwise coprimality of TF28. For the rest, sum the
prefix probabilities by Fourier expansion on a chosen
pair and subtract the saving from two initial zeros
in challenge one. Use CRT for joint cost, checking the
same three-call price and assumptions. Test the prefix
inequality for all split prime pairs through 127 with
shifts \(0,1,2,3,4,5,6\) by direct counting and compare
with complete cubic sums. Test the two-zero saving and
exception handling separately. These arguments retain
one full-width origin and are outside the short-prime
experiment.

### Sampling and finite controls before measurement

For the 192-bit draws, propose at most \(2^{21}\)
uniform integers, each with a uniform 96-bit ticket.
Use acceptance probability \(w(t)\log\ell/134\) rounded
down with a 128-bit log series and 96-bit comparison.
Reject composites first with a cheap small-prime filter
and 64 independent strong tests per surviving proposal,
charging the worst-case sampling error. Run one
diagnostic seeded bank at 20261216 and compare the
acceptance thresholds at small primes with high-precision
logarithms. Track draws, tests and setup time. Under
the translated rule, permit rejection at zero and
inspect both zero and nonzero shifts. Check every
complete cubic sum with all seven shifted sites on
the finite grid, using all exponent words in
\(\{0,1,2\}^7\) except the constant zero word.

## What is being priced

Use the [TF28 supply and moment model](cubic_unit.md)
with \(S=7766338\) pairwise coprime candidates
\(N=k2^{332192807}-1\) beyond trial division through
\(B=2^{28}\). There are no proper prime powers among them.
Each composite that can pass a noncube anchor has at
least two distinct split prime factors \(p,q\). Fix
any such pair for analysis. No implementation is given
these factors. Treat any nonunit challenge as a failure
through the ordinary three-bit rule, including zero.

Choose one anchor \(a\). Query \(U_N(a)\) and continue
only on one. For 20 challenges \(b\) use the shortened
test on \(b,ab,a^2 b\). On a prime with a good anchor
every nonzero challenge succeeds. At a chosen split pair
let the two additive cubic character labels of the
anchor be \(\alpha,\beta\in\{1,2\}\). Then for any
successful challenge the two labels \(u,v\) of \(b\)
must satisfy
\[
 \beta u-\alpha v=0\bmod3 .
\]
Equivalently a nonprincipal cubic character of conductor
\(pq\) must equal one at \(b\). This necessary condition
also prices false passes in the presence of further
prime divisors. It is not sufficient for a proof.

For costs, stop a bounding process once the pair
fails the anchor or ceases to align. Until then charge
three calls per round, saving one whenever this pair
already forces the first two bits to be zero. This
dominates the actual count even if other factors
make only one of the first two answers zero. A prime
that fails the anchor costs one call. Charge 61 extra
calls for the first retained prime. Charge any composite
pass and any retained prime with a zero challenge as
failure of the budget.

Use the first four modeled joint moments for the
probability of at least one retained prime. If the
anchor label law on any four prime positions differs
from independent uniform ternary labels by at most
\(\tau\), use \((2/3-\tau)^j-\tau\) on lower odd
terms and \((2/3)^j+\tau\) on upper even terms,
\(1\le j\le4\). This also accommodates a prime zero
probability below \(\tau\) when CRT uniformity is
used instead. The resulting lower estimate before
other risks is about 0.538254.

For an ideal per-position call mean at most \(u\)
and joint transcript error at most \(\delta\) for
any two positions, set \(m=u+61\delta\). With an
extra deterministic charge \(A\) for exceptions,
use the [previous second-moment calculation](cubic_price.py)
\[
 V=S m(61-m)+3\cdot61^2 S^2\delta,\qquad
 \Pr(\text{overrun})\le
 \frac{V}{V+(S(3-m)-61-A)^2}.
\]
This uses only the dominating processes. The proof and
full independent reproduction follow the selector,
and their time is reserved even if most positions fail.

## Short prime arguments, conditional on GRH

The 21 shared prime draws need 504 bytes of stored
arguments. All products for all positions can be
prepared once. Each of the 60 challenge arguments
uses at most 576 bits, so even a fixed-width table
plus the anchor costs only 4,344 bytes.

### Uniformity calculation

Write \(X=2^{192}\) and take a primitive nonprincipal
cubic character \(\chi\) of conductor \(f\) dividing
a product of at most four target integers. It is even.
Let \(W=\sum_{\ell<X}\log\ell\,w(\ell/X)\) over primes.
For dyadic \(Y\), the valuation formula for the central
binomial coefficient gives
\[
 \psi(Y)-\psi(Y/2)\le\log\binom{Y}{Y/2}\le\psi(Y).
\]
The upper estimate \(Y\log2\) for that binomial logarithm
and a dyadic sum bound \(\psi(X/8)\) by \((X/4)\log2\).
The lower estimate at \(X/2\) gives a difference at least
\((X/4)\log2-\log X\). On \([1/8,1/2]\), \(w\ge3/32\).
All higher prime powers together have weight at most
\(\sqrt X\log X\) by summing over bases up to \(\sqrt X\).
Thus \(W>0.016X>X/100\).

The Mellin kernel of \(w\) on the unit interval is
\(K(s)=2/((s+1)(s+3))\). Apply the explicit formula
by shifting the integral of
\(-L'/L(s,\chi)K(s)X^s\) from \(\Re s=2\) to the
left. The quadratic decay permits the usual sequence
of horizontal lines avoiding zeros. The trivial zeros
at \(0,-2,\ldots\) contribute less than one in total
absolute value. At \(-1,-3\) the functional equation,
the gamma logarithmic derivative at the corresponding
half integers and \(|L'/L(2,\bar\chi)|<1\) bound the
kernel residues by \((\log f+5)(X^{-1}+X^{-3})<1\).

**GRH is used here.** For a nontrivial zero
\(\rho=1/2+i\gamma\), \(|K(\rho)|\le2/(9/4+\gamma^2)\).
The completed logarithmic derivative at 2 gives
\(\sum_\rho\Re(2-\rho)^{-1}\le(\log f)/2+1\).
Indeed the real constant in the partial fractions
cancels by symmetry about the critical line and
\(|L'/L(2,\chi)|\le-\zeta'/\zeta(2)<1\).
The zeros cost at most
\((4/3)\sqrt X((\log f)/2+1)\). Removing prime powers
and using \(\log f\le4(n+28)\log2\) bounds the absolute
prime bias by
\[
 \frac{100}{X}\big[\sqrt X((2/3)\log f+2+\log X)+2\big]
 <7.76\cdot10^{-19}.
\]
For up to four local labels a nonconstant Fourier
coefficient uses just such a primitive character on
the active factors. Omitting all primes dividing the
full product costs less than \(1.47\cdot10^{-47}\)
in probability by the logarithm of that product.
Fourier inversion on at most \(3^4\) values, this
missing mass and the ticket rounding below together
give total variation at most \(\tau=10^{-13}\) per
draw. This bound covers all labels needed for any
pair of the dominating processes. It avoids a product
of error bounds over all prime factors of one candidate.

### Sampling and prices

Propose an integer in \([0,X)\) uniformly with an
independent 96-bit ticket. On a prime accept with
probability \(w(\ell/X)\log\ell/134\) rounded down.
Compute \(\log\ell\) by extracting a power of two and
using the first 40 odd terms of the series for
\(2\operatorname{atanh}z\), \(0\le z\le1/3\), at
128-bit fixed precision. Each fixed power loses at
most \(9/8\) last-place units by geometric decay.
Including the divisions, tail and at most 192 multiples
of the log-two error gives less than \(2^{16}\) such
units. The rounded ticket probability differs by
less than \(2/2^{96}\). Renormalizing costs at most
\(2\cdot13400/2^{96}<2^{-80}\) in total variation.
The small-prime filter and ticket precheck in the
[implementation](cubic_short.py) only avoid work.

With ideal independent random draws, \(2^{21}\)
proposals have expected accepted count over 150. The
chance of fewer than 21 is below
\(\exp(-129^2/300)<2^{-79}\). For setup only,
64 independent strong tests on each possible proposal
give total false-prime risk at most \(2^{-107}\).
Charge both events together below \(2^{-78}\). The
seeded timing control uses a deterministic generator.
A prize proof requires a separate deterministic test
of the target integer.

Under the ideal ternary law both anchor labels are
nonzero with probability \(4/9\). In each challenge
the pair forces the first two zeros in two out of nine
cases, so expected cost is at most \(25/9\) per reached
round. Continued alignment has probability \(1/3\).
Hence \(u=1+(4/9)(25/9)(3/2)=77/27\). Use
\(\delta=21\tau,\ A=0\). A false pass costs at most
\((1/3+\tau)^{20}\) per composite by independent
draws conditional on the anchor. Weighted arguments
are positive and smaller than any target prime so
zero challenges on prime inputs cannot occur. The
overrun bound is 0.00097310 and any false pass costs
at most 0.00222737 across all positions. The conditional
lower discovery estimate is **53.5053%**.

This distribution needs an additional hypothesis about
cubic characters. Existing uniform large-conductor
bounds for incomplete sums do not supply that conclusion
on this tiny prime range. If a pair's ratio character is
one on every allowed prime, products of those primes
cannot break its alignment.

## One long origin without the GRH assumption

Take a single uniform word of \(4(n+28)+128\) bits.
Set \(a=R\bmod N\) from that word and use \(b_j=R+s_j\)
modulo \(N\), with the same 20 fresh 192-bit offsets
across all positions. This takes 166,096,914 bytes
including offsets. The three arguments have the form
\(R^{i+1}+s_j R^i,\ i=0,1,2\). The three powers can
be prepared once per position. This version still
needs a full-width origin. CRT gives total variation
at most \(2^{-128}\) from the uniform joint origin law
on up to four candidates. Abort on an integer collision
among the 21 offsets including zero at cost at most
\(210/X\). The following bounds on composite passes
are unconditional in the offsets before any such abort.

**Composite risk.** With \(pq\le2^{200}\), condition
on the origin. For a good anchor the necessary character
\(\theta\) has conductor \(pq\). The elementary
completed interval bound from the primitive Gauss sum
and the harmonic sum is
\[
 \left|\mathbb E_{s<X}\theta(R+s)\right|
 \le \sqrt{pq}(1+\log(pq))/X<2^{-84}.
\]
Here the average means the interval starting at zero,
and complete periods vanish. The indicator at one
is at most \((1+2\Re\theta)/3\), also at a nonunit.
All offsets are independent given the origin. The
chance of passing is at most \((1/3+2^{-84})^{20}\).

Otherwise let \(p>2^{100}\) be the larger factor.
The chance of a shift collision there is at most
\(210(2^{-100}+1/X)\). At fixed noncolliding offsets,
the anchor at \(q\) is good with probability at most
\(2/3\) under uniform CRT. For each good residue
fix the origin modulo \(q\).
For each of two good anchor labels at \(p\), the
20 other labels there are then prescribed by the
alignment equations, or the pair has already failed.
For a fixed word of \(d+1\) nonzero-base labels on
distinct shifts modulo \(p\), the probability is at
most \(3^{-(d+1)}+d/\sqrt p\). Expand the indicators
as character sums, permitting \(1/3\) at a zero
site for an upper bound. Every nonconstant term
has at most \(d+1\) distinct linear factors and some
exponent nonzero modulo three, so the complete Weil
bound applies. With \(d=20\), the large-pair bound is
\[
 (4/9)3^{-20}+(4/3)20\cdot2^{-50}
            +210(2^{-100}+1/X)<1.275\cdot10^{-10}.
\]
Use the larger of the two bounds plus the CRT error
per position. On a prime a zero challenge requires one
of just 20 origins. Charge the union of those losses
by \(S(20\cdot2^{-128}+2^{-128})\).

**Call tail.** Now fix any bank of distinct integer
offsets. The product of nonzero differences has fewer
than \(210\cdot192\) bits of logarithmic size. At most
1,440 positions contain a divisor of this product
larger than \(B\), by pairwise coprimality and the
sieve. Pay \(A=61\cdot1440\) for them, whether or
not their identities can be computed. On every other
chosen pair, all shifts are distinct at both primes.

For a fixed choice of the two good anchor labels,
expand the anchor indicators and \(r\) alignment
conditions. The term constant in the alignment
expansion contributes \(3^{-r}/9\) per choice.
Each extended anchor indicator has mean \(1/3\),
including its value \(1/3\) at zero. For each
nonconstant alignment term, some shifted factor has
a nonzero exponent at **both** primes. At either
prime the normalized complete sum is at most
\(r/\sqrt p\) or \(r/\sqrt q\), including any
additional anchor character. The sum of absolute
expansion weights is at most one for this fixed
anchor choice. Adding all four choices bounds the
chance of reaching round \(r+1\) by
\[
 (4/9)3^{-r}+4r^2/\sqrt{pq}
 \le (4/9)3^{-r}+4r^2/B.
\]

For the first challenge, any prescribed nonzero-base
labels on the two sites at a prime occur with probability
at least \(1/9-1/\sqrt p-2/p\) by the same expansion,
subtracting both possible zero sites. There are
four good anchor label pairs and two orders for
the forced initial zeros. Thus the expected saving
is at least \(8(1/9-2^{-14}-2/B)^2\). It follows that
\[
 u=1+3\sum_{r=0}^{19}((4/9)3^{-r}+4r^2/B)
       -8(1/9-2^{-14}-2/B)^2<2.901454.
\]
Conditionally on the offsets, two positions have
independent uniform origins up to \(\delta=2^{-128}\).
The cost bound is uniform over all these fixed banks,
so it also bounds the unconditional risk. The overrun
risk is below 0.00284455 and the any-composite risk
below 0.00222737. The modeled lower estimate is
**53.3181%**. Only the label calculation here avoids
GRH. The prime supply and the runtime remain modeled.

## Empirical checks and what is missing

~~~sh
/usr/bin/time -l nice -n 15 python3 -B cubic_short.py
/usr/bin/time -l nice -n 15 python3 -B cubic_short_check.py
/usr/bin/time -l nice -n 15 python3 -B cubic_price.py
~~~

[Finite controls](cubic_short_check.py) covered 1,089
ternary patterns, 242 forced savings, all 30,604
nonconstant seven-site cubic sums, 338,695 CRT origins,
637 prefix probabilities and 91 first-round saving
bounds. There were 151 six-round aligned origins.
The collision example at shifts \(0,1,7,14\) marked
exactly 7 and 13 among the split primes. On the
weighted distribution at \(X=256,4096\), the largest
single-prime character magnitudes were 0.21335 and
0.04545. Maximum pair alignment probabilities were
0.50211 and 0.38382. These small examples would be
poor substitutes for the target bias proof.

The diagnostic bank took 12,193 proposals and 1,683
strong tests in 0.107 seconds on an Apple M4. Its
largest argument had 574 bits. The threshold checks
used 70-digit decimal logarithms. Python 3.14.6,
[prices and sampling](cubic_short.py), finite controls
and original-price replay used about 0.46 CPU seconds,
0.54 summed wall seconds and at most 23 MiB RSS.
No new candidate labels or holdouts were consumed.

The full allowance is 23,299,014 queries, 76 days
for setup including draws, mask, staging, extraction
and retries, and 25.72 T4-days each for a Lucas proof
and independent reproduction. After three modeled
products per call at 6.6899224 ms apiece, the remaining
time per parity is **0.86179 seconds**. At twice and
three times that product price it falls to 0.65095
and 0.44012 seconds. Actual reduction, scalar products,
lookups, transfers and any evaluator preprocessing
must fit the combined budget. A separate symmetric
independent-rate sensitivity at common shifts of
25%, 50% and 100% yields 52.84%, 50.20%, 39.12%
for the weighted rule and 52.66%, 50.01%, 38.93%
for the translated rule after charging risks.

**Open evaluator.** Neither estimate is an achieved
search rate. Computing even one parity on the unknown
modulus is still open at that price. The short-prime
version limits the input to a fixed list of 61 small
integers. For the translated version, applying the
fresh-argument circuit bound to the anchor still
charges all preprocessing involving the origin. The
uniform-search median stays near 325,150 T4-years.
