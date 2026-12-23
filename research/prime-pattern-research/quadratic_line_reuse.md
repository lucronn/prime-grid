# How often can a divisor be reused in one actual scan?

## Protocol · 2026-12-18

The [product](quadratic_line_packed.md) and
[ternary character](quadratic_line_character.md)
use a single coefficient for each supplied divisor
or oriented root. Test whether computing that
coefficient once can cover a material share of the
remaining positions **after** the two gcds and
the wheel through \(Y=2^{36}\). Allow the factors
of the screened candidates to have any distribution
consistent with the quartic. Use the actual uniform
odd affine draw of \(W=2^{26}\) positions in the
full \(R=2^{252}\), with either fixed sign. A single
repeated rational prime is enough to count the
whole pair, even if they have different orientations.
Also count incidences on one raw root separately.
Count an unordered pair once for every common
prime. An endpoint with no partner cannot use any
nontrivial squarefree row twice on that scan.

1. Use the [exact pair inclusion law](quadratic_line_stride.md).
   For \(Y<p\le 2^{58}\) apply a two-group finite
   density calculation on every non-exceptional
   root. Try lower orders \(13,12,9,6,5,2\)
   and upper \(14,13,10,7,4\) with the verified
   prefix through 65,536. Check them on every
   hit count up to 32 per group, with a missing
   final-term control. For the upper bound
   allow all four roots even at exceptional primes.
   For the lower bound remove divisors of \(AD\)
   using the bit count. Charge distinct positions
   congruent modulo \(W\), including on different
   roots, before applying the lower bound.
2. Use explicit prime progression bounds on the
   seven dyadic intervals from \(2^{36}\)
   to \(2^{43}\), with endpoint log rounding
   and partial summation. Use Brun–Titchmarsh
   to \(2^{58}\), then all integers to \(R\).
   Above \(R\) use the degree and bit length.
   Account for all finite endpoint errors.
3. On the previously labeled miniature lines,
   both signs, use the wheel through 63 and both
   gcds. For powers of two through the smaller
   of 32 and the whole line, compare all gcd
   pairs with grouping by prime and by root.
   Exhaust every start and odd step on the lines
   through 64 positions. Include a constant-step
   counterexample to the unrestricted sampling law.
   Use only known miniature factorizations.
4. Charge the raw draw, sieve, acquisition, proof,
   replay and reserve. Bound the expected number of
   isolated survivors, the chance of a 1% affected
   share and the probability of any shared prime
   above \(2^{58}\). Test a larger cutoff only if
   needed for a 99% bound. Count an entire affected
   position as free for the most favorable reuse
   comparison. Reject common divisors as a tenfold
   shortcut if even this fails. This test does not
   cover implementations sharing arithmetic among
   rows that have distinct supports.

One low-priority local thread. No target norms,
target sieve, prediction labels or accelerator.

### Refinement before arithmetic

In the upper density bound use the wheel alone.
Drop the two gcds for this direction to ensure
the progression step is coprime to every wheel
prime. Also evaluate the same upper profile to
\(2^{64}\). For the remaining tail retain only
the two split residue classes in the square term
and charge the mixed term separately by the
ordinary harmonic sum. Compare with the planned
integer-only tail. For the smaller-height check
use direct pair tests first, then independent
factor-to-row aggregation on the same labels.

### Cross-check after the first replay

The dyadic method gave 35.545 to 47.118 shared
pair/prime incidences and the above-64 tail below
0.000245. Test the prime-researcher improvement
with two integrations by parts on the complete
reciprocal-square integral, upper profile
\(16,13,10,9,6\) to \(2^{45}\), and the two-class
Brun–Titchmarsh bound thereafter. Require the
result to lie inside the dyadic enclosure.
Also price the probability that any selected
pair has composite gcd, union bounding products
of two large primes or the square of a prime.
Above the raw period use the degree and total
factor count only. Check square and mixed-product
roots on the miniature and include synthetic
repeated-factor controls if needed.

## Pair counts on the actual screened line

A nonunit divisor shared by two labels contains
a common prime. Count an unordered pair once for
each shared rational prime, writing \(C\) for
this total. Write \(C_1\) for the total with
the same raw root at that prime. A pair with
several common primes may contribute several
times. The number of labels with any shared
factor is at most \(2C\). Every label outside
that set requires its own nontrivial divisor
support if a method enumerates actual incidences.

Let \(n_p\) be the global number of screened
positions at which \(p\mid N_i\), and \(n_{p,r}\)
the corresponding counts in classes modulo
\(W=2^{26}\). By the [exact pair law](quadratic_line_stride.md),
\[
 EC=\frac{W^2}{2R^2}
 \sum_{p>Y}\left(n_p^2-\sum_{r\bmod W}n_{p,r}^2\right).
\]
A power-of-two scan never visits a class of
indices modulo its length twice. For any pair
from different classes the inclusion probability
is exactly \((W/R)^2\). Apply this formula at
each separate root for \(EC_1\). No prime-density
or independence assumption enters.

### Screen fractions along a fixed root

After both gcds, prime divisors are fully split,
\(p=\pm1\bmod16\). There are at most four roots
and exactly four for \(p\nmid AD\). For any one
nonexceptional root with \(Y<p\le2^{58}\), the
step \(p\) is prime to every wheel and additional
gcd modulus. The class length is at least
\(2^{194}\). For an upper bound use just the wheel
through \(Y=2^{36}\), valid also at every exceptional
root beyond \(Y\). The minimum length through
\(2^{64}\) is \(2^{188}\).

Use the [two-group polynomial](quadratic_line_isolation.md)
for the lower bound and its [even variant](quadratic_line_deep.md)
for the upper bounds. The same fixed prefix through
65,536 has 6,526 classes and product under .206.
For reciprocal masses \(s_-,s_+\) in that prefix
use \(x=2.352727-s_-\) as outer cap. At profile
\(d_0,\ldots,d_t\), each approximation charges
\[
 \sum_{j=0}^t\frac{x^js_+^{d_j+1}}{j!(d_j+1)!}
 +\frac1H\sum_{j=0}^t\binom{2^{33}}j
              \sum_{i=0}^{d_j}\binom{6526}i
\]
for prefix truncation and endpoints at length
\(H\). Below, subtract the repeated-pair losses
at indices two and four in the order-five Taylor
polynomial. Above, add \(.206x^5/5!\) to the
complete-period cap .09267034. Each profile
passed 1,089 pointwise controls.

| Bound | Orders | Maximum \(p\) | Endpoint bits | Fraction | Failed without last term |
|---|---|---:|---:|---:|---:|
| Lower | 13,12,9,6,5,2 | \(2^{58}\) | 185 | \(>.08536039\) | 28 |
| Upper | 14,13,10,7,4 | \(2^{64}\) | 175 | \(<.09485534\) | 29 |
| Upper | 16,13,10,9,6 | \(2^{45}\) | 195 | \(<.09358311\) | 29 |

Write \(\alpha\) for the lower fraction times
\(1-2^{58}/R\), and \(\beta_b\) for an upper
fraction times \(1+2^b/R\) at \(b=45,64\).
These charge rounding of the progression lengths.
At a nonexceptional prime through \(2^{43}\),
\(n_p\ge4\alpha R/p\), and each congruence class
modulo \(W\) has at most \(4(R/(Wp)+1)\) entries
by CRT. The summand including its prefactor is
therefore at least
\[
 8W^2\alpha(\alpha-1/W-2^{58}/R)/p^2.
\]
An upper bound through \(2^b\) is \(8W^2\beta_b^2/p^2\)
with all roots admitted. For the same-root count
divide both bounds by four, applying them once
per root with the factor four removed from each
individual count.

### Reciprocal squares of the possible primes

For both split classes together,
\(\theta(t)=t/4+E(t)\) with
\(|E(t)|\le4.144\sqrt t\) through \(10^{13}\).
On each \((x,y]=(2^j,2^{j+1}]\) for \(36\le j<43\),
partial summation against \(t^{-2}\) gives main
term \((1/x-1/y)/4\) and error bounded by
\[
 4.144\left(x^{-3/2}+y^{-3/2}
             +\tfrac43(x^{-3/2}-y^{-3/2})\right).
\]
Divide the lower and upper results by \(\log y\)
and \(\log x\) respectively. For the lower bound
subtract \(9227578/Y^2\), charging every possible
prime of \(AD\) above \(Y\) by bit length. This
leaves over \(1.3540023\cdot10^{-13}\).
The upper through \(Z=2^{43}\) is
\(1.411424\cdot10^{-13}\) before refinement.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.9](https://arxiv.org/pdf/1802.00085#page=8)

The independent prime-researcher refinement
integrates \(1/(t^2\log t)\) directly. For
\(a=\log Y,\ b=\log Z\) the upper is
\[
 \frac14\left(\frac{1-1/a+2/a^2}{Ya}
           -\frac{1-1/b}{Zb}\right)
 +\frac{7\cdot4.144}{3Y^{3/2}a}
 <1.395172\cdot10^{-13}.
\]
Integrate by parts twice on the tail integral,
bounding the last positive integral by its
initial logarithmic factor times \(1/Y\).
For the theta error use both endpoints and
integrate the derivative of the decreasing
weight against \(\sqrt t\), leaving the lower
endpoint twice and the integral of the weight
divided by \(2\sqrt t\). Above \(Z\),
Brun–Titchmarsh gives at most \(t/(2\log(t/16))\)
primes in the two classes up to \(t\). Partial
summation bounds their reciprocal squares by
\(1/(Z\log(Z/16))<4.205525\cdot10^{-15}\).
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For \(U<p\le R\), dropping the screen gives
\(n_p\le4(R/p+1)\). The all-integer tail costs
at most \(32W^2/U\). Retaining the two residue
classes in the square term and bounding the
cross term by the ordinary harmonic sum gives
\[
 8W^2\left(\frac1{8(U-16)}+
              \frac{2(1+\log R)+1}{R}\right).
\]
At \(U=2^{58}\) this reduces .5 to about .015625.
At \(2^{64}\) the charge is below .000245.
For \(p>R\), a degree-four polynomial with
nonzero leading coefficient occupies at most
four slots. Each label has at most
\(\lfloor(4k+2)/252\rfloor\) such prime factors.
By \(\binom n2\le3n/2\) for \(n\le4\) this
remaining charge is below \(1.24\cdot10^{-54}\).
In particular the probability of even one
common prime above \(2^{64}\) is below .000245.

### What the gcds could save

The first estimate gave \(EC<47.118\). The
improved bounds, using the tighter profile
through \(Z\), are
\[
 35.5452<EC<45.3859,\qquad 8.8863<EC_1<11.3467 .
\]
With [global screened density](quadratic_line_parity_tree.md)
in [.09034256,.092728], the expected number of
survivors exceeds 6,062,786.57. Fewer than 90.772
are affected on average. More than 6,062,695.8
are isolated in expectation. For equal cost per
survivor, even making every affected label free
improves the ratio of expected costs by less than
**1.000015×**. This also allows free gcd setup.
A bulk gcd screen would additionally have to
construct the values, remove shared composites
and pay for the tree. At the one-millisecond
raw charge and the ten-day deep screen, two
proof paths and 75 reserve days leave 227.780069
days for all selection work.

By Cantelli with variance at most
\(W\cdot.092728(1-.092728)\), the risk of fewer
than six million survivors is at most .001431.
Markov at 60,000 affected labels plus the
[165-million strike overrun](quadratic_line_deep.md)
gives a combined probability below **.002954**
of shortage, overrun or at least one percent
affected. This uses an unconditioned draw with
explicit overrun costs. No assertion about a
deliberately chosen exceptional stride follows.

### Almost all gcds are one or a single prime

If the gcd is composite there is a common
divisor \(pq\) with primes \(p,q>Y\), possibly
equal. Write \(S\) for the upper bound on the
sum of reciprocal squares over both split
classes above \(Y\), including the tail. For
distinct primes with \(pq\le R\) there are at
most 16 roots, hence at most \(32R/(pq)\)
positions. The pair law and an unordered sum
cost \(256W^2S^2\). For \(p^2\le R\) every
surviving root is simple since \(p\nmid cd\)
by the two gcds. There are at most four lifts.
The cost is at most \(32W^2S/Y^2\).
Above \(R\) each product still hits at most
16 positions, with at most
\(\binom{\lfloor(4k+2)/36\rfloor+1}2\)
such products per input. Multiply this by
\(15W^2/(2R)\). The three terms sum to less
than **\(2.382\cdot10^{-8}\)**. Thus a repeated
composite divisor row is exceptionally unlikely.
Distinct divisors might still be summed together
without enumerating the rows.

## Controls

Run [quadratic_line_reuse.py](quadratic_line_reuse.py)
with the [one-core command](quadratic_line_supply.md).
On 280,406 miniature screened pairs, direct gcds
gave 2,395 common prime incidences, 451 sharing
the same root, and seven composite gcds.
The grouped counts agreed on 38 width choices,
including 11,712 realized pair incidences over
21,504 exhaustive scans. Two simple square moduli
and three mixed products passed the lift counts.
In a period of eight with fixed unit step, the
pair 0,1 appears in a length-two scan with chance
\(1/8\), exceeding the random-stride bound \(1/16\).

The final replay used 1.57 CPU seconds, 1.59
wall seconds and 60,309,504 bytes peak RSS on
one low-priority M4 thread. The first pass used
1.60 CPU seconds. No accelerator, target powers,
new prediction set or full sieve. No throughput
credit for ordinary shared-divisor reuse.
