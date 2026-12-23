# External products chosen to expose factors

## Protocol · 2026-12-18

Use the same two signs separately and the
[one-scan law](quadratic_line_stride.md). After the
\(2^{36}\) wheel and two gcds, allow any collection
of nonzero external integers fixed before the draw.
One choice may use total binary lengths up to
\(2^{64},2^{67},2^{70}\) bits. Charge the first
power of each distinct relevant prime only and
let any common divisor remove the entire position
for free, even in circumstances where a real
algorithm would have to investigate it further.
Include a companion table chosen after the draw
from a fixed menu, with the entire budget granted
to each alternative. Do not assume independence
of alternatives, input factors or candidates.

1. Compare the budgets with a year of streaming
   at 320 decimal GB/s. To overestimate the
   number removed count all split primes between
   \(2^{36}\) and a cutoff. Use the [fixed-root
   bounds](quadratic_line_reuse.md) to \(2^{45}\)
   and \(2^{64}\), and try the shorter upper
   orders \(12,11,8,5,2\) through \(2^{80}\).
   Check the pointwise controls. Use the
   explicit large-argument Chebyshev bound in
   the split classes. Above the cutoff charge
   the maximum remaining number of prime factors
   and an endpoint per root. Compare fixed cutoffs
   \(2^{64},2^{68},2^{72},2^{76},2^{80}\) and
   use the best proved result for each budget.
2. Bound the probability of tenfold screening
   by letting the initial survivors reach
   6.5 million and bounding a downward deviation
   to 650,000 after each library. Also test
   one million. Apply a union bound at 1,
   1,024 and 65,536 choices and charge the
   initial capacity and strike risks once. Find
   the largest certified menu power of two with
   probability below half. Include a test for
   fixed setups assigned by part of the seed.
3. On every smaller \(k=12,14\) line with
   wheel through 63 and the same two gcds,
   use the three fixed external products of
   split primes in \((63,128],(128,256]\)
   and \((63,256]\). Check all starts and odd
   steps at half the full period. Compare
   literal gcds, prime-class union bounds, the
   finite subset variance, and the best menu
   choice for every draw. Include a negative
   control where one prime divisor is chosen
   from each selected composite after the draw.
   Count the true bit budget as well as the
   prior factor knowledge required.

Use one low-priority core and small moduli.
Reject the approach as a tenfold independent
shortcut only within the proved coverage model.
No target-size external product is to be built.

### Menu refinement before replay

Use the prime-researcher separation of a common
prefix and individual tails. Grant every product
all split primes in the prefix. They leave a
common fixed set. Charge its shortage once, then
charge the exceptional coverage of each tail by
the tail's own variance. Split the distance from
the mean to the threshold in fractions \(1/4,1/2,3/4\)
for the common loss. Also check treating the union
of all products as one larger library. For these
two strengthened menu tests add cutoffs
\(2^{84},2^{88},2^{92}\) only if the short profile
still gives a useful positive lower survivor count.
Retain the original comparisons as controls.

### Further test after the first budget bounds

The first method at \(2^{67}\) bits per choice
and 65,536 choices gave a per-draw tenfold risk
below .002446. This alone is insufficient if many
redraws are permitted. Strengthen the tail bound
through \(2^{92}\) with the last short profile,
then allow unscreened charges beyond that point.
Take the smaller of both tail bounds. Price every
draw at 1 ms per raw slot, grant free shared setup
and keep 75 days plus the proof and independent
replay. Test the risks across all affordable draws,
with arbitrary dependence among draws of uniform
marginal law. Check the single-output strategy
that chooses the product and draw adaptively and
makes a uniform guess among remaining labels.
Take thresholds 650,000 and 100,000, and assume
the broad mean ceiling on true primes. Check
the 65,536-choice menu and the largest power of
two certified below half under these assumptions.
A predictor that can prioritize the survivors
is outside this last test.

## Coverage of one product

Take absolute values and multiply the external
inputs. Call the result \(H\), with
\(\log_2 H\le B\). Every possible gcd hit uses
some \(p\mid H\). On the screened population
each is a split prime larger than \(2^{36}\).
Allow the method to remove a position even
if the gcd is the entire input. All bounds
below concern the number of positions left.
A true prime removed this way can only reduce
the success of a uniform guess among those left.

Let \(\alpha_z\) be a lower bound on the raw
fraction surviving **every** prime through
\(2^z\), starting with the two gcds and the
[deep wheel](quadratic_line_deep.md). For any
\(a<b\), write \(s=a\log2,\ t=b\log2\).
For the two split classes modulo 16 together,
the explicit theta error is at most
\(x/(80\log x)\) over the ranges used here.
Partial summation with weight \(1/(x\log x)\)
gives
\[
 4\!\!\sum_{\substack{2^a<p\le2^b\\ p=\pm1\bmod16}}\!\!
 \frac1p\ \le\ \log(t/s)+\frac1{20}
 \left(\frac1s-\frac1t+\frac3{2s^2}+\frac1{2t^2}\right).
\]
The endpoints contribute \(1/s^2+1/t^2\)
inside the parentheses. The integrated error
contributes \(1/s-1/t+(1/s^2-1/t^2)/2\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

For each prime the four possible root progressions
have length at most \(R/p+1\), where \(R=2^{252}\).
Multiply the bound by \(1+2^b/R\) and the
per-progression survival upper fraction at \(b\).
Subtract this even when it overlaps earlier
exclusions. Start with .09034256. The first two
fixed-root profiles are [independently priced](quadratic_line_reuse.md).
The third profile \(12,11,8,5,2\) uses the same
prefix through 65,536 and the bound .09267034
on the wheel product, with a 154-bit endpoint
numerator. All 1,089 pointwise controls passed,
with 29 failures on deleting the last term.

| \(b\) | Upper fraction at a root | Lower raw fraction after full prefix |
|---:|---:|---:|
| 45 | .09358311 | .06940891 |
| 64 | .09485534 | .03594525 |
| 68 | .10677310 | .02945982 |
| 72 | .10677312 | .02334587 |
| 76 | .10677330 | .01756312 |
| 80 | .10677618 | .01207740 |
| 84 | .10682239 | .00685754 |
| 88 | .10756168 | .00184647 |
| 92 | .11939100 | 0 |

Above \(2^z\) the product has at most
\(\lfloor B/z\rfloor\) distinct primes.
Their combined raw coverage is at most
\[
 h_z=4\lfloor B/z\rfloor(2^{-z}+1/R).
\]
This includes all primes greater than \(R\),
at most four positions apiece. For one chosen
product, the surviving raw fraction is at least
\(\alpha_z-h_z\). On the original cutoff grid,
the respective best results are as follows.

| Bits allowed | Cutoff exponent | Lower raw fraction | Expected survivors above |
|---:|---:|---:|---:|
| \(2^{64}\) | 68 | .02578335 | 1,730,291 |
| \(2^{67}\) | 72 | .02160976 | 1,450,206 |
| \(2^{70}\) | 76 | .01674076 | 1,123,453 |

Streaming at 320 decimal GB/s for 365 days
gives 80,732,160,000,000,000,000 bits, strictly
between \(2^{66}\) and \(2^{67}\). The proof
uses the binary length of the external integers
or a bound on the log of their radical. A short
program can implicitly specify a much larger
product. The physical cost of such a program
needs separate analysis.

## Adaptive choice among fixed alternatives

Each alternative is fixed before the draw, and
selection may use the entire observed scan, every
gcd outcome, or any part of the seed. The union
bound charges the number \(M\) of possible final
products. A branch combining several products
counts as their product with its total budget.
If the possible products depend on independent
external randomness, condition on that randomness
first.

For a flag set of fraction \(u\), the count in a
uniform odd affine scan of \(W=2^{26}\) has
mean \(Wu\) and variance at most \(Wu(1-u)\).
For \(T<Wu\), write
\[
 D(u,T)=\frac{Wu(1-u)}{Wu(1-u)+(Wu-T)^2}.
\]
This lower-deviation bound decreases as \(u\)
increases above \(T/W\). Use one if the gap
is nonpositive. An initial count above 6,500,000
costs the upper Cantelli tail using .092728.
Charge this and the [strike risk](quadratic_line_deep.md)
once per draw, even if a method could handle
either event. On all other draws a tenfold gain
requires at most 650,000 survivors.

Three upper bounds on the chance of at most
\(T\) survivors, before adding these charges,
are available.

* A direct union bound gives
  \(M D(\alpha_z-h_z,T)\).
* The union of all prime supports is one product
  with at most \(MB\) bits charged in the tail
  bound. Apply \(D\) once with that larger budget.
* For the common-prefix method let
  \(g=W(\alpha_z-h_z)-T>0\). Give the same
  entire prefix to every product. It leaves
  a common set of density at least \(\alpha_z\).
  If this count falls short of its lower mean
  by less than \(fg\), one of the individual
  tails must cover at least \(Wh_z+(1-f)g\)
  positions to leave at most \(T\). Its variance
  is at most \(Wh_z\). For \(0<f<1\) use
  \[
   D(\alpha_z,W\alpha_z-fg)
   +M\frac{Wh_z}{Wh_z+(1-f)^2g^2}.
  \]
  The two events may be dependent. This is
  the prime-researcher separation of the common
  prefix from the small individual tails.

At \(B=2^{67}\) bits per choice the following
upper probabilities include capacity and strike
costs. Each column uses its best proved cutoff.

| Threshold | Choices | Direct | Union product | Common prefix |
|---:|---:|---:|---:|---:|
| 650,000 | 1 | .00008620 | .00008620 | .00009114 |
| 650,000 | 1,024 | .00235300 | 1 | .00019817 |
| 650,000 | 65,536 | .14530076 | 1 | .00244561 |
| 1,000,000 | 1 | .00009098 | .00009098 | .00010660 |
| 1,000,000 | 1,024 | .00725227 | 1 | .00113748 |
| 1,000,000 | 65,536 | .45885437 | 1 | .02796098 |

For the original tail formula the largest certified
menu exponents with a bound below half are given
in direct, union-product, common-prefix order.

| Bits exponent | 650,000 | 1,000,000 |
|---:|---|---|
| 64 | 18, 11, 27 | 17, 7, 23 |
| 67 | 17, 8, 24 | 16, 4, 20 |
| 70 | 16, 5, 21 | 12, 1, 16 |

These are limits of the tested inequalities,
without a converse on larger menus.

### Redraws and uniform selection

For every prime above \(2^z\), replace the
quantity \(2^{-z}+1/R\) in the tail by
\[
 \max\{.119391(2^{-z}+1/R),\,2^{-92}+1/R\}.
\]
The first term covers primes through \(2^{92}\)
by the short upper profile. The second grants
every root beyond that cutoff. This improves
the common-prefix bound even though the full
lower fraction at 92 was vacuous.

The [cost model](quadratic_line_packed.md)
leaves 238.556792 days before any raw scan.
At one millisecond per slot it allows 307 full
draws, granting free sieve, gcds, external inputs
and menu selection. Consider a strategy that
chooses one draw and one product in any way
and then guesses uniformly among its remaining
labels. With a shortage probability bound \(r\)
per draw and a global prime mean at most 1.30,
success is at most
\[
 307(r+1.30/T).
\]
Indeed off the shortage event the probability
given the chosen survivor list is at most the
total prime count across the draws divided by
\(T\). This counts repeated primes again and
uses only uniform marginals. Predetermine up to
307 such draws, allowing early stopping. A rule
choosing nonuniform future draws from previous
answers needs a different analysis.

| Bits exponent | Per-draw shortage at 100,000 with \(2^{16}\) choices | Yearly success upper | Largest certified menu exponent below half |
|---:|---:|---:|---:|
| 64 | .00009318 | .032597 | 28 |
| 67 | .00010395 | .035903 | 25 |
| 70 | .00014513 | .048544 | 22 |

At threshold 650,000 the corresponding yearly
ceilings are .059936, .152554 and .725605, and
the certified exponents are 21, 18 and 15. This
rejects the specified library and uniform-guess
strategy within the assumed cost model. A ranking
signal among the remaining labels, implicitly
larger prime support, or generating new factors
from the draw can escape this bound.

## Replay

Run [quadratic_line_external.py](quadratic_line_external.py)
with the [one-core command](quadratic_line_supply.md).
All 4,352 half-period miniature draws passed,
including the direct union, individual variance
and seed-dependent controls. The three fixed
products occupied 27, 39 and 66 bits. The third
includes the first two. The best choice removed
20,864 positions across the draws. Using known
miniature factors to construct a fresh product for
each draw removed all 57,280 selected composites
at a mean 154.38 bits. This control had access to
the desired arithmetic evidence in advance. The
final M4 run used 0.52 CPU seconds, 0.54 wall
seconds and 59,408,384 bytes peak RSS. The first
pass used 0.44 CPU seconds. No target powers,
full product, accelerator or new prediction data.
