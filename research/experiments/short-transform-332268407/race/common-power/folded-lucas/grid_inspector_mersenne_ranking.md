# Can learned residue scores put a Mersenne prime in the first 14 tests?

The predictor's best rank was **2,128th**. It selected none of the 12
historical winners in 14 guesses per band. With these same three inputs,
even choosing a different positive convex score after seeing each answer
leaves at least **175 peers ahead** of every winner under the weighting
rule below. This rules out tuning the powers or mixing weights as a way
to recover the missed winners in these data.
[Offline replay](grid_inspector_mersenne_ranking.py) · [Prize-size limits](grid_inspector_mersenne_occupancy.md)

## Historical comparison

Use the [archived GIMPS list](../../ll-prefix/primes.html.gz). The
ten known winners with exponents from 100,000 to below ten million
supply the initial history. The evaluation uses all 12 winners from
ten million to below 80 million. In increasing order of exponent,
score a whole million-wide band before adding its winner to the
history. For smaller training bands fix the first two decimal digits
as in the [earlier comparison](grid_select_conditional.md). All bands
are disjoint. The analysis conditions on one hit in each chosen band
and predicts its location. It has access to the identity of the bands
containing hits. The choice of features and historical data is
retrospective.

Include every prime exponent in a band. Give it normalized weight
\(w_p\) proportional to \(u_p/(1-u_p)\) using the [LPW heuristic](grid_inspector_mersenne_gaps.md#retrospective-test).
Under independent Bernoulli labels these are the conditional
probabilities given exactly one hit. These populations precede trial
screening, whereas the prize cohort already has public work credited.

For each category r of a feature let O count earlier winners in r.
Let E sum the reference probability masses of r over those same
earlier bands. The learned ratio is \((O+1/2)/(E+1/2)\). Use three
coordinates, taking the natural logarithm of each aggregate.

* Multiply the ratios for residues modulo 4, 3, 5, 7, 11, 13, 17,
  19, 23, 29 and 31.
* Average the ratios for residues modulo 24, 30, 210, 2,310,
  32,766, 32,767 and 32,768.
* Multiply the ratios for six three-bit fields at offsets 1, 4, 7,
  10, 13 and 16, numbering the low bit zero.

For each coordinate \(x_i\), use four alternatives to the reference
with weights proportional to \(w_p e^{t x_i(p)}\), for
\(t\in\{1,-1,2,-2\}\). Normalize within the current band. Start the
13 models at equal weights. After each prediction, multiply their
weights by each model's probability of that winner divided by the
reference probability. Break ties in the mixture by smaller exponent.

| Winner | Peers including winner | Reference rank | Mixture rank | Guaranteed peers ahead under convex weighting |
|---:|---:|---:|---:|---:|
| 13,466,917 | 60,825 | 14,204 | 33,675 | 175 |
| 20,996,011 | 59,336 | 59,228 | 2,383 | 179 |
| 24,036,583 | 58,805 | 30,530 | 46,071 | 178 |
| 25,964,951 | 58,600 | 57,564 | 44,245 | 246 |
| 30,402,457 | 58,120 | 11,745 | 17,138 | 380 |
| 32,582,657 | 57,852 | 16,791 | 43,565 | 253 |
| 37,156,667 | 57,343 | 33,202 | 53,238 | 214 |
| 42,643,801 | 56,915 | 18,280 | 12,426 | 298 |
| 43,112,609 | 56,849 | 3,174 | 16,628 | 176 |
| 57,885,161 | 55,901 | 24,818 | 39,023 | 278 |
| 74,207,281 | 55,050 | 5,666 | 2,128 | 175 |
| 77,232,917 | 55,009 | 6,455 | 24,381 | 206 |

The mixture's joint likelihood was **0.322344 times** the reference.
Its mean rank divided by band size was 48.33%. Two winners ranked in
the first tenth. Across 690,605 slots, even picking the most favorable
individual model separately for each winner with favorable ties only
reached 2,068th. The reference masses of the 14 selected positions
sum to 0.002972 across the observed histories. Zero top-14 successes
alone is unsurprising at that reference rate.

## Bounding all convex reweightings of these coordinates

Allow any finite positive convex function \(F\) on \(\mathbb R^3\)
and rank by \(w_p F(x(p))\). This includes arbitrary nonnegative
mixtures of exponentials with **any real coefficient vectors**,
including products and reciprocal powers of the three aggregates.
The proof concerns exactly these inputs. Other features, transformations
of individual residues before aggregation, and nonconvex scores can
change the ordering.

At a winner z, take a subgradient g of F. A peer y with \(w_y>w_z\)
and \(g\cdot(x(y)-x(z))\ge0\) scores strictly higher by the supporting
hyperplane inequality. If g vanishes, all peers of higher reference
weight qualify. Otherwise rescale each feature by its positive band
standard deviation and adjust g inversely. Normalize g to maximum
absolute coordinate one. One component is now \(+1\) or \(-1\).

Cover each of the six faces of this cube by squares. Write a
standardized displacement with the leading axis first as \((u,v,t)\).
For a square centered at \((a/d,b/d)\) of half-width \(1/d\) on a face,
the minimum dot product multiplied by d is
\[
 \pm d u + a v + b t - |v| - |t|.
\]
Start with the entire face. Count only peers with a weight ratio
above \(1+10^{-10}\) and a positive lower bound over the whole square.
If the count falls short of 175, bisect both dimensions and certify
all four children. Each square in the final cover has at least 175
such peers. The peers may differ across squares.

The replay uses floating-point feature values and integer box bounds.
It scales differences by \(2^{24}\) and rounds. The worst contribution
of rounding alone is \(1.5d\) in these units. It requires a margin
above \(16d\), verifies standardized magnitudes below \(2^{20}\)
and limits d to 4,096 to keep all integer operations within 64 bits.
An independent implementation using floating-point box bounds with a
\(10^{-7}\) margin and a stricter \(1+10^{-9}\) weight ratio reproduced
all 12 counts. The numerical comparison concerns the computed scores.

The [validation calculation](grid_inspector_mersenne_validation.md)
quantifies the evidence required for a future selector to justify
a one-year discovery forecast.
