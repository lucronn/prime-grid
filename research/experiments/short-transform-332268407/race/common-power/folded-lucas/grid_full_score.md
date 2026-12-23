# Does the diagonal predict new primes?

The installed viewer's winning shift of **2,310** gave 44,648 prime
pairs in another 4,915,200 pairs outside the picture. After accounting
for small divisors, the expected count was 44,586.59. The difference
was **0.62 reference standard deviations**. A fitted score using
every bit of the destination also failed to improve selection on
the new data. [Replay](grid_full_score.py) · [Viewer and eleven earlier samples](grid_census_diagonal.md)

## Test on unseen rows

The installed worker checked 9,818,625 placements and reproduced
60,179 matches, width 150, from diagonal 31,881 to 34,191 in the
viewer. The model using only visible lengths and divisibility through
719 predicted this shift. The factors of 2,310 are 2, 3, 5, 7 and 11.
A pair at that distance always shares its divisibility by each.

I kept both signs and the earlier line selection and continued to the
next 16,384 rows per direction. For \(-886\le z\le-737\) and
\(\sigma=\pm1\), the source and destination are
\[
 A=1+32768j+\sigma z,\qquad B=A+\sigma\,2310 .
\]
All 600 progressions have distinct residues modulo 32,768.
Training used \(196609\le j\le212992\), the last previous sample.
Testing used \(212993\le j\le229376\). Any pair sharing a divisor with
the product of primes through 719 at either endpoint was removed for
the adjusted comparison. FLINT tested the remaining endpoints.
An independent progression sieve in reverse order reproduced the counts.

| Pairs | Eligible | Prime A | Prime B | Both prime | Expected | Observed / expected |
|---|---:|---:|---:|---:|---:|---:|
| All | 4,915,200 | 216,557 | 216,764 | 44,648 | 19,100.48 | 2.33753 |
| Both clear through 719 | 165,440 | 85,861 | 85,942 | 44,648 | 44,586.59 | 1.00138 |

Expectations pair the two lists at random within blocks of 256 rows on
each signed line, conditioning on both prime counts and eligibility.
For s eligible pairs with a and b prime endpoints, the mean is \(ab/s\)
and the variance is \(ab(s-a)(s-b)/(s^2(s-1))\), with zero variance
at \(s\le1\). Adding the previous eleven samples gives 569,567 matches
versus about 569,258.5 across **58,982,400** pairs before screening.
The adjusted excess is 0.91 reference standard deviations. This is a
comparison with random re-pairing of ordinary primes. The [separate
historical exponent test](grid_census_diagonal.md#matched-historical-rows)
finds one match among 14 Mersenne discoveries against 0.93 expected.

## Fitting a score to the two halves

Split each B into 16 low bits and 17 high bits, encoding each bit as
a sign. For each of 272 products of a low sign and a high sign, fit
a weight of +1 or −1 by the sign of its covariance with primality on
the 166,080 training survivors. Give zero covariance weight +1.
Freeze the weights, sum the weighted products, and take the highest
scoring half with ties ordered by a fixed independent permutation.
The test labels are revealed after scoring. A separate calculation
checked all 272 weights by counting equal bits and reproduced 1,191
scores by a direct loop.

| Screen on B, with A clear through 719 | Selected | Primes | Random mean | Reference SD |
|---|---:|---:|---:|---:|
| Through 719 | 82,720 | 42,899 | 42,971.00 | 101.61 |
| Through 2,657 | 69,965 | 42,897 | 42,970.69 | 91.05 |

The second row uses the same frozen score. The reference draws the same
number of survivors uniformly without replacement. One low-priority
CPU replay used 0.188 s to generate and label the training sample and
fit the score, then 0.0544 s to score and sort the test survivors.

For a positive control take the 256 primes from 727 through 2,657.
Write \(B=l+65536h\). For each p, give the low side a unit coordinate
vector at \(l\bmod p\) and the high side one at \(-65536h\bmod p\).
Their dot product is exactly \([p\mid B]\). Counting matches excluded
**25,509 composites** while keeping all 85,942 primes. The prime
fraction rose from 51.95% to 61.42%. The comparisons took 0.106 s.
Striking those same residue classes along the progressions took
0.00898 s and agreed at every position. Both methods begin with the
same survivor lists and trial primes. The timings cover the additional
screen only.

## Limits for the separate prize-size progression

These bounds apply to the [independent odd walks](grid_full_parity.md)
on the progression \(n=1\bmod 2q\), where q is a product of 216,697
distinct 512-bit primes. They use \(2^{28}\) raw positions and up to
14 choices with binary feedback. The campaign gets every trial strike
through the stated cutoff for free. It may read every low half in one
walk on one side and every high half on the other. Fix all other walks,
the slope, partition cell, coins and screen transcript, and follow the
path of failed proposals. For each slot the decision to nominate it
anywhere on this path must meet the condition in its row of the table.
The bounds concern that entire decision, including ranking across slots.

| Information used to decide | Free screen | Upper bound on finding a prime |
|---|---:|---:|
| 272 fixed binary products | \(2^{50}\) | 0.04887% |
| 440,000 fixed binary products | \(2^{50}\) | 49.821% |
| 900,000 fixed binary products | \(2^{28}\) | 49.405% |
| Exact unit-vector score on 131,072 equally spaced levels | \(2^{50}\) | 42.774% |
| Exact unit-vector score on 262,144 equally spaced levels | \(2^{28}\) | 41.462% |
| Unit-vector score with decision gap \(1/2400\) | \(2^{50}\) | 48.367% |
| Unit-vector score with decision gap \(1/5000\) | \(2^{28}\) | 48.858% |

The real score is a dot product of two vectors of norm at most one,
with arbitrary dimension and arbitrary functions of the respective
halves. The decoder can be nonlinear. The exact grid condition concerns
the value before any rounding. For the gap condition every accepted
score is separated from every rejected score by at least the stated
distance on the actual transcript. A real-valued network with
unrestricted access to both halves can fall outside all three models.
Fourteen choices are a comparison budget. Costs for proving candidates
on this progression differ from [direct Mersenne timings](grid_census.md).

### Derivation

Use the [rectangle bound](grid_full_parity.md#the-sieve-bound-for-the-chosen-candidates)
with cost C when the nomination matrix on a rectangle of area R has
nuclear norm at most \(2^C\sqrt R\). A matrix of unit-vector scores
has nuclear norm at most \(\sqrt R\) by the product of the Frobenius
norms of the two vector tables. Entrywise products keep this property
by tensoring vectors. Any absolutely convergent power series of
coefficient mass at most \(2^C\) therefore works by the triangle inequality.

**Binary products.** Each of D fixed inputs to a Boolean decoder is
a product of two signs, one from each side. Expand the decoder on the
whole sign cube into Walsh characters. Each character factors as a
product of two signs. Parseval bounds squared coefficient mass
\(\sum_S\widehat f(S)^2\) by one. Cauchy–Schwarz bounds absolute mass
by \(2^{D/2}\), so \(C=\lceil D/2\rceil\) suffices. The list of
products is fixed before reading their values.

**Exact score.** Suppose the full rectangular extension of the score
takes values in \(r_j=-1+2j/D,\ 0\le j\le D,\ D\ge1\).
Interpolate decoder values in \([0,1]\), assigning arbitrary such
values to unused levels. For interior k let
\(\phi_k(z)=(z-r_k)/(1-r_kz)\), and at the two endpoints use
\(\phi_k(z)=z-r_k\). Put
\[
 P_j(z)=\prod_{k\ne j}\phi_k(z),\qquad L_j(z)=P_j(z)/P_j(r_j).
\]
The L functions are one at their own knot and zero at all others.
On the unit circle the interior factors have absolute value one
and derivative bounded by \((1+|r_k|)/(1-|r_k|)\le D\).
Thus \(|P_j|\le4,\ |P'_j|\le4D^2\). All poles are outside the closed
unit disk. Parseval for the derivative and Cauchy–Schwarz with weights
\(1/k\) bound the sum of absolute Taylor coefficients by
\(4+4D^2\pi/\sqrt6<12D^2\).
In \(1/|P_j(r_j)|\) the interior terms \(1-r_k r_j\) pair to give
factors at most one, with at most one unpaired term bounded by two.
The ordinary spacing product gives
\[
 1/|P_j(r_j)|\le 2(D/2)^D/(j!(D-j)!).
\]
Summing the absolute masses for all j gives at most
\(24D^2 D^D/D!\le24D^2e^D\). Take C as the ceiling of its binary
logarithm using the latter bound.

**Real score with gap.** Write the score as \(\cos\theta\) and use
both signs of each angle on the circle. Cosine is 1-Lipschitz, so
the two decision sets have angular distance at least the gap
\(\delta=1/b\). Convolve the indicator of the \(\delta/2\)-neighborhood
of the accepted angles with the following kernel divided by its mean,
using normalized circular measure. Set \(d=68b,\ m=2b,\ r=d+m-1\).
\[
 K(\theta)=T_d\big(\sec(\delta/4)\cos(\theta/2)\big)^2
 \left(\frac{\sin(m\theta/2)}{m\sin(\theta/2)}\right)^2 .
\]
Here \(T_d\) is the Chebyshev polynomial. Its square has even parity
so K has integer trigonometric degree at most r. The nonnegative
kernel has mean at least \(K(0)/(2r+1)\) by bounding each Fourier
coefficient by the mean. Also \(K(0)\ge e^{d\delta/2}/4\) from
\(\operatorname{arcosh}(\sec x)\ge x\) for \(0\le x<\pi/2\).
Outside angular distance \(\delta/2\) the first squared factor is at
most one. The second factor has mean \(1/m\). The normalized tail
is at most \(\epsilon=4(2r+1)e^{-d\delta/2}/m<4.8\cdot10^{-13}\).

The convolution is an even polynomial in cosine with values in
\([0,1]\). On the actual transcript it approximates the decision
within \(\epsilon\). Its cosine coefficients are bounded by two.
The Chebyshev recurrence bounds the absolute monomial mass by
\(2(r+1)(1+\sqrt2)^r\). Use the ceiling of its binary logarithm
for C. The sum of smoothed decisions is at most
\(14+2^{28}\epsilon\) on the failure path. Each actual nomination
gets weight at least \(1-\epsilon\). Apply the rectangle bound to
the smoothed matrices at this enlarged budget and divide by
\(1-\epsilon\). The replay evaluates all ceilings with Arb intervals.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_full_score.py
~~~
