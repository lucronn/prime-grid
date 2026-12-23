# Pricing prime shifts of one anchor

## Protocol · 2026-12-19

For \(X=2^{2K},K=166490646,\ D=2^{111490646}\)
try one \(A=5D-1\bmod6D,\ X/8\le A<X/4\).
Sample odd \(s\) for \(p=A-6Ds^2\). Require
\(6DA\) nonsquare modulo every prime from five
through \(2^{23}\). Check the actual local product,
number of primes, bit cost of the wheel, probability
margins and number of starts for the proposed
[conditional prime supply](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
Compare two independent descriptions of the survival
product and compute a price using only stated bounds.

Use each independent group of size \(2^j\) starting at
\(j=22\) with one reply on its parity. Stop at the first
odd group and bisect it with \(j\) more replies. Check
the largest final \(j\) that leaves at least half success.
Use a lower intensity \(1.215\cdot10^{-7}\), ordered
pair upper \((1.24\cdot10^{-7})^2\), anchor loss .005,
reader loss .002 and auxiliary loss .000002. Compare
the looser interval \(1.20\) to \(1.26\) in the same
units with .0014 anchor loss. Compare a four-wise
layout with the same marginal probability using the
[previous polynomial construction](quadratic_line_bch.md),
charging the effect on the coefficient mask. No credit
for the availability of a large-scale parity routine.
Check whether the new shape improves the cost of
**acquisition**, including reading its actual addresses.

## Added comparisons after the first price

The actual isolated wheel factor permits a tighter bracket.
For the [fixed straight progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarystraight.md)
check \(1.229\) to \(1.232\) with zero common-center
failure. Also test \(1.22\) to \(1.24\). For the
[one polynomial proposal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryone.md)
check \(1.229\) to \(1.231\) subject to the
\(0.000501\) log tolerance and a .000003 center
debit. Use even orders through six for the square shift
and eight for the straight line. For a single polynomial
on all slots replace independent group multiplication
with the exact odd-subset identity. Check the price by
direct subsets for at most six groups and forward
differences through all 23. Require valid pointwise
polynomials and compare the least passing group count.
Charge .002002 additional risk in each case. These
further comparisons follow the original protocol's first
output and are exact algebra, with no fitted holdout.

## Reproducible prices

Run the [program](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py) with
\(\texttt{python3 -B}\) at low priority and all
numerical thread counts one. There are 564,163 primes
through \(2^{23}\), with summed bit lengths 12,349,275
and summed binary logs about 12,097,365.37917.
After every prime round down the survival product at
scale \(2^{96}\). The total rounding error is at most
the number of factors in these units, proving
\(28.39506469<Q<28.39506470\). A floating sum
of negative logs gives 28.395064691366787.
The central prime rate is \(1.23026188\cdot10^{-7}\).
With the common log tolerance .005001 the lower and
upper rates in units of \(10^{-7}\) are 1.22412469
and 1.23642985 rounded out, and with .000501 they
are 1.22964567 and 1.23087841.

For \(n\) visits and moment bounds \(a^r,b^r\) use
\[
 f(n)=\sum_{r=1}^{k}(-2)^{r-1}\binom nr
          \begin{cases}a^r,&r\text{ odd},\\b^r,&r\text{ even}.\end{cases}
\]
The pointwise lower follows by the
[generating function](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryone.md) or the
[binomial recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarystraight.md).
Fresh independent rows give \(1-\prod(1-f(n))\).
On one polynomial, toggle an odd group in each subset
to see that exactly half the subsets have odd count
if any group is odd. For \(g\) groups the sum of the
bounds multiplied by \(2^{1-g}\) therefore applies.
Their subset sizes are all multiples \(s2^{23-g}\)
with \(0\le s<2^g\). The code sums the degree-\(k\)
polynomial in \(s\) by forward differences, using
\(\sum_{s<m}\binom sr=\binom m{r+1}\). Direct
subset lengths agreed through six groups, and both
truncated and full parity polynomials passed at
every count through 128. All pricing uses rationals
before the final reported rounding.

The loose \(1.20,1.26\) two-moment case reaches only
.4957526004 after all 23 groups. With \(1.215,1.24\)
and .005 center loss, seven groups give .5032728337.
At \(1.22,1.24\) and the same loss, six groups give
.5018963013 and four cubic groups give .5285431157.
Here and below the two mantissas are in units of
\(10^{-7}\). For the sharpened bounds the least
passing group counts and floors rounded down are

| Candidate construction | Row degree | Number of rows | Groups | Root slots | Floor |
| --- | ---: | ---: | ---: | ---: | ---: |
| Square, fresh affine | 1 | 5 | 5 | 8,126,464 | .5069084743 |
| Square, fresh cubic | 3 | 3 | 3 | 7,340,032 | .5139176720 |
| Square, common cubic | 3 | 1 | 4 | 7,864,320 | .5110065175 |
| Square, common quintic | 5 | 1 | 3 | 7,340,032 | .5132785320 |
| Straight, fresh affine | 1 | 5 | 5 | 8,126,464 | .5065429865 |
| Straight, common cubic | 3 | 1 | 4 | 7,864,320 | .5095407460 |
| Straight, common quintic | 5 | 1 | 3 | 7,340,032 | .5119353781 |
| Straight, common degree seven | 7 | 1 | 3 | 7,340,032 | .5136978549 |

These are the first passing prefixes for each specified
formula. They charge .002002 plus .000003 for the square
center or zero for the straight center. No previously
known exclusions are included. The single affine subset
bound gives only .3180613842 and .3169089298 respectively
at 23 groups. For the square rows the degree of the
mask exponent is twice the degree in the table.
The [complete coset variant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycomplete.md)
uses the same fresh affine probability. The later
[pure dilation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md) has a separate pair
proof and [price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycoset.md).

The [base square theorem](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md)
gives over \(2^{110744900}\) distinct proof-ready prime
values at good centers outside its additional distance
exception. The deterministic straight class gives over
\(2^{166499970}\). Both use Dirichlet GRH, the same
wheel, preassigned positions and uniform independent
random bits for fresh coefficients. A fixed list of
prior discoveries must be debited as in the cited proofs.
These are conditional sampling budgets with no success
credit until the cost of the parity evaluations, setup,
validation and retries is supported.

The initial and extended M4 runs used .27 and .27 CPU,
.29 and .28 wall seconds, peak 18,939,904 bytes.
Python 3.14.6. The same 23 binary answers can require
very different high coefficients. Their price is open.
