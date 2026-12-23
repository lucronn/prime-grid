# Does one 8,192 by 8,192 rectangle give even odds?

The [screened rectangle](grid_parallel_pelldiskmiddenserectangle.md)
is large enough under a simple independent model, with a **56.09%**
chance of at least one prime. A calculation that also accounts for
the exponents in the next sieve interval gives **56.54%**. Substituting
the later full screen count gives **56.64%**. All three are
heuristics for one fixed set whose prime count is unknown. A 20% lower
prime rate gives **48.24%**. Even exact pairwise independence at the
original rate allows a hit probability of **48.44%**.

I tested the rate estimate on 256 disjoint smaller rectangles. The
combined count was 182 primes against 190.76 predicted. The lower
136 rectangles gave a fitted rate that predicted just 45.39 primes
for the remaining 120, which actually contained 66. These checks
leave the estimate too uncertain to establish a 50% threshold.

[Single-threaded replay](grid_parallel_pelldiskmiddenserectrate.py) ·
[Fixed-base proof and exact reader](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)

## Baseline and break-even point

The labels are \(n=1+2^a3^b\), with \(a=166096406+4i\),
\(b=104795165+4j\), \(0\le i,j<8192\). The replay reproduced the
original mask and its digest. Of 12,222,992 survivors through 8,192,
11,799,688 also have coprime exponents. A shared odd prime divisor
of the exponents would give an algebraic factor.

For a cutoff x and each surviving position assign
\[
 M(x)=\prod_{p\le x,\ p\ {\rm prime}}(1-1/p)^{-1},\qquad
 r_i=\frac{M(x)}{\log(n_i-1)}.
\]
Here log is natural. This applies a generic unsieved prime density
to the integers remaining after a small-prime screen. It assumes
that extra arithmetic effects above the cutoff average away.
The multiplier is 16.06426352 at 8,192. Using the midpoint log size
gives \(r=6.97573\cdot10^{-8}\) and \(\mu=\sum_i r_i\simeq0.823115\).
Using the endpoint sizes bounds the independent prediction
\(1-\prod_i(1-r_i)\) between 56.089% and 56.099%. This narrow range
only measures variation in size.

Under the midpoint model, 9,936,552 eligible labels suffice for 50%.
A multiplier below 0.842103 on the rate puts the full rectangle below
50%. At the nominal rate the Poisson probabilities are 43.91% empty,
36.14% singleton and 19.95% multiple. A cheap singleton locator alone
would leave the multi-prime cases to a separate readout.

### What pairwise independence permits

For probabilities \(r_i\) with \(\mu<1\), put mass \(r_i r_j\) on
exactly the unordered pair \(\{i,j\}\), mass
\(r_i(1-\mu+r_i)\) on exactly the singleton i, and the rest on zero
hits. Each position then has probability \(r_i\) and each distinct
pair is independent. The probability of any hit is
\[
 \mu-\sum_{i<j}r_ir_j .
\]
It is the sharp lower bound for these one- and two-point probabilities
by inclusion-exclusion. With the common midpoint rate this gives
48.43558%. The construction is a sensitivity check on the joint
probability model. No such random placement has been established
for this rectangle.

## Testing the heuristic at smaller sizes

Use \(a=22+4i,\ b=13+4j,\ 0\le i,j<192\). These have the same two
residues modulo four and all labels exceed 131,072. Remove positions
with \(\gcd(a,b)>1\) or a prime divisor through 8,192. Of 36,864
positions 6,528 remained. At each, compute \(z=5^{(n-1)/6}\bmod n\)
and use \(z^2-z+1=0\bmod n\), the exact order criterion for this
family. Passing labels also passed the independent half- and
third-exponent comparisons.

Partition into disjoint 12 by 12 tiles numbered by column and row
from zero through 15. Fit one scalar to tiles whose two indices sum
to less than 16, then apply it to all remaining tiles. Each subset
uses every position of its tiles. For each tile the occupancy
prediction is \(1-\prod(1-r_i)\). For the observed count K, the
ordered-pair statistic is \(K(K-1)\) and its independent prediction
is \((\sum r_i)^2-\sum r_i^2\). The table sums over tiles.

| Tiles and rate | Eligible | Primes observed / predicted | Nonempty observed / predicted | Ordered pairs observed / predicted |
|---|---:|---:|---:|---:|
| Lower 136, baseline | 3,426 | 116 / 137.10 | 79 / 79.65 | 108 / 199.93 |
| Held-out 120, baseline | 3,102 | 66 / 53.65 | 51 / 43.21 | 36 / 24.15 |
| Same held-out 120, fitted scale 0.84608 | 3,102 | 66 / 45.39 | 51 / 37.75 | 36 / 17.29 |

The lower and held-out observed-to-predicted count ratios were 0.846
and 1.230. The fitted rate worsened the held-out predictions.
Increasing the cutoff to 131,072 left 2,652 and 2,387 labels and
predicted 137.11 and 53.87 primes respectively. The tiles share
residue classes and sometimes rows or columns. A partition into
different positions does not establish independent samples.

## Arithmetic dependence and the next trial interval

On these exponent classes,
\[
 7\mid n\iff a=b\bmod3,\qquad 13\mid n\iff a=-b\bmod3.
\]
Both tests have period three in each index. Enumerating all nine
pairs proves the equivalences. A survivor has exactly one exponent
divisible by three. Among pairs primitive at three, each test strikes
one quarter of the pairs and their strike sets are disjoint.
The original screen left 6,456,058 positions with \(3\mid a\) and
5,343,630 with \(3\mid b\).

For a prime \(p>3\) let \(c=\operatorname{ord}_p(16)\),
\(d=\operatorname{ord}_p(81)\), \(m=\operatorname{lcm}(c,d)\).
Let A and B be the original starting exponents. A strike requires
\((-2^A3^B)^m=1\bmod p\) since the two varying powers generate the
unique subgroup of order m. In a complete period, without the
coprimality condition, the fraction is \(1/m\) when reachable.
For each odd prime \(\ell>3\) dividing m, conditioning on the
exponents being primitive at \(\ell\) multiplies this by
\(\ell/(\ell+1)\). Indeed the \(\ell\)-part of the strike is a
homogeneous linear equation in a and b modulo \(\ell^{v_\ell(m)}\)
with one unit coefficient. The minus sign has trivial odd part
and raising to the fourth power preserves every odd component.
The proportion with both exponents zero modulo \(\ell\) is
\(1/\ell\) under the equation and \(1/\ell^2\) in the unrestricted
grid. The ratio of surviving fractions gives
the multiplier.

If three divides m, then in the \(3\mid a\) branch a strike
requires \(3\mid m/d\). The coefficient of b must vanish modulo
three for the homogeneous equation to hold. When this is true
the coefficient of a is a unit, and the equation already holds
modulo three. Multiply the unconditional strike frequency by three.
Otherwise it is zero. In the other branch exchange c and d.
When three does not divide m there is no correction. The replay
verified both branch formulas over complete periods for all 28
primes from 5 through 113.

Only 2,052 of the 11,223 primes in \((8192,131072]\) have a positive
strike frequency in either branch. Multiplying the resulting
single-prime survival fractions gives the forecasts below. This
step assumes independence between the remaining trial primes and
ignores any additional dependence on the earlier mask. The formulas
for the individual primes alone do not need those assumptions.

| Branch | Original survivors | Predicted survival | Predicted survivors | Panel survivors before / after |
|---|---:|---:|---:|---:|
| \(3\mid a\) | 6,456,058 | 78.2607% | 5,052,553.30 | 50,520 / 39,563 |
| \(3\mid b\) | 5,343,630 | 76.5026% | 4,088,017.94 | 41,765 / 32,128 |
| Combined | 11,799,688 | 77.4645% | 9,140,571.24 | 92,285 / 71,691 |

The eight panel origins were \((1024k+128,1024[(3k+1)\bmod8]+512)\),
\(0\le k<8\), each 256 by 256 with disjoint row and column ranges.
An initial sweep of all eligible trial primes \(p=1\bmod3\) and a
second using the 2,052 reachable primes gave the same counts.
Actual panel survival was 77.6843%, versus 77.4650% after weighting
the two predictions by the panel populations. The generic ratio
\(M(8192)/M(131072)\) gives 76.5253% or 9,029,745.25 across the
original mask. Applying the new benchmark to the branch forecast
instead yields \(\mu=0.833217\) and a Poisson chance of 56.54%.
The deeper panel check measures small divisibility only. It supplies
no observations of prime frequency at prize size.

The subsequent [independent full-grid screen](grid_parallel_pelldiskmiddenserectdeep.md)
counted 5,049,232 and 4,116,727 survivors. The total of 9,165,959
was 0.278% above the earlier branch forecast. With that actual count
the same midpoint benchmark gives \(\mu=0.835531\) and a Poisson
hit probability of 56.64%.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectrate.py
~~~
