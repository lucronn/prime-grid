# Do the brightest overlaps select better prime candidates?

I ranked real pixels by their horizontal and diagonal prime neighbors.
On 53,248 smaller candidates the two groups differed by **0.25 standard
errors**. On one 100,000,001-digit grid I found **2,811 new composite
positions** by extending trial division from 110 million to 111 million.
The 5,712,316 survivors still need testing.

For a fresh grid, any 13 choices based on the viewer alone have probability
below **0.0007801%** of hitting even one prime. This bound allows the
entire image and any ranking rule. It applies when the random slope is
hidden. [Replay](grid_sphere_liftcheck.py) · [Grid definition](grid_sphere_shortlift.md) · [Viewer](<../../../../../../Explore Prime Grid.html>)

## Checking the selection rule

The installed JavaScript sieve and a separate ascending sieve agreed
on all 36,000,000 addresses coprime to six in (110,000,000, 218,000,000].
There were 5,715,127 primes. The two halves of the display show the same
numbers in reverse orientation. I counted each address once.

For each of 2,048 distinct complete rows, restrict centers to prime pixels
with a 2,310-column margin. Score the eight neighbors at offsets
\(\pm12,\pm2310,\pm32766,\pm32768\). The first two correspond to the
viewer's horizontal overlays and the last two are one step in each
diagonal direction. Take the 13 highest scores, breaking ties randomly,
and 13 uniform controls from the other eligible pixels in the same row.
The ranked positions averaged 4.153 prime neighbors against 1.178.
The script fixes all addresses before generating any candidates.

For a feasible primality check, keep the actual pixel addresses and the
80-bit construction's \(q,T\) and ternary tags. Use \(R=180\) and a
primorial cutoff of 31. Generate fresh parameters per row, shared by
both groups. Every 365-bit target passed the initial screen.
The deterministic [base-three test](grid_sphere_bandrotate.md#why-the-scalar-test-is-exact)
and FLINT primality agreed on every target.

| Rows | Tests per group | Ranked primes | Control primes |
|---|---:|---:|---:|
| First 1,024 | 13,312 | 347 | 342 |
| Second 1,024 | 13,312 | 348 | 344 |
| All 2,048 | 26,624 | 695 | 686 |

The prime rates were 2.6104% and 2.5766%. The paired difference was
0.0338 percentage points with a standard error of 0.1349 points, using
the row as the independent sampling unit. The experiment has limited
power to resolve small effects. Its measured rates apply to the smaller
candidates.

## Divisor checks on the fixed prize-size grid

Use exactly the full-size example \(\beta=v=1,\ h=0\). For
\(N_a=A+Da\), project A and D to all 53,932 primes p in
\((110000000,111000000]\) with two remainder trees. Each p exceeds the
address interval length and is coprime to D. Its only possible position
is the first \(a>110000000\) satisfying \(a=-A/D\bmod p\). Keep the
position when it lies in range and its pixel is prime.

This identified 2,811 distinct composite candidates, **0.0492%** of the
grid. The program checked every divisor against the expanded coefficient
formula and independently verified that each address and divisor is
prime. Among the ranked and control positions it found 18 and 19
exclusions respectively. All 37 also passed direct division of the
full integer. Some examples in the upper half, with zero-based coordinates,
are below.

| Group | Pixel (x, y) | Address | Prime neighbors | Divisor of the large candidate |
|---|---|---:|---:|---:|
| Ranked | (11298, 12870) | 115,115,557 | 4 | 110,166,971 |
| Ranked | (28982, 11362) | 164,510,509 | 4 | 110,111,059 |
| Ranked | (6699, 10587) | 189,927,217 | 4 | 110,828,149 |
| Control | (5001, 12513) | 126,819,673 | 1 | 110,669,267 |

On one low-priority thread the coefficients took 3.86 CPU seconds and
the extension took 1.30 seconds before verification. The whole replay
took 13.65 CPU seconds excluding Node. The exclusion list is specific to
the fixed coefficients. The function extended_screen returns the mapping
from address to verified divisors.

## Limits on ranking a fresh grid

Fix any allowed \(\beta,h\). Give both values to the ranking rule.
Let \(Y=110000000,\ U=218000000,\ W=\prod_{5\le p\le Y}p\) over primes,
\(q=47524000000000063,\ M=Wq\). Draw v uniformly from the units in
\([0,M)\). For each prime address a in the grid the family is
\[
    N_a=A+D_a v,\qquad D_a=2^{R+11}3^{16}a,\quad R=166096403.
\]
The user of the rule can see the viewer and any information independent
of v. The next two cases also allow specified divisor flags. The rule can
adapt to earlier binary prime answers. Running the rule with every answer
set to composite gives a list containing its first success if one occurs.
Thus a union bound over 13 choices suffices. The probabilities average
over fresh v. They give no guarantee for one particular v or for rules
using further information about it.

| Available divisor flags on large candidates | Addresses inspected | Upper bound for any prime in 13 choices |
|---|---:|---:|
| Initial screen through Y | All | 0.0007801% |
| Every prime through \(2^{32}\) | All | 0.00371% |
| Every prime through \(2^{84}\) | Up to 250,000 fixed before seeing v | 0.00500% |

For the first line, a common factor of \(A,D_a\) makes every target at
that address composite. Otherwise Brun–Titchmarsh on an interval of
length \(D_a M\) gives at most \(2D_a M/(\varphi(D_a)\log M)\) primes
in the progression. Dividing by \(\varphi(M)\) bounds a single pick by
\[
   6\frac{a}{a-1}\frac{M}{\varphi(M)\log M}<6.00\cdot10^{-7}.
\]
Here W has 158,689,623 bits. The explicit Mertens bound gives
\(M/\varphi(M)\le e^\gamma(\log Y+0.2/\log Y)q/(3(q-1))<12\).
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) · [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

### Allowing the trial reports

Let Z be the trial endpoint and m the number of inspected addresses.
At \(Y<p\le Z\), each divisibility flag either is constant or tests one
residue of v. Constant flags include the case \(p=a\). Merge coincident
tests. A report at p now either specifies one of at most m residues or
excludes all tested residues. Impose \(v\ne0\bmod p\) for primes
\(5\le p\le Y\) as an additional exclusion. Count initially in
\([0,M)\) and divide the resulting upper bound by \(\varphi(M)\).
Dropping the unit requirement at q costs at most \(q/(q-1)\) in the
main term below.

Write \(B_\pm(x)=e^\gamma(\log x\pm0.2/\log x)\). Under independent
uniform residues, the total mean of the tested proportions, including
the small exclusions, is at most
\[
  \lambda=m\log(B_+(Z)/B_-(Y))+\log(B_+(Y)/3).
\]
Use the following parameters, with natural logs in formulas for the
mean and the sieve.

| Z | m | \(\lambda\) below | Cap t | Sieve bits b |
|---|---:|---:|---:|---:|
| \(2^{32}\) | 5,715,127 | 1,037,745 | 1,100,000 | 20,000,000 |
| \(2^{84}\) | 250,000 | 286,581 | 310,000 | 39,000,000 |

Put \(s=10000,\ \eta=(\lambda/(t-s))^s<2^{-650}\). The binomial
moment of order s bounds the chance of at least t specified primes by
\(\lambda^s/(s!\binom ts)\le\eta\) in the independent model.
Each product of s trial primes is smaller than M, so the actual
probability of any s simultaneous residue conditions in the unrestricted
interval is at most twice the independent value by CRT. The discarded
tail among units therefore costs at most \(2M\eta/\varphi(M)\).

Fix a remaining report and a selected address. The specified residues
give one class modulo their product Q. Use two [Selberg upper squares](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
for the remaining exclusions.

1. For small primes and all negative answers, use squarefree indices
   containing up to t primes from these exclusions.
2. For a necessary condition for primality at the chosen address, avoid
   one residue modulo each \(Z<p\le z=2^b\). These primes exceed U
   and are below every candidate. Use squarefree indices at most z
   supported on these primes.

For each square, if \(g(p)\) is the excluded proportion, its mean under
independent residues equals \(1/G\) with
\(G=\sum_d\prod_{p\mid d}g(p)/(1-g(p))\) over its indices. Both index
sets contain every divisor of every member, as required by the weight
identity. In the first square the retained fraction of the full G is
the probability of at most t successes for independent Bernoulli
variables of means \(g(p)\), at least \(1-\eta\). For the second square,
group the harmonic sum through z by the radical of the part supported
on primes above Z. Summing the geometric series for the smaller primes
costs at most \(B_+(Z)\), so \(1/G\le B_+(Z)/\log z\).

Multiply both squares and the indicator of the specified class.
Summing the main terms over reports uses total independent report
probability at most one. The small-prime exclusions contribute
\(\varphi(W)/W\), cancelling the W part of the normalization.
For the endpoint errors use
\[
 C=(t+1)(e Zm/t)^t\ge\sum_{i=0}^t\binom Zi m^i .
\]
There are at most C reports and at most C residue choices per copy of
the first weight sum. Each copy of the second sum has at most z terms.
Each compatible CRT class has counting error at most one and each weight
has absolute value at most one. Thus the total normalized error is
\(C^3z^2/\varphi(M)<2^{-400000}\) for each pick. The final upper bound is
\[
   2M\eta/\varphi(M)+13\left(
       \frac{qB_+(Z)}{(q-1)(1-\eta)b\log2}+2^{-400000}\right).
\]
The replay checks both parameter choices with 160-bit interval arithmetic.

## Cost and probability check

The separate [T4 sample](../../broad-screen/cuda/summary.json) covers
4,096 steps. Extrapolating to exponent 337,223,773 gives 26.1111 days
per full probable-prime pass. Assigning the [leader's modeled odds](../../broad-screen/ranking.json)
of one in 2,231,746.14 to independent trials gives 1,546,929 tests
and 110,663 T4-years for 50% before final verification. That projection
motivated choosing 13 picks here. Throughput for the dense affine
candidates remains unmeasured at prize size.

For the affine family, the 55.89% estimate assumes independent screened
integers. The 80-bit decoding guarantee concerns extra divisor
contributions. The [shared Euler computation](grid_sphere_liftpower.md)
can obtain the prime-only answer exactly, but the 845-bit benchmark
took 32.5 times as long as direct testing. The [divisor series](grid_sphere_liftseries.md)
and [root probes](grid_sphere_liftsample.md) also fall short at full size.
The actual count of prime candidates on the fixed grid remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftcheck.py
~~~
