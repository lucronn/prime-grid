# Can small batches and adaptive trial division fit a year?

In the [shared order search](grid_radial_common.md), even granting
trial division through 100 million for free, the following model
allows at most **731 distinct full tests per year** at 320 GB/s.
The chance of selecting a prime within that budget is below **0.107%**.
Giving the algorithm the initial powering stage for free raises the
limits to **2,195 labels and 0.321%**. These limits concern explicit
residues and the specified information for selecting candidates.
[Arithmetic and controls](grid_radial_common_budget.py)

The [distribution](grid_radial_common_density.md) uses 62 independent
multipliers k conditional on a certified q. Write
\[
 N=332192810,\quad X=2^N,\quad H=2^{44}X,\quad
 s=110731752,\quad Q=2^s,\quad Q\le q<2Q.
\]
For each label \(n_a=1+2qka\), \(X<n_a<H<q^3\).
There are 920,562 choices of a per k and 57,074,844 positions overall.
For \(K=\lceil X/(2q)\rceil\), let \(R=255K>2^{N-s-2}\).
Each k is uniform on the R consecutive integers starting at K,
conditioning on \(q\nmid k\).

## Cost of writing residues

Charge one dense residue write per modular squaring after the first
64, with a 365-day budget of \(320\cdot10^9\) bytes per second.
Use the same reference rate as in the [grid strip estimate](grid_record_lcm.md).
Ignore all reads, arithmetic, memory capacity, screening, finding q
and replaying a proof. This is a bandwidth model for a particular
implementation. A compressed state or on-chip implementation requires
its own costing. [NVIDIA T4](https://www.nvidia.com/en-us/data-center/tesla-t4/)

For a whole batch before screening, the product of the labels has
over \(920562N\) bits, or 38.225 TB. The ordinary binary powers to
\(E=2kW\) and then q cost at least N squarings combined here, since
\(2qk\ge X\) and \(W\ge 2\). Even at that lower count, writing the
full product width costs over 1,258 years per unscreened batch.

Allow arbitrary sublists, including singleton tests and least common
multiples in place of products. Charge at least \(N-64\) writes per
covered sublist in the full case and \(s-64\) in the case where only
the q-power is charged. The former also allows one powering straight
to the exponent \(qE\ge X\). For orders using two stages and the
original W, the separate floors in the two binary logarithms still
give at least N. Shorter specialized computations would be outside
these charges.

### Sharing common factors

Within a single batch every pair gcd divides \(|a-b|<2^{35}\).
For labels from two batches, fix q. Before conditioning out multiples
of q, a divisor d hits either label with probability at most \(1/d+1/R\).
Indeed it cannot hit unless coprime to the stride in k, and then
there is just one residue class. The two k draws are independent.
Summing over \(2^{160}<d\le H\) gives the upper bound
\[
   2^{-160}+2(1+\log H)/R+H/R^2
\]
on the probability that the gcd exceeds \(2^{160}\). Conditioning
costs at most a factor \((1-2^{-1000})^{-2}\). A union bound over all
pairs gives an exception probability below \(2^{-108}\). This also
handles accidental duplicate labels across batches.

Outside that exception, the lcm of any r distinct positions has
binary logarithm at least
\[
                       rN-160\binom r2 .
\]
For each prime, the exponent lost on passing from a product to the
lcm is bounded by the sum of the pairwise minimum exponents.
The total widths of any collection of sublist moduli covering those
r positions are at least this large, since their product is a
multiple of that lcm.

Use the bound on just the first r distinct positions. With
\(r=732\) the lower bound times \(N-64\) exceeds the available
bits in a year. With \(r=2196\) the same is true even at \(s-64\).
The replay checks the integer thresholds and separately counts
divisor events on 12,100 smaller pairs.

## What may be used to choose the next test

Give the selector q, the complete list of scales, independent
randomness, and adaptive congruence observations of the multipliers.
On any path the observed moduli for each k may have lcm as large
as \(2^{150000000}\). This includes the full remainders of every
candidate modulo every prime through 100 million, since the corresponding
primorial has 144,251,803 bits. The selector may use arbitrary joint
calculations with those answers. After a proposed label is tested
it gets success or failure. An optional t extra bits allow other
information, including predictions computed from the full input.
A final proposed candidate is charged like any other test.

Fix q, independent randomness and a transcript of the congruences
along the all-failures path. The transcript fixes each k to one
class modulo \(T\le2^{150000000}\), by the generalized Chinese
remainder theorem. Adaptive choices are fixed by earlier answers,
so no further restriction applies before excluding multiples of q.
This gives at least \(l\ge 2^{71461055}\) terms for each k, since
\[
 \lfloor R/T\rfloor\ge 2^{N-s-2-150000000-1}.
\]
If q divides T, a nonempty class after conditioning loses nothing.
Otherwise the fraction lost is at most \(1/q+1/l<2^{-500}\).

Any proposed label is on a progression of stride \(S=2qaT<X\).
A nonreduced class cannot contain a prime greater than X. In the
reduced case, the Brun–Titchmarsh bound on the interval of length
\(lS\) starting one below the first label gives at most
\(2lS/(\varphi(S)\log l)\) primes.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For an upper bound on \(S/\varphi(S)\), take all primes through
\(Z=2^{28}\). There can be at most \(N/28\) larger prime divisors,
each adding less than \(1/(Z-1)\) to the natural log. The explicit
Mertens bound gives
\[
 V=e^\gamma\log Z\left(1+\frac{0.2}{\log^2 Z}\right)
        \exp\!\left(\frac{N}{28(Z-1)}\right)<36.149 .
\]
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

So each proposal on this path has conditional prime probability
at most
\[
 \rho=\frac{2V}{71461055\log2}\frac1{1-2^{-500}}
          <1.459571\cdot10^{-6}.
\]
The all-failures list covers every possible first success for this
transcript. Cap the list at the bandwidth limit before taking the
union bound, then add the probability of the large-gcd exception
once. If t other bits are available, run the same argument separately
with each possible bit string fixed and take the union over strings.
This avoids assuming that the answers are independent of the k values.
As usual the query budgets also apply on simulated paths, with
truncation at the budgets.

| Charged chain | Labels | Upper probability | Extra bits | Upper probability with bits |
|---|---:|---:|---:|---:|
| Full | 731 | 0.106695% | 8 | 27.314% |
| Only q-power | 2,195 | 0.320376% | 7 | 41.009% |

Without extra bits, at least 342,567 proposals are necessary to
reach 50% in this information model. This result leaves open methods
using the entire k directly to generate different kinds of evidence.
In particular, reordering after modest trial division and splitting
the explicit products cannot provide the target speedup on their own.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_common_budget.py
~~~
