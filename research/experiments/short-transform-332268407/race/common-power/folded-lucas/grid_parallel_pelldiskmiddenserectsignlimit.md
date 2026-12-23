# Can an adaptive trial sieve close the one-year gap?

Even if all trial outcomes through \(2^{48}\) were free, a class
of adaptive searches on the [fixed-sign grid](grid_parallel_pelldiskmiddenserectsign.md)
has a modeled one-year success ceiling of **20.76%** with a full
residue write at every squaring, or **41.52%** with one every two
squarings. These are deliberately generous upper bounds within the
stated model. The actual discovery probability is unknown.

The argument allows arbitrary trial primes at any size, chosen after
seeing earlier grid results. It assumes a particular local probability
model, one bit of traffic for a whole grid query at each further
trial prime, and a dense implementation of the direct sign test.
A different information source, compressed evaluation or a different
final test requires separate analysis.

[Bounds and replay](grid_parallel_pelldiskmiddenserectsignlimit.py) ·
[Progression census](grid_parallel_pelldiskmiddenserectsignlimit.cpp) ·
[Measured screening experiment](grid_parallel_pelldiskmiddenserectsignpriority.md)

## What the search can observe

Start with the 4,734,622 survivors through \(2^{40}\). At each
eligible unseen prime \(p=Mk+1,\ M=1679616\), assign the
[shared multiplicative residues](grid_parallel_pelldiskmiddenserectsignyield.md#shared-factors-and-independent-residual-choices)
independently of those at other primes. An individual address is
eliminated with probability \(a_p=h_p/k\), where \(h_p\) is the
number of compatible sixth roots. Arbitrary dependence between
addresses at the same prime is allowed if these marginals hold.

Take any finite menu of possible queries with
\(S=\prod_p(1-a_p)\ge\max_i r_i\). Give each address that survives
the menu an independent residual success probability \(r_i/S\).
The assumed initial rates satisfy
\[
 r_i=\frac{e^\gamma\,40\log2}{2D(\log A+6\log v_i)}
 \le r_*<2.144302\cdot10^{-7}.
\]
Use the smallest address for \(r_*\). The menu can include the
entire [latest schedule](grid_parallel_pelldiskmiddenserectsignpriority.md). Conditioning on
those completed queries leaves the stated model on the remaining
primes. The bound includes the rate adjustment for all such queries.

The search can request all local assignments across the grid at a
prime, learn the binary outcome of a complete sign test, or stop.
Use the [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)
of 320 GB/s for 31,557,600 seconds, giving a budget of
\(B=80,787,456,000,000,000,000\) bits. Grant every local query up
through \(2^{48}\) for free. Beyond that, charge **one bit for each
distinct prime** even for a table covering the whole grid.
This charge is stipulated per prime. It does not model joint answers
to many primes encoded into a single bit.

Direct binary powering in the sign test needs at least
\(b=332242919\) squarings on residues with at least b bits.
If it writes one full result at least every j squarings, charge
\(C_j=b\lfloor b/j\rfloor\) bits per test. Ignore all arithmetic,
reads, proof checking and overhead. Require that the search respects
the budget on any path.

## Bounding all possible schedules

Run the policy with the same random seed and local answers but
replace every full-test reply by failure. Condition on this simulated
transcript, including the random seed. Unqueried local assignments
retain their original distribution since the simulated history
depends only on the revealed tables. In particular, we have not
conditioned on any actual primality outcome.

An actual success must occur among this simulated list of tests.
If the simulated run requested a set Q of trial primes, its surviving
labels have conditional success probabilities at most
\[
                     r_* \prod_{p\in Q}(1-h_p/k)^{-1}.
\]
This follows by integrating out the unused primes and the residual
draws. It also applies to a choice of label that depends on the whole
observed grid. A union bound over the list suffices.

### Free interval

For \(2^{40}<p\le 2^{42}\), use the exact compatible root counts from
the audited schedule. Above that through \(2^{48}\), charge at most
\(1+[3\mid k]\) roots and require only the quadratic condition
\[
        \left(\frac{p}{61487}\right)
        \left(\frac{p}{21523}\right)=(-1)^k .
\]
Indeed, at a hit,
\((A v^6)^{3D}=-1\bmod p\). Raising to k gives the required character
of A, with \(p=1\bmod8\) removing signs and the factor two by
quadratic reciprocity.

The census sieves the progression in k using all primes through
\(2^{24}\). Before the character restriction there are 15,521,812
eligible primes above \(2^{40}\) through \(2^{48}\). In that range
5,173,134 pass the quadratic condition with \(3\nmid k\), and
2,584,538 pass with \(3\mid k\). This counts possible trial primes.
Testing the addresses against all these primes would be additional
work.

For each charge, upper bound \(-\log(1-h/k)\) by \(h/(k-h)\),
rounded up to a multiple of \(2^{-52}\). The quadratic-only totals
at 48 and 42 bits, in these units, are 1,641,462,000,180,276 and
439,402,809,682,643. The exact root counts through 42 bits contribute
219,545,928,083,622. The total free log multiplier is at most
\[
 F=\frac{1641462000180276-439402809682643+219545928083622}{2^{52}}
       <0.31566 .
\]

### Arbitrarily large primes

Let \(T=\lfloor(2^{48}-1)/M\rfloor=167582933\),
\(c=1.000001\), and L the number of paid primes. Put
\[
 A(t)=\sum_{p\in Q,\ T<k\le t}h_p .
\]
For \(k>T\), \(h_p/(k-h_p)\le c h_p/k\). The total paid log
multiplier is at most
\[
       c\int_T^\infty A(t)t^{-2}\,dt.
\]
Write \(y=t-T\). We have \(A(t)\le2L\) and \(A(t)\le2y\).
For \(y>3\) count the first root in the progression one modulo M,
then a possible second in the progression one modulo \(3M\).
The [interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on the interval of length \(My\), starting at \(MT+1\), gives
\[
               A(t)\le \frac{6y}{\log y}+\frac{2y}{\log(y/3)}.
\]
The two totients are \(M/3\) and M.

Choose \(U=2cB\). The part above U including c is at most \(L/B\).
Below U set \(x=\log(t/T)\). Use 4,096 equal panels up to
\(\log(U/T)\), bounding \(y/t=1-e^{-x}\) at each right endpoint.
For the first panel use the trivial bound \(2y\). For the rest,
evaluate the two decreasing reciprocal-log factors at the left
endpoint. Outward-rounded arithmetic gives an integral up to U
below **6.871706** before multiplying by c.

## Budget tradeoff

Since there are at most \((B-L)/C_j\) full tests, the simulated
transcript has conditional success bound
\[
 \frac{B-L}{C_j}\,r_*\exp(F+c\cdot6.871706+L/B)
 \ \le\ \frac{B}{C_j}\,r_*\exp(F+c\cdot6.871706),
\]
using \((1-u)e^u\le1\) for \(0\le u\le1\). This bound is uniform in
the transcript and hence holds after averaging. The combined factor
after charging the paid queries is below 1,322.63.

| Write interval j | Charged bits per test | One-year chance below |
|---|---:|---:|
| 1 | 110,385,357,225,640,561 | 20.76% |
| 2 | 55,192,678,446,698,821 | 41.52% |

Even this accounting rules out a 50% chance by spending the budget
on a different ordering of explicit trial-prime queries while using
these dense power tests. The upper bounds become less restrictive with
more widely spaced writes. With the modeled 3,077,621-test schedule,
writing every 4,096 steps still takes over 1.026 T4-years.

The replay checks the audit-log contribution and all numerical
inequalities. The flag also regenerates the progression census.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignlimit.py --rebuild
~~~
