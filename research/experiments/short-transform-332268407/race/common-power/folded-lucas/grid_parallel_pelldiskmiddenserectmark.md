# A cubic substitution marks every subset containing a prime

One shared randomized calculation on the [5,997,837 surviving positions](grid_parallel_pelldiskmiddenserectwheel.md)
gives a yes/no answer for **any subset**, including subsets chosen
after previous answers. A negative answer proves absence. With
probability above \(1-2^{-144}\) all answers are correct simultaneously.
On that event a positive answer can be narrowed to one prime in at
most 23 more queries, then checked by the [individual proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices).

The [replay](grid_parallel_pelldiskmiddenserectmark.py) matched all
2,080 subset queries on two reduced panels. Sharing exponent steps
saved 2.7–5.2 times the CPU work of separate powers in the same large
ring. Using individual small moduli was faster still. Even the early
exit for an empty group was 29–87 times slower across two runs than checking its
members with FLINT. The dense full-grid implementation is impractical.

## A substitution with a recognizable exception

Let \(M\) be the product of the screened labels. For a uniformly
random monic cubic H over \(\mathbb Z/M\mathbb Z\) form
\[
    E_n(H)=H(X^n)\bmod H(X).
\]
This is a vector of three coefficients. At a prime label \(n=p\),
Frobenius gives \(H(X^p)=H(X)^p\bmod p\), so the vector vanishes
modulo p for **every** H.

For every prime \(p\mid M\) and every label \(n\ne p\), the vector
is nonzero modulo p with probability at least \(1/12\). Importantly,
this includes primes associated with other labels. We need only that
\(p>2^{26}\), \(p=1\bmod3\) and \(n-1=2^a3^b\).
The congruence follows from \(n_i=1+3t_i^2\) at the label divisible
by p, which supplies a square root of minus three.

### Why one of degrees two and three works

For at least one \(d\in\{2,3\}\) we have
\[
   n\not\equiv p^j\bmod(p^d-1)\qquad (0\le j<d).
\]
If \(p-1\nmid n-1\), both choices work by reduction modulo \(p-1\).
Otherwise \(R=(n-1)/(p-1)>1\). Choose \(d=2\) or 3 dividing R.
A purported congruence gives, after subtraction of one and division
by \(p-1\),
\[
 R\equiv 1+p+\cdots+p^{j-1}\pmod{1+p+\cdots+p^{d-1}},
\]
with an empty sum at \(j=0\). Reducing modulo d forces \(j=0\).
Then \(p^d-1\mid2^a3^b\), which is impossible.

* At \(d=3\), \(p^2+p+1>3\) is odd and three modulo nine.
* At \(d=2\), \(p+1\) must be a power \(2^h\), as it is coprime to
  three. Then \((p-1)/2=2^{h-1}-1\) is a power of three, impossible
  modulo eight for \(h\ge4\).

### Probability of a nonzero vector

In \(\mathbb F_{p^d}^\times\) each equation
\(\alpha^n=\alpha^{p^j}\) now cuts out a proper subgroup. Each such
subgroup lies in a subgroup of prime index. In a cyclic group the
fraction outside the union of those larger subgroups is
\(\prod_{\ell}(1-1/\ell)\) over the distinct indices, by taking
exponents of a generator. It is at least \(1/3\) for two equations
and \(4/15\) for three.

The coefficients of H reduce uniformly modulo p. For \(d=3\), each
element outside the base field determines a monic irreducible cubic,
with three elements giving the same polynomial. If \(\alpha^n\)
avoids all conjugates of \(\alpha\), then \(H(X^n)\) is nonzero at
that root of H. The probability of these successful cubics is at least
\[
    \frac{(4/15)(p^3-1)-(p-1)}{3p^3}>\frac1{12}.
\]
For \(d=2\), use cubics equal to the irreducible quadratic of
\(\alpha\) times a linear term. Each quadratic has two conjugates,
and at least \(p-1\) choices of the linear root avoid \(\alpha^n\).
The probability is at least
\[
    \frac{[(p^2-1)/3-(p-1)](p-1)}{2p^3}>\frac1{12}.
\]

## One simultaneous guarantee for all masks

Draw 1,728 independent cubics and concatenate the three coefficients
per trial into a vector \(v_n\) of length 5,184 for each label.
Draw 64 independent uniform vectors \(c_j\) of the same length over
the coefficient ring, shared across the entire grid. Put
\[
  b_{jn}=c_j\cdot v_n,\qquad
  B_j(S)=\prod_{n\in S} b_{jn}\bmod M .
\]
Return yes if \(\gcd(M,B_1(S),\ldots,B_{64}(S))>1\). A prime in S
divides every product. Empty products equal one. In particular even
a **single unit product** proves a subset contains no prime. That
early exit can use the three coefficients of just one cubic, with
a fresh three-coordinate projection.

The [rectangle size bounds](grid_parallel_pelldiskmiddenserectangle.md)
give fewer than \(2^{47}\) distinct prime divisors of M since
\(\log_2 M<5{,}997{,}837\cdot332{,}277{,}508<26\cdot2^{47}\).
There are fewer than \(2^{70}\) pairs \((p,n)\) with \(p\ne n\).
The probability of an all-zero vector for any such pair is at most
\(2^{70}(11/12)^{1728}<2^{-146}\).

Condition on no such event. For any fixed p and each \(n\ne p\),
a projection is zero modulo p with probability \(1/p\). A union
bound over all \(n\ne p\) gives probability below \(2^{23}/2^{26}=1/8\)
that a given projection loses **any** of them. With 64 projections
the probability that some p has no clean projection is below
\(2^{47}(1/8)^{64}=2^{-145}\).
On the good event, every subset omitting all primes has, for each p,
at least one product nonzero modulo p. This proves the simultaneous
claim without a union bound over masks. The randomness estimates
require uniform independent draws. The replay uses a fixed seed
for reproducibility.

## Shared computation and reduced measurements

Write \(D=2^{166096406}3^{104795165}\). In the cubic ring, start
at \(X^D\), raise to the 81st power to advance a row and to the
16th power to advance a column. Skip gaps by using higher powers of
these steps. Multiply by X and substitute into H at a selected cell.
This uses a single initial exponentiation per cubic. Every subset
uses the same computed \(b_{jn}\).

In six-by-six reduced grids \(a=a_0+4i,\ b=b_0+4j\), I screened
through 256. The table gives median CPU microseconds over five
cubics. The first three columns of timings compute one substitution
per label. The last uses FLINT probable-prime checks on the labels.

| Origin | Labels | Product bits | Shared | Separate, same ring | Individual rings | FLINT |
|---|---:|---:|---:|---:|---:|---:|
| (6, 5) | 11 | 439 | 242 | 656 | 140 | 5 |
| (22, 13) | 10 | 708 | 563 | 1,916 | 395 | 16 |
| (74, 45) | 9 | 1,537 | 1,755 | 9,092 | 1,311 | 92 |

All three cubic evaluations agreed after reduction to each label.
For the four-by-four panel starting at \((6,5)\) the full 1,728
cubics and 64 projections marked 28 of 32 subsets. On its
six-by-six extension a reduced control using 32 cubics and eight
projections marked 1,792 of 2,048 subsets. FLINT exact primality
agreed throughout. These small panels use a different trial cutoff
and serve as correctness checks.

For each timing panel I removed its primes and ran 32 independent
early-exit attempts on the remaining eight labels. All 96 trials
across these three empty groups certified absence within 16 cubics,
91 with the first cubic.
The respective median CPU times were 238, 376.5 and 1,529.5 µs,
against 3, 6 and 52.5 µs for FLINT. Total replay CPU was 0.68 seconds.
An independent rerun gave the same 2,080 answers and the same 91
first-cubic exits. Its three medians were 174, 375 and 1,326 µs
against 2, 6 and 44 µs for FLINT.

## Size of the dense state

Even the lower bound on \(\log_2 M\) is
\(5{,}997{,}837\cdot332{,}192{,}809=1{,}992{,}438{,}320{,}954{,}133\)
bits. Writing three such residues once per squaring or cubing in
the initial ladder takes more than **20,056 years** at 320 GB/s (365 days per year)
for a single cubic. All 1,728 ladders would exceed 34 million
write-years. This estimate concerns the explicit full product and
the stated update schedule. Obtaining the group answer without
these wide states remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectmark.py
~~~
