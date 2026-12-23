# A one-bit screen for a randomly translated diagonal

A single parity bit from the Gaussian circle retains every prime. For a
new batch of \(2^{26}\) positions, a uniform common translation and a
sieve through \(2^{34}\) give the following upper bounds on the chance
that **any composite in the batch survives the sieve and the indicated rule**.

| Arithmetic per output | Rule after sieving | Upper bound |
|---|---|---:|
| One bit | \(A\bmod 2=1\) | 0.000250304 |
| One byte | \(S\bmod256\in\{7,9\}\) | \(1.304\times10^{-38}\) |

Every finalist needs a base-three Proth test. The bounds cover false
positives only. The chance of finding a prime is still unknown, and the
[explicit circle algorithm](grid_octic_circle.md) still requires an
infeasible number of operations at full size. The one-bit version drops
two of the three forms and allows all additions modulo two.
[Validation script](grid_circle_offset.py)

The [reusable screen](grid_circle_shortoffset.md) keeps 6,524,294 positions for every offset in another Proth family. The [folded sum](grid_circle_fold.md) cancels whole blocks at once. The [random grid](grid_circle_cube.md) replaces the Proth restriction with a three-form final check and gives a rigorous lower bound on selection probability.

For the bit, extract the coefficient at \((n-1)/8\) in
\[
 \left(\sum_{a\ge0}z^{a(a+1)/2}\right)
 \left(\sum_{j\ge1}z^{2j^2}\right)\pmod 2.
\]
Indeed \(x=2a+1\) forces \(4\mid y\) in the Gaussian count, so \(y=4j\).
Even the first factor alone has more than \(2^{166096402}\) terms
through the last requested index.

## A new batch

Fix \(m=221461601,\ b=110731207,\ T=2^{26},\ Y=2^{34}\).
Choose the integer H uniformly from \([2^b,2^{b+1})\) before inspecting
the sieve. Use
\[
 n_t=1+2^m(2+3(H+t)),\quad 0\le t<T,\qquad N=n_{T-1}.
\]
The [grid diagonal](grid_circle_overlay.md) supplies the spacing of three
steps. This choice changes both the exponent and the origin, so it needs
a fresh sieve. The guarantees apply to the initial draw of H. Selecting
an offset based on observed sieve results changes the distribution.

Because \(3T<2^b\),
\[
 3\cdot2^{m+b}<n_t<2^{m+b+3},\qquad
 100000000.02896699<\log_{10} n_t<100000000.45493573.
\]
All entries have 100,000,001 digits. Their multipliers are smaller
than \(2^m\), and any powers of two in a multiplier can be absorbed into
the exponent. All are \(17\bmod24\) because m is odd. This excludes
squares and makes 3 a quadratic nonresidue at every prime in the batch.
Thus \(3^{(n-1)/2}\equiv-1\bmod n\) is a necessary and sufficient
Proth test here.

## Why composites need square divisors

Use the counts in the [single-coefficient rule](grid_circle_score.md).
For positive x and y, let A count \(x^2+y^2=n\) with odd x, B count
\(x^2+2y^2=n\), and R count \(x^2-2y^2=n\) with \(2y^2\le N\).
Write C for the corresponding real count with \(2y^2\le n\).
Since \(N<8n\), the [unit intervals](grid_circle_sections.md) give
\(C\le R\le2C\). The exact score \(S=2A+3B+2R\) is 7 or 9 precisely
for primes.

For each of A, B and C, twice the count is zero if any inert prime
has odd exponent. Otherwise it equals the product of \(e+1\) over
split prime powers \(q^e\parallel n\). A prime here splits in all
three rings. Either filter passing forces an odd count, A for the
bit and B for the byte. Then exactly one prime p has odd exponent,
which is \(1\bmod4\), giving
\[
 n=p h^2,\qquad p=1\bmod8 .
\]
Indeed all other exponents are even and odd squares are \(1\bmod8\).
Thus p splits in all three fields. If n is composite, \(h>1\).

Let \(\ell=\Omega(h)\) count prime factors with multiplicity. An exponent
j in h contributes at most \(2j+1\le3^j\) to each of A, B and C.
At p its contribution after division by two is \(j+1\le3^j\).
Consequently \(S\le9\cdot3^\ell\). When \(\ell\le3\), the bound is 243
and the byte stores the exact score. A composite passing the byte
therefore requires \(\ell\ge4\). For the bit, \(\ell\ge1\) suffices
as a necessary condition.

## A bound requiring no independence between positions

Fix t. Every prime divisor of h exceeds Y after the sieve. Put
\(d=b-160=110731047,\ D=2^d\), and let r be 1 for the bit or 4 for
the byte.

For \(h\le D\), the requirement \(h^2\mid n_t\) fixes one residue of H
modulo \(h^2\), since \(\gcd(h,3\cdot2^m)=1\). Its probability is
at most \(1/h^2+2^{-b}\). Summing over h costs at most
\[
 \frac{u^r}{1-u}+2^{d-b},\qquad
 u=\sum_{q>Y,\ q\ \mathrm{prime}}\frac{1}{q^2}.
\]
The geometric sum counts ordered prime tuples, so it covers every h
at least once.

For \(h>D\), we have \(p<2^{m+b+3-2d}\). Given an odd p, the congruence
\(h^2=p^{-1}\bmod 2^m\) has at most four classes. Since
\(h<\sqrt N<2^m\), at most four h are possible. Each pair \((p,h)\)
fixes at most one H. Even counting all odd integers as possible p,
the probability is at most \(4\cdot2^{m+b+3-2d}/2^b=2^{-488}\).

Summing over t gives the batch bound
\[
 T\left(\frac{u^r}{1-u}+2^{-160}+2^{-488}\right).
\]
The elementary estimate \(u\le1/Y\) gives 0.003907 for the bit and
less than \(2^{-109}\) for the byte. The table uses the
Rosser–Schoenfeld inequalities \(x/\log x<\pi(x)<1.25506x/\log x\)
for \(x\ge Y\). Partial summation yields
\[
 u=2\int_Y^\infty \frac{\pi(x)}{x^3}\,dx-\frac{\pi(Y)}{Y^2}
 < \frac{2\cdot1.25506-1}{Y\log Y}.
\]
[Rosser and Schoenfeld, 1962, Theorem 1](https://doi.org/10.1215/ijm/1255631807)

## Scaled verification

The first two runs covered every offset. The last sampled 32 offsets
with seed 2310. The replay enumerated y directly, checked each square
by integer square root, and compared base-three Proth, FLINT primality,
and the exact score. Overlapping batches revisit labels. Counts below
are visits, with distinct labels reported separately.

| m | b | Width | Visits | Distinct | Primes | Score 9 | Extra bit hits | Extra bit hits after sieve through 13 | Extra byte hits before sieve |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 7 | 16 | 2,048 | 143 | 479 | 8 | 9 | 0 | 0 |
| 13 | 9 | 32 | 16,384 | 543 | 2,827 | 33 | 336 | 108 | 0 |
| 15 | 11 | 16 | 512 | 433 | 89 | 0 | 6 | 2 | 0 |

All 3,395 prime visits passed both filters. The largest score in these
runs was 36. To exercise byte reduction, an auxiliary composite
\(843810147833=17^2\cdot41\cdot73\cdot89\cdot97\cdot113\) at \(N=n\)
gave \(A=B=R=48\) by direct enumeration, score 336 and low byte 80.
The probability bounds above follow from counting and interval
arithmetic. Only small labels were enumerated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_offset.py
~~~
