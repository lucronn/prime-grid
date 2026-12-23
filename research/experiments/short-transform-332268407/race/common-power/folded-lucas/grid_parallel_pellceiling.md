# Can a deeper sieve make a one-year search plausible?

Under the shared-residue model below, even free trial division through
\(2^{80}\) plus \(2^{73}\) extra prime queries gives **less than 0.004546%**
chance of success in 14 full tests. The most generous write budget allows
731 tests and gives **less than 0.23733%**. These are conditional bounds.
The actual grid consists of fixed integers whose primality remains open.
[Interval replay](grid_parallel_pellceiling.py) · [Reduced checks](grid_parallel_pellrate.md)

| Free information | Maximum rate multiplier | Success in 14 tests below | Success in 731 tests below | Tests needed for 50%, at least |
|---|---:|---:|---:|---:|
| Through \(2^{80}\) and \(2^{73}\) extra primes | 33.637 | 0.004546% | 0.23733% | 154,008 |
| Through \(2^{256}\) | 186.641 | 0.02523% | 1.31685% | 27,756 |

The starting point is the **10,329,678 survivors** of the uniform screen
through \(X=262144\), before the six extra progressions. For
\(N_j=1+2^s3^j,\ s=332192932,\ 1\le j<2^{26}\), take the marginal rate
\(\rho_j=M(X)/(s\log 2+j\log 3)\), where
\(M(X)=\prod_{q\le X}q/(q-1)=22.2243300099\ldots\) over primes.
The ordinary Mertens approximation at 80 bits would give only about
\(e^\gamma 80/s=4.29\cdot10^{-7}\) per test at the shortest size.
[Uniform screen and cost model](grid_parallel_pellseed.md)

The two test budgets use 365 days and at least s binary squares per test.
Charging the measured 27.401922131 seconds per 4,096 Mersenne updates
gives 14 attempts if that rate transfers. Charging only one s-bit write per
square at 320 GB/s gives \(\lfloor365\cdot86400\cdot8\cdot320\cdot10^9/s^2\rfloor=731\).
Both scenarios give the sieve a separate free budget. At one trial prime
per INT4 operation, even 260 TOPS for a year gives fewer than \(2^{73}\)
queries. The write estimate applies to dense updates.
[Timing](grid_census.md#costs-and-assumptions) · [NVIDIA T4](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Conditional experiment

For each prime \(X<q\le2^{256}\), independently replace \(2^{s/4}\)
modulo q by one uniform nonzero residue \(U_q\) shared across j.
Strike a position if \(1+U_q^4 3^j=0\bmod q\), with probability \(f_j(q)\).
This retains the periodic overlaps at each prime. A label passing every q
gets an independent success coin of probability
\(\rho_j/\prod_q(1-f_j(q))\). The second table row bounds this coin below
\(1.802\cdot10^{-5}\), so the construction gives the intended marginals.

A query reveals the entire residue at one prime. A full test returns
one success bit. Fix any strategy's random choices and follow the path
that answers every full test with failure while revealing the requested
residues truthfully. Up to the first success this path makes the same
choices as the real one. Conditional on the simulated transcript, a
surviving position has probability \(\rho_j\prod_{q\ {\rm revealed}}
(1-f_j(q))^{-1}\). The unrevealed residues and coins retain their laws.
A union bound over the tested positions allows adaptive choices.
[Related shared-residue argument](proth_interval_budget.md)

## Bounding the multiplier

For \(4\mid j\) a strike requires a fourth root of minus one, so only
\(q=1\bmod8\) can strike, with four roots. For odd j a strike makes
\(-3\) a square, forcing \(q=1\bmod3\). There are at most four roots
at \(q=1\bmod12\) and two at \(q=7\bmod12\). Five already excluded
\(j=2\bmod4\). With w the applicable root bound,
\[
 -\log(1-f_j(q))\le w/(q-1-w)\le w/q+21/q^2 .
\]

For an allowed class a modulo \(m=8\) or 12 put \(Y=2^{33}\),
\(y=\log Y,\ z=\log Z\) with Z the free cutoff. Partial summation gives
\[
 \sum_{\substack{X<q\le Z\\q=a\bmod m}}\frac1q
 \le \tfrac12\left(\frac1{\log(Y/m)}
      +\log\frac{\log(Y/m)}{\log(X/m)}\right)-\frac{\pi(X;m,a)}X
 +\tfrac14\log(z/y)+\frac{y^{-1}-z^{-1}+y^{-2}+z^{-2}}{840}.
\]
The first interval uses \(\pi(x;m,a)\le x/(2\log(x/m))\).
On the second, \(|\pi(x;m,a)-\operatorname{Li}(x)/4|
\le x/(840\log^2 x)\) since \(Y>8\cdot10^9\).
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) ·
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.3 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

Multiply each class bound by w, sum, and add \(21/X\) and
\(4B/(Z-5)\) for B extra larger primes. The exact lower endpoint counts
for classes \((8,1),(12,1),(12,7)\) are 5,719, 5,709 and 5,756.
Exponentiating gives the larger multiplier on the odd positions in
both scenarios. The replay uses interval arithmetic before rounding.
The probability bounds depend on the imposed marginal rates and
the randomized residues at larger primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellceiling.py
~~~
