# Can a prime that strikes several positions guide the search?

In the [saved grid](grid_return_blocks.md), the first 128 primes after
65,536 produced **21,914** individual strikes. Only **948** of them
shared a row or column with another strike by the same prime. There
were 301 such unordered pairs in rows and 183 in columns. Each strike
counts a prime and one position that had survived the earlier screen.
All those positions were absent from the screen through 262,144.
[Offline replay](grid_return_density.py)

For a random continuation that preserves the exact 10,188,143-position
screen, I granted every possible shared row or column divisor report,
regardless of size, plus mixed directions. The probability of selecting
a prime in 14 tests is **below 0.003536%** under the observation rules
below. The count uses actual primes. For the fixed grid, the product of
the local density gains from every possible shared prime across *any*
pair is **less than 2.603** under the specified local model.

## A continuation of the saved grid

Use the same 6,144 row products and 8,192 column products and their
multipliers \(d\mid H=2^{360}-1,\ d=1\bmod 3,\ d<2^{353}\).
The original positions are \(n_d^0=1+2^{m_0}d\) with \(m_0=332192810\).
Set
\[
 m=166096584,\quad B=166096224,\quad
 w=1+6(2^B+u),\qquad n_d=1+2^m w d.
\]
Draw u uniformly among integers in \([0,2^B)\) satisfying
\(w=2^{m_0-m}\bmod q\) at every prime \(3<q\le2^{18}\) and all
30 auxiliary control primes. This specifies one residue for u at
each such q. The product of these primes has fewer than 525,279 bits,
so there are many possible draws. All candidate residues agree with
the original at the specified primes, and also at 2 and 3. Thus the
old sieve and control exclusions produce the same bit mask exactly.
[Grid construction](grid_return_supply.md) · [Control primes](grid_return_rows.py)

We have \(2^{B+2}<w<2^{B+4}\), hence \(wd<2^m\) and
\(n_d>2^{332192810}\). Each \(n_d\) is 17 modulo 24. As before,
\(3^{wH2^{m-1}}=-1\bmod n_d\) is equivalent to primality. At a prime
use Euler's criterion and odd \(H/d\). Conversely the sign forces all
prime factors to exceed \(2^m\), so there can be only one. In the
miniature version \(H=2^{12}-1,\ m=18,\ B=6,\ d\in\{1,7,13,91\}\)
the common power and direct Proth tests agreed with FLINT at all
256 positions, including 36 primes.

## Giving the selector the full residue at every shared prime

The selector learns u modulo every prime through \(2^{22}\), the
auxiliary primes and all primes dividing \(6H\). For each pair of
distinct positions with reduced ratio \(d_i/d_j=a/b>1\), a common
prime divisor must divide \(a-b\). Indeed \(b n_i-a n_j=b-a\).
Grant the residue of u at **all** primes dividing those differences
for the following pairs, including primes that strike neither member.

* Every pair along any one row or any one column of the entire grid.
* Every mixed pair changing the exponents of at most four of the 26 blocks.
* Up to 16,384 further ratios chosen adaptively. Each ratio covers
  all placements of that ratio on the grid.

These reports determine divisibility at the queried primes everywhere.
They are the only observations of u apart from yes/no primality answers
on selected positions. The selector may use any fixed data independent
of u and any computation on these observations.

Write P for the product of all revealed primes. A prime through
\(2^{22}\) is already covered. For each ratio remove
\(\gcd(a-b,47!)\) from the difference. Charge zero for a remainder
at most \(2^{22}\) and its bit length otherwise. The three fixed
families cost the following amounts, even allowing all sign vectors
consistent with \(a=b\bmod 3\) before checking whether a placement exists.

| Blocks allowed to change | Ratios above one | Charged zero | Bits charged |
|---|---:|---:|---:|
| First 13 | 659,380 | 360,720 | 8,487,166 |
| Last 13 | 797,161 | 1,836 | 102,782,937 |
| At most four, spanning both halves | 79,144 | 34,444 | 2,492,295 |

The product of primes through \(2^{22}\) uses at most \(2^{23}\) bits
in the log bound, by summing the dyadic bounds from
\(\binom{2k}k\le2^{2k}\). Charge another 360 for H and \(30\cdot33\)
for auxiliary primes. Each adaptive ratio costs at most 356 bits since
each side divides \(H/27\). This gives \(\log_2 P\le127985060\).

For fixed private coins, simulate all final tests returning failure.
Every residue transcript leaves precisely one progression for u modulo
P, even when the next query depends on earlier answers. There are
\(L\ge2^{38111163}\) compatible u values. A chosen label ranges over
L consecutive terms of one progression of step \(K=6d2^m P\).
Any prime dividing K divides P, and is smaller than every label.
For a reduced progression the Brun–Titchmarsh inequality gives
\[
 \Pr(n_d\text{ prime}\mid\text{residue transcript})
 \le 2K/(\varphi(K)\log L)=2P/(\varphi(P)\log L).
\]
A nonreduced progression has zero successes. Among products of a given
size the Euler ratio is maximized by using the smallest primes first.
The primorial through \(2^{27}\) has over 193,607,608 bits, and its
Euler ratio is below 33.351758. These bounds use
\(\theta(x)>x(1-0.05/\log^2x)\) for \(x\ge122568683\) and
\(M(x)=\prod_{p\le x}p/(p-1)=e^\gamma\log x(1+\delta)\) with
\(|\delta|<0.2/\log^2 x\) at the cutoffs here.
[Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708) · [Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

The actual and provisional choices agree through the first success,
so the union bound applies to all provisional tests. The bounds are
uniform over transcripts and also cover a finite collection of independent
draws with these budgets per draw, by fixing the other draws.

| Adaptive ratios | Upper bound per pick | Upper percent in 14 | Necessary tests at 50% |
|---:|---:|---:|---:|
| 0 | 0.000002189904 | 0.003066% | 228,321 |
| 16,384 | 0.000002525057 | 0.003536% | 198,016 |

This statement concerns the random continuation. Reading arbitrary
bits of u or using intermediate residues of primality tests would give
additional information.

## Every pair on the original fixed grid

A separate size bound applies to the original numbers. Take all
signed block-exponent differences e with
\(e_5\in[-2,2]\) and the others in \([-1,1]\), retaining ratios
\(a/b=1\bmod3\). There are \(s=2F+1\) such vectors with
\(F=1051265496901\). For block lengths \(\ell_j=\log_2 b_j\), form
\[
 Y=\sum_e\sum_j|e_j|\ell_j,\qquad V=\sum_e\sum_j e_j^2\ell_j^2.
\]
A two-residue recurrence computes both sums. The residue condition is
invariant under each independent sign flip, so all mixed terms in
\(\sum_e(\log_2(a/b))^2\) cancel, leaving V. By Cauchy–Schwarz and
pairing reciprocals,
\[
 \sum_{a>b}\log_2((a-b)/6)
 \le (Y+\sqrt{sV})/4-F\log_2 6
 <172244213660676 .
\]
Here \(6\mid a-b\) always. The numerator and denominator are odd and
equal modulo three.

This tightens the [lcm proof for the coefficient sequence](grid_return_blocks.md#can-a-short-linear-recurrence-supply-the-coefficient).
Every label is coprime to six. At a prime power dividing t labels,
their ratios to the least multiplier give \(t-1\) distinct ratios.
Their differences remain divisible by that prime power after division
by six, counted once per ratio. Hence on
the 10,188,143-position screen
\(\log_2\operatorname{lcm}(n_d^0)>3212183638191154\).
Dividing by \(220200960\log_2 3+1\) gives a lower bound of **9,203,694**
on the eventual rank for blocks of zero ternary sections. This concerns
the full sequence of sections. It leaves open a direct endpoint read.

### Local density comparison

Give away all primes through \(Z=2^{18}\), all control primes, all
prime divisors of H and every prime dividing any ratio difference. Their
distinct prime product has binary logarithm below 172,244,214,186,314.
The primorial through \(x=120000000000000\) exceeds this by the same
explicit theta bound. Assign a surviving label the baseline
\(M(Z)/(m_0\log 2)\), and for each additional revealed prime q allow
a gain of \((q-1)/(q-2)\). This models a single forbidden class out of
the nonzero residues. It even credits automatic avoidance at a prime
dividing the multiplier. The gain over the baseline is at most
\[
 \frac{M(x)}{M(Z)}
 \prod_{q>Z}\left(1+\frac1{q(q-2)}\right)
 \le \frac{M(x)}{M(Z)}\exp(1/(Z-1))<2.603.
\]
The correction follows by summing over all integers above Z. This
gives a maximum modeled rate below \(2.50810\cdot10^{-7}\), or
**0.00035114%** in 14 picks by the union bound. At least 1,993,549
tests would be needed for 50% under this rate ceiling. The product
bound is deterministic. Interpreting local gains as predictive odds
for these fixed numbers is a heuristic.

The replay used 1.70 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_density.py
~~~
