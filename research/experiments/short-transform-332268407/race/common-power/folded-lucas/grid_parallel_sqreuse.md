# Reusing a certified prime as the start of a larger prime

Take any decimal prefix up to 5,500 digits, including the 3,376-digit
prime \(2^{11213}-1\). Extend it to 100,000,001 digits by drawing a
fresh suffix uniformly among completions free of prime factors through
z. The chance of a prime in 14 draws crosses 50% at exactly
**2,712,122 digits of free trial division**, when the cutoff is a power
of ten. The proof uses finite prime counts and a two-part sieve.
[Offline replay](grid_parallel_sqreuse.py)

| Cutoff z | Rigorous bound for 14 fresh draws |
|---|---:|
| \(2^{128}\) | 0.00096076% to 0.00096082% |
| \(10^{2712121}\) | below 49.999995% |
| \(10^{2712122}\) | above 50.000006% |

Using the much longer [GIMPS record](https://www.mersenne.org/primes/?press=M136279841)
as the prefix gives weaker upper bounds, still far from the goal.
The following figures grant free screening through \(2^{128}\).
The last column gives the maximum average time per full test compatible
with the necessary count in 365 days.

| Reused prefix | Chance in 14 tests, at most | Tests necessary for 50% | Seconds per test |
|---|---:|---:|---:|
| Any decimal prefix through 5,500 digits | 0.00096082% | 1,009,981 | 31.23 |
| Entire 41,024,320-digit decimal record | 0.003259% | 297,822 | 105.89 |
| Entire 136,279,841-bit binary record, sparse Proth extension | 0.021408% | 45,326 | 695.76 |

The first two bounds allow any prefix in the corresponding length
range, even selected after the earlier outcomes. Each fresh draw must
still be uniform on the full screened population for that prefix.
Ranking individual suffixes by extra information falls outside this
calculation. The larger upper bounds reflect shorter intervals and
weaker estimates. They do not establish an advantage for the record.

## A directly provable extension of the binary record

Use \(p=136279841,\ P=2^p-1,\ B=332192811,\ e=166096406\),
\(t=B-p-e=29816564\). For \(0\le j<H=(2^t+2)/6\), put
\[
 u=6j+3,\quad K=P2^t+u,\quad N=1+K2^e .
\]
Since \(u<2^t\), the first p binary digits equal P. We have
\(2^{B-1}<N<2^B\), giving exactly 100,000,001 decimal digits.
Also \(K<2^{e-1}\) and \(K\equiv1\bmod6\), hence \(N\equiv17\bmod24\).
The Jacobi symbol of three is minus one. Euler's criterion and Proth's
theorem therefore give a deterministic equivalence
\[
 N\text{ prime}\quad\Longleftrightarrow\quad
 3^{(N-1)/2}=-1\bmod N .
\]

Use \(v=3^{2^{e-1}},\ a=v^{2^t},\ w=a^{2^p}\) modulo N. Check
\(wv^u=-a\). During the t squares forming a, multiply an accumulator
by the current value for each set bit of u. The combined test takes
**332,192,810 squarings** and at most \(t+1\) additional products.
The [Mersenne T4 timing](../../broad-screen/cuda/report.json) of
6.689922 ms per square would allow 14.19 such chains in a year if
all other work were free. Even that proxy requires more than
3,194 device-years for 45,326 chains. Full-size Proth arithmetic and
the other two populations have no measured timings here.

The sample screen takes \(0\le j<2^{20}\) and excludes one residue
per prime above three through 65,535. **159,432 of 1,048,576** positions
survive. Independent gcds used the expansion
\(2^B-2^{B-p}+u2^e+1\) at 256 positions. The SHA-256 for one survivor
byte per j in increasing order is
ebe600b2856fab10e618c35fce99995c69e939f0597d26520ccd23f37832fe4e.
These survivors have open primality. The probability bounds use the
entire H-term population.

## Counting survivors far beyond feasible trial division

Consider H terms of an arithmetic progression of stride d. Here d
is one for decimal prefixes and \(6\cdot2^e\) in the binary family.
All terms are coprime to d. Write
\[
 M(z)=\prod_{\ell\le z,\ \ell\ \mathrm{prime}}\ell/(\ell-1),\qquad
 V=\frac{d}{\varphi(d) M(z)} .
\]
For \(2^{128}\le z\le10^{2712122}\) with \(10^{40}z^{34}<H\), the
count of terms free of prime divisors through z lies between
\(HV(1-10^{-12})\) and \(HV(1+10^{-12})\).

To see this, omit primes dividing d and split the rest at \(z^{1/10}\).
For each part let b count distinct prime divisors of the term and use
the respective even truncation \(m=80,26\). Define
\[
 U=\sum_{j=0}^m(-1)^j\binom bj,\qquad C=\binom bm .
\]
Bonferroni gives \(U-C\le I=[b=0]\le U\). Since \(I,U\ge0\),
\[
 U_1U_2-C_1U_2-U_1C_2\le I_1I_2\le U_1U_2 .
\]
In each expanded sum the squarefree divisor is at most
\(z^{80/10+26}=z^{34}\) and appears at most once by unique
factorization. Every such divisor f divides \(H/f\) terms up to an
error of one by the Chinese remainder theorem. Replacing integer
counts by the main terms therefore costs at most \(3z^{34}\).
The main terms are exactly H times expectations for independent
divisibility events of probabilities \(1/\ell\).

For \(y\ge2973\), use
\(M(y)=e^\gamma\log y(1\pm0.2/\log^2 y)\).
The reciprocal sums in the two parts are at most \(\log M(z^{1/10})<14\)
and \(\log(M(z)/M(z^{1/10}))<2.31\). The respective inverse survival
probabilities are below 1,200,000 and 11. Thus the relative costs of
the two C terms are bounded individually by
\[
 a=1200000\,14^{80}/80!,\qquad b=11(2.31)^{26}/26! .
\]
By independence of the parts and \(U\le I+C\), the relative error
is at most \(a+b+2ab<10^{-15}\) before rounding actual counts.
The rounding error fits the claimed tolerance since \(M(z)<12000000\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## Counting primes in each population

Let \(n=100000001\). A positive decimal prefix A of length h gives
the interval \([AH,(A+1)H)\), \(H=10^{n-h}\). Its endpoints are
multiples of ten. For \(h\le5500\), use
\[
 |\pi(x)-\operatorname{Li}(x)|\le
 9.2211 x\sqrt{\log x}\exp(-0.8476\sqrt{\log x}) .
\]
Put \(R=\sqrt{(n-1)\log 10}\). After division by H the two endpoint
errors together are below
\(2\cdot9.2211\cdot10^{5500}R\exp(-0.8476R)<10^{-80}\).
Integrating \(1/\log x\) bounds the prime fraction before screening
between \(1/(n\log 10)-10^{-80}\) and
\(1/((n-1)\log 10)+10^{-80}\).
[Fiori, Kadiri and Swidinsky, Corollary 22](https://arxiv.org/pdf/2206.12557)

For longer prefixes and for the binary construction, Brun–Titchmarsh
bounds the number of primes by \(2dH/(\varphi(d)\log H)\). Use the
interval of length dH starting immediately before the first term, in
its reduced residue class modulo d. Here \(\log H\) is at least
\(58975681\log10\) for decimal prefixes through the record length
and greater than \(t\log2-\log6\) for the Proth extension.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

Every prime in these intervals survives. Divide the prime-count
bounds by the survivor bounds. In the Brun–Titchmarsh cases the
per-test ceiling simplifies to \(2M(z)/((1-10^{-12})\log H)\).
A conditional ceiling c on each fresh draw gives
\(1-(1-c)^k\) after k draws, with the analogous lower bound.
At \(z=10^{799746}\) in the record decimal case, 14 draws still
have probability below 49.999998%. In the binary case the bound is
below 49.999807% at \(z=10^{121715}\). For the short-prefix threshold
the prime fraction increases weakly with z because only composites
can be removed.

## Checks

A complete set of 256 divisibility patterns at primes 5 through 29
gave the two truncated bounds 426,342,525 and 517,397,925 around
510,935,040 actual units in one period of 1,078,282,205. For four
smaller Mersenne prefixes and five suffix lengths, the sieve agreed
with direct gcds. The signed power test, ordinary Proth test and FLINT
agreed on all 3,644 labels, including 465 primes. The replay uses
192-bit interval arithmetic for the full-size bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqreuse.py
~~~
