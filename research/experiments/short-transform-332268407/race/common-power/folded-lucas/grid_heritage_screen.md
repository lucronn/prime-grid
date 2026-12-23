# Optimizing all 8,388,608 subsets of 23 public primes

The best subset of the [23 public Proth primes](grid_record_gfn.py)
kept **28,688 of 65,536** prize-size candidates after trial screening.
A product of small primes kept **49,134** with much less setup.
On a separate test at 865–872 bits, the subset search gave **104
primes in 3,658 proofs**. An ordinary product under the same 192-bit
coefficient cap gave **119 in 3,908**. These tests give no evidence of
a saving in expensive proofs. [Offline replay](grid_heritage_screen.py)

## How the optimization works

For a subset x put \(K=\prod_i P_i^{x_i}\) and
\(n=1+2^e Kt^2\), with \(t>0,\ \gcd(t,6)=1\). Match the parity of
e to \([K=2\bmod3]\). For each prime \(5\le p\le4096\) the number
of forbidden residues of t is
\[
 1+\left(\frac{-1}{p}\right)(-1)^{x\cdot z_p},
 \qquad
 (-1)^{z_{p,i}}=
 \left(\frac{P_i\,2^{[P_i=2\bmod3]}}p\right).
\]
Here each input exceeds the screen limit and the dot product uses
binary arithmetic. The count follows by solving the quadratic in t
modulo p. Across a complete period, the fraction of eligible t left
after screening is
\[
 D(x)=\prod_{p\ \text{with two roots}}(1-2/p).
\]
Set \(w_p=\log(p/(p-2))\). Then \(-2\log D(x)\) equals
\(\sum_p w_p\) plus the Walsh transform of the array accumulating
\((-1/p)w_p\) at index \(z_p\), with \((-1/p)\) the Legendre symbol.
This determines the optimal complete-period survival across all
subsets. Finite intervals can have a different optimum.

The replay rounds each \(2^{28}w_p\) to the nearest integer using
interval arithmetic. Twice the sum fits in a signed 32-bit integer,
including the transform's doubled intermediate entries. The gap
between the two smallest scores is 8,457,494 at prize size and
8,287,950 on the smaller inputs. The pairwise rounding error is at
most 562 units. Direct modular powers and root counts check the
winning scores, and exhaustive integer products reproduce the
eight-input result for all 256 choices.

## Prize-size screen

For \(a=2^{15}\) use \(a\le t<7a\). For each K start e at
\(332192811-\lfloor\log_2 K\rfloor-2\log_2 a\), then add one
if parity requires it. This puts each label strictly between
\(2^{332192811}\) and \(2^{332192819}\), above \(10^{100000000}\).
The winning mask is 0x3e90ba with the first listed input at bit zero.
It selects 12 inputs and gives \(e=288842745\). The prefix multiplies
the primes from 5 through 4,096, the optimization cutoff.

| K | Bits | Clear through 4,096 | Clear through 65,536 | Fraction retained on extra primes, complete periods | Setup and sieve CPU seconds |
|---|---:|---:|---:|---:|---:|
| 1 | 1 | 12,140 | 9,203 | 75.212% | 0.0127 |
| Best subset | 43,350,037 | 38,372 | 28,688 | 74.944% | 0.2344 |
| Small-prime prefix | 5,808 | 65,536 | 49,134 | 74.995% | 0.0166 |

The best subset kept 3.12 times as many labels as \(K=1\) on this
interval. Its advantage came from the primes included in the score.
The last screen used only primes above the optimization cutoff.
The setup portion alone for the subset cost 0.1768 CPU seconds. The
replay used small residues and logarithms at this scale. The actual
number of primes and the cost of full proofs remain unknown.

## Reduced proofs

Use the first 23 primes \(1+k2^{10}\) for odd \(65\le k<1024\).
Their product has 403 bits. Set \(a=2^{12}\) and replace 332192811
by 864 in the exponent rule. The winning mask 0x25c995 selects
11 inputs and gives a 192-bit coefficient. Compare prefixes capped
at 192 bits and at 403 bits. The two panels use \([a,4a)\) and
\([4a,7a)\), each with 4,096 labels per family. Both panels use one
fixed coefficient and exponent, and all labels face the same screen
through 65,536.

| K | First panel primes / proofs | Second panel primes / proofs | Pooled rate | Primes per CPU second |
|---|---:|---:|---:|---:|
| 1 | 14 / 560 | 17 / 570 | 2.743% | 235 |
| Best subset | 49 / 1,821 | 55 / 1,837 | 2.843% | 171 |
| Prefix through 149, 188 bits | 57 / 1,961 | 62 / 1,947 | 3.045% | 255 |
| Prefix through 293, 398 bits | 67 / 2,106 | 49 / 2,113 | 2.749% | 187 |

The ratio per proof against the 188-bit prefix was 0.934. A rough
95% interval under an independent binomial model is 0.72 to 1.21.
The counts are exact for these panels. The model is only a scale
for sampling variation. Timings cover one low-priority run including
coefficient selection, screening and proofs. The subset setup used
0.1732 of 0.6081 CPU seconds versus 0.0012 of 0.4668 for the
188-bit prefix. Reusing the coefficient spreads that cost over
more labels. Independent checks ran outside the timing.

All families satisfy \(Kt^2<2^e\) and \(n=17\bmod24\). At a prime,
3 is a nonsquare. Conversely, if \(3^{(n-1)/2}=-1\bmod n\), every
prime divisor has predecessor divisible by \(2^e\). Two such factors
would exceed n. Thus the [base-three proof](grid_full_family.md)
is exact. The reduced replay checks every screen by a primorial gcd
and every surviving panel's prime count by FLINT probable primality.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_screen.py
~~~
