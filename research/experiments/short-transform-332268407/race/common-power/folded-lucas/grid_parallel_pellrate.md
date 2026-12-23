# Checking prime yield after choosing a row

Among 224 reduced rows, **120 contained a prime** and **112 contained
exactly one or two**. The independent model predicted 122.53 and 112.65.
Selecting the row with the most early survivors in each block of eight
gave 16 positive rows out of 28. Thirteen held one or two primes, against
a modeled 16.08 with standard deviation 2.61.
[Replay](grid_parallel_pellrate.py) · [Prize-size ternary grid](grid_parallel_pellternary.md)

## What was selected

Take \(s=4u,\ 16\le u\le239\) and \(N_j=1+2^s3^j\) for
\(1\le j\le\lfloor s/5\rfloor\). Remove any j sharing an odd divisor
\(d>1\) with s, since the label is then \(1+x^d\) with \(x>1\).
Screen through 4,096. For each consecutive disjoint block of eight u,
choose the row with the most survivors, breaking ties toward smaller s.

Screen all rows through 65,536. For every remaining label choose the
first prime g with Jacobi symbol \((g/N_j)=-1\). The congruence
\(g^{(N_j-1)/2}=-1\bmod N_j\) decides primality exactly by Euler's
criterion and Proth's theorem, since \(3^j<2^s\).

The model assigns independent probabilities
\(\rho_j=\prod_{p\le65536}(1-1/p)^{-1}/(s\log2+j\log3)\)
to these survivors. The replay updates the probabilities of zero, one
and two successes after each candidate. Each pair in the last three
columns gives the observed count followed by the model expectation.

| Rows | After 4,096 | After 65,536 | Primes | Rows with primes | Rows with one or two |
|---|---:|---:|---:|---:|---:|
| All 224 | 4,744 | 3,650 | 165 / 176.32 | 120 / 122.53 | 112 / 112.65 |
| Chosen 28 | 755 | 568 | 28 / 28.74 | 16 / 18.29 | 13 / 16.08 |
| Other 196 | 3,989 | 3,082 | 137 / 147.58 | 104 / 104.24 | 99 / 96.57 |
| Prime u, 46 rows | 1,004 | 775 | 41 / 38.70 | 28 / 26.55 | 24 / 24.28 |

The prime-u subset overlaps both selection groups. Chosen rows supplied
20.3 late survivors per row versus 15.7 elsewhere. Three chosen rows
held more than two primes. Row lengths grow with s, so the rule can
favor longer rows.

## Can the exponent guide individual tests?

When \(4\mid j\), the label is \(1+B^4\) and every prime divisor
is one modulo eight. For odd j it is \(1+3B^2\), forcing prime
divisors to be one modulo three. The class \(j=2\bmod4\) was
eliminated by five. The prime-j sample overlaps the odd sample.

| Binary exponent s | Shape | Survivors | Primes | Expected |
|---|---|---:|---:|---:|
| 64–508 | Quartic | 348 | 24 | 29.63 |
| 64–508 | Odd j | 634 | 58 | 56.34 |
| 64–508 | Prime j | 345 | 35 | 32.25 |
| 512–956 | Quartic | 950 | 32 | 32.15 |
| 512–956 | Odd j | 1,718 | 51 | 58.20 |
| 512–956 | Prime j | 825 | 20 | 28.59 |

The quartic group had the lower observed-to-expected ratio in the
first half and the higher ratio in the second. Prime j also changed
from above expectation to below it. These exploratory splits provide
no consistent ordering advantage. The full grid uses one selected
s with prime u and millions of survivors. Its prime probabilities
and dependence between positions remain unverified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with gmpy2==2.3.2 --python 3.12 python -B -u grid_parallel_pellrate.py
~~~
