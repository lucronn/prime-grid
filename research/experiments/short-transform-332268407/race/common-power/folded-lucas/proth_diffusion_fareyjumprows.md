# Denominator factors in the 4,096-row inverse search

**385 additional 100-million-digit candidates have verified
factors.** Of 67,108,864 inputs, 53,214,823 are eliminated and
13,894,041 remain unresolved. The factors came from checking
the denominators before applying the [inverse jumps](proth_diffusion_fareyinversejump.md).
The [full-precision check of the other rows](proth_diffusion_fareyjumpclip.md)
found zero admissible nonnegative band entries.
[Replay and updated survivor mask](proth_diffusion_fareyjumprows.py)

## Rebuilding the list

Start from the [verified 24-bit sieve](proth_diffusion_fareydouble.md).
For \(65536\le d<69632\), include each prime \(p>2^{24}\)
dividing \(58+d^2\). At these primes \(d^2=-58\bmod p\).
For \(U=166\,096\,403,\ S=2^U(3073+6i)\),
\[
 p\mid 1+58S^2
 \quad\Longleftrightarrow\quad
 58S=\pm d\bmod p
 \quad\Longleftrightarrow\quad dS=\pm1\bmod p .
\]
Each form gives two progressions in \(0\le i<2^{26}\).
These are trial factors from the norm of a denominator and
include both signs, even when only one signed denominator
would be a nonunit.

| Prime factors above the cutoff | Progressions | Raw hits | Newly excluded labels | Distinct new prime witnesses |
|---:|---:|---:|---:|---:|
| 1,716 | 3,432 | 1,880 | 385 | 285 |

The smallest new index is 22,909, with factor 99,791,389
from \(d=68\,485\). The largest new factor is 4,656,834,139,
at index 6,681,758 from \(d=68\,241\). Direct modular evaluation
confirmed every new factor. A second method strips all possible
cofactors through 289 since \(58+69631^2<290\cdot2^{24}\).
It verifies the residual prime and uses the second pair of
progressions. All 3,432 matched. A separate application by
strided slice assignments starting from the common 24-bit
mask agreed at every byte.

The updated byte mask, one for unresolved and zero for eliminated
in increasing index order, has SHA-256
~~~text
3516a8082a718c59996b83b047b8af485b398f7cd30fee2571cb27ab36605f74
~~~

## Effect on the estimate

Assume the same total mean of 1.78825 primes and independent
equal rates over the remaining labels. Then
\(p=1.78825/13\,894\,041\). The 50% projection becomes
\(\lceil\log(0.5)/\log(1-p)\rceil=5\,385\,497\) full tests.
This is 150 fewer than on the previous list. Allowing one repeat,
2,300,000 T4 seconds per proof and 1,000 seconds setup gives
392,777.95 T4-years, excluding the additional sieve time.
Charging a whole year for a new selector, one proof, replay
and setup permits 1.9386 T4 seconds per remaining label.
The factor count is exact. These odds and proof timings remain
model inputs. The separate Mersenne baseline is 110,663 T4-years.

The low-priority M4 replay regenerated the prior list in 6.11909
CPU seconds. The extension including the row comparison took
0.170686 CPU seconds, with 6.97 elapsed in total and 214,056,960
peak resident bytes. The independent mask application with another
rebuild took 7.991006 internal CPU seconds, 10.04 elapsed and
319,340,544 peak resident bytes. Development runs were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyjumprows.py
~~~
