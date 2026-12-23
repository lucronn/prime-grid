# A short character fingerprint for square multiples

The [103,266,741-digit control](../full-order/proof.md) has no prime
factor through \(2^{20}\). A search using 64 quadratic signs recovered
the 19-digit prime in its squarefree part. This is a targeted check.
The original construction used a known prime near \(10^{18}\), and
that proximity to a perfect power motivated the search range.

## What the signs determine

For a candidate \(N=P v^2\), every odd prime \(\ell\nmid N\) gives
\[
 \left(\frac{N}{\ell}\right)=\left(\frac{P}{\ell}\right).
\]
For the [palindrome counts](../palindrome/proof.md), odd parity
implies this shape with \(P\equiv7\bmod16\). The implication also
applies when \(v=1\). At primes dividing \(N\) we skip the observation.
Only a final divisibility check with \(1<P<N\) establishes compositeness.
A missing match carries no primality information.

The [search program](recognize.cpp) receives only the first 64 usable
odd primes and their signs on standard input. It searches
\[
 2^{20}<P<2^{64},\quad P\equiv7\bmod16,\quad
 -1024\le P-b^k<1024,\qquad b\ge2,\ k\ge3.
\]
For each of the 2,717,700 power windows the interval has 128 entries
in the correct residue class before clipping to the size range. For
each small prime and possible starting residue, precompute the mask of
entries giving the required sign by enumerating squares. Each test
intersects two 64-bit words. Empty masks stop early. This uses
347,865,024 positions counting any overlap of windows. The program
deduplicates matches.

## Checks

The [driver](check.py) generates the observations from the trace
circuit for \(X\) modulo a product of small primes, then evaluates
\(2^{d+2}-X^2\) modulo those primes. This uses the known generator
only to supply the input. The separate search executable does not
read the circuit, its parameters or a list of test answers.
A second implementation of the ideal arithmetic checks \(N\bmod P^2\)
at each returned value. The found prime divides \(N\) exactly once.
Certified real intervals check the number of digits. Each positive
input gave exactly one match.

| Input | Digits of \(N\) | Recovered divisor |
|---|---:|---:|
| Original control | 103,266,741 | 1,000,000,000,000,000,183 |
| Near \(1729^3\) | 20,539 | 5,168,743,607 |
| Near \(77773^3\) | 1,661,765 | 470,420,842,088,983 |
| Near \(923456^3\) | 82,411,662 | 787,496,481,741,603,047 |
| Near \(1987345^3\) | 458,979,435 | 7,849,098,867,464,088,631 |

The four additional inputs are deliberately constructed from primes
in the specified range. The signs of the unrelated prime
1,000,057,761,421,157,623 gave zero matches. The five recoveries
demonstrate correctness on these cases. They provide no estimate
of how often an arbitrary composite will be caught.

The first local run spent 0.262 seconds on the original character
search and 0.060 to 0.067 seconds on each subsequent one, including
process startup, excluding compilation, input generation and final
verification. The search covers fewer than one part in three billion
of all 64-bit integers in the allowed residue class, by counting
slots. Its main use is to check proposed arithmetic selectors
against structured counterexamples. [Recorded observations](result.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
