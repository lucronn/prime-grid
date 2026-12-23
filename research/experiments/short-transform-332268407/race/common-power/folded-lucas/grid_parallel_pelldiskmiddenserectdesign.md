# One coefficient blocks every prime below 1,894,606,849

The coefficient **385,871,302** gives **16,711,935 different numbers**
from 100,000,001 to 100,230,438 digits. Each passes trial division
through 1,894,606,848 by construction. A quadratic restriction blocks
41 eligible primes and a cubic restriction blocks the other 14.
At the very next prime, direct substitution rules out the input
310,334,510.

The reduced version yielded **3.109 times as many proven primes per
proposal** as four controls on fresh inputs. After applying the same
trial division to the controls the ratio was **1.044**, consistent
with sampling variation. The ordinary rough-number model still
requires about **4.19 million full tests** for a 50% chance. Primality
of the prize-sized survivors remains open.

[Replay](grid_parallel_pelldiskmiddenserectdesign.py) ·
[Earlier quadratic restriction for powers of two](grid_affine_order_sparse.md)

## A grid of pairs of primes

Set
\[
 D=128\cdot3^8=839808,\quad M=6D=5038848,\quad
 a=2\cdot47161\cdot4091,\quad B=av^6,\quad
 X=B^D,\quad N=X^2-X+1.
\]
Use \(310333934\le v\le327111149\) with \(257\nmid v\).
The function N increases strictly on positive inputs. The replay
encloses \(2D\log_{10}B\) at the endpoints between 100000000.00856
and 100230437.40819, with integer parts 100000000 and 100230437.
The correction from \(X^2\) to N changes each logarithm by less
than \(10^{-500}\). The preceding integer v gives only 100,000,000
digits.

The search uses \(a=2^e u w\) for \(e=1,2,3\) and primes
\(257<w<u<65536\). Require \(a^{128}=-1\bmod257\) for the proof
below. These choices give 31,559,220 starting triples. Fixing u and
e leaves a row of bits indexed by w. Each trial prime needs at most
six masks shared across all rows, one for each possible pair of
quadratic and cubic values of \(2^e u\).

The primes 2 and 3 never divide N since B is even and D is even.
If \(p>3\) divides N, X has order six modulo p. Thus B has order
exactly M since D contains only powers of two and three. Write
\(p=Mk+1\). For \(p\nmid a\) put \(z=a^{Dk}\bmod p\).
At a hit \(p\nmid v\), so \(X^k=z\) by Fermat's theorem.
For the two primitive sixth roots \(\xi,\xi^{-1}\), the condition
\(z=\xi^{\pm k}\) is equivalent to
\[
 a^{(p-1)/2}=(-1)^k\bmod p,\qquad
 \big[a^{(p-1)/3}=1\bmod p\big]=[3\mid k].
\]
Indeed these prescribe the square and cube components of z up to
inversion. Multiplication by w multiplies both components. Mark a
partner forbidden exactly when both conditions hold.

Independently, compute the degree h of the polynomial gcd
\[
 \gcd(T^2-T+1,\ T^{k\bmod6}-a^{Dk})\quad\text{over }\mathbb F_p .
\]
There are exactly \(Mh\) roots in v. Each common root t gives
\(v^M=t/a^D\), and the right hand side has kth power one. The
cyclic group of size Mk then gives M distinct solutions. A prime
dividing a gives no roots.

FLINT and GMP agreed on every eligible prime through \(2^{33}\).
The first 55 polynomial gcds all have degree zero. At
\(p=1894606849\) the example \(v=310334510\) gives
\(X=863931839\bmod p\) and \(N=0\bmod p\).

| Cutoff | Eligible primes | Primes admitting roots | Product of local survival rates |
|---:|---:|---:|---:|
| 1,894,606,848 | 55 | 0 | 1 |
| 2,147,483,648 | 63 | 3 | 0.990038 |
| 4,294,967,296 | 129 | 23 | 0.949229 |
| 8,589,934,592 | 228 | 54 | 0.923387 |

The last column multiplies \(1-Mh/p\) under uniform independent
residues. Above the guaranteed cutoff, actual counts in this
short interval require locating the roots.

## Proof path

Since \(X=-1\bmod257\), we have \(N=3\bmod257\).
Quadratic reciprocity gives \((257/N)=-1\). Any prime N must
therefore satisfy \(257^{(N-1)/2}=-1\bmod N\).

For a certificate use \(N-1=X(X-1)\) with \(X>\sqrt N\).
The factors of X follow from the two coefficient primes, 2 and
the factors of the 29-bit input v. For each distinct prime
\(q\mid X\) supply a base b with
\[
 b^{N-1}=1\bmod N,\qquad
 \gcd(b^{(N-1)/q}-1,N)=1.
\]
The sign test supplies the condition for two. Retry with other
bases as needed for the odd q. At every prime divisor of N, each
successful base has order divisible by the full q-part of \(N-1\).
Consequently every such divisor exceeds X, proving primality.
For prime N a primitive root supplies all these witnesses.

## Fresh inputs at reduced size

Use \(D=2\) with witness 5 and \(a=2uw\) for primes
\(4099\le w<u<6144\). This preserves the same order argument and
the forced sign. Sample four controls with seed 257 after excluding
the first trial prime 13, which otherwise strikes twelve out of
thirteen residues. Continue the search using only the trial primes.
The selected \(a=2\cdot5107\cdot4523\) excludes all 26 eligible
primes below 673. Literal enumeration agreed with the polynomial gcd
root counts for all five coefficients at all 26 primes.

Use \(5\nmid v\) on an initial interval \(512\le v<1536\) and
a fresh interval \(1536\le v<5632\). The Pocklington checks and
FLINT's primality decisions agreed on all 20,480 numbers including
425 primes. The initial interval gave 42 primes out of 819 designed
inputs and 40 out of 3,276 controls, with 1,078 controls surviving
trial division. Results below use only the fresh interval.

| Coefficient | Inputs | Through 672 | Proven primes |
|---:|---:|---:|---:|
| **46,197,922** | **3,277** | **3,277** | **150** |
| 52,596,158 | 3,277 | 740 | 31 |
| 63,633,422 | 3,277 | 834 | 40 |
| 46,996,802 | 3,277 | 762 | 38 |
| 54,442,202 | 3,277 | 2,067 | 84 |

After equal screening the rates are 4.58% and 4.38% on fresh
inputs, compared with 5.13% and 3.71% in the initial interval.
The gap on fresh inputs lies within ordinary sampling variation.

At prize size, taking \(e^\gamma\log(1894606848)/(10^8\log10)\)
as a heuristic success probability gives \(1.65239\cdot10^{-7}\).
Independent draws with that rate reach a half chance at 4,194,808
tests. The model assumes generic density beyond the cutoff. The
replay took 0.27 CPU seconds for design and full-size local checks,
2.46 CPU seconds including the reduced proofs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectdesign.py
~~~
