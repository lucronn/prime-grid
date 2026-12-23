# A single product tests whether an extra norm point exists

The [diffusion walk](proth_diffusion_fareyheat.md) can reach a
second positive point precisely when \(n=1+58S^2\) is composite.
A deterministic decision takes \(\widetilde O(n^{1/4})\) modular
operations through a product over a rectangle. This improves the
exponent of the direct point loop. Its scaling matches the
[blocked factorial method](proth_eta_strassen.md). The base-three
Proth proof was already much cheaper on the measured inputs.
[Replay](proth_diffusion_fareygrid.py)

## Covering both prime forms

For one input take \(B=\lfloor\sqrt n\rfloor\). For a group of
inputs take the largest such cutoff and assume every \(n>4B\).
Use a single product independent of \(S\),
\[
  X=\lfloor\sqrt{2B}\rfloor,\quad Y=\lfloor\sqrt{B/29}\rfloor,\qquad
  Z=\prod_{x=1}^X\prod_{y=1}^Y(x^2+58y^2).
\]
Then for each \(n\) in the group
\[
                   \boxed{n\ \text{is prime}\iff \gcd(n,Z)=1.}
\]
If composite, take a prime \(p\mid n,\ p\le B\).
By the [divisor lattice](proth_diffusion_fareypool.md),
\(p=b^2+58c^2\) or \(p=29b^2+2c^2\) with \(b,c>0\) and \(b\)
odd. In the first case \((x,y)=(b,c)\) contributes \(p\).
In the second case \((2c,b)\) contributes \(2p\). Both fit the
same rectangle. Conversely every term is positive and at most
\(4B<n\). A prime cannot divide any term. Even a gcd equal to
\(n\) proves compositeness here. The argument decides existence,
without computing the number of extra points or identifying a
particular factor in every positive case.

A second product can use only odd second coordinates. Write a
prime form as \(p=g b^2+2h c^2,\ gh=29\). For odd \(c\) keep
it. For even \(c\) use
\[
                    2p=h(2c)^2+2g b^2 .
\]
Thus using both types, take odd second coordinates and either
odd first coordinates with each summand at most \(B\), or first
coordinates divisible by four with each summand at most \(2B\).
The same gcd test works, even for primes whose original coordinate
has a very high valuation at two. Allowing multiples changes the
test compared with [counting exact divisors in layer zero](proth_diffusion_fareydepth.md).

## Evaluation and scaling

Use the modulus \(M=\prod n\) over the group. Build
\(F(z)=\prod_{y=1}^Y(z+58y^2)\bmod M\) by a balanced product tree.
Evaluate at the \(x^2\) in blocks of at most \(Y\) using a
multipoint remainder tree, and multiply all values modulo \(M\).
Only monic division is required. Neither coprime inputs nor known
factors are needed. The replay reuses the [shared polynomial
constructor](proth_shared.py). There are \(O(1)\) blocks as
\(B\) grows. With fast multiplication the cost is
\(\widetilde O(\sqrt B)\) operations modulo \(M\), plus recovering
the individual gcds. Modular operations cost more for larger groups.

At the target \(S=2^{166096403}(3073+6i)\),
\(7S\le\lfloor\sqrt n\rfloor<8S\). Even the smallest input
needs **\(Y\ge2^{83\,048\,206}\)**, while
\(X<2^{83\,048\,218}\) even for the largest. The \(4B\) condition
holds across the whole pool. Just the modulus for all 19,611,146
unresolved labels would exceed 814 decimal TB if materialized.
Processing smaller groups trades sharing for memory. Retire
explicit trees of this width.

## Measurements

Twenty shared products for groups of eight matched literal
multiplication, the odd-coordinate variant, direct enumeration
of all norm points and FLINT on all 160 inputs. The inputs used
\(5\le u\le9\) and \(s=1+6i\) for \(0\le i<32\). There were
53 primes. On 38 composites the gcd was the whole input.

For \(s=1\), each entry below is a single CPU time in seconds.
The direct method computes the full extra-point count by the
[theta series loop](proth_diffusion_fareydepth.py). The other
methods only decide whether the count is zero. All methods
agreed wherever run. The blocked factorial uses \(B!\bmod n\)
and the Proth test uses Python modular exponentiation.

| \(u\) | \(X\) | \(Y\) | Direct count | Norm product | Blocked factorial | Proth |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 353 | 46 | 0.000220 | 0.000435 | 0.000813 | 0.000004 |
| 16 | 999 | 131 | 0.002040 | 0.001100 | 0.001542 | 0.000003 |
| 19 | 2,825 | 371 | 0.018658 | 0.003775 | 0.004652 | 0.000005 |
| 22 | 7,992 | 1,049 | 0.133339 | 0.016068 | 0.018494 | 0.000005 |
| 25 | 22,607 | 2,968 | — | 0.068567 | 0.069844 | 0.000014 |
| 28 | 63,942 | 8,396 | — | 0.262866 | 0.269374 | 0.000011 |

The 8.30× difference from the direct count at \(u=22\) compares
a Python loop with FLINT polynomial arithmetic on a different
decision task. The microsecond proof timings are noisy. These
figures give no end-to-end discovery speedup. The one-thread
low-priority M4 run used 1.3196 internal CPU seconds, 1.60
elapsed and 65,093,632 peak resident bytes. GPU and Colab usage
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareygrid.py
~~~
