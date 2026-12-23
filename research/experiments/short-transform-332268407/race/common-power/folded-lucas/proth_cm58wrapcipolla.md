# Shared square roots over an interval of possible divisors

Two further intervals produced nine new verified composites.
**12,824,664 unresolved**, 54,284,200 verified composite among
\(2^{26}\) labels. The fastest new procedure was about two to three
times slower than ordinary sieving on the 256-term comparison.
It therefore gives no improvement to the projected discovery time.
[Code](proth_cm58wrapcipolla.py) · [Packed mask](proth_cm58wrapcipolla.bits)

## From factors to positions

Keep \(n_i=1+58(2^U s_i)^2,\ U=166096403,\ s_i=3073+6i\).
Let \(r_j=L+2j,\ 0\le j<D\), with \(L>2^{26}\) odd,
\(D<L\) and \(A=-58\). If \(p=r_j\) is prime, it can divide an
input only if \((A/p)=1\). Given \(a^2=A\bmod p\) the two roots are
\[
 i=\left(\pm a(58\cdot 2^U)^{-1}-3073\right)6^{-1}\bmod p .
\]
Each root in the index range gives one hit. This avoids the
[multipoint evaluation on all 67 million labels](proth_cm58wrapjump.md).

The [Euler calculation](proth_cm58wrapblind.md) returns a number
\(G\) divisible by every eligible prime and coprime to
\(\max(29,D)!\). The root calculation tolerates any extra factors.
There are two ways to share the exponent of Cipolla's algorithm.

### Before inspecting the individual terms

In a component of characteristic \(p\), take \(w=t^2-A\),
\(y^2=w,\ \alpha=t+y\). If \((w/p)=-1\), then
\(\alpha^p=t-y\) and \(\alpha^{p+1}=A\).
For \(Q=2^{D-1}(D-1)!\) compute
\[
 u+vy=\alpha^{(L+1)/2}
      Q\sum_{h=0}^{D-1}\binom{-L/2}{h}(\alpha-1)^h
                 \pmod G .
\]
As in the Euler interpolation, at a prime \(p=r_j\) this equals
\(Q\alpha^{(p+1)/2}\). When \(w\) is a nonsquare, the power is
a square root of \(A\), which lies in the base field since
\((A/p)=1\). Therefore \(v=0\) and \(u^2=AQ^2\bmod p\).
Take the GCD with these two differences and store the two
simultaneous index residues modulo that GCD. The procedure
repeats with other \(t\) on the remaining quotient. Trial
\(t=0,\ldots,11\) left one of the original seven primes for
direct resolution. All six larger intervals needed zero fallbacks.

### Combining the choices of \(t\) by the Chinese remainder theorem

Retain every \(r_j\) dividing \(G\). Alternatively, start directly
with every \(r_j\) coprime to \(\max(29,D)!\) and having Jacobi
symbol \((A/r_j)=1\). Both rules retain every eligible prime.
The second uses a primorial to check coprimality. All retained
integers are pairwise coprime because a common odd prime would
divide the difference of indices, of magnitude below \(D\).

Choose the first \(t_j\in[0,63]\) with Jacobi symbol
\(\left(\frac{t_j^2-A}{r_j}\right)=-1\).
If none occurs, explicitly check primality and solve directly
for a prime. For all the others form the simultaneous integer
\(T=t_j\bmod r_j\) by CRT and let \(H\) be their product.
Use one common large power in the quadratic algebra
\[
             (T+y)^{(L+1)/2}\pmod{H,\ y^2-T^2+A}.
\]
Reduce this pair at each \(r_j\) and multiply by \((t_j+y)^j\).
Exactly the required power \((p+1)/2\) results at \(p=r_j\).
Reject a component when the coefficient of \(y\) is nonzero
or the constant coefficient fails to square to \(A\). Every
eligible prime passes. A composite giving a valid root can
also yield a proper divisor. Every reported index is checked
by direct modular powering. One inverse of \(58\cdot2^U\) modulo
\(H\) supplies all the scales.

## Measurements

Two runs timed the same 256 odd terms from 67,141,633 through
67,142,143 with all five algorithms. Each row gives a median of
five CPU times in milliseconds, rotating the starting algorithm
each time. Every method returned the same 14 indices and divisors.

| Method | First run | Replay |
|---|---:|---:|
| Exact Euler product and reflected polynomial lookup | 159.670 | 286.719 |
| Euler screen and CRT | 0.445 | 0.696 |
| Small-prime prefilter and CRT | 0.271 | 0.384 |
| Direct FLINT primality tests and independent roots | 0.096 | 0.189 |
| Jacobi, probable-prime tests and independent roots | 0.101 | 0.199 |

The matched timings include construction and lookup. They exclude
the mask and the independent checks. On these intervals the
probable-prime comparison gave exactly the same eligible product
as FLINT's full primality function. The speedup relative to the
reflected polynomial is specific to replacing a slow lookup.
Ordinary trial sieving remained faster.

The following six runs used 512 consecutive odd terms with first
term \(2^b+1\). The final replay used three trials per timing.
The two CRT methods required no individual fallback.

| \(b\) | Eligible primes | Raw labels | Euler and CRT, ms | Prefilter and CRT, ms | Probable-prime comparison, ms |
|---:|---:|---:|---:|---:|---:|
| 27 | 24 | 25 | 1.147 | 0.599 | 0.246 |
| 28 | 29 | 18 | 1.329 | 0.834 | 0.275 |
| 36 | 19 | 0 | 1.898 | 1.211 | 0.439 |
| 50 | 17 | 0 | 3.056 | 2.799 | 0.441 |
| 80 | 14 | 0 | 8.211 | 7.912 | 0.911 |
| 127 | 11 | 0 | 24.758 | 36.113 | 1.879 |

The larger prime factors usually have both roots outside the
finite list. Every approach here still considers intervals of
possible divisors explicitly. Even the smallest packet scan
through the square-root bound would visit more than
\(2^{166096424}\) packets of 512 odd integers from the end
of the completed 26-bit sieve. A change in this scaling is needed.

## Verified exclusions and archive

| Index | Prime divisor |
|---:|---:|
| 5,234,443 | 268,435,639 |
| 7,998,757 | 134,217,929 |
| 8,971,065 | 268,435,961 |
| 16,948,126 | 268,436,089 |
| 19,862,667 | 268,435,813 |
| 35,566,842 | 134,217,773 |
| 37,611,634 | 134,218,433 |
| 39,041,288 | 134,218,493 |
| 55,998,522 | 268,436,279 |

The full replay rebuilt the earlier mask, checked its hash and
cleared the nine new positions. A separate calculation verified
these nine factors, the preceding Euler hit and the four polynomial
controls by trial division through the square root and powers
reduced modulo \(p-1\). Setting those bits back in three stages
reproduced all three recorded prior mask digests.

The packed file uses low bit first within each byte. One means
unresolved. The SHA-256 values of the 8 MiB file and then the
unpacked one-byte-per-label mask are

~~~text
f520084d9875df9e7f6de4881f62b697bfba0f93930564c68a04e1cf05eba8e3
771febb802760fa134f22e41e067e97e71e6d901657db712bcc8318399e77ae7
~~~

The mask function took 0.0454 CPU seconds to load and verify
the archive. The full run including the prior mask took 18.33
internal CPU seconds, 20.02 seconds elapsed and 486,621,184
peak resident bytes. The timed replay with the benchmark took
2.63 CPU seconds. Runs used one low-priority CPU thread and
zero GPU or Colab time. Earlier experiments were additional.

With the [previous assumptions](proth_cm58wrapcolumn.md) of
1.78825 expected primes, independent uniform survivors and
2,300,000 T4 seconds per test, the model requires 4,970,994 tests
for a 50% chance, about 362,547 T4-years with one verification
and 1,000 seconds of setup. The search still needs an efficient
way to screen millions of labels and a full proof of a selected
candidate.

Use the benchmark flag for the comparison and the mask flag to
rebuild the archive from scratch.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcipolla.py --benchmark
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcipolla.py --mask
~~~
