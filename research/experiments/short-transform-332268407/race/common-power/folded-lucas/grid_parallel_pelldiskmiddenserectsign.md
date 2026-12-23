# One fixed-base test for a grid screened through 2⁴⁰

The base 257 gives a deterministic test for all **6,508,953** inputs
in a new family of 100,015,086 to 101,719,866 digits. Two complete
screens through 1,099,511,627,776 agreed on **1,774,331 proven
composites** and **4,734,622 unresolved positions**.

With the same rough-number heuristic used for the
[previous family](grid_parallel_pelldiskmiddenserectstar.md#revised-one-year-estimate),
a smallest-first search needs **3,256,872 tests** for a 50% chance.
That is 29.47% fewer trials than the previous 4,617,722. The change
reflects a deeper sieve on a different family. A year would allow
9.69 seconds per full test. The first modular power still requires
over 332 million squarings by binary powering. No full-size prime
has been verified by this calculation.

[Proof and replay](grid_parallel_pelldiskmiddenserectsign.py) ·
[Saved mask](grid_parallel_pelldiskmiddenserectsign.bits) ·
[Sixth-root sieve](grid_parallel_pelldiskmiddenserectsign.cpp) ·
[Independent cubic sieve](grid_parallel_pelldiskmiddenserectsigncheck.cpp)

## The candidate construction

Use the [coefficient search](grid_parallel_pelldiskmiddenserectdesign.md) with a larger power of
two in the coefficient and a smaller degree. Write
\[
 \begin{aligned}
 D&=6^7=279936,\qquad M=6D=1679616=256\cdot6561,\\
 A&=2^{403}\cdot61487\cdot21523,\qquad v=sq,\\
 B&=Av^6,\qquad X=B^D,\qquad N=X^2-X+1.
 \end{aligned}
\]
Take \(6000\le s<12000,\ 257\nmid s\), and q prime in
\([18000,29000)\). The 5,977 columns and 1,089 rows give distinct
products since q is the largest prime factor. Interval arithmetic
at the endpoints gives
\(166121460<\log_2 X<168953040\), with the upper endpoint below
168953039.77. For the decimal sizes the correction to \(2\log_{10}X\)
is less than \(10^{-500}\) in absolute value.

There is no polynomial split over the rationals in v. In fact
\(N=\Phi_M(Av^6)\). At a root, \(\zeta=Av^6\) is a primitive Mth
root of unity. Over \(\mathbf Q(\zeta)\) the polynomial for \(1/v\)
is \(T^6-A/\zeta\), Eisenstein at a prime above 61487. This prime
is unramified since \(61487\nmid M\), and divides A just once.
The degree is therefore \(6\varphi(M)=12D\), the whole degree of N.
Individual integer values can of course be composite.

## Why a single sign proves primality

For every position,
\[
         \boxed{\quad N\text{ prime}\iff257^{(N-1)/2}=-1\bmod N.\quad}
\]
Indeed \(D=128\bmod256\), \(A^{128}=-1\bmod257\), and \(257\nmid v\).
Thus \(X=-1\bmod257\), \(N=3\bmod257\). Quadratic reciprocity gives
\((257/N)=(3/257)=-1\). This proves necessity by Euler's criterion.

For sufficiency put \(F=2^{403D}\) and \(R=X/F\). The endpoint bound
\[
              2(61487\cdot21523\cdot348000000^6)^2<2^{403}
\]
implies \(F>R^2+R\). If the sign passes, the order of 257 modulo
every prime divisor p contains the whole two-part of \(N-1=X(X-1)\).
Hence \(F\mid p-1\), including at positions with even s.

In fact **a single prime divisor one modulo F suffices**. A proper
such divisor gives \(N=(1+Fu)(1+Fw)\) with u and w positive, since
\(N=1\bmod F\). Expanding yields
\[
            u+w+R=F(R^2-uw).
\]
The left side is positive, so \(uw\le R^2-1\). The same left side is
at most \(uw+1+R\le R^2+R<F\), a contradiction. This criterion
avoids factoring the inputs and retrying witnesses at individual odd
prime divisors of X.

## A shorter check of a supplied witness

Let \(L=6561,\ t=112635356,\ U=2^t,\ Y=X/U\). A certificate consists
of a residue W satisfying
\[
                   W^{U/256}=B^L\bmod N .
\]
Every prime divisor p of N exceeds three. Indeed X is even, and
as a square it is either zero or one modulo three, giving N one
modulo three. Then \(X^2-X+1=0\bmod p\) forces X to have order
six. Hence B has order M, as all the
prime divisors of D divide six. Thus \(L\mid p-1\) already and
\(B^L\) has order 256. The equality gives \(U\mid p-1\).

If N were composite, use \(N=(1+Uu)(1+Uw)\) as above. Both u and w
are positive multiples of L. We would have
\[
       U-Y\le u+w\le uw/L+L<Y^2/L+L.
\]
The middle inequality follows from \((u-L)(w-L)\ge0\).
But the interval bound for X gives \(LU^3>2X^2\). With \(Y>2L\)
this implies \(U>Y+Y^2/L+L\). The certificate therefore proves
primality in **112,635,348 squarings** plus setup and comparison.
Here \(B^L\) fits in four million bits.

For a prime, \(z=257^{(N-1)/U}\) has order U. Consequently
\(z^{U/256}\) equals an odd power of \(B^L\). Choose the inverse of
that odd exponent modulo 256, raise z to it, and the result is W.
There are just 128 possibilities for the final comparison.
Producing z and determining its power still costs essentially the
long original test. This is a saving for an independent verifier.

The reduced replay uses \(D=2\), \(B=2^e c\), odd c below 512,
\(6\le e\le24,\ 2c^2<2^e,\ B^2=-1\bmod5\). Base five then has the
same required sign. FLINT and the sign test agreed on 857 cases with
58 primes. The shorter check uses 4 in place of 256 and 3 in place
of L. It accepted all 58 certificates and rejected the substitution
\(W=1\) at each prime.

A separate **4,559-bit prime** retained base 257 and the 256th root.
Take \(B=7\cdot2^{15}\), \(D=128\), \(t=1520\), \(L=3\), and \(W=z^{111}\).
Both checks passed. A separate Pocklington proof used base eleven,
checking the sign and the component at seven since
\(X=2^{1920}7^{128}>\sqrt N\).

## Sharing the trial division

Every trial prime has the form \(p=Mk+1\). For such a prime put
\(z=A^{Dk}\bmod p\). Any hit must satisfy \(X^k=z\) and X must be
one of the two primitive sixth roots. The [two residue
conditions](grid_parallel_pelldiskmiddenserectdesign.md#a-grid-of-pairs-of-primes) exclude all
57 eligible primes before **608,020,993** for the entire grid.
This prime divides the candidates at \((6000,25301)\) and
\((6719,18013)\), where \(X=558501211\bmod p\).

Through \(2^{40}\) there are 73,896 eligible primes. Of those,
20,637 admit at least one primitive sixth root r satisfying \(r^k=z\),
and 4,114 admit both. For each allowed root, match
\[
                       s^M=r A^{-D}q^{-M}\pmod p.
\]
The first calculation indexes the right sides and scans the left
sides. One inverse supplies an entire row table by prefix products.
Only prime column inputs need powering. A composite column value
comes from one product of earlier powers. The 134,325,263,061
candidate and active-prime pairs reduce to 26,953,839 table entries
and 123,347,349 column lookups, plus setup and checks. Every hit
was verified by direct modular substitution using ordinary remainders.

The second calculation sieves k independently and indexes columns.
It matches \(s^{3M}=-A^{-3D}q^{-3M}\) and checks the original
polynomial. Of 2,403,128 matches, 332,153 had \(X=-1\bmod p\) and
were discarded. Both programs obtained **2,070,975 incidences** and
identical survivor masks. In two runs the native loops used 4.73–4.96
and 1.95–2.19 CPU seconds respectively on one low-priority thread.
Compilation and preparing the first list of primes are extra costs.
Fourteen positions were also checked with Python powers over all
eligible primes, without the two character restrictions.

The mask stores increasing prime rows and all 6,000 columns, including
cleared positions at multiples of 257. The bit index is
\(6000\cdot\operatorname{rank}(q)+s-6000\), with rank starting at zero
and low bit first in each byte. The 816,750 bytes have SHA-256

~~~text
b91904402307ce3e250b42dfc2973064056744caf1ce4cc540fa3f0274f7339f
~~~

## Modeled cost

Uniform independent residues at the trial primes predict 4,735,505
survivors from the product of \(1-Mh_p/p\), where \(h_p\) is the
number of admissible primitive sixth roots. We observed 4,734,622.
The proximity checks sieve attrition only.

For each survivor use
\[
 r(v)=\frac{e^\gamma\,40\log2}{2D(\log A+6\log v)}.
\]
Assume independent prime events with these approximate rates. Order
by increasing v and stop when \(-\sum\log(1-r(v))\) first reaches
\(\log2\). An independent partial selection of the smallest products
reproduced both thresholds.

| Rate | Median tests | Largest v in the prefix | Chance over the full mask | Seconds per test in a year |
|---|---:|---:|---:|---:|
| As modeled | 3,256,872 | 234,948,931 | 63.43% | 9.69 |
| 20% lower | 4,074,941 | 270,589,472 | 55.28% | 7.74 |

Direct binary powering needs at least 332,242,919 squarings per test,
allowing only 29.17 nanoseconds per squaring in the first row, even
before the other operations. At the [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)
of 320 GB/s, writing one 332,242,919-bit residue every 4,096 steps
would take more than 1.086 device-years over that schedule. This
is a lower bound for that write schedule. The actual GPU rate on
the new family is unmeasured.

The default replay checks the mask, proof examples and forecast.
Use the flag shown to run both full screens as well.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsign.py --rebuild
~~~
