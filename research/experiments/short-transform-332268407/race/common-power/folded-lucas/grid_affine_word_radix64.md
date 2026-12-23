# Fusing the shift weights into a radix-64 prime test

For the [8,924,558 candidates](grid_affine_word_shifts.md) that survived
the original sieve, the same square can use four groups of six
transform stages. On one full-size random input the new kernel took
**1.423129 CPU seconds** and the earlier one took **1.483421**. Every
output digit agreed. That is a **1.042×** ratio in a single comparison.
The calculation still requires hundreds of millions of steps per test.
The [split square](grid_affine_word_split.md) subsequently reached
about 0.62 CPU seconds per update in full-size comparisons.

[Native square](grid_affine_word_radix64.cpp) · [Replay](grid_affine_word_radix64.py) ·
[Original square](grid_affine_word_shifts.cpp)

## One table for all shifts and both directions

Use \(D=2^{24}\), \(m=D/64\), \(s=32q\), \(0\le s\le D/2\),
\(P=2^{64}-2^{32}+1\) and \(\rho=4882691093261110209\) modulo P.
Put
\[
 \gamma=2^{24}+2^{-24},\quad \lambda=\rho^{32},\quad
 \psi=\lambda^3,\quad w=\lambda^6 .
\]
The replay checks \(\gamma^2=2,\ \lambda^m=\gamma\),
\(\lambda^{3D}=-1\) and \(\lambda^{2D}\ne1\).
Consequently \(\lambda\) has order \(6D\), \(\psi\) has order \(2D\)
and w has order D. These choices supply the required negacyclic twist.
At a reduced power-of-two length d from 64 to D, replace \(\rho\) by
\(\rho^{D/d}\), and use d in the transform formulas.

Because \(\lambda^{2m}=2\), one array of \(\lambda^j\) for \(0\le j<2m\)
provides every power of \(\lambda\) by indexing and a shift. An exponent
divisible by m just needs a power of \(\gamma\). Even powers are shifts
and odd powers are a sum of two shifts. In the code the reduction of a
shift uses \(2^{64}=2^{32}-1\) and \(2^{96}=-1\). The array takes **4 MiB**
at D and the kernel rebuilds it at each call. Storing a full forward and
inverse array of twiddles at every interface would take **260.0625 MiB**.
Including the 64 MiB input, 128 MiB work array and 8 MiB parity array,
the four large arrays total **204 MiB**. The largest local tile uses 4 KiB.

## Exact factorization of the weighted transform

Write \(e(i)=\lceil si/D\rceil\), \(g(i)=D e(i)-si\). The original
forward transform has entries
\[
 F(k)=\sum_i x_i 2^{e(i)}(\psi\rho^{-s})^i w^{ik}.
\]
Split \(i=a+mt\), \(k=k_0+64k'\), with \(0\le a<m\) and
\(0\le t,k_0<64\). For each a first transform the 64 values
\[
 x_{a+mt}\gamma^{h(a,t)},\qquad
 h(a,t)=(3-q)t+2(e(a+mt)-e(a)),
\]
using the root \(w^m=\gamma^6\). The exponent h equals \(3t\) if qt
is even. For qt odd it equals \(3t+1\) when \(g(a)<D/2\), and \(3t-1\)
otherwise, by the two possible roundings of \(st/64=qt/2\).

Multiply each output by the single combined factor
\[
 \lambda^{(3-q+6k_0)a+2m e(a)}
   =\lambda^{(3+6k_0)a+g(a)/32}.
\]
The remaining transform has length m and root \(w^{64}\). Each subsequent
split at stride r uses factor \(\lambda^{6rka}\). Each inner transform
of length 64 needs only shifts, adds and subtracts because the root is
\(\gamma^6=2^3\). The final short transform squares the spectrum locally
and immediately inverts it. Reverse the steps using reciprocal factors.
Fold \(1/D=\gamma^{-48}\) into the final phase at full size.

This computes the same weighted negacyclic square for the mixed radices
\(b2^{e(i+1)-e(i)}\). The original bound \(4D(b/2+3)^2<P\) and the
[parity reconstruction](grid_affine_word_shifts.md#two-transforms-and-one-extra-bit)
apply. The final pass balances the coefficients and folds the carry with
a minus sign. This is the update \(x\mapsto x^2\) or \(3x^2\) modulo
\(1+b^D2^s\), preserving the base-three Proth certificate.

## Counting general field multiplications

The original radix-two code makes D/2 data multiplications and D/2
twiddle updates at each of 24 stages per direction. The input and
output weight loops add \(4D\), and the pointwise squares add D, giving
\(53D=889{,}192{,}448\). Both counts below omit the short scalar setup
powers. They count calls in the main loops, including multiplies by one
in the original kernel.

At the first interface, for each \(k=0,\ldots,63\) exactly
\(\gcd(3-q+6k,m)\) indices have a shift-only factor. For even q they
total 64. For odd q, the residues \(3-q+6k\bmod128\) run over all
even classes. Exactly one is zero. The other 63 give a total of
\(6\cdot64\) such indices since each valuation \(j=1,\ldots,6\) occurs
\(64/2^j\) times. The zero class contributes at most m, attained at
\(q=3\). At either remaining interface \(r=64,4096\), the number of
shift-only factors is \(r\sum_{k=0}^{63}\gcd(6k,m/r)\).

Both directions together with the D pointwise squares therefore need
112,672,000 to 113,196,928 general field multiplications. The fresh
table adds 524,287 products. Even the higher total is **6.778313 per
digit**, a factor of **7.819×** fewer than the original count. The
kernel also performs modular shifts, table lookups, data transfers,
parity checks and carry operations.

## Measurements

The reduced replay compared 504 squares covering 1,238,016 digits with
both the previous C++ kernel and independent integer arithmetic in GMP.
Eight complete reduced tests checked all 6,549 intermediate powers.
FLINT confirmed the three primes and five composites. Timings below
are the medians of seven single-core trials after one warmup, alternating
which kernel runs first. Each call includes allocation and setup.

| D | s | Original ns/digit | Radix 64 ns/digit | Time ratio |
|---:|---:|---:|---:|---:|
| 4,096 | 32 | 49.561 | 42.480 | 1.167× |
| 4,096 | 2,048 | 49.316 | 44.678 | 1.104× |
| 262,144 | 32 | 69.424 | 57.331 | 1.211× |
| 262,144 | 131,072 | 68.485 | 57.671 | 1.188× |

Two single-step checks used D at full size and multiplier three.

* At \(b=1046528,\ s=D/2\), the repeating digit pair \((b,b/2)\)
  needed 2,774,293 parity corrections. The independent identity
  \((2b^2-1)^2R=12(b+b^2)^2\bmod(1+(2b^2)^{D/2})\) held at every
  digit. The new kernel took 1.542958 CPU seconds.
* At \(b=913408,\ s=32\), the original and new kernels returned identical
  digit arrays on the seed-2310 random input. Both used zero parity
  corrections. The measured times appear above.

The replay defaults to reduced checks. Add the argument shown for the
two full-size checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_radix64.py --full
~~~
