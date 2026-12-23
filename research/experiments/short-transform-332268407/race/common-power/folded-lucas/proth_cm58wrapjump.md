# A reflected product and derivative lookup on the full interval

The product over all 67,108,864 labels modulo a selected 148-bit
composite \(H\) took **0.208341 CPU seconds**, including lookup
of four affected indices. Each was still active in the
[preceding mask](proth_cm58wrapwalk.md). Removing them leaves
**12,824,674 unresolved** and **54,284,190 verified composite**.
[Product and mask replay](proth_cm58wrapjump.py)

| Index \(i\) | Verified prime divisor |
|---:|---:|
| 11,553,007 | 536,871,463 |
| 32,593,939 | 536,873,611 |
| 33,001,735 | 536,872,639 |
| 35,565,077 | 536,872,519 |

The four primes were selected after a modular square-root search
near \(2^{29}\). A separate trial sieve checked their labels
against all 3,957,808 odd primes through \(2^{26}\). This exercise
tests recovering selected divisors simultaneously from a common
modulus. The runtime omits selecting that modulus and constructing
the prior mask.

## Half the block degree

Use \(M=332192807,\ c=29\cdot2^M,\ s_i=3073+6i,\ n_i=1+c s_i^2\).
Put \(B=8192\). The [previous block product](proth_diffusion_fareyintervalproduct.md)
uses a degree-\(2B\) polynomial for a block of \(B\) consecutive
indices. Center block \(j\) at
\[
             x_j=3073+6jB+3(B-1).
\]
The arguments \(s_i\) in the block are exactly
\(x_j\pm t\) for \(t=3,9,\ldots,3(B-1)\). Define
\[
 \begin{aligned}
 Q_t(Y,c)&=(1+ct^2)^2+2c(1-ct^2)Y+c^2Y^2,\\
 U(Y,c)&=\prod_t Q_t(Y,c).
 \end{aligned}
\]
Substitution gives \(Q_t(x^2,c)=(1+c(x+t)^2)(1+c(x-t)^2)\).
Thus \(U\) has degree \(B\) in \(Y\), and a single multipoint
evaluation on the 8,192 squared centers returns every block
product. The product tree and monic remainders work over
\(\mathbb Z/H\), including at repeated points.

## Decoding a marked block

Carry \(V=\partial_c U\) alongside \(U\) by the product rule.
Hold \(c\) as a formal parameter through differentiation. All
coefficients can be reduced modulo \(H\) during construction.
Compute \(g=\gcd(U(x_j^2,c),H)\), and skip blocks with \(g=1\).
For the rest evaluate \(U_Y\) and \(V\) at their squared centers.

If \(6x_j U_Y\) is a unit modulo \(g\), form
\[
        h=\frac{cV-s_{jB}x_jU_Y}{6x_jU_Y}\bmod g,
           \qquad i=jB+h .
\]
Use the least nonnegative \(h\). If \(h<B\) and \(g\mid n_i\),
return \((i,g)\). Otherwise scan the marked block directly using
\(\gcd(g,n_i)\). This also covers a nonunit denominator.

To verify the formula, at each prime \(p\mid g\) there is a
vanishing factor in the block. If two vanish, the derivative
\(2x_jU_Y\) vanishes modulo \(p\) by the product rule. With
unit denominator exactly one index \(i_p\) therefore carries
the whole power \(p^e\parallel g\). Writing \(W\) for the
other factors, modulo \(p^e\) we have
\[
        x_jU_Y=c s_{i_p}W,\qquad V=s_{i_p}^2W.
\]
The computed \(h\) gives \(i_p-jB\) modulo \(p^e\). Verifying
\(g\mid n_i\) confirms all the primes point to the same index.
Also \(\gcd(H,n_i)=\gcd(g,n_i)\) for each index of this block.
Thus the fallback is exact, including prime powers and multiple
hits. It was unnecessary on the selected modulus.

With fast polynomial multiplication the block calculation takes
\(\widetilde O(B+2^{26}/B)\) operations modulo \(H\), plus
\(B\) scalar checks per fallback block. The size of \(H\) still
governs the cost of each operation. The calculation uses the
complete progression, including earlier exclusions.

## Residue and verification

For the full test, \(H\) is the product of the four displayed
primes and \(3,5,7,11,13,17,19,23,29\). The lookup routine
receives only \(H\), the width, interval size and exponent.
The modulus and the product residue, respectively, are

~~~text
268743838426059266175821572581776932712626995
42782073885583042118633260657771496078855971
~~~

For each large prime the replay checks the reported root by
direct modular exponentiation. Two distinct indices cannot
share it. Such a shared prime would divide \(6(i-j)\) or
\(3073+3(i+j)\), both smaller in absolute value. For each
small prime the product over a full period and remaining tail
agrees with the residue. These CRT checks determine the whole
residue. A separate 72 tests on shorter progressions compared
all products and individual GCDs to direct arithmetic, including
499 fallback blocks.

The full mask replay verified the earlier SHA-256 and cleared
only the four previously active indices. The resulting SHA-256,
using one byte per raw label with one for unresolved, is

~~~text
abcab8e8ac545fd7501e071a51f7f5a1e5ae8ab9f5fd3944c50e188a4ec78fee
~~~

The single nice-19 thread took 21.3439 CPU seconds including the
prior mask, 23.89 elapsed and 477,167,616 peak resident bytes.
The modular-root pilot, independent sieve and first short run
were additional. GPU and Colab use was zero. Omit the flag for
the product and lookup alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapjump.py --mask
~~~
