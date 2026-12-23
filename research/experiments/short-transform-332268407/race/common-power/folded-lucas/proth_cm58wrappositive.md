# A signed Fourier quotient for the prime product

For \(n=1+k2^M\equiv17\bmod24\), \(M\ge3\) and odd
\(0<k<2^M\), define
\[
 U_n(X)_{ab}=n^{-1/2}e_n(Xa^2/2-ab),\qquad
 e_n(z)=\exp(2\pi i z/n),\qquad x=-2/3\bmod n .
\]
Both divisions in the phase data use modular inverses. The signed
quotient
\[
 \boxed{\frac{\operatorname{Tr}(U_n(x)^{n-1})}
              {\operatorname{Tr}(U_n(x)^{(n-1)/2})}
       =\begin{cases} n&n\text{ prime},\\1&n\text{ composite}\end{cases}}
\]
works even when the denominator is negative or has magnitude
larger than one. A single quotient on the product of distinct
labels returns the product of the prime labels. Using short
initial trace powers, the shared chain takes \(M-2\) iterations
of \(z\mapsto z^2-2\).

The pooled control with 20 labels and 12 primes took **5.294 CPU
ms** versus **0.571 ms** for separate Proth tests. The depth bound
below is exact for a polynomial working on every primitive trace.
[Replay](proth_cm58wrappositive.py)

## Why the rational phase forces a prime hit

Use the polynomial sequences
\[
 \begin{aligned}
 &V_0=2,\quad V_1=X,\qquad v_0=0,\quad v_1=1,\\
 &A_{j+1}=X A_j-A_{j-1}\quad\text{for either sequence}.
 \end{aligned}
\]
For \(z+z^{-1}=X\), \(V_j=z^j+z^{-j}\) and
\((z-z^{-1})v_j=z^j-z^{-j}\). In particular
\[
 V_{ab}=V_a(V_b),\quad V_{2j}=V_j^2-2,\quad
 v_{2j}=v_j V_j,\quad V_j^2-(X^2-4)v_j^2=4.
\]

At \(X=x\), \(\Delta=x^2-4=-32/9\) is a unit and for a prime
label \(p\) we have \((\Delta/p)=1\) since \(p=1\bmod8\).
Both eigenvalues \(z,z^{-1}\) lie in the prime field. Also
\[
       x+2=4/3=(z+1)^2/z,\qquad (3/p)=-1
\]
since \(p=5\bmod12\). Thus \(z\) is a nonsquare and its order
has two-part \(2^M\). In characteristic zero the eigenvalues are
\((-1\pm2\sqrt{-2})/3\). No positive power is rational. Its
complex modulus would force such a power to be \(1\) or \(-1\),
making \(x\) the rational algebraic-integer trace of a root of
unity, contrary to its denominator.

Write \(L=2^M\) and \(E=L/4\). At a prime,
\(V_{kE}(x)=0\bmod p\), since \(z^{kE}\) has order four.
More generally \(V_{aE}(x)=0\bmod p\) for every odd multiple
\(a\) of \(k\).

For the converse take **any** residue \(Y\) at a prime divisor
\(q\mid n\). If \(V_E(Y)=0\bmod q\), a root \(u\) of
\(u^2-Yu+1=0\) in the quadratic extension satisfies
\(u^{2E}=-1\). Its order is exactly \(L\). Frobenius fixes \(u\)
or exchanges it with its inverse, so \(q\equiv1\) or \(-1\bmod L\).
Its cofactor has the same residue. Two nontrivial factors one
modulo \(L\) would exceed \(n<L^2\) in product. Two factors
minus one modulo \(L\) would either both be \(L-1\), making
\(n\) square, or have product at least \((L-1)(2L-1)>L^2\).
Being two modulo three excludes a square. Thus \(q=n\).
With \(Y=V_a(x)\) this proves the exact gcd test
\[
          \gcd(n,V_{aE}(x))=n\ \text{or}\ 1
\]
according to primality for odd \(a\) divisible by \(k\).

## Signed traces and repeated factors

For any \(h=1\bmod8\), \(h>1\), and \(X\) with
\(\gcd(h,\Delta)=1\), \(\Delta=X^2-4\), the [cyclic quadratic
calculation](proth_cm58wrapchirp.md) at an even time \(2j\)
gives
\[
 \operatorname{Tr}(U_h(X)^{2j})=d_j\,(\Delta/(h/d_j)),
 \qquad d_j=\gcd(h,v_j(X)).
\]
The proof for even times uses only a unit discriminant and
\(h=1\bmod8\). One may lift \(X\) to an integer greater than two
before the local calculation to avoid integer zeros of \(v_j\).
The symbol is Jacobi, including value one at modulus one.

Put \(G=\gcd(h,V_j(X))\). The identity with constant four gives
coprimality of \(v_j(X)\) and \(V_j(X)\) at every odd prime.
Consequently \(d_{2j}=d_j G\) even with arbitrary repeated factors,
and multiplicativity gives
\[
   \frac{\operatorname{Tr}(U_h(X)^{4j})}
        {\operatorname{Tr}(U_h(X)^{2j})}
       =G\,(\Delta/G).
\]
For \(h=n,X=x,j=kE\) the sign is one at a prime, and \(G=1\)
at every composite. This proves the opening quotient.

## A single trace quotient with mixed inputs

Take distinct labels \(n_i=1+k_i L\) satisfying the hypotheses at
the same \(M\), and \(H=\prod_i n_i\). A prime label is coprime
to every other label. Indeed if it divided another one the
cofactor would be one modulo \(L\), contradicting the size bound.
Every prime divisor of a composite fails the \(V_E\) test for
**any** seed.

With \(a=\operatorname{lcm}_i k_i\), the signed trace quotient
at \(h=H,X=-2/3,j=aE\) therefore gives exactly
\[
             G=\prod_{i:\ n_i\ {\rm prime}} n_i .
\]
Its residue modulo three is \((-1)^{\#\text{prime labels}}\).
The following CRT version removes the large common odd exponent.

1. Set \(H_i=H/n_i,\ x_i=-2/3\bmod n_i\). For every isolated
   label with \(\gcd(n_i,H_i)=1\), compute \(Y_i=V_{k_i}(x_i)\).
2. Keep only these isolated labels with
   \(\gcd(Y_i^2-4,n_i)=1\). Every prime label passes, as its
   powered eigenvalue has order \(L\ge8\).
3. Form \(Z=\sum_{\rm kept} H_i (H_i^{-1}\bmod n_i) Y_i\bmod H\).
   At a kept label it is \(Y_i\). At every omitted label it
   vanishes because each included \(H_i\) contains that entire
   label. In particular \(Z^2-4\) is a unit modulo \(H\).

At a prime label \(Z^2-4=(x_i^2-4)v_{k_i}(x_i)^2\) is a
nonzero square. Thus the sign in the quotient at \(h=H,X=Z,j=E\)
is again positive. Both this quotient and \(\gcd(H,V_E(Z))\)
equal \(G\). For the gcd alone the unit-discriminant restriction
on composite seeds can be dropped. At the prize exponent
the calculation of \(V_E(Z)\) takes 332,192,805 modular squares
and subtractions after setup.

The replay uses the [weighted readout](proth_cm58wrappooled.md).
With \(W=\sum_i w_i H_i\) and \(\sum_i w_i<L\), reduce
\(W(H/G)^{-1}\) modulo \(G\) when \(G>1\). The result is the
ordinary sum of \(w_i G/n_i\) over prime labels, since that sum
is below \(G\). Reducing again modulo \(L\) gives the total
prime weight. Use zero when \(G=1\). The [decoder](proth_cm58wrapgate.md)
recovers the count and up to twelve indices.

## Sharp degree and depth for a uniform filter

Work over a prime field with \(p=1+kL\), \(k\) odd. The primitive
\(L\)-th roots give exactly \(E=L/4\) distinct values
\(Y=u+u^{-1}\) since only inversion identifies two roots. Any
nonzero polynomial vanishing on all of them has degree at least
\(E\). The polynomial \(V_E\) has precisely these roots and
attains the bound. With additions and scalar multiplication
free, binary multiplication depth at least \(M-2\) is necessary
for a division-free polynomial, since degree at most doubles
each layer. The stated recurrence attains that depth.

Before powering by \(k\), the split inputs \(X=z+z^{-1}\) for
nonsquares \(z\in\mathbf F_p^\times\) comprise \(kE\) distinct
points. Neither \(1\) nor \(-1\) is a nonsquare. Their complements
among all split inputs have size \(kE+1\). The same argument
gives exact minimum polynomial degree \(kE\), attained by
\(V_{kE}\). The parallel depth bound is \(\lceil\log_2(kE)\rceil\),
attainable with unrestricted width by forming monomials in
parallel. These statements concern uniform tests over the
variable trace. The one prescribed input \(x=-2/3\) and methods
using Jacobi symbols are outside this polynomial lower bound.

There is also a tradeoff for zero tests with divisions. Consider
an algorithm deciding membership in the primitive group of traces
among all \(L\)-th root traces, using field arithmetic and at most
\(q\) equality tests and \(d\) total nonscalar multiplications or
divisions on each path. Follow the path over a formal variable.
After \(s\) charged operations all stored values can be expressed
with one common denominator and degrees at most \(2^s\).
Multiplication squares the common denominator. For division by
\(P/D\), replace the common denominator \(D\) by \(DP\), scaling
the other numerators by \(P\). Each equality with unequal formal
sides can depart from the formal path at at most \(2^d\) input
values. The zeros of successive nonzero divisors can affect at
most \(1+2+\cdots+2^{d-1}\) more. An identity follows the same
branch on all remaining inputs. If all inputs have been
accounted for, stop the argument there. Otherwise a formally
zero divisor would be invalid on every remaining input.

The smaller class has \(E\) members, since the other class has
\(E+1\). A constant answer on the formal path therefore requires
\[
                q\,2^d+2^d-1\ge E .
\]
The right side becomes \(kE\) for the split-input decision.
An arbitrary coefficient chosen separately for each unknown
input would fall outside this model.

## Checks and cost

Across indices 0 through 127 at each of \(M=43,67,127,255\),
all 50 primes and 462 composites matched FLINT. Of the signed
denominators, 74 had magnitude above one and 45 were negative.
Twenty-three local powered seeds had nonunit discriminant.
Over eleven small prime fields the replay checked both degree
statements on 751 split traces.

The mixed control at \(M=395\) uses indices 42, 9, 46, 83 and
34,345. The last four share 37 and the last label contains
\(37^3\). The first is isolated with a bad seed discriminant.
Here all assigned seeds are zero, giving a cheap degenerate
case. The gate control has twenty pairwise coprime labels.
Both signed pooled formulas, the gcd path and separate Proth
tests matched independent FLINT primality checks. The times
are medians of three CPU runs on prebuilt labels, including
the CRT seed, shared iteration, gcd and decoding for the
pooled path. The direct path includes individual powers and
collecting the product and indices. The two signed quotient
checks ran separately.

| Control | Product bits | Prime count | Pooled ms | Direct ms |
|---|---:|---:|---:|---:|
| Mixed | 2,129 | 0 | 0.092 | 0.118 |
| Gate | 8,750 | 12 | 5.294 | 0.571 |
| Gate and mixed | 10,879 | 12 | 9.340 | 0.935 |
| Add index 2,027 | 11,306 | 13 | 7.925 | 0.598 |
| \(M=511\), indices 0 through 63 | 34,509 | 2 | 47.706 | 2.845 |

With the 11,187,428 [incoming labels](proth_cm58wrapchirp.md)
one full-width residue needs more than 3,716,383,423,678,380 bits.
Writing it once per step at 320 GB/s requires over 15,291 years
in the dense implementation. This traffic calculation grants
free setup, reads and arithmetic.

The replay used 2.645 internal CPU seconds on one low-priority
thread, 3.54 elapsed seconds and 59,539,456 peak resident bytes.
Development checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrappositive.py
~~~
