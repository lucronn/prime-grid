# A two-checkpoint primality test with a three-term modulus

A single chain of **332,192,849 squares** works for 12,260,577
distinct candidates with 100,000,001 to 100,000,011 digits.
Each candidate has a multiple of the form
\(2^{332192850}-2^{209670450}+v\), with v fitting in 40 bits.
Reduction after squaring takes shifts, additions, one multiplication
of a full-width value by v and one multiplication of short integers.

On one 6,802-bit composite the complete sparse power chain took
**22.195 ms** versus **34.230 ms** for the usual GMP Euler power,
a **1.54×** speedup. All 466 smaller labels agreed with FLINT
primality, including 52 primes. The large candidates have open
primality status. Their sieve depth and full-width speed are unmeasured.

[Replay and callable test](grid_heritage_sparse.py) · [Earlier shared Euler powers](grid_heritage_variants.md) · [Earlier quartic checkpoints](grid_heritage_supply.md) · [Earlier signed reduction](grid_heritage_norm.md)

## Labels and supply

Use
\[
 a=122522400,\qquad h=209670450,\qquad m=a+h=332192850,\qquad
 T=2^a-1 .
\]
The labels and the working moduli are
\[
 N_v=1+2^h(T/v),\qquad R_v=vN_v=2^m-2^h+v .
\]
Use \(v=27w<2^{40}\), where \(w=1\bmod3\), every prime divisor
of w is in \([5,8192]\), and \(w\mid T\). For example
\(v=659947067325\) satisfies these conditions.
Reducing \(2^a-1\) modulo 81 gives 27, so \(27\parallel T\).
Consequently \(N_v=5\bmod12\) since h is even. The label decreases
strictly with v and lies between \((7/8)2^{m-40}\) and \(2^{m-4}\).
Interval logarithms verify the digit bounds.

For every prime p in the specified range, find the largest e such
that \(2^a=1\bmod p^e\) by short modular powers. There are 153 usable
primes. Count products in increasing prime order, recursing on the
size allowance and the required remaining class modulo three. A table
of prefix counts by class handles the single-prime suffixes. Once
\(p^2\) exceeds the remaining allowance, every further suffix has
already been counted. The resulting supply is **12,260,577**. This
counts the constructed labels before any additional trial screen.
Three reduced counts agreed with exhaustive enumeration.

## Proof and common arithmetic

For a chosen v compute
\[
        X=3^{2^{h-1}},\quad Y=X^{2^a}\pmod {R_v}.
\]
Save X and continue the same squaring chain to Y.
The test accepts exactly when \(X+Y=0\bmod N_v\).
Indeed \(3\nmid N_v\) and
\[
           Y/X=3^{2^{h-1}(2^a-1)}=3^{v(N_v-1)/2}\pmod {N_v}.
\]
At a prime, three is a nonsquare and v is odd. Conversely a prime
q dividing both \(N_v\) and \(X+Y\) sees the order of three with
two-part exactly \(2^h\). Thus q and its complementary divisor are
one modulo \(2^h\). A proper split would give
\(N_v\ge(2^h+1)^2>2^m\) since \(h>a\).

This also proves that one chain modulo any multiple of the selected
labels gives
\[
      \gcd\!\left(X+Y,\operatorname{lcm}_v N_v\right)
        =\prod_{v:\,N_v\ {\rm prime}}N_v .
\]
The common exponent is shorter than the 368,132,534-bit exponent
of the earlier single-coefficient smooth grid. Pooling many candidates
still needs a large modulus. In fact a common divisor of any two
labels divides \(R_v-R_u=v-u\), hence is below \(2^{40}\).
The measured gain here comes from reducing one candidate at a time.

## Folding a square with one word multiplication

Put \(U=2^h\), \(A=2^a\). The code works for \(a<h\le2a\)
and \(v<2^{a-1}\). Given \(0\le x<R_v\), split
\(x^2=l+Uz\) with \(0\le l<U\).
Since \(R_v<2^m\), \(z<2^{h+2a}\le A^4\).
Write z in four A-digits and let S be their sum. Then
\[
 z=(A-1)\sum_{i=1}^3\lfloor z/A^i\rfloor+S .
\]
Divide S by \(A-1\) by adding its top bits to its low a bits and
subtracting \(A-1\) at most once. This gives \(z=qT+r\) exactly
using only shifts, masks, additions and one comparison. Now
\[
       x^2=l+Ur+q(R_v-v)\equiv y=l+Ur-qv\bmod R_v .
\]
Since \(x^2<(UT+v)^2\) and \(v^2<UT\),
\(q\le UT+2v<2^m\). Thus \(b=\lfloor y/2^m\rfloor\) lies in
\([-v,0]\). Form
\[
       (y\bmod 2^m)+bU-bv .
\]
It lies strictly between \(-R_v\) and \(2R_v\), because
\(vU<R_v\) and \(2^m<2R_v\). One final addition or subtraction
of \(R_v\) suffices. The short product bv fits in 80 bits here.

## Checks and timing

The reduced run checked 3,728 squares, including boundary cases,
against direct remainders. Both saved powers also agreed with
independent GMP powers modulo \(N_v\) for every tested label.
For timing, use \(a=2520,\ h=4321,\ v=659947067325\).
The table gives median CPU milliseconds in three trials with
rotating order on one low-priority core. Timings cover the powers.
Setup, terminal comparisons and independent checks are extra.

| Method | CPU ms |
|---|---:|
| GMP Euler power modulo \(N_v\) | 34.230 |
| GMP two checkpoints modulo \(N_v\) | 34.159 |
| Two checkpoints using the sparse Python reduction modulo \(R_v\) | 22.195 |

The two implementations of the checkpoints matched and
\(Y=X\big(3^{(N_v-1)/2}\big)^v\bmod N_v\) held.
A 40-bit v makes the working modulus wider than the prime candidate.
The comparison covers this cost at the reduced size. The
[full-width transform measurements](grid_heritage_transform.md)
refer to a different family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_sparse.py
~~~
