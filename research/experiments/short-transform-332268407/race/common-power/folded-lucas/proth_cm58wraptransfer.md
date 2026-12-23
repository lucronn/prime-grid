# Evaluating the weighted quadratic product in blocks

For \(s_i=s_0+6i,\ 0\le i<N,\ n_i=1+c s_i^2\), compute
\[
 H=\prod_i n_i,\qquad
 D=\sum_i\prod_{a\ne i}n_a,\qquad
 U(q)=\sum_i q^{s_i^2}\prod_{a\ne i}n_a .
\]
Here \(s_0\) is a nonnegative integer. The [implementation](proth_cm58wraptransfer.py)
takes \(c,q\) as inputs modulo any integer \(L\ge2\). It uses
\(\widetilde O(N^{2/3})\) ring operations for fixed \(s_0\),
including when \(q\) or some \(n_i\) is a zero divisor.
The calculation works with numerators throughout.

Three independent direct streams verified the projections at
\(N=2^{26}\). The three blocked calculations together took
0.863 CPU seconds. Two nine-label examples show the information
lost by reducing the weighted product at an auxiliary prime.

## The common power

For the quadratic search, set \(s_0=3073,\ M=332192807\) and
\(c=29\cdot2^M\). For any subset of the
[pairwise coprime survivors](proth_cm58wrappartition.md), write
\(H_*\) for its product. The three sums above still use the
entire raw interval. Each survivor \(n_i\) is coprime to every
other raw label. Thus \(D=H/n_i\bmod n_i\) is a unit there and
\[
       U(q)/D=q^{s_i^2}\pmod{n_i}.
\]
Taking \(q=3^{29}\) gives all the initial Proth powers. With
\[
 q=3^{29\cdot2^{M-2}},\qquad G=\gcd(H_*,U(q)^2+D^2)
\]
the ratio gives the quarter powers \(3^{(n_i-1)/4}\) and \(G\)
is the product of the prime labels in the subset. Indeed a prime
label is 17 modulo 24 so three is a nonresidue. Conversely any
prime divisor of \(n_i\) that divides \(G\) sees a power of
three of exact order \(2^M\), namely \(3^{29s_i^2}\). Both
divisor and cofactor are one modulo \(2^M\), forcing the cofactor
to be one since \(n_i<2^{2M}\).

Using raw \(H\) as the GCD modulus can include shared factors of
composites, which divide both \(U\) and \(D\). The unit condition
holds for the chosen \(H_*\). On the raw interval, the
[corrected quotient](proth_cm58wrappooled.md) divides out these
contributions using \(\gcd(H,D^2)\). The earlier
[interval-product construction](proth_diffusion_fareyintervalproduct.md)
uses different operands and can take a GCD on the raw interval.

## Polynomial times geometric sequences

For a block of width \(b\) starting at index \(bj\), write
\(x_j=s_0+6bj\) and define its omitted products
\[
 E_r(j)=\prod_{0\le a<b,\ a\ne r}(1+c(x_j+6a)^2),\qquad 0\le r<b.
\]
Its product \(H_j\) has degree at most \(2b\) in \(j\). Its
derivative sum \(D_j=\sum_r E_r(j)\) has degree at most \(2b-2\).
Its weighted sum is
\[
 U_j=q^{x_j^2}W_j,\qquad
 W_j=\sum_{r=0}^{b-1}
       q^{12s_0r+36r^2}\, E_r(j)\,(q^{72br})^j .
\]
All exponents are nonnegative. The common phase \(q^{x_j^2}\)
advances by a running multiplier starting at
\(q^{12s_0 b+36 b^2}\) and multiplied by \(q^{72b^2}\) after
each block.

Let \(d=2b+1\). For a polynomial \(P\) of degree less than \(d\),
the sequence \(P(j)\lambda^j\) has generating denominator
\((1-\lambda z)^d\). Indeed the coefficient of \(z^j\) in
the product of the series and that denominator is
\(\lambda^j\) times the \(d\)-th backward difference for \(j\ge d\).
This vanishes by an integer polynomial identity. The argument
holds for \(\lambda=0\), repeated ratios and arbitrary composite
moduli. The numerator follows by multiplying the first \(d\)
terms by the denominator and truncating before \(z^d\).

For \(0\le j<d\), one forward prefix pass and one backward suffix
pass give all \(E_r(j)\) in \(O(b)\) ring operations per row. This
provides the initial terms for \(H_j,D_j\) and each of the \(b\)
geometric sequences in \(W_j\). Add their generating fractions by
a balanced tree. The resulting denominator has degree at most
\(bd\) and constant coefficient one. A single series inversion
extends \(W_j\) to \(K=\lfloor N/b\rfloor\) terms. The two
polynomial sequences share the inverse of \((1-z)^d\).

Starting with \((1,0,0)\), append blocks with the product rule
\[
  (H,D,U)\longmapsto
  (HH_j,\ DH_j+HD_j,\ UH_j+HU_j).
\]
The final incomplete block uses individual updates. With fast
polynomial multiplication the work and storage are
\(\widetilde O(b^2+N/b)\), giving the claimed bound at
\(b\asymp N^{1/3}\). For \(K\le d\) direct multiplication costs
\(O(b^2)\) labels and the replay uses it instead. The bound counts
operations in the supplied residue ring. The cost of obtaining
\(q\) depends on that ring.

## Full progression checks

For a known auxiliary prime \(\ell>3\), compute \(q\bmod\ell\) by
reducing \(29\cdot2^{M-2}\) modulo \(\ell-1\) first. Use width
256 and 262,144 blocks. Only the first 513 blocks need individual
omitted-product tables.

| \(\ell\) | \(q\) | \(H\) | \(D\) | \(U\) | \(U/D\) | CPU s |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000,000,007 | 157626560 | 902172309 | 303640463 | 729689924 | 388337570 | 0.321915 |
| 998,244,353 | 997222412 | 700571777 | 402711819 | 976557140 | 979607368 | 0.258939 |
| 810,310,997 | 258644439 | 0 | 606094570 | 328344750 | 134533674 | 0.281655 |

The last prime divides exactly one raw label, at \(i=21505679\),
\(s_i=129037147\). The reduced ratio equals its direct local
quarter power. Its square plus one is 433197027 modulo that
prime. For the two other moduli the direct stream saw no
vanishing factor.

An independent C++17 calculation iterated all 67,108,864 indices
per modulus. It updated \(n_i\) by its first and second differences
and advanced \(q^{s_i^2}\) using the phase rule at width one. It
checked both final values by direct substitution at \(i=N\) and
also ran the two collision cases below. Together the streams took
0.674724 CPU seconds. At this size the compiled direct calculation
was faster than the blocked Python/FLINT calculation.

## What the auxiliary calculation misses

Take \(N=9,\ \ell=2^{31}-1\) and the same \(s_0\) at \(M=127\)
and \(M'=1057\). The difference 930 is divisible by 31 and 30.
Thus \(2^M\bmod\ell\) repeats, and \(2^{M-2}\bmod(\ell-1)\)
repeats since \(\ell-1=2(2^{30}-1)\). The four projected values
\((q,H,D,U)\) in both cases are
\[
             (1570010373,1625349058,469126954,2128072353).
\]
The auxiliary ratio in both cases is 597462751. For these small
examples all nine labels are pairwise coprime and we can compute
the corresponding quantities modulo the actual product first.

| \(M\) | \([U]_H\bmod\ell\) | \([U/D]_H\bmod\ell\) | \(G\bmod\ell\) | Prime indices |
|---:|---:|---:|---:|---|
| 127 | 70935608 | 766783466 | 112345066 | 8 |
| 1,057 | 1263605683 | 467914610 | 1 | none |

Brackets denote the least nonnegative representative. All nine
local quarter powers matched direct powering in each case. FLINT
independently checked every primality decision. The auxiliary
tuple alone cannot determine these canonical reductions or the
GCD across exponents.

More generally, fix finitely many auxiliary primes \(\ell>3\)
with \(\nu_2(\ell-1)\le M-2\). Choose a positive even increment
divisible by the orders of 2 modulo all the \(\ell\), all odd
parts of \(\ell-1\) greater than one and all starting labels \(n_i\).
Every projected tuple repeats, while every original label becomes
a proper divisor of its new counterpart. Including the orders
modulo the odd trial primes preserves the finite sieve. This
obstruction concerns a uniform decision from the projections.
It leaves open methods using the exponent itself or the true
product modulus.

At prize size \(H_*\) has unknown factorization. Evaluating \(q\)
by ordinary modular powering there still takes \(M-2\) squarings
after the odd part. The sublinear transfer reduces the work to
combine labels once \(q\) is available. The prize-size GCD remains
unevaluated.

## Replay

The blocked routine also matched 400 direct small comparisons
at four widths over ten moduli, including a modulus above
\(2^{64}\). Of these cases 144 had nonunit \(q\), 105 had
nonunit \(H\), and 150 had nonunit \(D\). The replay checks an
empty interval and a singleton separately.

The final replay took 1.027367 internal CPU seconds, 1.15 elapsed,
and 95,191,040 peak resident bytes. The independent streams and
development checks were additional. All checks used one low-priority
CPU thread and zero GPU or Colab time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wraptransfer.py
~~~
