# A 192-bit description of the shared binary multiplier

For the [binary phase family](proth_binary_phase.md), two 96-bit
integers specify a multiplier and the same reference word for all
8,994,752 labels. Every prime passes. Over a fresh shared draw the
expected number of composite matches is below **0.004265** for all
labels or **0.002845** for six million. The bounds hold for the actual
integers and allow arbitrary dependence between labels.

One implementation reads a single 32-bit block of a long-numerator
fraction. A second implementation uses only 96-bit numerators and
reads two 33-bit blocks. Both still require extracting distant digits
from fractions with roughly 332-million-bit denominators. The compact
description saves space for the multiplier. Efficient extraction at
these offsets remains open. [Replay](proth_binary_compact.py)

## Sampling and the common word

Use the [one-word test](proth_binary_word.md) with \(B=2^m,\ m=125000000\),
\(n=1+Bh\), and its common exponent \(E\). Write
\[
 D_b(j;v,d)=\lfloor 2^b\{2^jv/d\}\rfloor,\qquad J=E-m.
\]
The size and divisibility inputs from the binary phase proof are
\[
 2^{332192839}<n<2^{332192882},\qquad
 c=2^J-h,\qquad Bc=2^E+1-n.
\]
Thus \(n\mid c\) at a prime and \(\gcd(c,n)=1\) at a composite.

Set \(Q=2^{96}\), \(S=332192946\), \(R=2^S\). Choose \(q\) uniformly
among primes in \([Q/2,Q)\), then \(U\) uniformly in \(1,\ldots,q-1\).
Put \(t=\lfloor RU/q\rfloor\). For \(b=32,33\) the common word is
\[
 Y_b=D_b(0;t,B)
    =\left\lfloor 2^b\,\frac{[2^{S-m}U]_q}{q}\right\rfloor ,
\]
where brackets give the least residue. Indeed \(P=B/2^b\) is integral
and \(\lfloor t/P\rfloor=\lfloor RU/(qP)\rfloor\). The formula uses
one short modular power, multiplication and integer division.

The guard passes automatically. For \(j=[(R/P)U]_q\ne0\),
\(t\bmod P=\lfloor Pj/q\rfloor\ge\lfloor P/q\rfloor>2^{107}\).
Since \(t/n<R/n<2^{107}\),
\(ht/n=t/B-t/(Bn)\) stays in the same cell of width \(2^{-b}\)
as \(t/B\). Hence \(D_b(0;ht,n)=Y_b\). The single-block version
accepts exactly when \(D_{32}(J;t,n)=Y_{32}\).

## Two short numerators and the borrow

Compute \(r=[2^S U]_q\). Since \(qt=2^S U-r\),
\[
 2^Jt/n = 2^{J+S}U/(qn) - 2^Jr/(qn).
\]
Read \(z=[D_{33}(J+S;U,qn)-D_{33}(J;r,qn)]_{2^{33}}\).
The exact word \(D_{33}(J;t,n)\) is either \(z\) or
\([z-1]_{2^{33}}\) by the floor of a difference. Accept if
\([z-Y_{33}]_{2^{33}}\) is zero or one. This permits either
borrow, including at a wrap through zero. A prime always passes
because its exact word is \(Y_{33}\). On a composite, the true word
of an accepted label is at most one cell away from \(Y_{33}\)
on the circle. For **either implementation**, a match implies
\[
             \|tc/n\|<\delta,\qquad \delta=2^{-32},
\]
as adjacent cells of width \(2^{-33}\) span \(2^{-32}\).
All error estimates below apply to this single event.

## Fourier estimate for the rounded multiplier

Let \(e(x)=\exp(2\pi i x)\), \(K=2^{46}\). At a composite fix
\(1\le\ell<K\) and let \(\alpha\) be the centered fractional part
of \(\ell c/n\). Coprimality and \(K<n\) give
\(1/n\le|\alpha|<1/2\). Define
\[
 H_q(x)=q^{-1}\sum_{u=0}^{q-1}e(xu/q).
\]
First include \(U=0\). Expanding the rounding factor
\(e(-\alpha[Ru]_q/q)\) by discrete Fourier inversion gives exactly
\[
 q^{-1}\sum_{u=0}^{q-1}e(\alpha\lfloor Ru/q\rfloor)
 =\sum_{|j|\le(q-1)/2} H_q(-\alpha-j)\, H_q(R(\alpha+j)).
\]
For \(k\) the nearest multiple of \(q\) to \(x\), the geometric sum
gives \(|H_q(x)|\le\min(1,1/(2|x-k|))\), taking 1 at equality.
The first factor is bounded by 1 at \(j=0\) and \(1/(2|j|-1)\)
elsewhere. These weights over the whole possible range of \(j\)
sum to at most \(3+\log Q<70\) by integral comparison.

Fix such a \(j\), putting zero weight on primes where it is absent.
Let \(x=R(\alpha+j)\). For \(k=0\),
\(|x|\ge R/n>2^{64}\) gives \(|H_q(x)|<2^{-65}\).
For \(k\ne0\), the integer \(k\) is divisible by \(q\) and
\(|k|<RQ\). At most \(A=\lfloor(S+96)/95\rfloor=3496768\)
eligible primes can divide it. All possible integers \(k\) satisfy
\(|x-k|\le Q/2\). Ordering them by distance in whole steps from
the nearest integer to \(x\) gives the same harmonic sum bound
\(3+\log Q<70\). The Rosser–Schoenfeld prime counting inequalities
give a population at least
\[
 Q/\log Q-1.25506(Q/2)/\log(Q/2)>4\cdot10^{26}.
\]
Thus after averaging over \(q\) the second factor contributes at most
\(2^{-65}+70A/(4\cdot10^{26})\) in absolute mean.
Removing \(U=0\) changes each conditional mean by at most
\(2/(Q/2-1)\). Consequently every indicated frequency satisfies
\[
 |\mathbb E\, e(\ell tc/n)|\le
 \eta=70(2^{-65}+70A/(4\cdot10^{26}))+2/(Q/2-1)
 <4.474\cdot10^{-17}.
\]

## From frequencies to a match probability

Use the circle kernel
\(F_K(x)=K^{-1}|\sum_{j=0}^{K-1}e(jx)|^2\) of integral one.
Its Fourier coefficients are \(1-|\ell|/K\) for \(|\ell|<K\)
and zero elsewhere. Outside \(\|x\|<\epsilon=\delta/128\)
its mass is at most \(1/(2K\epsilon)=1/256\), by integrating
\(1/(4K\|x\|^2)\) on both sides. Convolve it with the indicator
of \(\|x\|<\delta+\epsilon\). For \(\|x\|<\delta\) the result is
at least \(1-1/256\). Every Fourier coefficient of the indicator
is bounded in magnitude by \(2(\delta+\epsilon)\). Taking expectations,
\[
 \Pr(\|tc/n\|<\delta)\le
 \frac{2(\delta+\epsilon)(1+2K\eta)}{1-1/256}
 <4.742\cdot10^{-10}.
\]
The replay multiplies the unrounded rational bound by the label
count. This also bounds the probability of any false match.

## Checks and cost

For \(m=8,\ x=1,\ E=37440\) and \(m=9,\ x=13,\ E=2770560\),
the controls used 3-bit words and 4-bit differences. They exhausted
all \(q,U\) in the respective prime intervals \([8,16)\) and \([16,32)\)
and compared direct integer division against both formulas.
All 136 prime cases passed both tests. The 136 composite cases
produced 20 single-word and 19 two-word matches. Every match passed
the circular-distance check. The replay also checks Fourier inversion
at 16 frequencies per small composite and prime modulus.

At full scale the replay verifies the example prime \(q=175\cdot2^{88}+1\)
by Proth's theorem. For \(U=31415926535897932384626433832\), it gives
\(r=12949907293441110197041702063\) and \(Y_{32}=4171514620\)
using short arithmetic alone. This sample verifies the common reference.
The error bound concerns a fresh uniform draw.

Direct computation of a target word still requires \(2^J\bmod n\)
or \(2^J\bmod qn\), respectively. The split version can reuse the
latter residue for its other word by shifting left \(S\) bits and
reducing again. Computing the first residue by ordinary powering
still takes about \(\log_2 J\) full-width squarings per denominator.

~~~sh
rtk proxy nice -n 19 python3 -B proth_binary_compact.py
~~~
