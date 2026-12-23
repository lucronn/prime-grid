# Do the cubic classes select more primes on smaller grids?

The cubic class used for the first group on the 75-million grid
selected **52 primes among 2,836 survivors** here. Random selection
of the same number within each multiplier gave a conditional mean of
**57.53**. The first sample was 0.14 reference standard deviations
above its mean and the second was 1.39 below. The simple angle cut
also changed direction. These samples give no evidence of a useful
gain from either rule at prize size.

[Replay](grid_eisenstein_classes.py) · [Group assignment](grid_eisenstein_descent.md) · [Full grid](grid_eisenstein_wheel.md)

## Construction and outcome checks

Set \(B=19\). For each pair of distinct primes from \(7,13,19\) take
all four positive odd solutions of \(a^2+3b^2=4d\), where d is the
product of the pair. Choose the sign of b to make \(a+b=0\bmod4\).
Use
\[
 A=\operatorname{lcm}\{n\le38:\gcd(n,6)=1\}=6183948445675,\quad
 F=43\cdot61\cdot67\cdot73,\qquad U=3^{175},
\]
\[
 K=A^2FW,\qquad Z=UK,\qquad N=1+Z(Z+1)a^2/d.
\]
The first sample uses all 512 primes W from 79 through 3,847.
After inspecting that sample I repeated the same comparisons on the
next 512 primes through 8,329. Every W supplies twelve candidates.
All 12,288 integers are distinct and range from 779 to 800 bits.

A gcd with the product of all primes through 719 left 4,186 survivors
in the first sample and 4,231 in the second. For each survivor put
\(Y=2^{(N-1)/3}\bmod N\). The 74 and 97 successes satisfied
\(Y^2+Y+1=0\bmod N\). Every other survivor failed \(Y^3=1\bmod N\),
a direct compositeness witness.

For sufficiency, \(v_3(N-1)=175\). At a success every prime divisor
p of N gives Y order 3, so \(p=1\bmod U\). A proper split would
give \(N=(1+Uu)(1+Uv)\) with u and v positive. Writing \(c=a^2/d\)
gives \(u+v+Uuv=Kc+UK^2c\). Both \(Kc\) and \(K^2c\) are integers,
\(0<c<4\), and the replay checks \(U>64K^2\) even at the largest W.
Thus \(uv\le K^2c\) and \(u+v\le uv+1<U\). Comparing coefficients
would force \(u+v=Kc,\ uv=K^2c\), contradicting
\((u-v)^2=K^2c(c-4)<0\). This certifies all 171 primes.

## Class definitions

In the inert field with \(h^2=-3\), put
\(\omega=(-1+h)/2,\ \gamma=(a+bh)/2,\ \pi=1+Za/\gamma\).
A match means \(\chi_q=\pi^{(q^2-1)/3}=\omega^2\bmod q\).
Multiplying by rational \(4d\) leaves this character unchanged and gives
\(4d\pi=(2Z+1)a^2+3b^2-2Zabh\). On every certified prime the replay
checks \(b(2Y+1)+a(1+2Z)=0\bmod N\) and independently compares the
match flag with \(q^{(N-1)/3}=Y^2\bmod N\) for every q.

The three eligible primes \(q=11\bmod12\) strictly between \(2B\)
and \(4B\) are 47, 59 and 71. Assign each candidate to the first
match in that order, or leave it unassigned. Two additional cuts
overlap these four groups. One uses the cubic character at 131,111,
the first auxiliary prime on the large grid. Only the character
is tested at that q since the reduced A need not support the
associated point. The other takes \(a^2>2d\), the angles with
\(|\arg\gamma|<\pi/4\).

## Conditional comparison

Within each W let s count survivors, t those selected by a given
cut, and b the primes among all s. Drawing t survivors uniformly
without replacement has mean \(tb/s\) and variance
\(tb(s-t)(s-b)/(s^2(s-1))\). An empty set contributes zero and
a singleton has zero variance. Sum means and variances over W,
assuming independent draws for this reference calculation. Each
entry below gives **survivors, primes, conditional mean, residual in
reference standard deviations**. The mean uses the observed prime
count at each W.

| Selection | First 512 multipliers | Next 512 multipliers | Combined |
|---|---:|---:|---:|
| First match 47 | 1,416 / 24 / 26.115 / −0.567 | 1,431 / 37 / 35.493 / +0.355 | 2,847 / 61 / 61.608 / −0.108 |
| First match 59 | 948 / 19 / 16.367 / +0.792 | 930 / 29 / 21.531 / +1.981 | 1,878 / 48 / 37.897 / +2.009 |
| First match 71 | 588 / 13 / 9.344 / +1.383 | 682 / 10 / 13.961 / −1.239 | 1,270 / 23 / 23.305 / −0.074 |
| Unassigned | 1,234 / 18 / 22.174 / −1.135 | 1,188 / 21 / 26.015 / −1.250 | 2,422 / 39 / 48.189 / −1.689 |
| Match at 131,111 | 1,433 / 24 / 23.467 / +0.143 | 1,403 / 28 / 34.063 / −1.385 | 2,836 / 52 / 57.530 / −0.961 |
| \(a^2>2d\) | 2,450 / 38 / 44.110 / −1.513 | 2,467 / 60 / 56.562 / +0.733 | 4,917 / 98 / 100.673 / −0.432 |

The largest combined excess occurred in the second reduced group,
at q=59. Its 2.009 reference standard deviations are exploratory
across six dependent comparisons. The twelve coordinates repeat
for every W, and the large grid fixes one multiplier across millions
of coordinates. These controls cannot estimate the prime density
of an individual large-grid group.

## Limits on the full grid

For every auxiliary q, the identity \(4dN=a^2(1+2Z)^2+3b^2\)
already precludes \(q\mid N\) because \(-3\) is a nonsquare and
\(0<|b|<q\). The character cut therefore adds no exclusion at q.
For a split prime \(\ell>75\,000\,000\) there are two possible
residues of Z making \(\ell\mid N\) at a fixed coordinate. The
Chinese remainder theorem permits either along with any fixed
compatible residues at all 46 auxiliary primes if Z can vary.
The particular full-size Z is fixed, so this argument establishes
no statistical independence for that grid.

Before the extra sieve through 76 million, the first large-grid
group contained 7,090,323 of 21,235,644 candidates. Even if that
group contained every prime and at least one existed, its prime
density relative to the full grid could reach at most
\(21\,235\,644/7\,090\,323\approx2.995\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_classes.py
~~~
