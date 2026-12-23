# A 50-bit coefficient for the ternary prime grid

One coefficient gives the exact prime count in a selected interval and
the position of a singleton. Its numerator and denominator polynomials
allow direct lookup of any term from the ternary digits of its exponent.
The [replay](grid_parallel_pellsection.py) matched FLINT on 350 labels.
Extracting the coefficient at prize size remains open.

## Skipping the first 332,192,933 binary digits

Use the [common-base proof](grid_parallel_pellseed.md#one-exact-power-for-every-subset)
with \(s=332192932,\ 1\le h\le T=2^{26}-1\). Put
\[
 R=2^s,\quad N_j=1+R3^j,\quad E=2^{s-2}3^h,\quad
 Y=2275^E,\quad M=(Y+1)(Y^2+1),\quad B=(M-4)/(2R).
\]
Here Y is the ordinary unreduced power. For \(1\le j\le h\),
\(N_j\mid M\) exactly at prime labels. Lifting the exponent gives
\(v_2(Y-1)=s,\ v_3(Y-1)=h+1\). Since
\(M-4=(Y-1)(Y^2+2Y+3)\), the second factor has valuation one at
both two and three. Thus B is odd and \(3^{h+2}\mid B\).

Take a set I of positions in \([1,h]\), and \(K=2^{24},\ w_j=1+Kj\).
The [screen](grid_parallel_pellseed.md) bounds the number of hits
by \(10,329,678<K\) even before the six extra progressions. Because
\(2R(2\cdot3^j)=-4\bmod N_j\),
\[
 [N_j\mid M]=[B=2\cdot3^j\bmod N_j].
\]
For any \(0\le k\le\min I\), divide this congruence by \(3^k\). With
\(d_j=2\cdot3^{j-k}\), the formula is
\[
 W=[x^{B/3^k}]\sum_{j\in I}\frac{w_j x^{d_j}}{1-x^{N_j}}\pmod{2^{50}} .
\]
Indeed \(0<d_j<N_j\). The low 24 bits give the count. The next 26
give the sum of prime indices modulo \(2^{26}\), hence the exact index
for a singleton. A positive count also permits bisection. The case
\(k=0\) replaces index M by B, jumping \(s+1\) binary coefficient
sections. A suffix starting at k permits k further ternary sections.

## Looking up a coefficient of either polynomial

Take \(P=\prod_{i\in I}(1-x^{N_i})\) and let U be P times the displayed
sum. Write the requested exponent as \(Ra+b,\ 0\le b<R\).
A subset J of I gives \(a=\sum_{i\in J}3^i\). It is uniquely determined
by the base-three digits, which must all be zero or one and supported
on I. For an invalid a both coefficients vanish. Otherwise put
\(c=|J|\).

* In P the coefficient is \((-1)^c\) if \(b=c\), and zero otherwise.
* In U it is \((-1)^cw_j\) if \(b-c=2\cdot3^{j-k}\) for an index
  \(j\in I\setminus J\), and zero otherwise.

The bound \(2\cdot3^h+h<R\) prevents any carry from b. The polynomials
have exactly \(2^{|I|}\) and \(|I|2^{|I|-1}\) terms respectively.
The lookup avoids expanding them. Coefficients of their quotient still
require combining terms.

## Two limits on direct evaluation

**Linear recurrences.** Let \(h=T\) and include the last label in I,
as on the full unscreened row. Any further section taking coefficients
at indices \(au+b,\ 0\le b<a\), with a a product of powers of two and
three, sends each summand to \(w_jx^{e_j}/(1-x^{N_j})\) for
\(e_j=a^{-1}(d_j-b)\bmod N_j\) in \([0,N_j)\). This holds for the
actual digits of the target index as well.

Reduce modulo two. All weights are odd. Each denominator has \(N_j\)
distinct roots in the algebraic closure, and a root unique to the last
denominator is a pole. Since \(\gcd(N_h,N_j)\mid3^{h-j}-1\) for
\(j<h\), the number of such poles is at least
\[
 N_h-\sum_{j<h}\gcd(N_h,N_j)>(R-1)3^h>2^{438557963}.
\]
The last bound uses \(\log_2(R3^T)>438557963.25\) and
\(1-1/R>7/8>2^{-1/4}\). Consequently every linear recurrence over
the binary field generating the entire remaining series has at least
that order. For the full row even the binary length of B exceeds
\(2^{438557966}\), since \(\log_2 B>33E-s-1>32E\).
These bounds leave direct calculation at a single index open.

**A common fraction for the final flags.** Consider the extended
screened prefix through \(52,258,292\) and suppose it has both prime
and composite labels. Write \(\Lambda\) for the label LCM and
\(L'=1113400083138608\). The [prefix bound](grid_parallel_pellseed.md#could-a-much-smaller-fraction-carry-each-step)
gives \(\log_2\Lambda>L'+1\). Suppose a common fraction \(a/b\) with
invertible denominator equals zero modulo every composite label and one
modulo every prime label. Then a is a nonzero multiple of the composite
LCM, and \(a-b\) a nonzero multiple of the prime product. These two
moduli multiply to \(\Lambda\) because prime labels divide no other
labels. Thus \(2\max(|a|,|b|)^2\ge\Lambda\). A larger component
stored densely needs over 69.58 decimal TB. At one or two prime labels,
the numerator alone needs over 139.17 TB by subtracting at most
\(2\cdot438557964\) bits from the log bound. This applies to explicit
common fractions, including those obtained by substituting
\(3^j=-1/R\bmod N_j\) in a shared rational function of \(3^j\).

## Checks

On the seven rows \(s=28,52,\ldots,172\) with \(h=s/2\), the replay
evaluated Y modulo \(2R3^hN_j\) for each label, retaining enough
precision for exact division. It checked the shifted congruences at
\(k=0,\lfloor j/2\rfloor,j\), the pooled gcd and independent FLINT
primality. The hit counts were 2, 2, 1, 1, 1, 4 and 1. These checks
compute the requested coefficient by testing the individual terms.

At \(s=28\) a separate multiplication verified the lookup at all
1,024 denominator and 5,120 numerator terms for \(I=[1,10]\), and at
64 and 192 terms for \(I=[5,10], k=5\), with extra zero probes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellsection.py
~~~
