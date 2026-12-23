# Can the scalar grid inherit a public residue?

No [scalar-grid label](grid_gaussian_scalar.md) divides either
\(2^E-1\) or \(2^E+1\) for **any** \(1\le E\le1,176,936,219\).
One division by the common wheel and a search in its reciprocal
cover every exponent, including the ordinary Fermat numbers through
\(F_{30}\). The proof includes composite labels. It also applies to any
odd positive multiplier \(v<2^{10747883}\) on the same wheel and shift.

A second check used the [December 18 PrimeNet exports](../../cofactor/reuse/refresh-20261218/proof.md).
All 29,653,729,280 possible pairings of the 3,535 archived parents
with the 8,388,608 labels failed a necessary order condition. This
check uses only the published exponents, so errors in a residue or a
missing factor cannot change it. [Offline replay](grid_prize_reuse.py)

A full residue modulo any of these parents cannot be transferred
to an unknown prime label simply by reducing it again. A residue
class modulo \(M\) determines its reduction modulo \(N\) for every
representative precisely when \(N\mid M\). Even a product of all
the parents would have no prime grid label as a divisor. The result
concerns this form of reuse. It leaves the primality of the labels
open and allows other uses of archive information.

## Independent test on the actual archive

Let \(p\) be a prime exponent in the reports. At every prime
\(q\mid2^p-1\), the order of two is exactly \(p\). Thus \(q=1\bmod p\),
as is every divisor of that parent. The [scalar grid](grid_gaussian_scalar.md#a-common-test-with-a-24-bit-count)
uses \(s=235387244,\ W=\operatorname{primorial}(2^{26})/6\), and
\(N=1+2^sWv\). Every archived \(p\) exceeds \(2^{26}\), so it would
have to divide \(v\). The parity correction \(1+2^{24}\) is too small.
For every exponent I tested all 256 seeds \(1+3\cdot 2^{24+h}\)
and all 15 factors \(1+2^{328\cdot 2^j}\) by modular arithmetic.
None vanished. Every multiplier is a product of these inputs.

## Extending the exclusion to both signs and every exponent below \(5s\)

Put \(a=Wv\), so \(N=1+2^sa\). The wheel has 96,805,568 bits.
Every seed has at most 281 bits, the correction has 25, and the
product of any subset of the other factors is less than
\(2\cdot 2^{328(32768-1)}\) by the geometric sum. Hence
\[
   2^{96805567}<W\le a<2^{107553451}.
\]
For \(E=ks+r\), \(0\le r<s\), multiplying by the unit \(a^k\)
gives the equivalence
\[
 N\mid 2^E+\delta\quad\Longleftrightarrow\quad
 N\mid (-1)^k2^r+\delta a^k,\qquad \delta=\pm1.
\]
For \(k\le3\) the right hand integer has magnitude below \(N\)
since \(a^2<2^{s-1}\). It is nonzero by oddness and \(a>1\)
when \(k>0\), or by \(E>0\) when \(k=0\).

For \(k=4\), divisibility would give a positive integer
\[
 D=\frac{a^4+\delta 2^r}{1+2^s a}
 < \frac{2a^3}{2^s}<2^{87273110},\qquad
 D\equiv\delta 2^r\bmod W .
\]
Here \(a^4>2^s\). For \(r<96805567\), both \(2^r\) and \(D\)
are below \(W/2\). The congruence forces \(D=2^r\), impossible
because \(D\) and \(2^r\) have opposite parity.

For \(96805567\le r<s\), the distance of \(2^r/W\) to the nearest
integer must be \(D/W<2^{-128}\). Its first 128 fractional bits
would therefore be all zeros or all ones. Put
\[
       Q=\left\lfloor 2^{s+128}/W\right\rfloor .
\]
The required bits are exactly the 128 bits starting at position
\(s-r\) from the low end of \(Q\), since shifting down by \(s-r\)
leaves \(\lfloor 2^{r+128}/W\rfloor\). Even the earliest window
fits in the \(s+128-96805567\) significant bits. Any such run of
128 equal bits includes at least eight whole consecutive equal
zero bytes or eight whole consecutive all-one bytes. Neither
pattern occurred in the 17,322,726 bytes of \(Q\).

## Checks

The replay compared both sides of the divisibility equivalence
on 40,320 small cases, including 32 actual divisibilities. It also
checked the reciprocal indexing on small odd divisors against
independent modular powers. One low-priority run of the controls,
the restored reports and the full reciprocal search took 1.225 CPU
seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_prize_reuse.py
~~~
