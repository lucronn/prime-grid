# What remains after fixing one coordinate of the paired grid

In the [paired grid](grid_parallel_sqjointgold.md) let \(N=2^k\)
and fix an odd positive a with \(a^2<N\). For every odd \(k\ge5\)
the XOR of the complementary circle counts has an exact answer.
With \(n=N-a^2\), it is one precisely when
\[
 a\equiv\pm3\bmod8,\qquad n=p s^2,\quad
 p\text{ prime},\quad \nu_p(s)\text{ even}.
\]
In particular fixing the coordinate at one gives **zero for every
\(k\ge7\)**, including even k. The same rule applies to fixing c in
the other half by renaming the three free coordinates.

Restricting the complementary labels to one above a square changes
the answer in both directions. Among 722 slices the two parities
differed in 157. The modular-form calculation that gives the full
answer runs into a dimension bound on the restricted series, even
when the constant shift of one is removed. [Replay](grid_parallel_sqjointgoldsparse.py)

## A ternary marginal

Let \(R_5(m)\) count positive odd \(c,d\) with \(c^2+4d^2=m\),
and assign zero at nonpositive m. In the binary field use
\(\Delta(q)=\sum_{v>0,\ v\ {\rm odd}}q^{v^2}\), the reduction of
the modular discriminant. Then
\[
 P(n)=\bigoplus_{b>0,\ b\ {\rm odd}}R_5(n-2b^2)
     =[q^n]\Delta^2\Delta^5=[q^n]\Delta^7.
\]
Here an integer count inside an XOR is reduced modulo two.
The integer sum before reduction is the number of positive odd
solutions of \(n=c^2+2b^2+4d^2\). Fixing \(c=1\) instead would
leave the indicated member of the square-shift family on the
right but count only its single prescribed representation.

For \(n=7\bmod8\) the integer sum equals \(r_3(2n)/48=H(8n)/4\),
where \(r_3\) counts ordered signed three-square representations
and H is the Hurwitz class number. Indeed
\[
 2n=(c+2d)^2+(c-2d)^2+(2b)^2.
\]
Exactly one of the three coordinates is even, necessarily twice
an odd integer. Put it last. Of the sign choices for the two odd
coordinates, half give their half-sum odd. Their half-difference
is then twice an odd integer by reduction modulo sixteen.
This gives a bijection to signed odd \((c,b,d)\), accounting for
the factor \(3\cdot2\cdot8\). The second equality is Gauss's
three-square class-number formula for \(2n=2\bmod4\).

Write \(n=d_0 s^2\) with \(d_0\) squarefree, so \(d_0=7\bmod8\)
and \(D=-8d_0\) is fundamental. The quadratic order class-number
formula gives
\[
 H(8n)=h(D)\sum_{f\mid s} f\prod_{r\mid f}
                  (1-\chi_D(r)/r),
\]
where r runs over primes. In the sum modulo two, an unramified
prime in f makes its term even. Hence the sum is odd precisely
when \(\nu_r(s)\) is even for every \(r\mid d_0\).

## Why the exponent of two matters

For odd k every prime \(r\mid 2^k-a^2\) has \((2/r)=1\), so
\(r=\pm1\bmod8\). In this case the ordinary class group of
discriminant D has the following properties.

* Its 2-rank is \(\omega(d_0)\) by quadratic genus theory.
  If there are at least two odd ramified primes, \(8\mid h(D)\).
  Indeed the ideal above two has order two, since norm two is
  impossible. It lies in the principal genus because every odd
  prime-discriminant character evaluates on it as
  \((r^*/2)=1\), where \(r^*=(-1)^{(r-1)/2}r\). These characters
  generate the genus characters. Thus the subgroup of squares
  has at least two members and its index is at least four.
* For \(d_0=p\) prime the 2-primary part is cyclic. Write
  \(p=x^2-2u^2\) using splitting in the norm-Euclidean
  \(\mathbf Z[\sqrt2]\) and the unit of norm minus one. Both x and
  u are odd. In \(\mathbf Q(\sqrt{-2p})\) the element
  \(2u+\sqrt{-2p}\) has norm \(2x^2\). Its ideal is the ramified
  ideal above two times the square of an ideal of norm \(|x|\).
  Indeed p does not divide x, and any odd prime ideal common to
  the element and its conjugate would divide \(2\sqrt{-2p}\).
  This ideal of norm \(|x|\) therefore has class of order four.
  Its genus character is \((8/|x|)\). Since
  \(x^2=p+2\bmod16\), this character is negative when \(p=7\bmod16\)
  and positive when \(p=15\bmod16\). The element of order four
  in a cyclic 2-group is a square precisely when the group has
  order at least eight. Thus \(h(D)/4\) is odd exactly for
  \(p=7\bmod16\).

Since \(s^2=1\bmod16\), \(d_0=n=-a^2\bmod16\), giving the opening
rule. For \(a=1,\ k=2m,\ m\ge4\), the coprime factors
\(2^m-1,\ 2^m+1\) are both nonsquares. The first is seven modulo
eight and the second can be a square only at \(m=3\), by factoring
the difference of squares. Thus \(d_0\) has at least two primes.
If it has at least three, genus rank suffices. With exactly two,
one comes from each factor, so their residues are seven and one
modulo eight. The preceding ramified-ideal argument applies.
The exceptional odd values of \(P(2^k-1)\) occur at \(k=3,4,6\).

## Preserving all representations at just the square addresses

Define
\[
 F(q)=\sum_{e>0,\ e\ {\rm odd}} R_5(1+4e^2)\,q^{1+4e^2},\quad
 S(n)=[q^n]\Delta(q)^2 F(q).
\]
In a slice the selected labels come from the positive solutions
\(b^2+2e^2=(n-1)/2\). They can be sparse even when the unrestricted
sum ranges over many b. At \(a=3\) both phenomena already occur.

| k | n | Only \((b,e)\) | Selected label | Full P | Restricted S |
|---:|---:|---|---:|---:|---:|
| 7 | 119 | (3, 5) | 101 prime | 0 | 1 |
| 9 | 503 | (3, 11) | \(485=5\cdot97\) | 1 | 0 |

Through \(k=19\) at odd \(k\ge5\), the numbers of slices with
\((P,S)=(0,0),(0,1),(1,0),(1,1)\) were 521, 61, 96 and 44.
The two orders of summation for the full ternary product agreed
at all 131,072 tested indices \(n=7\bmod8,\ n<2^{20}\).

## A dimension bound specific to the square projection

Consider matching a prefix by a series in a binary vector space
stable under the good odd Hecke operators
\[
             [q^m]T_r f=f_{rm}+[r\mid m]f_{m/r}
\]
for primes r outside a fixed level L. This includes ordinary
integral-weight modular forms with trivial character reduced modulo
two. Use \(X=2^{332192818}\), \(R=2^{166096404}\), so \(257R^2<X\).
Take equality of coefficients through X.

First use F. Every prime \(r=3\bmod4\) is absent from the factors
of every \(1+Y^2\). At rows \(5s\) and columns \(T_r f\), for primes
\(s,r=3\bmod4\) through R outside L, the entries form an identity
matrix. The first summand always vanishes, and the second gives
\(F_5=1\) on the diagonal. The same proof uses rows \(257s\) for
\[
 F_8(q)=\sum_{v>0,\ 3\nmid v}C(1+64v^2)q^{1+64v^2}
\]
because \(C(257)=1\), with C the positive odd-first circle count.
This progression contains the [random square shifts](grid_parallel_sqjointtail.md).

The bound persists when packing the indices as bare squares. Write
\(F(q)=qG(q^4),\ F_8(q)=qG_8(q^{64})\). For G use columns \(T_r f\)
and rows s for primes \(r,s=11\bmod25\) through R outside L.
At distinct primes the product rs is a nonsquare. On the diagonal
\(1+4r^2\) is five times an integer equal to two modulo five, so
its count is even. Indeed every factor splits, five occurs exactly
once, and the quotient is a nonsquare. The second summand supplies
\(G_1=1\). For \(G_8\) use primes \(17\bmod25\) and rows \(4s\).
Now \(8r=11\bmod25\) and the same argument uses
\(1+256r^2=1+4(8r)^2\) and \((G_8)_4=1\).

Consequently the dimension exceeds
\(2^{166096376}-\omega(L)\) before packing and
\(2^{166096372}-\omega(L)\) after packing. Here
\(\pi(R;m,b)\ge R(1/\varphi(m)-1/(840\log R))/\log R\)
for the indicated reduced classes at moduli 4 and 25.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

This also excludes a short full-level polynomial in \(\Delta\)
for the aggregate \(\Delta^2 F\) through \(X+2\). Its leading
degree in q is seven, so any matching polynomial is divisible by
\(\Delta^2\) and division recovers F through X. The span of
\(\Delta,\ldots,\Delta^D\) is Hecke stable, by lifting to weight
\(12D\) with powers of \(E_4\equiv1\bmod2\) and reducing the
full-level cusp space. Thus D must reach the raw dimension bound.
Letting X grow excludes fixed such spaces for the infinite series.

The argument concerns reproducing these series through a cutoff.
An algorithm tailored only to particular complementary indices or
to the actual finite wheel subset could avoid that requirement.
The replay constructed the four identity matrices at primes through
5,000 with respective sizes 339, 339, 33 and 35 in about 0.09 CPU
seconds including the ternary tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldsparse.py
~~~

