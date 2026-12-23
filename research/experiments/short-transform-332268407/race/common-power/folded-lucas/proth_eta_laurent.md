# Limits on scalar substitution for the degree cutoff

In one [leading-bit class](proth_eta_radix.md), the actual rough inverse
graph has a retained edge at degree 27 and an uninterrupted block of
**55,332,697 higher degrees**. A universal point-evaluation algorithm
recovering the retained sum for arbitrary amplitudes on this graph needs
at least **55,332,698 base-field degrees** in its queries. The specific
moment weights have additional structure. The bound concerns methods
that use only point values and must work for every choice of amplitudes.
[Replay](proth_eta_laurent.py)

The bound is over finite fields. The dyadic construction uses the
size and ordering of lifted integers, with slot \(27-e\).

Use \(m=332192807,\ W=2^m,\ Y=2^{30},\ N=65075262,\ C=3WN\) and
\(p=469762049\). Fix leader \(r=32\) with \(a=2,\ b=1\bmod3\).
Here \(2^i\le a<33\cdot2^{i-5}\), \(A=2^i\), and
\[
 e=27-\lfloor\log_2(C/(Ab))\rfloor.
\]
Take \(Y<a<2^{166096418},\ Y<b<W\), both free of prime factors
through \(Y\). On \(ab\equiv1\bmod W\), \(ab=1+Wh\) with
\(h=2\bmod3\) and \(h\ge2\). Thus \(Ab>(32/33)2W\) and \(e\ge1\).
The retained edges are exactly those with \(e\le27\).

## A rough-value estimate

Consider a polynomial in an integer variable having at most three
roots modulo each prime \(5\le q\le Y\). Every interval of
\(M\ge2^{32760}\) consecutive integers has a value avoiding all
these primes. To see this let \(v_q\) be the number of roots divided
by \(q\). Then
\[
 \sum_q v_q\le3\log Y<63,\qquad
 \prod_q(1-v_q)\ge\prod_{n=4}^Y(1-3/n)
 =\frac6{Y(Y-1)(Y-2)}>2^{-90}.
\]
Truncate inclusion-exclusion after 511 primes for a lower bound.
In the independent product the difference from the exact answer
is at most the next term, bounded by \(63^{512}/512!<2^{-512}\).
For the interval, each intersection on \(j\) primes uses at most
\(3^j\) residue classes by CRT. Counting each class costs at most
one in rounding. The total error is below
\(512(4Y)^{511}=2^{16361}\), smaller than
\(M(2^{-90}-2^{-512})\).

## Edges at every degree in the block

Put \(\ell=\lceil m/3\rceil=110730936\). For every
\[
 L=\ell+32768=110763704\le i\le
 U=\lfloor m/2\rfloor-3=166096400
\]
use
\[
 x=3\cdot2^\ell v,\qquad a=x-1,\qquad b=W-1-x-x^2.
\]
The leading-bit interval for \(a\) supplies at least
\(\lfloor2^{i-5-\ell}/3\rfloor\) consecutive choices of \(v\).
The pair has the required parity and residues modulo 3, and
\(ab=(x-1)W+1-x^3=1\bmod W\). As a polynomial in \(v\) the
product is cubic with leading coefficient a unit at every \(q\ge5\)
prime. The rough-value estimate supplies an admissible pair.
Since \(x<2^{i+1}\), we have \(x^2<W/32\) and \(15W/16<b<W\).
Thus \(2^{27}<C/b<2^{28}\), giving \(e=i\).

The [first-tile records](proth_eta_erasure.md) supply
\(a=1073743397,\ t=40543234,\ h=2+3t\) in the same class.
Here \(A=2^{30}\) and \(A(h+1)<3Na<2Ah\), hence \(e=27\).

## Why adaptive scalar queries still need the full block

Let the input be \(F(z)=\sum c_{a,b}z^{e(a,b)}\) over \(\mathbf F_p\)
on the graph above. Arbitrary one-sided weights on \(a\) suffice to
choose the amplitudes, since the inverse \(b\) is unique. The requested
output is the sum of coefficients through degree 27.

Follow a deterministic exact algorithm on the all-zero transcript,
allowing it to choose points adaptively in finite extensions. Let \(Q\)
be the product of the distinct minimal polynomials over \(\mathbf F_p\)
of the nonzero queries. A query at zero always returns zero.
If \(\deg Q\le U-L+1\), choose
\[
 H(z)=-z^{27}(z^L)^{-1}\bmod Q(z),\qquad
 F(z)=z^{27}+z^L H(z).
\]
The inverse exists since \(Q(0)\ne0\). Use the remainder of degree
below \(\deg Q\), or \(H=0\) for no nonzero queries. Every exponent is
attainable by the edges above. This input gives the same replies
and a retained sum of 1. Hence the distinct query orbits must supply
at least \(U-L+2\) degrees in total. An extension point can supply
multiple degrees. This argument does not bound an algorithm using
the fixed arithmetic weights directly.

## Removing the inverse condition

Before imposing the inverse relation, for each \(32768\le i<166096418\)
choose a rough \(a_i=5\bmod6\) in the leading-bit interval and a rough
\(b_i=1\bmod6\) in \((C/2^{i+1},C/2^i]\). Both exist by the same
estimate applied to linear polynomials. These intervals lie within
the operand bounds. On the resulting grid, \(e(a_i,b_j)=27+i-j\).
The mask for degrees 0 through 27 is upper triangular with diagonal
one, so an explicit separated representation on the Cartesian product
needs at least **166,063,650 rank-one terms**. The same lower bound
holds if all negative degrees are accepted. This test of the mask
uses pairs outside the inverse graph.

The replay checks the size inequalities and the archived pair.
At \(m=33,\ Y=4096,\ N=248\) it enumerates 307 rough inverse edges
in the class and matches the degree-nine cutoff to direct sums for
three moments. All degrees 9 through 21 occur. Over \(\mathbf F_{17}\),
\(z^9(z^2-3)\prod_{j=1}^{10}(z-j)\) gives zero at ten nonzero base
points and one point of degree two, with retained sum 9.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_laurent.py
~~~
