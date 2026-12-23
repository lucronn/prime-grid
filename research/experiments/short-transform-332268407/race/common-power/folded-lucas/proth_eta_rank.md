# Where to impose the product cutoff

For the [binary screen](proth_eta_binary.md), the leading-bit weight on
one integer has a small matrix representation. Applying the other
weight to its inverse **before** limiting the product can require
rank at least \(2^{7909348}\) at one binary split. There is a shortcut
for the entire submatrix that witnesses this rank. A divisibility
argument below discards its rows and columns together before evaluating
the inverse. It also excludes a larger family that is still an
exponentially small fraction of potential factors. [Checks](proth_eta_rank.py)

## The separate weights

Split the binary input at any bit. Index rows by the high part and
columns by the low part. Work over \(\mathbf F_2(z)\).
Take the table \(z^{C(a)}\) of the depth-27 prefix schedule with
31 leading bits, restricted to an allowed bit-length range,
odd inputs and a specified nonzero residue modulo 3. The rank is at most
\[
       4+\sum_{k=1}^{30}\min(2^{k-1},3\cdot 2^{31-k})=163837.
\]
A zero high part supplies one row. High parts with at least 31 bits
supply a row multiplier and a choice among three low-part residue
masks. For a high part of length \(k<31\), count the possible high
parts or the possible remaining leading bits and low residues.
Oddness only masks columns at a nontrivial split. The powers of two
at the length boundaries are even. This argument also applies to
the separate weight on \(b\).

## Substituting the inverse first

Set \(s=23728054,\ u=94912233,\ q=2^s,\ Q=2^u\). Thus
\(Q=2^{17}q^4,\ W=2^{332192807}=Q^3q^2\).
Use indices \(x=1\bmod 6\) in \(1\le x<2^{\lfloor s/3\rfloor}\).
Choose the unique
\[
 q\le y_x<4q,\quad y_x=-(3x^2)^{-1}\bmod q,\quad y_x=1\bmod3 .
\]
The \(y_x\) are distinct because \(x^2<q\). For row \(x\) and
column \(v\) take
\[
 j=x+qy_v,\qquad a=1+Qj,\qquad b=a^{-1}\bmod W .
\]
These are a submatrix at the cut after \(u+s\) low bits, with
the row and column order transposed from the preceding convention.
Here \(2^{30}<a<2^{166096418}\). In a column the first 64 bits and
length of \(a\) are fixed, as \(Qx+1<Qq\) and \(y_v\ge q\).

Let \(E=1-Qj+Q^2j^2\), which lies strictly between 0 and \(Q^3\)
since \(q^2\le j<5q^2\). Expanding the inverse gives
\[
 b=E+Q^3(q\lambda-x^3),\qquad
 \lambda=[x^2 v^{-2}]_q\in[1,q).
\]
Indeed \(Q^4\) is divisible by \(W\) and
\(-j^3=-x^3-3qx^2 y_v\bmod q^2\).
The odd number \(\lambda\) is 1 precisely on the diagonal.
There \(Q^3<b<Q^3q\) and \(a=2,\ b=1\bmod3\), using even \(s\)
and odd \(u\). The diagonal survives orientation since \(b>A\).
Every off-diagonal \(b\) exceeds \(2Q^3q\), so its log code is
strictly larger, even after rounding. In the matrix with entries
\(z^{C(a)+C(b)-mL}\) and the orientation and residue filters, the
diagonal product gives the unique lowest-degree term of the determinant.
This works for all three schedules. There are more than
\(2^{\lfloor s/3\rfloor-3}=2^{7909348}\) indices.

All constructed products exceed \(W2^{28}\). The rank applies to
materializing the indicated table with unrestricted degrees. A method
aggregating low degrees directly can bypass this matrix.

## Excluding factors near multiples of powers of two

Let \(m=332192807,\ 0<h<2^{28},\ n=1+2^m h\) with \(n-1\) not
a cube, as for every eligible input. Take
\[
 90598047\le u\le94912239,\quad B=2^u,\quad P=2^{m-3u},
 \quad t=Ph,\quad T=2^{28}P.
\]
There is **no divisor** \(a=Bj+c<2^{166096418}\) with \(j\ge1\)
and \(C=|c|\ge1\) satisfying
\[
           16 C^6 T^3\le B\min(B,P^2).                       \tag{1}
\]
In particular powers \(C=2^e\) are allowed through
\(6e\le\min(11u-3m-88,4u-m-88)\).
At \(u=94912233\) the bound includes \(C\le2^{7909339}\), so
the preceding construction with \(c=1\) can be removed by the
divisor rule without computing \(b\). At \(u=94912239\) the bound
extends to \(2^{7909343}\).

For the proof suppose \(a\mid 1+B^3t\). Since \(Bj=-c\bmod a\),
the following are integers:
\[
       k=(j^3-c^3t)/a,\qquad d=(j^2+Bc^2t)/a .
\]
Throughout the range \(C\le B^{1/12}\) by (1) using \(P^2\)
and \(7u-2m\le64\). Also \(j<B/4\),
\(C^3T\le B/(4\sqrt T)\) and \(C^2T\le B^{2/3}\).

* If \(j^2\le B/2\), then \(j^3+C^3T<a\), giving \(k=0\).
  Thus \(t=(j/c)^3\) is an integer cube and \(n-1=B^3t\) is a cube.
* If \(j>2C^2T\), then \(0<j^2+Bc^2t<3Bj/4<a\), contrary to
  integrality of \(d\).
* Otherwise \(\sqrt{B/2}<j\le2C^2T\). The displayed formulas give
  \(0<k<7C^4T^2/B\) and \(0<d<3C^2T/\sqrt B\) by dividing the
  numerators by \(j(B-C)\). Use \(j^2=kB+cd,\ jd=k+c^2t\)
  to eliminate \(j\):
  \[
          k^2+2kc^2t-cd^3=kBd^2-c^4t^2 .
  \]
  The right side is divisible by \(\min(B,P^2)\).
  The left side is positive since
  \[
   \frac{C d^3}{2kc^2t}
    <27\cdot2^{27}\frac{C^5 T^2}{B^{3/2}}
    \le 27\cdot2^{27}B^{-1/12}<1.
  \]
  Its upper bound is
  \[
     (49C^2T/B+14+27C/\sqrt B)\,C^6T^3/B
           <16 C^6T^3/B\le\min(B,P^2).
  \]
  This contradiction covers the middle range.

For \(u=90598047\) the cases \(c=\pm1\) imply
\(\nu_2(a^2-1)\le90598047\) for every proper factor below
\(A\). The bound transfers to its complementary factor because
their product is 1 modulo \(W\).

Even at the largest offset the fraction of odd integers removed
at that \(u\) is just \(2^{1+7909343-94912239}=2^{-87002895}\)
on complete residue blocks. Across all these \(u\), (1) gives
\(\log_2(C/B)\le-(2u+m+88)/6\) when using \(P^2\).
The total fraction over the entire range is less than \(2^{-85000000}\)
by summing this conservative bound. The main effect here is avoiding
a particular high-rank intermediate table.

## Verification

The replay checks 2,634 entries against direct modular inversion
at even \(s=8,10,\ldots,24\) and the actual leading-bit widths at
\(s=72\). It tests the elimination identities on 3,910 actual
small divisors across all three cases and exhausts 279,916 possible
factors in two scaled exclusion ranges.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_rank.py
~~~
