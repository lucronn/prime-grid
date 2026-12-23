# A wider range for the signed divisor test

Let \(P>2^{240}\) be prime with \(7\nmid P-1\). For any positive even
\(B\le P^{2/3}/256\), set \(N=1+BP^2\). Give each prime dividing \(N\)
a sign and extend completely multiplicatively to its divisors, with
\(\chi(N)=-1\). Then
\[
 \boxed{\displaystyle
      P\mid\sum_{d\mid N}\chi(d)d\quad\Longleftrightarrow\quad
      N\text{ is prime}.}
\]
The [linear grid](grid_record_linear.md) uses \(P=2^{136279841}-1\)
and the sign given by the residue modulo three. It satisfies this
range since \(2^{136279841}\ne2\bmod7\) and
\(3(59633129+28+8)<2(136279841-1)\).
The wider range follows from simultaneous congruences at repeated
prime factors. The expense of evaluating the sum at full size remains
open. [Basic test](grid_record_character.md) ·
[Independent checks](grid_record_character_range.py)

## A local zero

For prime \(N\) the sum is \(1-N\). Suppose instead that \(N\) is
composite. First, no proper divisor greater than one can be
\(\varepsilon=\pm1\bmod P\). Otherwise
\(N=(aP+\varepsilon)(bP+\varepsilon)\) with positive even \(a,b\).
Then \(P\mid a+b\), while
\(B=ab+\varepsilon(a+b)/P\ge(a+b)(1-1/P)\ge P-1\).

If the divisor sum vanishes modulo \(P\), one local geometric sum
does too. Write \(q^e\parallel N\) for this prime power and put
\[
 X=\chi(q)q,\qquad F_e(X)=1+X+\cdots+X^e=KP,\qquad Y=N/q^e.
\]
We have \(X^{e+1}=1\bmod P\). If \(q^e=N\), then
\(X^e=-1\bmod P\) by the sign condition, forcing \(X=-1\bmod P\)
and contradicting the divisor exclusion. Thus every \(q^i\) for
\(1\le i\le e\) is a proper divisor. It follows that the order of
\(X\bmod P\) is exactly \(e+1\) and is odd, since an even order
would produce \(-1\) at half that order. Hence \(e\ge2\) is even
and \(e=6\) is excluded by \(7\nmid P-1\).

Now \(X^e=q^e\) and \(Y=X+tP\) for an even integer \(t\).
The integer \(K\) is positive and odd. Expanding
\(N=X^e(X+tP)\), subtracting one, dividing by \(P\), and multiplying
by \(X\) modulo \(P\) gives
\[
             K A+t=0\bmod P,\qquad A=X(X-1).                 \tag{1}
\]

## Large base in the square case

If \(q\ge P\), the size of \(N\) forces \(e=2\) and \(Y\le B\).
Write \(X=Y+vP\) and \(Y^2+Y+1=K'P\). The latter follows from
\(Y=X\bmod P\). Here \(K'\) is odd. Expanding \(N=Y(Y+vP)^2\) modulo
\(P^2\) gives \(K'Y(Y-1)+2v=0\bmod P\) by the same calculation as
in (1). Since \(Y(Y-1)=-(2Y+1)\) and \((2Y+1)^2=-3\) modulo \(P\),
\[
                     3K'+2v(2Y+1)=0\bmod P.
\]
The left side is odd. Its magnitude is at most
\(9Y^2/P+12qY/P\), since \(|v|\le 2q/P\).
This is below \(P\) by \(qY=\sqrt{NY}\), \(N<2BP^2\) and \(Y\le B\).
This excludes \(q\ge P\).

## Common bounds for the remaining cases

With \(q<P\), positivity of \(Y\), coprimality with \(q\) and the
evenness of \(t\) give \(t\ge2\). Thus \(Y\ge tP/2\ge P\).
The geometric sum with \(q\ge3\) satisfies
\(q^e/2<KP<2q^e\). Consequently
\[
 q^e<2BP,\quad t q^e<4BP,\quad Kt<8B,\quad K<4B,\quad t<8B.
\]
The positive multiple \(KA+t\) in (1) is at least \(P\).
Using \(A<2q^2\) and \(t<P/2\) gives
\[
                 K q^2>P/4,\qquad q^{e+2}>P^2/8.             \tag{2}
\]
For \(e\ge10\) this is impossible because
\(Kq^2<4B(2BP)^{1/5}<P/4\).

## Exponents two and eight

For \(e=2\), put \(W=2X+1\). Then \(A=-W\) and \(W^2=-3\) modulo \(P\).
Both \(KW-t\) and \(3K+tW\) are odd multiples of \(P\).
Since \(|W|<3q,\ t<P/2,\ 3K<P/2\), this implies
\(Kq>P/6\) and \(tq>P/6\). Using \(K<2q^2/P\) gives
\(q>P^{2/3}/3\). It follows that \(tq^2>P^{5/3}/18\),
contradicting \(tq^2<4BP\).

For \(e=8\), the order nine gives
\[
 0=X^6+X^3+1=A D+2X+1\bmod P,\qquad
 D=X^4+X^3+X^2+2X+2.
\]
Hence \(K(2X+1)-tD\) is an odd multiple of \(P\).
By (2) and \(q^8<2BP\) we have \(P^{1/5}/2<q<P^{5/24}\).
The magnitude of this multiple is at most
\[
 3Kq+7t q^4 <12 B P^{5/24}+448 B P^{1/5}<P,
\]
which is impossible.

## Exponent four

Use three polynomials
\[
 W=4X+1,\qquad D=X^2+2X+3,\qquad E=4X^3+3X^2+2X+1.
\]
We have \(F_4=A D+W\) and \(A E=5+(4X-5)F_4\).
Multiplying (1) by \(D,E\) respectively shows that
\[
                 u=(KW-tD)/P,\qquad v=(5K+tE)/P
\]
are integers. Both are odd. The polynomial identity
\(5D+WE=16F_4\) gives two exact equalities
\[
                 16K^2=vD+uE,\qquad 16Kt=vW-5u.
\]
Squaring the second equality and using the first modulo \(|W|\)
yields
\[
             25u^2=t^2(41v+10u)\pmod{|W|},                  \tag{3}
\]
since \(16D=41,\ 16E=10\bmod |W|\).

We bound both sides. First (2) gives \(q>P^{1/3}/2\), so
\(t|D|\le2tq^2<8BP/q^2<32BP^{1/3}<P/2\).
As \(|u|\ge1\) and \(|W|<5q\), we obtain
\(Kq>P/10\), whence \(q^5>P^2/20\). Also \(q<P^{5/12}\)
from \(q^4<2BP\). In particular
\[
 |u|\le10Kq/P<20q^5/P^2,\qquad
       t q^3/P<|v|<7t q^3/P .
\]
The latter bounds use \(2q^3<|E|<6q^3\) and
\(5K<10q^4/P<tq^3\). It follows that
\[
               \frac{u^2}{|v|}<400q^7/P^3<400P^{-1/12}<1/100.
\]
Since \(1\le |u|\le u^2\), the difference in (3) is nonzero, with
magnitude below \(42t^2|v|\). But
\[
 \frac{42t^2|v|}{q}
 <294\,\frac{t^3q^2}{P}
 <294\cdot64\,\frac{B^3P^2}{q^{10}}
 <\frac{294\cdot64\cdot400}{256^3}<1.
\]
Thus the difference is smaller than \(q<|W|\), contradicting (3).
This disposes of every possible local zero on a composite input.

## Replay

The program uses smaller primes with the same upper limit on \(B\).
For 601 inputs, including 29 primes, it enumerates all 4,437 sign
assignments satisfying the sign condition. It compares direct
divisor sums with the Euler products and independent FLINT decisions.
Ten additional composite zeros outside the range exercise the
congruences for \(e=2,4,8,10\), including the branch \(q\ge P\).
The constants check directly at the record exponent.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_character_range.py
~~~
