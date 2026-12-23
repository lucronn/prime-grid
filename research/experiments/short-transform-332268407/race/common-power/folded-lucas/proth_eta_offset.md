# Extending the quartic columns to larger signed offsets

The [quartic calculation](proth_eta_quartic.md) covers \(0<s^2\le2S\).
For the same columns, the entire additional range
\[
             2S<s^2,\qquad |s|\le2^{15379289}
\]
contains **zero pairs**. Together the two results give exactly
47 pairs across \(2^{15379291}\) distinct classes, a fraction
\(2^{-95351653}\) of the odd residues modulo \(B\). Their contribution
to the [large divisor sum](proth_eta_histogram.md) is the 32-byte
value in the quartic calculation. The proof uses divisibility to force
a rational approximation to a quadratic equation to be exact.
[Replay](proth_eta_offset.py)

## Parameters and identities

Write \(m=332192807,\ r=(m+1)/4,\ W=2^m=Q^4/2,\ Q=2^r\),
\(S=2^{27682741}\), so \(Q=S^3/2^{21}\). Put \(B=4QS,\ T=2^{26}\)
and \(H=3T\). Assume \(1<a<b,\ ab=1+Wh,\ 0<h<H,\ h=2\bmod3\).
Take \(c=\pm1\) and
\[
                   a=c-2sQ+BJ,\qquad w=|s|.
\]
The exponent bound guarantees
\[
 2^{100}w^9\le S^5,\qquad
 2^{300}\max\{w/S,w^3/S^2,w^5/S^3\}<1.
 \tag{1}
\]
Positivity gives \(J\ge0\). If \(J=0\), then \(s<0\) and multiplying
the product equation by \(2(2s)^4\) modulo \(a\) gives
\(a\mid h+32s^4\), impossible since \(0<h+32s^4<a\).

Inversion modulo \(B\) gives \(b=c+2sQ+By\), with \(y\ge J\ge1\).
The quartic identities allow **signed** \(u\) here. To derive them,
expand \(ab-1\) and divide by \(4QS\), obtaining
\[
 c(J+y)-Qs^2/S+4QSJy+2Qs(J-y)=hQ^3/(8S).
\]
First \(J+y\) is even, then reducing modulo \(4Q\) gives
\[
      J+y=QU/S,\qquad U=4Su+c s^2>0.
\]
Substitution and division by \(4Q\) give
\(cu+SJy+s(J-y)/2=hQ^2/(32S)\). Since \(J+y=0\bmod 2S\),
\[
               cu+sJ=kS
\]
for an integer \(k\). Write \(A=4SJ-2s\), so that
\(a=c+QA,\ b=c-QA+4Q^2U\). Multiplication gives
\[
 16S^2(k-J^2)+4QAU=hQ^2/2.
\]
Divide by \(Q\). Since \(A\) is even, \(2^{25}(k-J^2)/S\) is
divisible by 8, giving \(J^2=k\bmod S/2^{22}\).

Expanding \(4AU\) and substituting \(sJ=kS-cu\) gives the integer
\[
 M=\frac{hS}{T}-4Ju-cks
   =-\frac{3su}{S}-\frac{cs^3}{2S^2}
       +\frac{2^{21}(k-J^2)}{S^3}.
 \tag{2}
\]
Since \(Ju=c(kSJ-sJ^2)=-cks\bmod S/T\), it follows that
\[
 M=3cks,\qquad sM=3cu^2,\qquad UM=3su^2
                 \pmod{S/T}.
 \tag{3}
\]
Here \(k s^2=u^2\bmod S/T\) by squaring \(sJ=kS-cu\).
We also have
\[
 JU=hS^2/T-MS-su,\qquad JU<7S^2.
 \tag{4}
\]
The identity follows from the definition of \(M\). For the bound,
\(a>3.99QSJ,\ b>3.99QSy,\ y\ge QU/(2S)\) and \(ab<HQ^4/2\)
give \(JU<96 S^2/3.99^2\). Also \(a<2^{14}Q^2\) gives
\(J<4097Q/S<Q/100\).

## Large positive u

Suppose \(u>16w^2/S\). Then \(y=QU/S-J>3.9Qu\), hence
\(Ju<48 S/(3.99^2\cdot3.9)<0.8S\).
If \(k=0\), \(u=wJ\) would imply \(0<J^2<0.8S/w<S/2^{22}\),
contrary to the congruence on \(J^2\). Thus \(wJ\ge S-u>0.2S\)
and \(u<4w\). In particular \(|k|<w+1\).

The last two terms of (2) each have magnitude below \(1/96\)
of the first. Their ratios are \(w^2/(6uS)\) and at most
\(2^{21}(|k|+J^2)/(3wuS^2)\). Therefore \(M\ne0\), and
\(|M|\ge1\) forces \(wu\ge S/4\). Now \(J<3.2w\),
\(|k|<4w^2/S\), and \(|M|<13w^2/S\).
By (1), \(|M-3cks|<S/T\), so (3) forces \(M=3cks\).
This is impossible since \(|M|<3w\) and \(k\ne0\).

## A divisibility condition when u is smaller

Positivity of \(U\) leaves \(|u|\le16w^2/S\). If \(u=0\), then
\(c=1,\ U=s^2\). In this case \(D=(b-a)/2\) satisfies
\[
             D^2=4Q^2s^2+(8s^4-h)Q^4/2,\qquad D\le2s^2Q^2 .
\]
For \(v=v_2(2wQ)\) we have \(2v<m\), so \(v_2(D)=v\).
One of \(D\pm2wQ\) is divisible by \(2^{m-v-1}\), which exceeds
\(4w^2Q^2\) by (1). Hence \(D=2wQ\), forcing \(h=8s^4>H\).

Take \(u\ne0\). We have \(U\le65w^2\) and
\[
 |k|\le7wS/U+16w^2/S^2,\qquad (|k|+J^2)U^2<50S^4.
\]
Indeed the first follows from \(kS=sJ+cu\) and (4), and the second
uses \(J^2U^2<49S^4\) and (1). By (2),
\[
 |UM-3su^2|
 \le 2^{14}w^5/S^2+2^{28}S/U.
\]
For \(U\ge2^{56}\) this is less than \(S/T\), giving
\(UM=3su^2\) by (3). Define the integer
\(V=T(sM-3cu^2)/S\) for all \(U\). Multiplying (4) by \(s\) and
using \(sJ=kS-cu\) gives \(kU=cu^2+(S/T)(hs-V)\).
For \(U\ge2^{56}\), we also have \(UV=-12cT u^3\). These two
relations imply
\[
                      U\mid 3u(hs-V).
 \tag{5}
\]
Indeed the odd part of \(U\) divides \(3u^3\), so multiplying the
relation for \(kU\) by \(3u\) proves that part. Put \(\ell=v_2(s)\).
Since \(cu+sJ=kS\) and \(w<S\), \(v_2(u)\ge\ell\).
Then \(v_2(4Su)>2\ell\), giving \(v_2(U)=2\ell\). The formula for
\(UV\) gives \(v_2(V)\ge\ell\), which proves the power-of-two part.

## A quadratic forced to vanish

Use (3) to remove the large power of two from a denominator. Put
\[
 z=\frac{V}{Ts}=\frac{sM-3cu^2}{sS},\qquad
 F(z)=2^{21}(h/T-z)^2+U^2 z.
\]
Then \(R=2^{31}s^2 F(z)=(hs-V)^2+32U^2Vs\) is an integer.
With \(X=JU/S^2\)
we have \(0<X<7\) and, by (4),
\[
  h/T-z=X+\epsilon,\qquad
  \epsilon=su/S^2+3cu^2/(sS),\qquad
  |\epsilon|<2^{10}w^3/S^3.
\]
The \(2^{21}X^2\) term cancels the \(J^2\) term of (2), leaving
\[
 F(z)=2^{21}\epsilon(2X+\epsilon)
  +U^2\left(\frac{2^{21}k}{S^4}-\frac{3su}{S^2}
            -\frac{cs^3}{2S^3}-\frac{3cu^2}{sS}\right).
\]
Since \(|k|<w^3 S\), the bracket has magnitude below
\((2^{21}+2^{10})w^3/S^3\). Thus \(|F(z)|<2^{40}U^2w^3/S^3\).
If \(U<2^{56}\), then \(|R|<2^{183}w^5/S^3<1\) by (1).
For \(U\ge2^{56}\), (5) implies \(U^2\mid9u^2R\), while
\[
      9u^2 |R|/U^2 < 9\cdot16^2\cdot2^{71}w^9/S^5
                    <2^{83}w^9/S^5<1.
\]
Since \(u\ne0\), both cases force \(F(z)=0\).

Its discriminant \(U^2(U^2-h/8)\) must be a rational square.
Consequently \(4U^2-h/2\) is a rational square with denominator
dividing two, hence an integer square \(d^2\). But \(D=(b-a)/2\)
is a multiple of \(Q\), and the exact product gives
\[
                   (D/Q)^2=(dQ)^2+4cU .
\]
For \(d>0\) this contradicts the spacing of integer squares since
\(0<4U\le260w^2<2Q-1\). If \(d=0\), then \(h=8U^2<H,\ c=1\),
and \(D/Q=2\sqrt U=2QU-4SJ+2s\). Hence
\(s=\sqrt U\bmod 2S\). Both magnitudes are less than \(S\), so
\(s=\sqrt U\) and \(u=0\), already excluded.

## Replay

The replay checks the exponent inequalities with a 21-bit margin
in the final integer bound. It starts from 256 direct modular inverses
at four smaller depths, allowing arbitrary \(h\) to exercise nonzero
terms. Of these, 192 distinguish the sign of \(3cu^2\) in (3).
It also checks 16 quartic pairs and 16 re-indexings with negative
\(u\). A separate 48 synthetic cases check (5) from its modular
hypotheses. These computations check the identities. The inequalities
above exclude all pairs in the added range at prize size.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_offset.py
~~~
