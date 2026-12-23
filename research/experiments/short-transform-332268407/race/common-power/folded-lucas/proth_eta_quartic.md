# A family of complete residue classes at prize size

The [line calculation](proth_eta_strips.md) works with the smaller
factor modulo \(B=2^{110730945}\). For a particular collection
of \(2^{13841373}\) such classes, the full answer consists of only
**47 pairs**. One of these resolves a previously open special case.
With \(Q=2^{83048202}\) and \(v=65Q\),
\[
 1+142805000\cdot2^{332192807}=(2v^2-2v+1)(2v^2+2v+1).
\]
This is the Sophie Germain identity. The [replay](proth_eta_quartic.py)
verifies the polynomial product over the integers, the trial bitmap
and the digit lengths using interval arithmetic. At label 47,601,666
the input has 100,000,008 digits and each factor has 50,000,004.

Across the 67,108,864 labels the count is now **61,678,775 proven
composites**, 483 unresolved square cases and 5,429,606 eligible
labels. The resolved label was already outside the selection mask.
The stronger statement here is exhaustiveness across the stated
classes, including inputs with no known factors.

## The exact set of pairs

Use \(m=332192807,\ W=2^m,\ H=3\cdot2^{26},\ r=(m+1)/4,\ Q=2^r\).
Write \(S=2^{27682741}\), so \(B=4QS,\ Q=S^3/2^{21},\ W=Q^4/2\).
Consider \(H<a<b,\ ab=1+Wh,\ 0<h<H,\ h=2\bmod3\).
Choose
\[
 c\in\{-1,1\},\qquad 0<|s|\le 2^{13841371}=\sqrt{2S},\qquad
                  a=c-2sQ\bmod B .
\]
The classes are all distinct, by first reducing modulo \(Q\) and
then comparing \(s\bmod 2S\). The only pairs are
\[
 c=1,\quad 1\le s\le70,\quad 3\nmid s,\quad h=8s^4,\quad
 a=1+2s^2Q^2-2sQ,\quad b=1+2s^2Q^2+2sQ .
\]
Conversely each displayed pair qualifies by direct multiplication.
The resulting 32-byte contribution in the [tail format](proth_eta_histogram.md)
is

~~~text
c4b9178800142612000004414470c41948980030148000094400000001080421
~~~

The parity is for these classes alone. There can be other pairs
at the same labels. Each displayed pair is coprime since its
difference is \(4sQ\) and each factor is 1 modulo \(sQ\).
Neither factor is a square. A square root would be
\(\pm1\bmod Q\) since the square is \(1\bmod2Q\). Writing that
root as \(dQ\pm1\), the size gives \(d<102\) and comparison forces
\(d^2=2s^2\), impossible. Each factor therefore contributes at
least one prime with odd valuation, so the complete count
\(\tau(ab)/2\) is even.

## Two congruences

As \(Q^2\) is a multiple of \(B\), the inverse of \(c-2sQ\) is
\(c+2sQ\bmod B\). Write
\[
 a=c+Q(4SJ-2s),\qquad b=c+Q(4Sy+2s)
\]
with \(J,y\ge0\). If \(J=0\), reducing \(2+hQ^4\) modulo \(a\)
after multiplying by \((2s)^4\) gives \(a\mid h+32s^4\), which
is positive and smaller than \(a\). Thus \(J\ge1\). Also
\(J<8192 Q/S<Q/100\) by \(a<2^{14}Q^2\).

Set \(K=Qs^2/S\le2Q\). Dividing \(ab-1\) by \(B\) gives
\[
 c(J+y)+4QSJy+2sQ(J-y)-K=0\bmod 4QS.
\]
First \(2S\mid J+y\), so \(J-y\) can be replaced by \(2J\bmod 2S\).
Consequently there are integers \(u,k\) with
\[
                 J+y=cK+4Qu,\qquad cu+sJ=kS .                    \tag{1}
\]
The first equation implies \(u\ge0\). Put \(A=4SJ-2s,\ C=4cs^2+16Su\).
Now \(b=c-QA+Q^2 C\), giving the exact relation
\[
        16S^2(k-J^2)+QAC=hQ^2/2 .                                \tag{2}
\]
Since \(8\mid AC\) and \(Q=S^3/2^{21}\), this implies
\(J^2=k\bmod S/2^{22}\). In particular \(u^2=ks^2\bmod S/2^{22}\).
Expanding \(AC\) in (2) gives the integer
\[
 M=\frac{hS}{2^{26}}-4Ju-cks
    =-\frac{3su}{S}-\frac{cs^3}{2S^2}+\frac{2^{21}(k-J^2)}{S^3}.
                                                                    \tag{3}
\]
Equation (1) and \(J^2=k\bmod S/2^{22}\) give
\(M=3cks\bmod S/2^{26}\).

## Excluding positive u

Suppose \(u>0\). Then \(y>1.99Qu\), and both
\(a>3.99QSJ,\ b>3.99QSy\). Since \(ab<3\cdot2^{25}Q^4\),
\[
 Ju<\frac{48}{3.99^2\cdot1.99}S<1.6S,\qquad
 |k|<1.6(1+|s|).
\]
If \(u\ge32\) or \(s^2\le S/16\), then \(y>3.92Qu\) and \(Ju<0.8S\).

If \(M=0\), multiplying (3) by \(S\) yields
\(3|s|u<|s|+2^{23}\), hence \(|s|u<2^{22}\).
The congruence \(u^2=ks^2\bmod S/2^{22}\) must hold as an
integer equality because \(|k|<2^{24}\). This forces \(k\ge1\)
and \(u\ge |s|\). Then \(Ju\ge J|s|\ge S-u>0.8S\), contradicting
the stronger product bound for small \(s\).

If \(M\ne0\), the last two terms of (3) have combined magnitude
below \(1/4\). Thus \(|s|u>S/4\), giving \(u\ge32\) and \(Ju<0.8S\).
For \(k=0\) we would have \(u=|s|J\) and \(J^2\ge S/2^{22}\),
hence \(|s|<2^{22}\) and \(|s|u=|s|^2J<2^{33}\sqrt S<S/4\).
For \(k\ne0\), \(J|s|\ge S-u>0.2S\), so \(u<4|s|\).
Also \(J<3.2|s|\). Thus \(|k|<7,\ |M|<25\) by (1) and (3).
The congruence \(M=3cks\bmod S/2^{26}\) now forces equality.
This gives \(|s|\le8\), contrary to \(u\ge32,\ u<4|s|\).

## The surviving case

At \(u=0\), (1) forces \(c=1\) and
\((a+b)/2=1+2s^2Q^2\). Thus \(D=(b-a)/2>0\) satisfies
\[
                 D^2=(2sQ)^2\bmod W,\qquad D<1+2s^2Q^2 .
\]
Write \(z=2|s|Q,\ v=\nu_2(z)\). Since \(2v<m\), also
\(\nu_2(D)=v\), and one of \(D\pm z\) is divisible by
\(2^{m-v-1}\). This exceeds \(D+z\) by \(s^2\le2S\) and
\(Q=S^3/2^{21}\). Hence \(D=z\). Substitution gives
\(S(y-J)=|s|-s\), forcing \(s>0\). The range and residue of \(h\)
give exactly the 47 pairs stated above.

## Checks and scale

Run the [line replay](proth_eta_strips.py) for 560 whole classes
at scaled exponents. The command below checks the actual constants,
800 exact product identities, 36 additional boundary classes at
\(m=1199\), and the full-size residue contribution by modular
powering modulo \(3q\) for each of the twelve row moduli.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_quartic.py
~~~

These classes occupy only \(2^{-96889571}\) of the odd low parts.
The exclusion does not put the full large-factor sum within reach.
