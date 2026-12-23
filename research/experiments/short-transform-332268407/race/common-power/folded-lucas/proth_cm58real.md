# Strongly ambiguous real classes and short periods

Write \(S=2^u s,\ n=1+58S^2,\ D=58n,\ t=2S\). For the
[quadratic pool](proth_diffusion_fareypool.md) take
\(u=166\,096\,403,\ s=3073+6i,\ 0\le i<2^{26}\).
Use the ordinary ideal classes of \(\mathcal O=\mathbb Z[\sqrt D]\),
including when this order is nonmaximal.

There are exactly \(2^{\omega(n)}\) classes represented by
conjugation-invariant invertible ideals, where \(\omega(n)\) counts
distinct prime factors. Two classes have regular continued-fraction
period two. Over the full prize pool the extra classes have period
at least ten, with just this possible exception at period six.

* A proper unitary divisor \(p\) of \(n\) belongs to
  \(31,37,59,61,67,127,419,421,1597,3307\), or
* \(p=1+58r^2\) for an integer \(r>0\) with \(S\equiv r\bmod p\).

The second case supplies a simple progression test once \(r\)
is chosen. The period-eight exclusion uses a simultaneous
[integer sieve](proth_cm58real.py) over **all 67,108,864 labels**.
This exclusion eliminates a possible way of recognizing composites.
It eliminates zero labels from the prime search.

## Counting the classes

An ideal is strongly ambiguous here when it equals its conjugate.
A class is strongly ambiguous when it contains such an ideal.
Clear denominators and remove rational content. A primitive integral
ideal has lattice basis \(a,b+\sqrt D\). Indeed, in a basis
\(a,b+c\sqrt D\), closure under multiplication by \(\sqrt D\)
forces \(c\mid a,b\), hence \(c=1\). Closure also implies
\(a\mid D-b^2\) and conjugation invariance gives \(a\mid2b\).
Since \(D\equiv2\bmod4\), we have \(4\nmid a\) and \(b\) is even
when \(a\) is even. Hence \(a\mid b\).

The resulting ideal \(I(a)=(a,\sqrt D)\) is invertible precisely
when \(a\) is a unitary divisor of \(D\), meaning
\(a\mid D,\ \gcd(a,D/a)=1\). In this case \(I(a)^2=a\mathcal O\).
For \(g=\gcd(a,D/a)>1\), the multiplier \(\sqrt D/g\) stabilizes
the ideal and lies outside \(\mathcal O\), precluding invertibility.
For unitary divisors the ideal product is
\(I(a)I(b)=c I(ab/c^2)\), with \(c=\gcd(a,b)\).

By the [period-two expansion](proth_diffusion_fareyunitprobe.md)
\(\sqrt D=[58S;\overline{2S,116S}]\), the fundamental unit
of this order is \(\eta=2n-1+t\sqrt D\) and all units have norm
one. This is the usual continued-fraction solution of Pell's
equation in integer coordinates.

Exactly \(I(1),I(58),I(n),I(D)\) are principal. Indeed,
if \(I(a)=(\alpha)\), then \(\alpha^2/a\) is a totally positive
unit \(\eta^j\). For even \(j\) a generator
\(\beta=\alpha\eta^{-j/2}=ax+y\sqrt D\) satisfies \(\beta^2=a\).
The cross term vanishes, giving \(a=1\) or \(a=D\).
For odd \(j\) multiply by \(I(58)=(58S+\sqrt D)\) and remove the
rational common factor in the product formula. The identity
\((58S+\sqrt D)^2=58\eta\) reduces this to the even case.
Conversely \(I(D)=(\sqrt D)\) and the product formula gives
\(I(n)\) as well.

Thus the \(2^{2+\omega(n)}\) unitary divisors of \(D\) give
\(2^{\omega(n)}\) distinct ordinary classes of this kind.
At prize size half that count is odd exactly for primes.
Indeed \(n\equiv17\bmod24\) is nonsquare. If \(n=q^e\) for a
prime \(q\) and odd \(e>1\), then the geometric sum in
\((q^e-1)/(q-1)\) is odd. This would force
\(2^{2u+1}\mid q-1\), whereas \(q<\sqrt n<2^{2u+1}\).
Counting all strongly ambiguous classes still requires a way to
account for the unknown unitary divisors.

## Explicit periods from the Euclidean algorithm

Represent each class by \(I(mp)\), where \(p\) runs through the
unitary divisors of \(n\) below \(\sqrt n\), including 1, and
\(m\in\{1,2\}\). Put \(k=58/m,\ q=n/p\).
The other three equivalent divisors of \(D\) are \(kp,mq,kq\).
Lattice bases give the quadratic irrational \(\sqrt D/(mp)\).
Changes of basis act by integral fractional linear transformations
of determinant \(\pm1\), so the ordinary ideal class corresponds
to the periodic digit word up to rotation by the continued-fraction
tail equivalence theorem.

For \(p=1\) the period is \((2kS,2mS)\). For \(p>1\) use the
following table, where equality \(p=mS\) is impossible since
\(\gcd(n,58S)=1\).

| Condition | \(x\) | \(P\) | \(Q\) | \(\delta\) |
|---|---:|---:|---:|---:|
| \(p<mS\) | \(p\) | \(kS\) | \(mS\) | \(1\) |
| \(p>mS\) | \(mS\) | \(q\) | \(p\) | \(-1\) |

Divide \(P=(a/2)x+z,\ Q=(d/2)x+y\) with \(0<y,z<x\).
Both \(a,d\) are positive even integers. The table gives
\(yz\equiv-\delta\bmod x\). Write
\[
 A=\begin{pmatrix}x&y\\ z&(yz+\delta)/x\end{pmatrix},
 \qquad T(b)=\begin{pmatrix}b&1\\1&0\end{pmatrix}.
\]
The ordinary rational continued fraction of \(x/y\), choosing the
terminal expansion with length \(\ell\) such that
\((-1)^\ell=\delta\), gives \(A^t\) as a product of digit matrices.
The top right entry is uniquely fixed by the determinant and
\(0<z<x\). Let \(W\) be the reversed list of those digits, giving
the matrix \(A\).

The exact period is \((a,W,d,\mathrm{reverse}(W))\). Indeed the
matrix \(M=T(a)A T(d)A^t\) satisfies
\[
 M_{21}=2xQ=t mp,\quad M_{11}-M_{22}=aM_{21},\quad
 \mathrm{tr}(M)=4PQ+2\delta=4n-2,\quad\det(M)=1.
\]
It fixes \(a/2+\sqrt D/(mp)\), with eigenvalue \(\eta\). Since
the shift is integral this is the desired cycle. A shorter
repeated word would give a smaller unit \(>1\) in the multiplier
ring of \(I(mp)\), which equals \(\mathcal O\) by invertibility.
The same verification with \(A=I\) gives the case \(p=1\).

Consequently the length is \(2+2\ell\). The two rows with
\(p>1\) give lengths \(2\bmod4\) and \(0\bmod4\), respectively.
For period four the second row would have \(A=T(x)\),
so \(p=i x+1,\ q=j x+1\) with \(i,j\ge1\). This gives
\(i+j=(58/m-ijm)S\ge S\), yet \(ij<58/m^2\) implies
\(i+j\le58\).

## Period six

Here \(p<mS,\ A=T(b)T(c)\), so \(p=bc+1,\ y=b,\ z=c\).
Writing \(K=k,\ L=m\), one has \(Kb-Lc=jp\) for some integer
\(j\) since \(b\equiv LS,\ c\equiv KS\bmod p\).
Exchange \(K,L\) and \(b,c\) together if needed to make \(j\ge0\).

When \(j=0\), coprimality gives \(b=Lr,\ c=Kr\).
Thus \(p=1+58r^2,\ S\equiv r\bmod p\). Conversely if this \(p\)
is a proper unitary divisor of \(n\) and the congruence holds,
then \(S=r+ph\) with \(h\ge1\). Both scales produce period six,
since \(mr,kr<p\) and \(p=1+(mr)(kr)\).

When \(j>0\),
\[
 b=\frac{cL+j}{K-jc},\qquad 1\le c<K,\quad 1\le j\le(K-1)/c.
\]
Enumeration over \(K\mid58\) gives 15 integral choices and the ten
distinct possible divisors listed above.

## Period eight

Here \(p>mS,\ x=mS,\ A=T(b)T(c)T(d')\). For brevity write
\(d=d'\) in this section only. Then
\[
 x=bcd+b+d,\qquad y=bc+1,\qquad z=cd+1,\qquad yz=1+cx.
\]
Put \(p=ix+y,\ q=jx+z,\ v=116/m^2,\ h=v-2ij\).
Since \(pq=1+vx^2/2\), we have
\(hx=2iz+2jy+2c\), so \(1\le h\le114\).
For \(B=hb-2i,\ E=hd-2j\) substitution yields
\[
                  c(BE-2v)=-h(B+E).                         \tag{1}
\]

If both are positive then \(BE<2v\le232\) and
\(c\le h(B+E)<54\,000\). Both negative is impossible since
\(BE<4ij<2v\). In the mixed case assume \(B>0>E\) by exchange.
Then \(h>c|E|\) and
\(B=(2vc+h|E|)/(h-c|E|)<40\,000\).
In these cases \(b,d<41\,000,\ c<54\,000\), hence
\(x<10^{14}\), impossible in the prize pool.

In the remaining case exchange ends if needed to set \(E=0\).
Then \(hd=2j,\ v=h(id+1),\ hb=2i+2(id+1)c\). Inserting this
in \(hx=h(bcd+b+d)\) and completing the square gives
\[
 \big(2d(id+1)c+2id+1\big)^2=1+2vd(x-d)=1+232r(S-r),
 \qquad r=d/m.
\]
The finite constraints \(2ij<v,\ d=2j/(v-2ij)\) give only the
nine integral offsets below. For each offset the replay initializes
one bit per label. For each prime \(l\ge5\) it intersects this mask
with the periodic set of indices where \(1+232r(S-r)\) belongs
to the squares modulo \(l\), including zero. A period of \(l\)
bits repeated eight times packs into \(l\) bytes. Every final
mask is empty.

| \(r\) | 1 | 2 | 3 | 4 | 7 | 14 | 19 | 28 | 57 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Last prime used | 131 | 137 | 113 | 127 | 127 | 127 | 127 | 127 | 131 |

The same sieve also rules out nine quotients in the period-six
progression. Indeed \(S=r+h(1+58r^2)\) implies
\(1+232h(S-h)=(116hr+1)^2\), so \(h\) cannot be any of
the nine offsets.

## Controls and cost

The replay factors 680 smaller labels with \(3\le u\le10\),
odd \(1\le s<256\) prime to three. They include 184 primes,
496 composites and eight labels with repeated prime factors.
For each unitary divisor of \(D\), direct integer continued-fraction
iteration of the quadratic irrational through the first repeated
state agreed with the rational Euclidean construction. All 12,624
comparisons matched. The 3,156 cycles included 1,360 of period
two, 181 of period six and 11 of period eight. Seven of the last
11 followed the square relation, and the other four fell in
the bounded case.

For example \(S=25\,600=25\,579+21\) has the unitary divisor
\(25\,579=1+58\cdot21^2\). At \(m=1\) its period is
\((116,21,1218,2,1218,21)\). At \(S=8,\ p=47,\ m=1\) the
period is \((18,1,6,1,10,1,6,1)\).

The single-thread nice-19 M4 replay used 0.16984 CPU seconds for
controls and 2.73798 for the full mask sieve, 4.17 seconds elapsed,
with 55,050,240 peak resident bytes. Exploratory checks were
additional. GPU and Colab use was zero. No discovery speedup was
measured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58real.py
~~~
