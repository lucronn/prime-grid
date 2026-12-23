# Two cutoffs for Mersenne divisor-pair parity

Let \(p\ge3\) be odd and \(M=2^p-1\). For prime exponents \(p>11\)
the parity criterion below needs bins only through
\(\lfloor(4p-1)/15\rfloor\). With the separate bit
\(C=\tau(M)/2\bmod2\), it needs bins only through
\(\lfloor(2p+3)/11\rfloor\). The second bound works for every odd p.
Both concern the ranges of the required statistics. Computing them
at prize size remains open.

| Prime exponent | All nontrivial pairs, maximum j | With C parity, sufficient j |
|---:|---:|---:|
| 332,192,831 | 88,584,754 | 60,398,696 |
| 334,424,399 | 89,179,839 | 60,804,436 |

[Replay](grid_inspector_mersenne_cutoff.py) · [Current direct schedule](grid_inspector.md)

## Why zero parity in every bin proves primality

Every prime divisor q of M has 2 as a square modulo q, since
\((2^{(p+1)/2})^2=2\bmod q\). Thus \(q=\pm1\bmod8\), and the
same holds for every divisor. Write \(\epsilon(a)=\pm1\) matching
a modulo eight and \(v(a)=\nu_2(a-\epsilon(a))\), with
\(v(1)=\infty\). The signed value \(\epsilon(a)a\) is multiplicative.
Consequently \(v(ab)\ge\min(v(a),v(b))\), with equality at unequal
depths.

Each unordered divisor pair has one member \(d=1\bmod8\) and
the other \(e=-1\bmod8\). Omit \((1,M)\). All remaining members
have depth below \(v(M)=p\), so \(v(d)=v(e)=j\ge3\). Write \(b_j\)
for the parity of the number of pairs at j. Since M is a nonsquare,
\[
       \sum_j b_j=\tau(M)/2-1\pmod2 .
\]
If C is even this sum witnesses compositeness. If C is odd,
there is a unique prime r to an odd exponent, and that exponent
is one modulo four. Write \(M=r s^2\). Take from every pair
the member a with even r valuation, allowing the trivial member
one. The map \(a\mapsto s^2/a\) is an involution on this list
with exactly one fixed member s. When \(s>1\), \(v(s^2)=v(s)+1\).
At every depth up to \(v(s)\) the involution preserves depth.
The omitted one and its partner lie above this range. Thus
\[
             b_j=0\ (j<v(s)),\qquad b_{v(s)}=1.
\]
If \(s=1\), M is prime. This proves the criterion, including the
role of the C bit when shortening the range.

## Bound on every nontrivial pair

Set \(t=2^j,\ d=1+tu,\ e=tv-1\) with u and v positive odd.
The minimum product is \(t^2-1\) and p is odd, so \(p>2j\).
Expanding gives \(u=v\bmod t\), with equality of integers
impossible since \(2^{p-2j}\) is even. Put
\[
 a=\min(u,v),\qquad h=|u-v|/t,\qquad
 \delta=\begin{cases}1&u>v\\-1&u<v.\end{cases}
\]
Then
\[
         2^{p-2j}=a^2+(ta-\delta)h\ge t.
\]
Equality occurs only for \(a=h=1,\ \delta=1\), giving
\(p=3j,\ d=t^2+t+1,\ e=t-1\). In that case the top bin is odd.

Apart from that family and \((p,j)=(11,3)\), we claim
\(15j\le4p\). Suppose \(3j<p<15j/4\). Define
\[
       B=2^{p-3j},\quad z=t/B,\quad
       k=(a^2-\delta h)/t,\quad ah+k=B.
\]
Here h and k are odd. If \(k<0\), then
\(B=a^3+(at-1)|k|\ge t\), impossible. Thus \(1\le k<B\).
We have \(B<z^3\), hence \(B\le z^3/2\). The exponent of z is
\(4j-p\), positive odd. At \(z=2\) the conditions force \(B=4\)
and \((p,j)=(11,3)\), realized by \((d,e)=(89,23)\).
Otherwise \(z\ge8\).

Since \(a^2=kBz+\delta h>B(z-1)\) and \(ah<B\),
\[
 h^2<B/(z-1),\qquad
 h^3/B<\sqrt{B/(z-1)^3}<1.
\]
Also \(kBzh^2=(B-k)^2-\delta h^3<B^2\). Eliminating a gives
the even integer
\[
 L=(k^2-\delta h^3)/B=k(2+zh^2)-B .
\]
It exceeds minus one. It cannot vanish because \(2+zh^2>2\)
is twice an odd integer and cannot divide B. Hence
\[
       2\le L< B/(z^2h^4)+1,\qquad B>z^2h^4.
\]
In particular \(z^2\mid B,\ h^4<z/2,\ L\le z/2\).
The two expressions for L imply
\[
            L^2=\delta h^3(2+zh^2)^2\bmod B .
\]
Writing \(U=L/2\), this yields \(U^2=\delta h^3\bmod z\).
Exact equality here would require \(z^2\mid z h^5(4+zh^2)\),
impossible at \(z\ge8\). Thus \(U^2\ge z-h^3>z/2\).
Since \(U\le L-1<B/(z^2h^4)\le z/(2h^4)\), we obtain
\(h^8<z/2\).

Now reduce the same congruence modulo \(z^2\). Its difference
has absolute value bounded by
\[
          L^2+4h^3(1+zh^2)<z^2 .
\]
Indeed \(L^2\le z^2/4\). For \(h=1\) the other term is
\(4(1+z)<3z^2/4\). For \(h\ge3\) it is less than
\(8zh^5<4z^2/h^3\). The congruence forces
\(L^2=4\delta h^3(1+zh^2)\) exactly, which in the original
congruence implies \(B\mid z^2h^7\). This contradicts \(B>z^2\)
because h is odd. Finally, equality \(15j=4p\) requires p
divisible by 15, establishing the prime-exponent bound.

## The fixed member has smaller depth

Suppose \(M=rs^2,\ r>1,\ s>1,\ j=v(s)\ge3\) and \(t=2^j\).
This bound works even if r is composite. Write
\[
 s=|1+At|,\qquad u=|A|,\qquad r=2bt-1
\]
with A odd and b positive. The form of r follows from
\(s^2=1\bmod2t\) and \(p>j\). Already
\((2t-1)(t-1)^2+1>t^3\), so \(p>3j\) and b is odd.
We prove \(2^p>t^{11/2}/4\), or \(11j<2p+4\).

For \(3\le j\le8\), the replay checks every odd p with
\(2p\le11j-4\) and every possible s through
\(\lfloor\sqrt{M/(2t-1)}\rfloor\) at exactly that depth.
None of the 882 squares divides M. Henceforth \(t\ge512\).

Expanding modulo \(t^2\) shows that \(h=(2b-2A)/t\) is integral.
A second expansion gives
\[
  2^{p-2j}=h+3A^2+t(2A^3+2Ah)+t^2 A^2 h.
\]
Thus \(h=5\bmod8\) and \(k=(h+3A^2)/t\) is integral.
Substitution yields
\[
  2^{p-3j}=k-4A^3+t(2Ak-3A^4)+t^2 A^2 k.                 \tag{1}
\]
For \(p>4j\) this gives \(k=4A^3\bmod t\). For \(p>5j\)
it further implies \((k-4A^3)/t\) is odd.

### Large u relative to h

Suppose \(u\ge |h|t/4\), which includes every negative h since
\(A=b-ht/2\). Then
\[
         M>(7/4)b t^3u^2\ge (7/64)b h^2t^5 .
\]
Here \(2bt-1\ge(15/8)bt\) and \(tu-1\ge(47/48)tu\).
This first gives \(p>4j\) and k even. Using
\(A=b-ht/2\) in k shows that
\[
        (3b^2+h)/t=k+3bh-3h^2t/4
\]
is odd. Therefore \(3b^2+|h|\ge t\).
When \(|h|\ge t/2\), the displayed lower bound on M suffices.
Otherwise \(b>\sqrt t/3\). For positive h use \(h\ge5\)
in the bound. For negative h use \(|h|\ge3\) and the stronger
\(u>|h|t/2\). Both give \(M>t^{11/2}/4\).

### Smaller u

Now \(h\ge5,\ u<ht/4\). The factors of M give
\[
 r=t^2h+2At-1>t^2h/2-1,\qquad
               M>(3/8)t^4 h u^2 .
\]
Thus \(p>4j\), and (1) gives \(k\ge4\).
Since \(hu^2\ge h+3u^2-3\ge4t-3\), also \(p>5j\).
In particular \(|k-4A^3|\ge t\).

If \(h\ge t\), either \(k\ge t/2\), giving
\(hu^2\ge t^2/2-3\), or \(4u^3>t/2\), giving
\(hu^2>t^{5/3}/4\). In both cases the result follows
from the bound on M at \(t\ge512\).
If \(t/4\le h<t\), then \(u^2>t\) by \(k\ge4\), also sufficient.
If \(u\ge ht/64\), use \(h\ge5\) to obtain
\(M>(375/32768)t^6>t^{11/2}/4\).

In the last range \(h<t/4,\ u<ht/64\), we have
\(u^2>5t/4\) and \(M>(24/25)t^4hu^2\), using
\(r>(31/32)t^2h-1\). The two relations for k give
\[
  4Ah+3k=0\bmod t,\qquad
  \frac{3k}{uh}=\frac3{tu}+\frac{9u}{th}<\frac16.
\]
The multiple of t is nonzero by the second inequality.
Hence \(uh>6t/25\), and
\[
          M>(24/25)(6/25)\sqrt{5/4}\,t^{11/2}
             >t^{11/2}/4 .
\]
This completes the fixed-member bound.

## Independent controls

The replay directly enumerated 43 nontrivial pairs over all 20 odd
exponents from 3 through 41. Every prime decision agreed with FLINT.
The three pairs at \(p=15\) give two in bin three and one in bin five,
so early cancellation does occur. The odd-C composite branch was
checked separately on 168 explicit products \(127s^2\), with
\(s=7^a17^b31^c127^{2d}\) and \(3\le v(s)<7\). These have the
needed congruence through depth \(v(s)+1\) and exercise the involution.
The depth cutoff itself uses the exact Mersenne identity.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_cutoff.py
~~~
