# Entire rows at the prize exponent from a rational point on the unit circle

The [shared sweep](proth_diffusion_pascalstrips.md) uses a residue
\(s\) up to sign. For more than \(2^{55365468}\) distinct rows,
every point in the row has a multiplier of the form \(h=2u^2\).
This excludes all 4,798,585 eligible labels at once from these
rows. The full sweep has \(2^{110730943}+1\) rows. The fraction
covered by this family is less than \(2^{-55365471}\).

I evaluated **20,868** of the rows at the full exponent.
They add **23,118** individual points on 5,813 labels at eight
low valuations of the even coordinate. Their parity changes both
opening queries. Each query still has unknown contributions.
[Replay](proth_diffusion_pascalrays.py) · [Earlier high part](proth_diffusion_pascal.md)

## When a whole row lies on a single tangent

Put \(m=332192807\), \(L=2^{110730944}\),
\(N=1+h2^m,\ h=2+3t,\ 0\le t<2^{26}\).
Take coprime positive \(p,q\) with \(q\) odd and set
\[
 s=p/q\bmod L,\quad g=q^2+4p^2,\quad A=q^2-4p^2,\quad B=4pq .
\]
Suppose \(g\le2^{55365473}\). We have \(A^2+B^2=g^2\).
For the orientation of the row at \(s\), every point satisfies
\[
 X^2+Y^2=N,\qquad X=A/g\bmod 8L,\quad Y=B/g\bmod 4L.
\]
These residue conditions follow from \(X=1+8a,\ Y=4b\) and
the parametrization of \(a,b\) in the sweep. In particular
\[
 16L^2\mid (gX-A)^2+(gY-B)^2
              =g^2(N+1)-2g(AX+BY).
\]
Since \(16L^2\mid N-1\) and \(g\) is odd,
\(AX+BY=g\bmod 8L^2\). By Cauchy–Schwarz,
\[
 |AX+BY-g|\le g(\sqrt N+1)<2^{55365473+166096418}=8L^2 .
\]
Thus \(AX+BY=g\) over the integers. This is the tangent at
\((A/g,B/g)\) on the unit circle.

Put \(V=(AY-BX)/g\). Its square is \(N-1\), so \(V\) is integral.
Since \(m\) is odd, the only possibilities are
\[
    V=2^{166096404}u,\qquad h=2u^2,\qquad
    1\le |u|\le10033,\qquad 3\nmid u.
\]
Conversely
\[
           X=(A-BV)/g,\qquad Y=(B+AV)/g
\]
give the point exactly when \(BV=A\bmod g\).
Indeed \(\gcd(B,g)=1\) and \(A^2+B^2=g^2\) give integrality of
both coordinates from this one condition. The high power in \(V\)
ensures the original row congruences. The computation uses only
\(2^{166096404}\bmod g\) to find one progression of signed \(u\).
Flipping \(s\) and \(u\) together flips \(Y\). Using the positive
rational representative and both signs of \(u\) counts each
positive-even-coordinate pair once. The two self-opposite residues
are absent in this range.

In these rows \(v_2(Y)=2+v_2(p)\), since the second numerator is
\(4pq+AV\) and \(p\le\sqrt g/2\). Hence these points are disjoint
from the earlier high-valuation part. All 6,689 possible square
labels lie outside the [eligible archive](proth_diffusion_sections.md).
They can still contribute to the unmasked queries.

## How many rows this eliminates for the eligible labels

Distinct reduced fractions in the stated range give distinct
residues up to sign. Indeed \(pq'+p'q\le\sqrt{gg'}/2<L\) by
Cauchy–Schwarz, so congruence would imply equality of fractions
or a vanishing positive sum. Also \(p\le 2^{55365473/2-1}\)
and \(q\le2^{55365473/2}\), giving at most \(2^{55365472}\) rows.

For the lower bound let \(K=2^{27682735}\) and take
\(1\le p,q\le K,\ q\) odd. Then \(g\le5K^2<2^{55365473}\).
There are \(K^2/2\) choices before enforcing coprimality. The
number sharing an odd divisor greater than one is at most
\[
 K^2\sum_{d\ge3,\ d\ {\rm odd}}1/d^2
 <K^2\sum_{d\ge3,\ d\ {\rm odd}}\frac1{d^2-1}=K^2/4
\]
by telescoping. This leaves more than \(2^{55365468}\) rows.
The argument classifies their possible labels implicitly. Summing
all their square-label contributions would require further work.

## Actual partial answers

Restricting to \(g\le2^{17}\) gave 6,942 occupied rows of 20,868.
The count by \(v_2(Y)\) was as follows.

| Valuation | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Points | 13,007 | 5,796 | 2,539 | 1,064 | 441 | 179 | 74 | 18 |

The direct address differences and the 65 summary words agreed on
all 191 answers for this contribution. Combining point families by
XOR gives the following partial totals.

| Contribution | Odd labels | Odd probes | Opening at 36,350,633 | Opening at 61,516,457 |
|---|---:|---:|---:|---:|
| \(v_2(Y)\ge83048204\) | 6,665 | 84 | 0 | 1 |
| Rational rows through \(2^{17}\) | 4,198 | 110 | 1 | 1 |
| Combined | 2,503 | 100 | 1 | 0 |

The opening bits reversing illustrates why a partial parity cannot
be fed to the decoder as a completed answer. All 83,048,202 lower
valuation levels still have unexamined positions. There is no
new candidate selection from these partial answers.

At \(m=37,41,47\) and 64 labels, the independent check enumerated
each possible even coordinate in the row and lifted the unique
odd coordinate by the original norm equation. It used the largest
\(g\) allowed by \(g(\lfloor\sqrt{N_{\max}}\rfloor+1)<8L^2\).
All 261 complete rows agreed, including 44 signed points.
