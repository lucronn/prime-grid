# Recovering a Gaussian coordinate pair from mixed precision

For an odd \(n\equiv1\bmod8\), consider integer points
\[
                A^2+B^2=n,\qquad A\text{ odd},\quad 4\mid B.
\]
Every representation has this form after choosing the order of the
coordinates. Supply \(b\) low bits of \(B\) and a nonzero rational
direction \(d\) whose unit vector is within Euclidean distance
\(2^{-c}\) of \((A,B)/\sqrt n\). An angular error of at most \(2^{-c}\)
radians suffices. Take \(b=0\) for no low bits, otherwise \(b\ge3\).
Take \(c=0\) for no direction.

One two-dimensional lattice reduction and at most one perfect-square
test per sign of an odd residue recover **all** compatible points under
the following sufficient precision bounds. With no low bits there is
just one reduction. The last column uses \(n<2^{332192839}\).

| Information | Sufficient inequality | Sufficient bits |
|---|---:|---:|
| Low bits only | \(2^{3b}>16n\) | \(b=110730948\) |
| Direction only | \(2^{3c}>18n\) | \(c=110730948\) |
| Both | \(2^{3(b+c)}>36n\) | \(b+c=110730949\) |

For example, 55,365,475 low bits and 55,365,474 direction bits
meet the mixed bound. A primitive point gives \(A/B\bmod n\) with
square \(-1\). A nonunit \(B\) can instead expose a divisor.
For a prime in the [Proth block](proth_oriented.md), a primitive
point exists. The calculation assumes the specified information about
that point. Finding it cheaply remains open, as does the runtime of a
reduction at the target size. The [integer replay](proth_arc.py) uses
known points to generate partial information.

## The residue of a dot product

Let \(L=2^b,\ M=L/2\) for \(b\ge3\), and \(L=M=1\) for \(b=0\).
Write \(K=LM\). For positive \(b\) the supplied \(B_0=B\bmod L\)
fixes \(B^2\bmod 2L\). Thus \(A^2\equiv n-B_0^2\bmod 2L\)
determines \(A\bmod L\) up to sign. Indeed two odd square roots have
a sum and difference of which one has 2-adic valuation exactly one,
so the other vanishes modulo \(L\).

For a chosen lift \(A_0\bmod L\), expand the squared distance from
\((A_0,B_0)\) to \((A,B)\) to obtain
\[
 A_0 A+B_0 B\equiv \frac{n+A_0^2+B_0^2}{2}\pmod K.
\]
Use the lattice
\[
 \Lambda=\{(u,w)\in\mathbb Z^2:\ w\equiv u B_0 A_0^{-1}\pmod M\},
\]
of determinant \(M\). For any of its vectors let
\(\lambda=uA_0^{-1}\bmod M\). The dot product \(H=uA+wB\) satisfies
\[
 H\equiv\lambda\frac{n+A_0^2+B_0^2}{2}
        +(u-\lambda A_0)A_0+(w-\lambda B_0)B_0\pmod K.
\]
Both parenthesized coefficients are multiples of \(M\), which
justifies using the low residues in the last two terms.
When \(b=0\), use simply \(\mathbb Z^2\) and the vacuous congruence
modulo one.

The replay obtains both the root and inverse from one iteration
scheme. For \(t=n-B_0^2\equiv1\bmod8\), start at \(y=1\) and
replace \(y\) by \(y(3-ty^2)/2\). The error \(E=1-ty^2\) becomes
\(E^2(3+E)/4\), so a solution modulo \(2^{s+1}\) lifts to one
modulo \(2^{2s}\). Keeping the iterate modulo \(2^{2s-1}\)
preserves that square. At the end \(A_0=\pm ty\bmod L\) with
inverse \(\pm y\) of the corresponding sign.

## Choosing a direction for the dot product

With no real direction, take a shortest nonzero lattice vector.
Its length is at most \(\sqrt{2M}\) by Minkowski's theorem applied
to a square. Thus \(|H|\le\sqrt{2nM}<K/2\) if \(L^2M>8n\),
the first row of the table.

Otherwise put \(\delta=2^{-c}\). Let \(s,t\) denote the components
of \((u,w)\) along the supplied unit vector and its perpendicular.
Take a shortest nonzero vector in the metric
\(s^2+\delta^{-2}t^2\). The transformed lattice has determinant
\(M/\delta\), giving
\[
 s^2+\delta^{-2}t^2\le 2M/\delta.
\]
Indeed a centered square of half-width just over \(\sqrt{M/\delta}\)
contains a nonzero vector, and discreteness allows the endpoint.
For \(d=(p,q)\) one can clear the direction's denominators and
minimize \((pu+qw)^2+2^{2c}(pw-qu)^2\) using integer Gauss
reduction. Its reduced first vector is shortest: when the second
vector is at least as long and its projection on the first is at
most half the first length in magnitude, adding a multiple of the
first cannot shorten the second. A combination with at least two
copies of the second already exceeds the first in the perpendicular
component.

The chord bound places the normalized true point within
\(\delta^2/2\) of one in the normal coordinate and within
\(\delta\) of zero in the tangent coordinate. Therefore
\[
 |H-\sqrt n\,s|
 \le\sqrt n\left(\tfrac12\delta^2|s|+\delta|t|\right)
 \le \tfrac32\sqrt{2nM}\,\delta^{3/2}.
\]
This is strictly less than \(K/2\) when
\(L^2M\,2^{3c}>18n\), giving both remaining rows. The nearest
lift of the known residue is unique. Orient the vector to make
\(s\ge0\), then compare \(\sqrt n\,s\) with the midpoint of the
two bracketing lifts using integer squares.

Finally, with \(D=u^2+w^2>0\), test whether
\[
 Z^2=Dn-H^2
\]
is a nonnegative square. For each sign try
\[
 (A,B)=((uH-wZ)/D,\ (wH+uZ)/D).
\]
Check integrality, the supplied low bits and direction, and the norm.
These checks return the exact set of compatible points, including
an empty set on inconsistent input.

## A limitation of the natural real approximation

For \(n=1+vT^2\) with nonsquare \(v\), suppose
\(a^2+b'^2=vD^2\) for integers \(a,b'\) and \(1\le D\le2T\).
The point \(T(a,b')/D\) lies on the circle of squared radius \(n-1\).
Every exact point on the desired circle obeys
\[
 \left\|(A,B)-T(a,b')/D\right\|^2\ge1+2T/D .
\]
Indeed the integer \(aA+b'B\) is at most \(vDT\) since
\((vDT+1)^2>vD^2n\). Equality would force
\((aB-b'A)^2=vD^2\), impossible. Substituting the resulting bound
\(vDT-1\) into the squared distance proves the claim. In particular
an integer representation of \(v\) gives a point on the nearby
circle that cannot be corrected by rounding a few units.

## Integer controls

For all 416 inputs \(n\equiv17\bmod24\) below 10,000, direct
enumeration supplied the signed circle points. For low bits alone
the replay tested every possible residue divisible by four at the
stated threshold. All 5,934 returned sets agreed. It also compared
1,728 direction-only and 1,728 mixed sets against enumeration, the
latter using three low bits. Directions came from rounding both
components of \(2^{c+1}(A,B)/\sqrt n\) to integers. Normalization
changes the unit vector by at most \(\sqrt2/2^{c+1}<2^{-c}\).

For larger controls take \(n=1+25(1+6j)2^m\). A base-three Proth
proof and Cornacchia reduction supplied one point for each prime.
At the smallest total precision satisfying the mixed inequality the
replay checked every split with \(b\ge3,\ c\ge1\), recovering the
original point in all 353 cases. All midpoint and chord comparisons
used integers.

| \(m\) | \(j\) | Modulus bits | \(b+c\) | Splits |
|---:|---:|---:|---:|---:|
| 16 | 1 | 24 | 10 | 7 |
| 32 | 1 | 40 | 15 | 12 |
| 64 | 22 | 76 | 27 | 24 |
| 128 | 42 | 141 | 49 | 46 |
| 256 | 38 | 269 | 92 | 89 |
| 512 | 331 | 528 | 178 | 175 |

    rtk proxy nice -n 19 python3 -B proth_arc.py
