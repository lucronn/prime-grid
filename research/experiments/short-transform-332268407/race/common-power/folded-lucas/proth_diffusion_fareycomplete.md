# Completing the eight inequalities and folding four rays

The [eight tests on differences of squares](proth_diffusion_fareywedges.md)
for \(h=83\,048\,201\) can each be evaluated on either side of
the strict inequality, keeping the residue test. For the first seven,
this holds separately at every valuation \(0\le t\le\lfloor h/2\rfloor\).
For the eighth it holds even after selecting any one of the 16
opposite residue pairs of \(A,v\bmod64\).

There is a stronger local rule. On **every quartet** of slopes
defined below, the uncut contribution for each test is one at
\(u_0=5\bmod8\) and zero at \(u_0=1\bmod8\). Thus either side
can be used with a known correction, independently on each quartet.
One 768-state table removes the edge traversal after two projections.
Finding the relevant triangles for all the slopes together remains
open. [Exact replay](proth_diffusion_fareycomplete.py)

## What happens upon removing the sign

For the ordinary seven tests write \((U,W)\) for a pair in the
[original list](proth_diffusion_fareywedges.md), \(m=4^t A\),
\(i=2^t j\) and \(k=h-t\). The eighth uses \(k=h+2\). In both
cases use
\[
               j^2+Av=4^k,\qquad j,A,v>0\text{ odd}.
\]
The selected sides are \(v>\alpha A\) with
\(\alpha=4^{t+1}W/U\) and \(\alpha=5\) respectively.
For the ordinary tests the uncut mark is
\(Uv-4^{t+1}WA\equiv\pm1\bmod32\).
At \(k\ge2\), \(Av\equiv-1\bmod8\) implies
\(A\equiv-v\bmod8\). Thus the mark becomes \(rv\equiv\pm1\bmod32\),
where \(r=U+4W,\ U+16,\ U\) at \(t=0,1,\ge2\), respectively.

In the binary power-series field put
\[
 T=\Delta(q)=\sum_{j>0\ {\rm odd}}q^{j^2},\qquad
 Y_{s,a}=\sum_{n\equiv a\bmod 2^s,\ n\in\mathbb Z}q^{n^2}.
\]
Use the [theta and Lambert roots](proth_diffusion_scalar.md)
\(A_{2,a}=1,\ A_{s,a}^2+A_{s-1,a}A_{s,a}=T^{2^{s-2}-1}\)
at odd offsets \(a\), identifying opposite offsets at each level.
The order of \(A_{s,a}\) in \(T\) is \((|a|_s-1)/2\) for the
least absolute residue magnitude \(|a|_s\). Then
\[
 Y_{s,a}=T\prod_{\ell=3}^s (A_{\ell,a}/A_{\ell-1,a})^{2^\ell},
 \qquad
 \sum_{A,v>0\ {\rm odd},\ v\equiv\pm a\bmod32}q^{Av}
           =T A_{5,a}^2 .
\]
The ordinary uncut counts therefore come from \(T^2 A_{5,a}^2\),
\(a=r^{-1}\bmod32\). For every such \(a\) **the ninth even
section vanishes**, so every coefficient at \(4^k\) for \(k\ge5\)
is zero. This includes all valuations permitted by the original
inequality at the target. If instead summing over every possible
valuation in the uncut count, four additional layers can contribute.
At \(k=1,2,3,4\) the masks in order of the eight absolute odd
classes of \(v\) are 03, 8e, c3 and ff. At the target \(t=h-k\ge2\),
the four choices \(U=1\) each have combined parity one, and
\(U=3,5,7\) give one, zero and one respectively. Their XOR is zero.

## The extra seed as sixteen bilateral sums

Here the uncut test is \(v-5A\equiv\pm2\bmod64\). For the sign
\(+2\), the necessary product residue \(Av\equiv-1\bmod8\)
forces \(A\equiv1\bmod4\). The opposite sign is obtained by
simultaneous negation of the two residue classes. For
\(a=1,5,\ldots,61\) let \(b\) be the positive residue of \(5a+2\)
modulo 64. Use \(F_{a,b}\) for the sum of \(q^{Av}\) over positive
\(A,v\) with \((A,v)\equiv\pm(a,b)\bmod64\).

Kronecker's double Lambert identity gives, in characteristic two,
\[
 F_{a,b}=\sum_{n\in\mathbb Z}
 \frac{q^{(a+64n)b}}{1+q^{(a+64n)64}}
 =q^{ab}E(Q)^3
      \frac{\theta(q^{64(a+b)};Q)}
           {\theta(q^{64a};Q)\theta(q^{64b};Q)},
 \quad Q=q^{4096}.
\]
Here \(E(Q)=\prod_{j>0}(1+Q^j)\) and
\(\theta(z;Q)=\sum_{n\in\mathbb Z}Q^{n(n-1)/2}z^n\).
For the first equality expand the negative \(n\) denominators
in inverse powers. For the second one can first work over the
complex numbers with minus signs in both products and the signed
Jacobi theta, then reduce the integral coefficients modulo two.
Indeed in the variable \(x=q^{64a}\), with \(y=q^{64b}\) and
\(|Q|<|y|<1\), the two expressions after removal of \(q^{ab}\)
are \(\sum_n y^n/(1-xQ^n)\) and
\(E(Q)^3\theta(xy)/(\theta(x)\theta(y))\) in that convention.
Both multiply by \(y^{-1}\) under \(x\mapsto Qx\), have the
same principal part at one by Jacobi's triple product and have
no further poles except its translates. The difference is
holomorphic on the punctured plane. Its Laurent coefficients
vanish since \(Q^n\ne y^{-1}\) for all integers \(n\).

Complete the square using
\(\theta(q^{64x};Q)^2=q^{-(x-32)^2}Y_{6,x-32}\)
and \(E(Q)^6=(T/q)^{1024}\) by Jacobi's cube identity. The
ordinary powers of \(q\) cancel, giving
\[
              F_{a,b}^2=T^{1024}
       \frac{Y_{6,a+b-32}}{Y_{6,a-32}Y_{6,b-32}} .
\]
Write \(c=(a+b-32)/8\) and
\(D(x)=A_{3,x}^4 A_{4,x}^8 A_{5,x}^{16} A_{6,x}^{-32}\).
Consequently the series for this pair including the odd square is
\[
          TF_{a,b}=T^{512}D(a-32)D(b-32)\,\Gamma(c).
\]
The factor \(\Gamma=Y_{6,8c}^{1/2}\) equals
\(T^{32} A_{3,c}^{256}\) for odd \(c\), \(T^{128}\) for
\(c=2\bmod4\), zero for \(c=4\bmod8\), and one for \(8\mid c\).
These cases follow by dividing the summation variable by eight
and pairing opposite integers.

As in the [previous symbolic section calculation](proth_diffusion_trunc.md),
even sections commute with the substitution \(T=\Delta(q)\).
For each odd root exponent replace one factor by
\((A_{s,a}^2+T^{2^{s-2}-1})/A_{s-1,a}\) in descending order of
\(s\), collect like monomials modulo two and retain the terms
of even degree in \(T\) with all exponents halved. For every term
seen the order is at least one, so the linear coefficient is the
parity of the terms of order one.

| \(a\bmod32\) | First fixed section | Monomials in fixed set | Linear coefficient |
|---|---:|---:|---:|
| 1, 9 | 21 | 872 | 0 |
| 5 | 10 | 0 | 0 |
| 13, 29 | 19 | 0 | 0 |
| 17, 25 | 21 | 468 | 0 |
| 21 | 0 | 0 | 0 |

The replay checks equality of whole monomial sets with the next
section. This proves vanishing for each pair at every \(4^k\),
\(k\ge11\). For example at \(k=10\) the mask was still 5555
in hexadecimal, with eight individual ones.

## Local completion by four translated rays

Put \(X=2^k,\ d=2X\). Use the
[Farey parametrization and transfer](proth_diffusion_farey.md).
Split \(A=ab,\ v=ce\) with \(bc,ae=X\pm j\). The two factors
of the difference of squares are coprime so either ordering
gives a unique split. The slope \(u\bmod d\) satisfies
\(c\equiv au,\ e\equiv-bu\bmod d\), and exchanging the ordering
negates \(u\). Choose \(u=1\bmod4\). The positive splits correspond
to Farey edges straddling \(u/d\), with denominators \(a,b\)
both odd. Vertical edges have weight zero. For \(64\mid d\)
the residue \(v\equiv-u^2 A\bmod64\) holds. The seven ordinary
tests each select one absolute class of \(A\bmod32\) since
\(Uu^2+4^{t+1}W\) is odd. The eighth does too, since
\((u^2+5)/2\) is odd. These selections are fixed within any
set of translates separated by a multiple of 32.

Take \(d\ge128\) and group \(u=u_0+i d/4\), \(0\le i<4\),
where \(0<u_0<d/4,\ u_0=1\bmod4\). Record all eight bits at
once via \(W(a,b)\) equal to the bit for \(|ab|_5\) when
\(ab\) is odd and zero otherwise. Use the dyadic transfer
\[
 B_W(a,b)=[a\ {\rm odd}]\left(W(a,2b)+[b\ {\rm even}]
     (W(a,2b-a)+W(a,2b+a))\right),\qquad
 UW(a,b)=B_W(a,b)+B_W(b,a).
\]
At the real boundary use rays ending slightly above their rational
endpoints. The finite-depth edges above the endpoint all occur
for a sufficiently small height. At each projection with resulting
denominator \(D=d/2,d/4\), the even vertex of the terminal triangle
is the rational endpoint itself. The denominators of its two
odd neighbors sum to \(D\). Both outer neighbors have positive
limiting norm and the even vertex's norm tends to zero. Hence
the two local terms of the projection coincide, by separate
evenness of the weight and \(32\mid D\). Their XOR is zero.
The quartet sum is just one complete ray with weight \(U^2W\).

Construct a potential \(P(a,b)\) modulo 32 on pairs with at
least one odd coordinate, starting at \(P(1,1)=0\). The replay
checks all 1,536 transitions on 768 states and the boundary values
\[
 \begin{aligned}
 P(a,a+b)=P(a+b,b)&=P(a,b)+(U^2W)(a,b),\\
 P(a,b)+(U^2W)(a,b)&=[a\equiv\pm3\bmod8]\cdot\mathtt{ff}
                               &&(a+b=0\bmod32).
 \end{aligned}
\]
The first line accumulates the crossed edges in a mediant walk.
On the final edge \(a+b=d/4\) and \(au_0=1\bmod d/4\) by
unimodularity. Thus the exact uncut mask is
\[
                \boxed{[u_0\equiv5\bmod8]\cdot\mathtt{ff}} .
\]
In particular every test gives that same individual bit. Two
quartets with representatives differing by \(d/8\) cancel at
\(d\ge256\). All slopes needed at the target exceed these bounds.

The same potential supplies the residual ray at any finite
height in two projections. Keep the two levels of local triangle
corrections in the linked transfer. Then on the final ray, stop
at the first bracketing edge whose semicircle is below the point
and read \(P\) on its denominators. If the real part is exactly
the mediant of the last crossed edge, either update gives that
same answer. For the cutoffs here no point lies on a boundary
arc. On a straddling ordinary edge with \(bc+ae=D\), one has
\(a,b<D\), so the powers of two in \(ce\) and \(ab\) agree.
For the first seven tests this precludes \(ce=\alpha ab\).
For \(\alpha=5\) equality would force \(D/2\mid ab\) by reduction
modulo \(D\), whereas \(D^2\ge4abce=20(ab)^2\). On the
determinant-two chords with odd denominators, \(ce\) is odd
and \(ce\equiv-ab\bmod4\), excluding both cases. The cost of
summing the terminal states and corrections at all slopes
is still open.

## Checks and cost

Direct divisor enumeration verified 80 ordinary cells at
\(1\le k\le10\) and 144 seed cells at \(2\le k\le10\). An
initial control attempted the seed residue restriction at
\(k=1\), where \(Av=3\bmod8\). The corrected control uses
the stated range. Direct unprojected walks verified all 1,016
quartets at \(d=128,256,\ldots,8192\). The final low-priority
single-thread M4 replay took 0.547 internal CPU seconds,
0.75 seconds elapsed and 30,687,232 peak resident bytes.
Exploratory calculations and the first control run were additional.
GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareycomplete.py
~~~
