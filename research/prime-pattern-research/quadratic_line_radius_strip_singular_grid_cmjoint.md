# Combining the last two children with the actual common series

## Protocol · 2026-12-19

Take the two-child case of the [movable origin](quadratic_line_radius_strip_singular_grid_cmproject.md)
with \(h=s+1,\ q=2^s,\ K=s+r,\ N=4^K/q=2qB,\ B=2^{2r-1}\).
Let \(C=U^s(DR_{s,b})=SG\) with \(S\) the unrestricted
square series and \(G=U^s(t^{(b^2-1)/8}D/L)\). Use the
[quadratic generator](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
to form a joint recurrence on \(C\) and the child before
expanding any individual odd progression. Predict that the
corrections after the first have disjoint supports on \(G\)
when tracked by the two indices in \(t^{2qA+bm}\). Test
whether these are exactly slices of the first correction,
with their union cancelling out and leaving only one parity
of the original square series. Check which steps still
matter at the scalar output. Price the support of an
intermediate state and of the final answer separately for
root lags 20, 21 and 22.

Compare both children and the projected recurrence to direct
integer divisor counts and triangular products for \(s=1,2,3\),
then \(4,5\), every signed low residue, \(r=2,3\).
Use a separate sparse replay in \((A,m)\) through \(2B-1\)
for \(r=2,3,4\), then \(5,6\). Compare slices obtained by
valuation with independent expansions of the odd divisors.
Probe the final step, including the lower-sign boundary,
and test physical exponents under injective spacing and
after deliberately reducing the spacing. Reject any failed
identity. Use small local integer operations with no fitted
labels, production powers or accelerators.

### Follow-up on the size of the first correction

The replay confirmed disjoint slices. In the later
corrections fix the odd divisor parameter to one and
take its even multiplier in \([B/2,3B/4)\). Predict that
both signs and every \(|z|<2^{r-2}\) survive in the first
correction as distinct positions, and at least two in
each five terms of the same progression remain eligible
under the restriction modulo five. Test every position at
\(r=4,5,6\), using \(q=8B,\ b=5\). Price the partial
corrections at production by small integer formulas.

### Boundary at five

The first last-layer support test used arbitrary input bits.
For the actual input apply the [five-adic correction](quadratic_line_radius_strip_singular_grid_cmappell.md)
before testing the character. At the scheduled origins
\(b=0\bmod5\), seek a separate factorization ruling out
the central boundary term. Test all \(q=2^s,\ 6\le s\le10\),
\(B=128\), \(0<b<q\) with \(b=1\bmod8,\ 5\mid b\).
For every nonsquare \(b\) require that the central endpoint
vanish. Look for counterexamples at the two neighboring
multiples of five, comparing direct square representation
counts with the normalized half-divisor formula.

## A joint recurrence before visiting any progression

Write \(X=\Delta(t),\ D=X+\Delta(t^5)\), work in
characteristic two and keep \(|b|<2q,\ b=1\bmod4\).
Set
\[
 S_\epsilon=\sum_{z=\epsilon\bmod2}t^{2qz^2+bz},\quad
 S=S_0+S_1,\quad G=U^s(t^{(b^2-1)/8}D/L),\quad C=SG .
\]
The children after \(s\) sections are \(S_0G,S_1G\).
By the [theta ratio](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
their multipliers on \(C\) are \(\alpha=s_{s+3}(b)=S_0/S\)
and \(1+\alpha\). The constant term of \(\alpha\) is one.
Its Artin–Schreier image is the other branch's Tate coordinate,
\[
 F=\alpha^2+\alpha=u_{s+2}(b)+u_{s+1}(b)
   =u_{s+2}(b+2q)=XV^2,\quad
 V=\prod_{m=3}^{s+2}s_m(b+2q).
\]
The middle equality adds the two sibling coordinates
\(u_{s+1}v^2\) and \(u_{s+1}(1+v)^2\).

Initialize \(c_0=C,\ d_0=0\). The shared state is
\[
 c_{j+1}=Uc_j,\qquad d_{j+1}=Ud_j+V U(Xc_j).
\]
Indeed \(U(\alpha c)=\alpha Uc+V U(Xc)\). At every step
the two outputs are \(\alpha c_j+d_j\) and
\((1+\alpha)c_j+d_j\). After \(s+2r\) steps extract their
linear coefficients. Since \(C(0)=0\), these are the
linear coefficients of \(c_{s+2r}+d_{s+2r}\) and
\(d_{s+2r}\) respectively. No Lambert progression need
be individually evaluated to define the recurrence.

The cost question is what remains if the correction itself
is projected to the one bit. For \(j\ge1\) define
\[
 H_j=S\sum_{i=0}^{j-1}F^{2^i},\qquad
 d_j=U^j(G H_j).
\]
The latter equality follows by telescoping
\(\alpha+\alpha^{2^j}\) and pulling \(\alpha^{2^j}\)
out of the section. Each \(H_j\) multiplies the same
underlying series \(G\), even though the recurrence
works directly on \(C\).

## Every later correction cancels a slice of the first

Temporarily retain two coordinates \((A,m)\) for a monomial
\(t^{2qA+bm}\). In these coordinates \(S\) is supported
on \((z^2,z)\). For a sign \(\sigma=\pm1\) and positive
odd \(u,d\), the [Tate formula](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
expands \(F\) at the powers \((2qu+\sigma b)d\).
Thus the contribution \(T_i=S F^{2^i}\) has tuples
\[
       A=z^2+2^i du,\qquad m=z+\sigma 2^i d .                 \tag{1}
\]
These series can be considered before specialization:
the [Laurent addition law](quadratic_line_radius_strip_singular_grid_cmratio.md)
at width two gives \(1+\alpha\) by allowing all positive
\(d\) at odd \(u\). Squaring and adding removes exactly
the even \(d\)'s. Hence in the two coordinates as well,
\[
                 \sum_{i\ge0}T_i=S(1+\alpha)=S_1.
\]
All sums are locally finite in \(A\).

For **every** \(i\ge1\) one has
\[
 A-m^2=2^i d\,(u-2\sigma z-2^i d),\qquad
                     v_2(A-m^2)=i.                            \tag{2}
\]
The parenthesis is odd. Once repeated tuples within each
\(T_i\) are reduced modulo two, their supports for \(i\ge1\)
are disjoint. The diagonal \(A=m^2\) of \(T_0\) is exactly
\(S_1\). Off that diagonal, the valuation-\(i\) part
of \(T_0\) is exactly \(T_i\) for \(i\ge1\). In particular
\[
                H_j=S_1+\sum_{i\ge j} T_i,\qquad j\ge1.        \tag{3}
\]
This is a disjoint union on the right. The corrections
delete the off-diagonal entries of the first one by
increasing valuation. After cancellation the odd child
needs only the odd square positions on \(G\). Adding the
common input leaves the even child with exactly the
original even square positions.

At [production](quadratic_line_radius_strip_singular_grid_cmproject.md)
\(r=a+4\) for lag \(a=20,21,22\), \(b=w>0\) and
\(\theta=b/(2q)<90\cdot2^{a-73}\). In (1), \(|m|\le A\),
so every term below \(N=2qB\) satisfies \(A<2B\).
As \(4B<2q\) and \(b\) is odd, reduction modulo \(2q\)
recovers \(m\) uniquely in that range, then \(A\).
Thus (2) and (3) hold on actual visible indices without
hidden collisions. Index \(N\) of the multiplier can be
dropped because \(G(0)=0\).

## A large transient even after screening at five

Fix \(1\le j\le2r-3\). In (3) take \(u=1\) and let
\(n=2^i d\) run over the multiples of \(2^j\) in
\([B/2,3B/4)\). Use both signs and all
\(|z|<2^{r-2}\). Then
\[
 A=n+z^2<7B/8,\qquad m=z+\sigma n,\qquad
                         |m|>B/3+\sqrt B .
\]
These terms lie strictly below \(N\). In any other
representation of the same pair, \(|z'|<\sqrt B\)
forces the same sign and \(n'>B/3\). Hence \(u'=1\).
Now \(A-|m|=z^2-\sigma z\). Its other possible root
\(\sigma-z\) has the opposite parity, while \(z\) must
have the parity of \(m\) because \(n\) is even. This
proves uniqueness among the later corrections. Every
one of these terms really survives in \(H_j\).

The requested \(G\) bit at \(N-2qA-bm\) corresponds
to the positive label
\[
              8q(N-2qA-bm)-b^2.
\]
Since \(b=0\bmod5\) for the scheduled starts, its slope
in \(n\) at fixed \(z,\sigma\) is a unit modulo five.
Even counting only the labels \(2,3\bmod5\) gives at least
\[
        4(2^{r-1}-1)\left\lfloor\frac{B}{20\cdot2^j}\right\rfloor
\]
distinct positions. Labels divisible by five can also
contribute. They are unnecessary for this lower bound.

| Lag | All rectangle positions at \(j=1\) | At least, classes 2 and 3 | Prefixes exceeding \(2^{61}\) after filter |
|---:|---:|---:|---:|
| 20 | 295,147,869,994,980,737,024 | 118,059,147,997,985,583,924 | 1–6 |
| 21 | 2,361,183,100,697,334,251,520 | 944,473,240,278,880,013,520 | 1–9 |
| 22 | 18,889,465,368,528,627,433,472 | 7,555,786,147,411,424,129,844 | 1–12 |

There is also a later bound before screening. For
\(i\ge r+1\), every tuple with \(A<2B\) has
\(|z|<2^r\le2^i/2\). Thus \(m\) alone fixes \(z,\sigma,d\)
at that scale and then \(A\) fixes \(u\).
Use \(|z|<2^{r-1}\) and \(2^idu\le B/2\). All are
visible since \(\theta B<90<2^r-1\). Summing over
\(i\ge r+1\) amounts to counting \(u\) odd and
\(v=2^{i-r-1}d>0\) with \(uv\le2^{r-3}=x\).
The hyperbola count is \(D_0(x)-D_0(x/2)\) where
\(D_0(x)=\sum_{k\le x}\lfloor x/k\rfloor\).
Multiplication by \(2(2^r-1)\) gives at least
541,968,938,767,620, 2,265,427,811,618,172 and
9,451,912,375,755,336 off-diagonal positions
in \(H_{r+1}\) respectively.

## Exact final correction range and the boundary at five

For \(i\ge2r\), \(A\ge2B\), so all terms are invisible.
At \(i=2r-1\), visibility forces \(d=u=1,\ \sigma=-1\)
and
\[
         z^2+\theta z<\theta B,\qquad
          \text{label}=8qBb-(b+4qz)^2 .                      \tag{4}
\]
In particular \(z=0\) is always present on arbitrary
input bits, so the full correction count there is \(2r\).
The production bounds on \(\theta B\) are 1.40625,
11.25 and 90. Thus \(|z|\le1,3,9\), respectively.

For \(5\nmid z\) the label in (4) is a nonzero square
modulo five, so the actual \(G\) coefficient vanishes.
For \(5\mid z\) the [unit-part identity](quadratic_line_radius_strip_singular_grid_cmappell.md)
requires first removing every power of five. At \(z=0\)
the label is \(b(8qB-b)\), a product of coprime factors.
The second is \(7\bmod8\), nonsquare and coprime to five.
An odd half-divisor count of the unit part would require
\(b/5^{v_5(b)}\) to be a square, since two coprime
nonsquares give a divisor count divisible by four.
As \(b=1\bmod8\), this forces \(v_5(b)\) even and \(b\)
itself square. But \(b=1+2^{s_0+2}(27+90v)>1\)
with \(s_0=166094307,\ 0\le v<2^{2037}\).
A square root would be \(\pm1\bmod2^{s_0+1}\)
by factoring its square minus one, yet strictly between
one and \(2^{s_0+1}-1\) by the size bound. This is
impossible.

Consequently \(2r-1\) correction steps suffice at lags
20 and 21 for these actual starts. At lag 22 only
\(z=\pm5\) can still contribute in the last layer. Keep
the \(2r\) bound there. A general omission at multiples
of five fails: at \(q=256,\ B=128,\ b=185,\ z=5\)
the label 20,353,615 has unit part 4,070,723 and
coefficient one. This is a small control outside the
production family.

## Replay and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmjoint.py)
matched 220,264 projected bits and all 248 children
including 128 odd answers by direct divisor counts.
The fresh levels supplied 206,464 bits and 192 children.
At general small origins with \(|b|<q\), stopping one
step early failed in 19 of 62 checks. In the sparse
calculation at \(r=2,\ldots,6\), the weights of \(T_0\)
were 92, 886, 8,504, 78,944 and 723,436. Subtracting
the later slices left exactly 4, 8, 16, 32 and 64
odd diagonal positions. Deliberately using \(2q=4\)
lost terms to collisions in every window. All 18,016
rectangle positions at \(r=4,5,6\) were distinct,
including 7,198 in the two selected classes. All 107
boundary norm counts agreed with the unit-part formula.
The 39 central nonsquare cases vanished and eight of
52 outer nonsquare cases were nonzero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmjoint.py
~~~

The initial test, rectangle check and boundary check
used .45, .05 and .07 M4 CPU seconds respectively.
Total **.57 CPU seconds**, .62 summed wall, peak RSS
39,632,896 bytes. No production powers, training,
accelerator or cloud. The two implementations check
the algebra on exact small inputs. There is no measured
prime enrichment.

The lower bounds charge reading individually variable
bits of \(G\) in a materialized partial correction.
Even the first such correction alone exceeds the
\(2^{61}\)-bit traffic allowance. Combining the slices
symbolically eliminates all off-diagonal work and leaves
11,863,283, 23,726,567 or 47,453,133 raw even-child
positions, precisely the direct trace expansion.
No lower bound on arbitrary algorithms for the actual
\(G\) follows. A further speedup would have to use
relations among those remaining diagonal marks or
compute the joint state without exposing its individual
input bits. The production parity price is still open.
