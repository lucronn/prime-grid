# Short progressions for a pairwise-independent draw

## Protocol · 2026-12-19

The [high-bit sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md) has both a low
carry and a full-width wrap. Preserve the same global
density assumption with a negligible, explicit endpoint
charge. Use \(q=2^{204}-d2^{103}+1\), the first positive
odd \(d<4096\) with a Proth witness among the primes
through 53, and period \(Q=q^{10}\). This avoids
testing large labels. Prove pairwise independence and
charge exact sampling and the shortened range. Bound
the number of ordinary integer progressions needed to
describe the drawn addresses, including all breaks.
Preserve geometric tags at the native slot indices and
compare with unrolling both carries on the original
power-of-two domain. No change to the proof family.

Test periods \(7,11,13,17,49\), every intercept and
stride, block lengths through the smaller of seven
and the least prime factor, and both tag powers. Verify
exact coverage, weights, wraps, both signs and constant
strides. Compare with a direct count for the optimal
fixed step on the toy inputs. Include a nonunit
difference just beyond the allowed length and an
unsplit-wrap control. Check the dimension-two choice
on the power-of-two domain with all seeds at toy size.
At physical size compute only the period, gap,
step and break counts for reproducible sample seeds
and the verified deadline. Require a proved bound on
all seeds. No slot-sized array or production arithmetic.

## Independent line-cover check after the first run

A second researcher supplied a lower bound even for
arbitrary real line covers. Check its two endpoints
against an exact minimum line cover on 13 and 17
points at moduli 17 and 49 with all strides and
intercepts zero and half the period rounded down.
Compute finite median intervals using the totient
weights and explicit rounding on the grid for block
sizes of the two physical schedules. Count integers
only. Include the original timing in the total.

## One wrap using a certified period

Set \(U=2^{2040}\). The [witness search](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.py)
gave \(d=125\) and base five for
\[
 q=(2^{101}-125)2^{103}+1,\quad Q=q^{10},\qquad
                       5^{(q-1)/2}=-1\bmod q .
\]
At every prime divisor the order contains \(2^{103}\)
and so the divisor exceeds \(\sqrt q\). This proves
primality. The period \(Q\) satisfies
\(0<U-Q<2^{1950}\), checked exactly.
On each independent block take uniform \(a,c\bmod Q\)
and \(v_i=(a+ic)\bmod Q\), using this directly in
\(b_i=b_*+6v_i\). Every positive slot difference
is less than \(q\), so the two-slot map is invertible
modulo \(Q\) even though the period itself is composite.
The change in any true global fraction is at most
\((U-Q)/U<2^{-90}\) by total variation. The mean and
all moment bounds use this shortened fraction.

Equivalently apply the [block proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md)
with odd period and couple its extremal law (2) to the
one for \(U\). For a block of size \(m\) and mean
below .8, \(A\) decreases and \(C\) increases with
the fraction. Their changes are each at most
\(m\cdot2^{-90}\). As \(B=1-A-C\), the total variation
of the three masses is the larger of those changes.
Thus the joint success debit is below \(2^{-64}\)
for the displayed menus. The .8 and .36 inequalities
have more than enough slack. With one 2040-bit draw
per seed, reject the full attempt at any out-of-range
seed for an additional loss below \(128\cdot2^{-90}\)
on the 64-block menu, or resample those seeds exactly
and charge retries. The first crossings persist even
with the one-attempt charge. Prior discoveries cost
at most \(nw_0/Q\) separately.

## Uniform upper bound for affine pieces

Take \(n\ge3,\ N=n-1,\ \theta=c/Q\) and
\[
           D=\min_{h\ge1}\{h+N\|h\theta\|\},
\]
where the double bars denote distance to the nearest
integer. In \((i,Nv_i/Q)\) coordinates the points are
a translate of the lattice of vectors
\((h,N(h\theta-r))\) of determinant \(N\), intersected
with \([0,N]\times[0,N)\). The diamond of radius
\(\sqrt{2N}\) in the sum of absolute coordinates has
area \(4N\). Minkowski's theorem and a limit from
larger diamonds give \(D\le\sqrt{2N}\), since a
vertical vector alone has length at least \(N\).
For \(N=2\) use \(h=1\) directly.

Choose the minimizing primitive vector \(v=(h,z)\),
reflecting vertically if needed so \(z\ge0\).
The lattice lines parallel to it have parameter
\((hy-zx)/N\) in a translate of the integers.
Its allowed interval has length \(h+z=D\) with at
least one endpoint omitted, so there are at most
\(\lceil D\rceil\) occupied lines. On each line the
points form **one complete arithmetic progression**
since the lattice vector is primitive and the box
is convex. The direct algorithm minimizes the score
through \(h\le\lfloor\sqrt{2N}\rfloor\), then follows
each residue modulo \(h\) until the next wrap, jumping
to each new piece by exact division. It visits
\(O(\sqrt n)\) starts and endpoints. Constant strides
and \(n\le2\) are direct cases.

For comparison on the original domain, partition the
two fractional coordinates of \(ic/M\) and \(ic/R\)
into \(H\) equal bins each. Two among \(H^2+1\)
points share bins. Their index difference
\(h\le H^2\) gives centered increments of absolute
value at most \(M/H,R/H\). Along each class modulo
\(h\) break at every wrap of either coordinate. The
difference of the two residues divided by \(R\)
is exactly the high address. Each wrap count is
bounded by \(h+(n-h)/H\), yielding at most
\(3h+2(n-h)/H\) pieces for \(h\le n\).
This gives an \(O(n^{2/3})\) construction with
\(H\) of order \(n^{1/3}\). It is an upper bound
for that method.

## Lower bound even with changing steps

The following geometric argument is due to the
independent prime-researcher review. Let \(K\) be
the minimum number of real lines covering the input
points, allowing different directions on every line.
Take a primitive shortest vector for the maximum norm,
writing it as \((h,z)\) with \(h>0,\ z\ge0\) after
reflections. Put \(T=\max(h,z)\le\sqrt N\) by the
square form of Minkowski, \(P=h+z\ge D\).
For \(z=0\) the claimed lower bound is trivial.
For \(z>0\) index its parallel lines by
\(s=(hy-zx)/N+z\). Direct intersection with the square
gives chord length in units of this vector
\[
            \min\{N/T,Ns/(hz),N(P-s)/(hz)\}.
\]
The number of lattice points on a chord is at least
its length in these units minus one, allowing open
ends. Suppose a cover uses \(J\) parallel and \(B\)
other lines. If \(B+1\ge N/T\), then \(K\ge\sqrt N-1\)
for an optimal such cover. Otherwise each chord with
\[
          (B+1)hz/N<s<P-(B+1)hz/N
\]
has more than \(B\) points and forces that parallel
line. Consequently \(J+B\ge P-1-2hz/N+B(1-2hz/N)\).
For nonnegative slope the right side is at least
\(P-2\). For negative slope use the endpoint
\(B=N/T-1\) to get \(N/T-2+P-2\min(h,z)\).
In either case the minimum number of arithmetic
pieces \(K_{\rm AP}\) satisfies
\[
      \min(D,\sqrt N)-2\le K\le K_{\rm AP}
                            \le \lceil D\rceil .           \tag{1}
\]
This concerns descriptions by individual lines. The
input still has a short formula in \(a,c,Q\).

For an integer \(l\) with \(l+2<\sqrt N\), put
\[
   F(t)=\frac2N\sum_{h\le t}(t-h)\frac{\varphi(h)}h,
          \qquad E(t)=\frac{t(t+1)}{2Q}.
\]
The event \(D\le t\) is the union of arcs about
reduced fractions \(r/h\) of radius \((t-h)/(Nh)\).
They are disjoint for \(t<\sqrt N\). An overlap of
different centers would force a nonzero integral
cross difference bounded above by \(t^2/N<1\).
Each arc has grid discrepancy at most \(1/Q\).
Thus, uniformly in the intercept,
\[
       F(l)-E(l)\le\Pr(K_{\rm AP}\le l)
                          \le F(l+2)+E(l+2).
\]
Summing \(\varphi(h)/h=\sum_{d\mid h}\mu(d)/d\)
gives \(F(t)=6t^2/(\pi^2N)+O(t\log(2t)/N)\).
The asymptotic median is \(\pi\sqrt{N/12}\) when
\(Q/N\to\infty\). For the actual sizes the finite
totient sums with bounded downward rounding give
medians in **5,252–5,254** per large block and
**796–798** per small one.

## How the weights transfer

A piece with slots \(i_0+jh\) and addresses
\(u_0+j\delta,\ 0\le j<m\), contributes the following
factor at power \(s=1,3\), block offset \(o\) and
\(P_0=2^{166094356}\). Put \(L=1+P_0(b_*+6u_0)\),
\(A=6P_0\delta,\ w=z^s\). Its generating polynomial is
\[
     w^{o+i_0} q^{L^2-2}
          \sum_{j=0}^{m-1}
                 (w^h q^{2LA})^j (q^{A^2})^{j^2}.          \tag{2}
\]
Here \(q\) is a formal variable. All pieces in one
block share \(h,A\) and the quadratic term. Keep the
linear shift, slot factor and finite endpoints of
each piece. The two joint answers pair these polynomials
with the primitive norm marker at their actual exponents.

| Blocks | Total positions | Pieces on seed 20261219 | Universal cap | Seconds per piece at cap |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 67,108,863 | 3,910 | 16,384 | 1,217.0–1,257.6 |
| 64 | 49,536,594 | 48,578 | 79,680 | 250.2–258.6 |

The seed is one reproducible draw, used for both
menus in table order. The cap and median results are
independent of that choice. Times divide the entire
19,939,617–20,604,029 seconds by the cap. They include
all setup beyond the two hours already charged,
piece generation, both weights, the primitive condition,
validation and retries. Equation (2) compresses the
address list. Direct expansion still visits every
position. A fast way to pair these finite theta
polynomials with the marker is missing.

## Reproduction

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearruns.py
~~~

The replay verified the Proth witness, all physical
piece endpoints and lengths, 21,203 small rows with
both tag powers, and 4,096 two-wrap seeds. Ignoring
breaks changed 9,374 rows. In 478 cases a different
fixed step or orientation used fewer pieces. At the
first forbidden slot difference each test period
lost independence. The unrestricted line-cover
control gave exact agreement on 247 panels and one
extra generated line on 17. The control enumerates
all lines with at least three remaining points and
allows the other points to be paired arbitrarily.
All lower and upper bounds held.
