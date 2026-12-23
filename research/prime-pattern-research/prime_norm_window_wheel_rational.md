# A rational square test for ordinary panel intervals

## Protocol · 2026-12-20

Keep the [one-word inventory](prime_norm_window_wheel_precision.md),
its exact signed clips, all 20 panels of 268,536 ranks and the
original probability, proof and acquisition charges. Seek a
simultaneous test of an ordinary rank interval and a free
coordinate interval. Use the real square root on two overlapping
charts, reserving the boundary for the first chart. Preserve
every signed site before testing multiplicity.

* Use a common polynomial of degree 47 in the radicand on each
  packet. Compare the real Taylor truncation with a rational
  function of numerator and denominator degree 47 constructed
  from an odd power. Require absolute error below \(1/(64T)\)
  simultaneously over every free index in the packet and all
  ranks of all panels. Test a nearest-integer gate at \(1/(8T)\).
  Target fewer than \(2^{3500000}\) rational packets for both
  charts, counting every empty packet.
* Challenge even an arbitrary real-coefficient ratio chosen
  after seeing the inputs. Require accuracy \(1/(8T)\) at
  every integer of its contiguous piece on one fixed rank.
  Interpolate on reflected square roots. Also allow ratios in
  the free coordinate itself and test reciprocal parameters
  on the real conic. Seek a lower bound within 32 bits of the
  upper at degree 47 in the radicand. Check whether degree
  2,200,000 can fit a year at one bit per piece. Distinguish
  these dimensions from the rank degree or the number of
  integer variables in a range query.
* On tiny panels compare direct signed counts, divisor counts,
  both root charts, every contiguous rank interval and the
  first two sites per rank. Test negative signs, a chart tie,
  truncation without rounding, loss of the chart filter and
  insufficient order. Check the power identity independently
  by multiplication, both interpolations using exact fractions,
  a lost node and the real spacing estimates. Reject the
  construction on a single lost site or failed error bound.

Use one low-priority local thread and symbolic production
exponents. No production labels, GPU, cloud work, model training
or predictive holdouts.

### Refinement after the contiguous tests

The interpolation only used minimum node separation. Try choosing
nodes by their positions in a sorted, possibly disconnected list
of covered indices. Add scattered rational nodes to the exact
interpolation checks. Give each ratio its own support, with
coefficients chosen after seeing the draw. Retain the requirement
to approximate the root pointwise throughout the covered set.
Compare to a divided-difference lower bound for the polynomial.

### Companion after the scattered-node check

For a ratio measured directly in the free index, try the
\(d\)-th power of the weighted squared distance to a packet
corner on the real conic. Use both charts and every rank,
checking the reflected estimate, an omitted mixed term and
the same integer gate. Target order \(2d\) in the packet
width at degree \(d\) in the free index.

## Result

At degree 47 in the radicand, a rational function reduces the
number of intervals needed to certify the real square test over
the entire draw. Even granting free solution of the resulting
integer inequalities, the following counts still rule out a
literal sweep at the annual bit budget.

| Pointwise formula | Necessary number of formulas | Sufficient number of packets |
|---|---:|---:|
| Polynomial of degree 47 | \(>2^{6920675}\) | \(<2^{6920699}\) |
| Ratio of degrees at most 47 | \(>2^{3496758}\) | \(<2^{3496778}\) |

With degree measured in the **free coordinate** instead, the
distance construction below uses \(<2^{3533980}\) packets at
degree 47. The corresponding lower bound exceeds \(2^{3460334}\).

The upper bounds cover all 20 panels together. The lower bounds
already hold on one subarc at one rank. They allow a different
formula on each arbitrary subset of that arc. They require an
accurate value at every integer index, including misses. A
method that controls only the square decision, skips indices by
another argument, or contracts a family without reading its
members individually falls outside this comparison.

### Signed charts for the entire draw

Let \(r=166096404,\ T=2^r,\ X=T^2\). With
\(P=\prod_{5\le p\le2^{25}}p<2^{48402918}\), the
[actual ordinary labels](prime_norm_window_wheel_twobands.md) are
\[
 N_i=X+1+2^{110730965}(3+18(c_0+P(v+a_j+iw))),
 \qquad 0\le i<268536,
\]
where \(0\le c_0<P,\ v<V=2^{r+240},\ 0<a_j<R=2^{r+128}\)
and \(0<w<2R\). Thus \(v+a_j+iw<V+2^{21}R\), and
\[
             X<N_i<X(1+2^{-6962200}).
\]
Indeed the increment is below \(64\cdot2^{110730965}PV\).
All \(N_i\equiv17\bmod72\). Put \(t_i=(N_i-17)/72\).
The clips on \(2x^2+x\) and \(9z^2-2z\) are both
\([0,X/32)\). The two unaries are nonnegative on integers
and a true sum is \(t_i<X/32\), so equality enforces both clips.

Use \(m=12x+3,\ n=18z-2\). The joint equation is
\[
             m^2+2n^2=N_i .
\]
Take these two charts.

1. At every integer \(z\) with \(|18z-2|\le T/2\), use
   \(C=N_i-2n^2\). Try \(m=\pm k\) at the recovered
   nonnegative root \(k\). Require \(m\equiv3\bmod12\).
2. At every integer \(x\) with \(|12x+3|\le3T/4\), use
   \(C=(N_i-m^2)/2\), an integer since \(m\) is odd. Try
   \(n=\pm k\) and require \(n\equiv-2\bmod18,\ |n|>T/2\).

The latter inequality assigns the tie to chart one. Every true
site with \(|n|>T/2\) satisfies \(m^2<N_i-X/2<9X/16\).
For either chart the free index lies in a consecutive integer
interval, and \(X/8<C<2X\) even at the extra points of the
second chart. The two sign tests recover the original signed
coordinates by ordinary integer division. At most one sign of
each root passes the required residue.

### One polynomial or ratio per packet

In each chart partition the free indices into consecutive
packets of at most \(W=T2^{-b}\) entries. Use \(C_0\) at
the first free index with reference label \(X+1\). This reference
only defines the coefficients. It need not be sampled. For any
index of the packet and any rank in any panel,
\[
     |C-C_0|\le 36TW+2^{-6962200}X .
\]
For the first chart the signed change in \(n\) is at most
\(18W\) and \(|n+n_0|\le T\). For the second chart the two
bounds on \(m\) give \(12W\) and \(3T/2\), followed by
division by two. The total number of free indices across the
charts is at most \(T/18+T/8+2<T/4\), so each construction
uses fewer than \(2^{b-1}\) packets, including the last
short packet of each chart.

**Polynomial.** Use \(b=6920700\), \(u=(C-C_0)/C_0\) and
replace \(\sqrt{C_0}\) by its downward rounding at step
\(1/(256T)\). Multiply by
\(\sum_{j=0}^{47}\binom{1/2}{j}u^j\). Here
\(|u|<2^{10-b}\). Each binomial coefficient has modulus at
most one. The scale error costs at most \(2/(256T)\) and the
tail at most \(4T\,2^{-48(b-10)}<1/(256T)\).

**Rational.** Use \(b=3496779\), giving \(W=2^{162599625}\).
Put \(c=\lfloor\sqrt{C_0}\rfloor,\ d=47,\ D=2d+1=95\).
Define integer polynomials of degree \(d\) by
\[
               (c-s)^D=A(s^2)-sB(s^2).
\]
The two polynomials collect the even and odd powers of \(s\)
respectively, with positive coefficients. For \(s=\sqrt C\)
set \(u=(c-s)/(c+s)\). Then
\[
           \frac{A(C)}{B(C)}-s=\frac{2s u^D}{1-u^D}.
\]
Indeed the reflected expression is \((c+s)^D\).
Since \(|C_0-c^2|<4T\), dividing
\(|C-c^2|\) by \((c+s)^2>X/8\) gives
\(|u|<2^{10-b}\). The exponent \(95(b-10)=2r+247\)
puts the error below \(1/(64T)\).

In either construction clear positive denominators to write
the estimate as \(A/B\). Test for an integer \(k\ge0\) with
\[
                    8T|A-kB|\le B .                     \tag{1}
\]
There is at most one, obtainable by nearest-integer division
at a supplied position. If \(C=k^2\) the error bounds ensure
the test passes. Otherwise a pass would give
\(|s-k|<9/(64T)\) and \(s+k<4T\), contradicting
\(1\le |C-k^2|\). The test followed by the chart filters is
therefore exact, including at a composite with multiple sites.

On a given panel the three integer variables in (1) are the
free index, the rank and \(k\). The chart and packet bounds
and any suffix bounds restrict their ranges. The two
polynomials in \(C\) have degree at most 94 in the free
index and 47 in rank after substitution. The inequalities
are linear in \(k\). This gives the joint range problem
explicitly. Even at a supplied input, the direct rational
numerator can take up to \(95(r+2)=15779158570\) bits by
\(A<(3T)^{95}\). The small replay enumerates the two
indices. Searching (1) implicitly still needs an algorithm.

### A companion with smaller free-index degree

Write the conic as \(a s^2+e w^2=N_i\), with
\((a,e,w)=(1,2,n)\) or \((2,1,m)\). Here \(w\) denotes the
free coordinate within this calculation. Keep \(c\) as above
and let \(w_0\) be the initial free coordinate of the packet.
Use the positive squared distance
\[
 L(s)=a(s-c)^2+e(w-w_0)^2
     =N_i+ac^2+e w_0^2-2e w w_0-2acs .
\]
Reduce \(L(s)^d=A-sB\) by \(s^2=(N_i-e w^2)/a=C\).
The rightmost expression for \(L(s)\) is affine in \(s,w,N_i\).
Each elimination of \(s^2\) introduces a polynomial of total
degree at most two, so \(A\) has total degree at most \(d\)
in \(w,N_i\) and \(B\) at most \(d-1\). The same degree bounds
apply in the free index and rank together. This uses both
coordinates to cancel the square of the free variable
**before** taking the power.

Set \(b=3533981,\ d=47\). Since \(L(-s)>L(s)\ge0\),
the reduced denominator \(B\) is positive. From the earlier
bound on \(|c-s|/(c+s)\) and \(|w-w_0|\le18W\),
\[
   0\le \frac{L(s)}{L(-s)}
       \le(2^{20}+2\cdot18^2\cdot8)\,2^{-2b}
       <2^{22-2b}.
\]
For \(v=(L(s)/L(-s))^d\) the error is \(2s v/(1-v)\).
Here \(2d(b-11)=2r+372\), giving the same strict
\(1/(64T)\) accuracy and the same integer test. The gain
is in free-index degree, with a larger packet count than
the preceding ratio of degree 47 in \(C\).

### A lower bound allowing scattered indices

Fix any one rank and restrict the first chart to
\(T/4\le n=18z-2\le T/2\). There are more than \(T/73\)
such indices. Give the method arbitrary real coefficients for
each formula on a subset of these indices. They may depend on
the full draw. Require absolute error at most \(1/(8T)\) at
each covered index and nonzero denominators there.

For \(m_*\) covered indices in increasing order and an
interpolation order \(D\), set
\(h=\lfloor(m_*-1)/D\rfloor\). When \(h>0\) take the
\(D+1\) entries at zero-based list positions
\(0,h,\ldots,Dh\). Consecutive chosen indices differ by at
least \(h\). Write \(s_j=\sqrt{N_i-2n_j^2}\). The radicands
differ by at least \(18Th\), and \(s_j+s_{j+1}<3T\),
so the roots are separated by more than \(6h\).
For nodes with successive separation at least \(a\), the
absolute Lagrange denominator at node \(j\) is at least
\(a^D j!(D-j)!\). The sum of the reciprocal factorial
products is \(2^D/D!\).

**Ratio in the radicand.** For degrees at most \(d\) in \(C\)
take \(D=2d+1\) and \(P(s)=A(s^2)-sB(s^2)\). This polynomial
has degree at most \(D\). On the selected nodes
\[
              |P(s_j)|\le T^{-2}|P(-s_j)|
\]
because the numerator of the ratio of absolute values is
bounded by \(1/(8T)\) after division by \(|B|\), whereas
the denominator is at least \(2s_j-1/(8T)>T\).
Interpolate at the reflected node maximizing \(|P(-s_j)|\),
which is positive. Each interpolation numerator factor has
size less than \(3T\). Dividing through by the maximum gives
\[
                1\le T^{-2}(T/h)^D/D! .                \tag{2}
\]

**Polynomial in the radicand.** At degree \(d\) take \(D=d+1\).
The order-\(D\) divided difference of the polynomial vanishes.
That of the root has absolute value at least
\[
    \left|\binom{1/2}{D}\right|(2X)^{1/2-D}
      \ge 2^{-3D}T^{1-2D}
\]
by the mean value theorem and the expression of the binomial
magnitude as the \((D-1)\)-st Catalan number divided by
\(2^{2D-1}\). The errors contribute at most
\(2^D/(8T(18Th)^D D!)\). Combining these inequalities
again gives (2).

In both cases \(m_*\le D(h+1)\), including \(h=0\).
Using \((D!)^{1/D}\ge D/e\) in (2) gives
\(m_*<3T^{1-2/D}\) for \(3\le D<2^{23}\), since
\(D\ll T^{1/3}\). Full coverage therefore needs
more than \(T^{2/D}/219\) formulas. At degree 47 the
orders 95 and 48 give the two lower bounds in the table.

### Allowing a ratio in the free index

An arbitrary ratio \(A(n)/B(n)\) of degrees at most \(d\)
also covers ratios in \(z\) at the same degree. A
rank-dependent formula reduces to such a ratio by fixing
the rank. Now take \(D=2d+2\) and parametrize the real conic
at \(N=N_i\) by
\[
 n(t)=\sqrt{2N}\frac{t}{1+t^2},\qquad
 s(t)=\sqrt N\frac{1-t^2}{1+t^2},\qquad 0<t<1 .
\]
The reciprocal \(1/t\) keeps \(n\) and negates \(s\).
Since \(|n'(t)|\le\sqrt{2N}<2T\), the nodes \(t_j\)
are separated by at least \(9h/T\). Form the polynomial
\[
 Q(t)=(1+t^2)^{d+1}\big(A(n(t))-s(t)B(n(t))\big)
\]
of degree at most \(D\). At every selected node,
\(|Q(t_j)|\le T^{-2}t_j^D |Q(1/t_j)|\).
Interpolate at \(1/t_j\) maximizing \(t_j^D|Q(1/t_j)|\)
and multiply the equation by \(t_j^D\). The numerator
factors now have absolute values \(|1-t_j t_k|\le1\).
Thus
\[
              1\le T^{-2}(2T/(9h))^D/D! .
\]
This implies \(m_*<T^{1-2/D}\) for \(4\le D<2^{23}\),
using \(2e/9<1\) and the same bound on the additive \(D\).
The required number of formulas exceeds \(T^{2/D}/73\).
At degree 47 **in the free index** this is above
\(2^{3460334}\). The degree-47 construction **in \(C\)**
has free-index degree 94. These bounds use different
notions of degree. At degree 2,200,000 in either variable
the corresponding lower bound still exceeds \(2^{67}\).

### Costs and evidence

The [earlier secant method](prime_norm_window_secants.md)
handles affine floors plus explicit corrections. The present
test uses a real rational approximation on the whole packet.
The [dyadic polynomial calculation](prime_norm_window_directions.md)
concerns modular roots before clipping. The lower bounds
here require the stated real accuracy on every covered
index. The construction and these lower bounds are
deterministic.

The matched 4,539-call inventory has a conditional .50004431
net floor under Dirichlet GRH and the prior execution model,
with over \(2^{166096620}\) possible prime lifts per position.
Charge 75 reserve days, 9,400 setup seconds, .0010003 seconds
per original slot, one CPU second and 4,981,829.14 projected
T4 seconds for proof and independent replay. The remaining
20,077,978.73 seconds would have to pay for all formula
generation, packet decisions, index acquisition, output and
transfers. Even a Julian year at 320 decimal GB/s moves
fewer than \(2^{67}\) bits. The formula count alone defeats
a design transferring one bit per formula. No speedup in
discovery time has been demonstrated.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_rational.py
~~~

The [replay](prime_norm_window_wheel_rational.py) used
\(T=512,1024,2048\), degree eight for the smaller rational
tests and degree 47 for 282 Taylor endpoint tests.
All 18,512 root tests on 72 rational packets matched direct
square detection. The degree-12 distance companion matched
at all 18,512 inputs too. Dropping the mixed coordinate term
lost 11 exact roots. The 71 signed sites at 80 labels agreed
with direct integer enumeration and the divisor identity.
Of 360 rank intervals, 65 were empty and 237 contained a
multi-site rank. Dropping negative recovered roots lost
34 sites, dropping the second chart's strict cut duplicated
three, including two ties, and flooring the estimate missed
48 exact roots. Order one produced 18,438 wrong square
decisions. The checks covered 15,680 root spacings and
340 exact interpolations, including 85 on scattered lists.
Deleting a node changed all 340 values.

Four local M4 runs used 1.13 CPU and 1.20 summed wall seconds,
with peak RSS 17,530,880 bytes. No production draw, training,
GPU or cloud work. The physical arguments await independent
review. A further test would need a decision for the joint
integer inequalities that avoids pointwise root approximation
on the full free axis.
