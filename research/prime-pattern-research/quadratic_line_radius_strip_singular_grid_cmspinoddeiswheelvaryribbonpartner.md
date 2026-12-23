# Small cross terms of the reduced complement

## Question · 2026-12-19

Could a search start with small absolute values of the
integer \(h\) in the [shortest-vector reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md)?
Grant all label data and a free search of the initial
segment. On one original unscaled affine draw the
probability that **any** source at **any** position has
a reduced complement with \(|h|\le2^{165745000}\) is
below \(2^{-39}\). At \(2^{165744799}\) the upper is
below \(2^{-140}\). These are unconditional incidence
bounds, counting both signs and every possible tie.

Use the [height calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonheight.md)
with \(R=2^{166490646}, H=2^{111490647}\),
\(K=R^2/(2^{49}H)\). Thus \(r=\sqrt N<R/2\) on
each actual label. For a source \(z=a+b\xi\),
\(\xi=\sqrt{-6}\), set
\[
   T=\sqrt{N+1/8},\qquad
   F(w)=T|w|^2-\Re(z\bar w^2).
\]
Let \(w=c+d\xi\) minimize \(F\) on nonzero lattice
vectors and let \(v=e+u\xi\) be a reduced complement
of determinant one. Put \(m=|w|^2,\ m'=|v|^2\),
\(h=ce+6du\). Both directions are primitive and
\[
   mm'=h^2+6,\qquad f=F(w)\le1,\qquad
   fF(v)=3/4+g^2\le1 ,
\]
where \(g=Th-\Re(z\overline{wv})\) satisfies
\(|g|\le f/2\). The determinant of the form is \(3/4\).

## Switching directions

Take dyadic \(B<L<R\) as below. For \(m<L\), count
the original short directions in shells \(M=1,2,4,\ldots,L/2\).
For \(m\ge L\) and \(|h|\le B\), integrality gives
\(m'\le P=B^2/L\), since \(P\) is integral and \(6/L<1\).
Even when \(f\) is extremely small we have
\[
   f\ge m(T-r)=\frac{m}{8(T+r)}\ge\frac{L}{12R},
       \qquad F(v)\le12R/L .
\]
Write \(A'+B'\xi=z\bar v^2\). Then
\[
  6B'^2=(m'r-A')(m'r+A')\le2m'r F(v)\le12m'R^2/L.
\]
In the shell \(M'\le m'<2M'\) it suffices to take
\(|A'/m'|\le R,\ |B'/m'|\le V=2R/\sqrt{LM'}\).
Here \(1\le V\le R\), since \(LM'\le B^2\) and
\(L\ge4\). The complement only needs to obey these
box constraints for the upper bound.

For clarity, [equation (1) of the height bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonheight.md)
at a general shell \(M\) and half-width \(1\le V\le R\)
takes the form
\[
 \frac{E_{M,V}}{R^2/H}\le
   2^9 MV/R+
   2^{76}\left(\frac{\sqrt{HM}}{R}+\frac{MH^{3/2}}{R^2}\right).
\]
Indeed the complete sums in its (2) are independent of
the width. The support in its (3) now has cutoff
\(T_0=2H/V\). Both nonzero frequency estimates are
linear in \(T_0\), cancelling the \(V\) from the Fourier
volume. The zero frequency retains the factor \(MV/R\).

## Whole-row cost in probability

For the original shells use \(V=\sqrt{R/M}\).
Their \(M\)'s sum to less than \(L\). The complement
shells through \(P\) sum to less than \(2P\).
The sums of square roots are below \(4\sqrt L\)
and \(4\sqrt P\) respectively. Multiply the normalized
count by \(2^{49}\) for \(K\) and \(2^{27}\) for
all positions. The total probability is at most
\[
  2^{87}\sqrt{L/R}+2^{88}B/L
  +2^{154}\frac{\sqrt H}{R}(\sqrt L+\sqrt P)
  +2^{152}(L+2P)\frac{H^{3/2}}{R^2}.
\]
For both choices below the first term and square-root
error are each below \(2^{-300000}\), and the \(2P\)
part of the last term is at most \(2^{-297.5}\).
The two main contributions use
\(\log_2(H^{3/2}/R)=745324.5\).

| \(\log_2 B\) | \(\log_2 L\) | \(\log_2 P\) | \(2^{88}B/L\) | \(2^{152}LH^{3/2}/R^2\) |
| ---: | ---: | ---: | ---: | ---: |
| 165745000 | 165745129 | 165744871 | \(2^{-41}\) | \(2^{-40.5}\) |
| 165744799 | 165745028 | 165744570 | \(2^{-141}\) | \(2^{-141.5}\) |

In the second row the two displayed terms total
\((1/2+1/(2\sqrt2))2^{-140}\), leaving more than
the required margin for the remaining terms. This
paper estimate gives no cost for a simultaneous
search over the later values of \(h\).
