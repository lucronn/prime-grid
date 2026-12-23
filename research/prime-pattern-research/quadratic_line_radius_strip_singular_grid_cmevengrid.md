# A differentiable coordinate for the even slots

## Protocol · 2026-12-19

Apply the [two-phase law](quadratic_line_radius_strip_singular_grid_cmphase.md)
before extracting the even group exponents. The
[whole-series obstruction](quadratic_line_radius_strip_singular_grid_cmtailgrid.md)
uses a digit that cancels in this projection. Test
whether the normalized even part is strictly differentiable
on each parity of slope indices in a fourth-power
coordinate, and whether its derivative at the even
indices is a unit. Test the exact predicted orders
of pair differences for \(j=0,\ldots,7\) on each
parity of \(j\), including differences six and both
parities of slope indices. Use \(n=7\), then 13
and 19 with production exponents reduced on short
units. Compare the actual group projection to additive
digit pairs, and drop the geometric correction as a
control. Require exact agreement. Price the precision
needed to distinguish the requested indices, and
state which part of the projected calculation remains
open. No large powers, new prime labels, GPU or cloud.

## A derivative on the actual even section

Take odd \(n\ge3\), and write \(L_i\) for the normalized
tail in the [phase theorem](quadratic_line_radius_strip_singular_grid_cmphase.md).
Let \(\mathcal C_0\) mean the even section in \(Y=1+z\):
\[
          \mathcal C_0(f^2+Yg^2)=f .
\]
This retains the even group exponents and halves them.
Equivalently the coefficient at \(z^b\) is the sum
of the input coefficients at \(2b,2b+1\). It is a
continuous binary linear operator on formal series.
Put \(B=1+z+z^3\) and fix \(\epsilon=0,1\).
For \(j\in\mathbb Z_2\) define
\[
 u(j)=Y^{4j},\qquad
 f_\epsilon(j)=B^{-nj}\mathcal C_0(z^{3-n}L_{\epsilon+2j}).
                                                                    \tag{1}
\]
These functions of \(u(j)\) are **strictly differentiable
on their set of nodes**. That is, the divided difference
between two distinct nodes tends to the derivative at
a node whenever both approach it. The derivative is
continuous. This concerns the values on this compact
set, without assuming extension to an ambient disc.

For a dyadic \(J\ge2\) the two-point slope is exactly
\[
 \frac{f_\epsilon(j+J)+f_\epsilon(j)}{u(j+J)+u(j)}
  =\frac{B^{-nj}}{Y^{4j}}\,
       \mathcal C_0\big(z^{3-n} W_{\epsilon+2j,2J}\big),       \tag{2}
\]
where \(W_{i,L}=z^{-4L}(B^{-nL}L_{i+L}+L_i)\).
Indeed \(Y^{4J}+1=z^{4J}\), and a square can be
moved through \(\mathcal C_0\) by taking its root.
The coefficient \(3-n\) is even. It is legitimate
to multiply by \(z^{3-n}\) since the two series on
the right before this shift start at order at least
\(n-2\). The difference of \(W\) at successive scales
converges uniformly to \(Y L_i'\), which has zero
even section since \(L_i'\) is a square. Thus the
successive slope differences tend to zero uniformly.
The nonarchimedean triangle inequality gives uniform
convergence of (2) to a continuous function \(g(j)\).

For two indices differing by an odd positive multiple
of \(J\), telescope the numerator and denominator in
steps of \(J\). Each denominator step has order \(4J\)
and the sum also has order \(4J\), since the multiplicity
is odd. The error after subtracting \(g(j)\) times
the total denominator is bounded by the largest step
error, including the uniform variation of \(g\) on
\(j+J\mathbb Z_2\). Dividing by the total denominator
preserves the uniform convergence estimate. Approximate
any odd two-adic multiple by odd positive multiples.
This proves strict differentiability.

### An exact distance on half the slopes

Suppose now \(n=1\bmod6\), as for both production
lengths. For \(J\ge2\) the
[leading quotient digit](quadratic_line_radius_strip_singular_grid_cmuniform.md)
implies
\[
     [z^{n-2}]W_{\epsilon+2j,2J}
       =\operatorname{Tr}_{4/2}(\omega(\omega+\epsilon))
       =1+\epsilon.
\]
Indeed only the first pair can occur at this order.
The series inside the section in (2) starts at order
at least one. Its linear coefficient is therefore
the constant of the section. The slopes for
\(\epsilon=0\) are units, and those for \(\epsilon=1\)
are divisible by \(z\). Telescoping an odd number of
steps and passing to the limit gives, for any distinct
\(a,b\) of the same parity, \(J=2^{v_2(a-b)}\),
\[
 \begin{aligned}
 v_z(f_0(a)+f_0(b))&=4J=v_z(u(a)+u(b)),\\
 v_z(f_1(a)+f_1(b))&\ge4J+1 .
 \end{aligned}                                                \tag{3}
\]
In particular the even-start map preserves distances
on each of the two parity classes. The normalization
in (1) matters. Without \(B^{-nj}\) the first discrepancy
is at \(J+1\), since \(v_z(f_\epsilon(j))=1\)
and \(v_z(B^{n(a-b)}+1)=J\).

## What the derivative computes

At any fixed extra precision \(h\), slopes for \(J/2\)
and \(J\) with \(J\ge4\) eventually agree modulo \(z^h\), uniformly
in the base. Equivalently
\[
 f_\epsilon(j+J)=f_\epsilon(j)
      +z^{2J}\big(f_\epsilon(j+J/2)+f_\epsilon(j)\big)
                                                \bmod z^{4J+h}.
\]
This predicts additional digits of a **difference**
from the preceding scale. It requires the base value
to the full requested precision.

In the rational-index construction let \(\xi=x/n\),
\(\epsilon=\xi\bmod2,\ j=(\xi-\epsilon)/2\).
The true even section of \(F_x=z^{2x}L_\xi\) is
\[
              z^{x+(n-3)/2} B^{nj} f_\epsilon(j).
\]
To supply that entire section at the low width
\(D=2^{165309973}\), the needed precision on
\(f_\epsilon\) is \(P=D/2-x-(n-3)/2\).
Rounding the argument of \(f_\epsilon\) to a fixed
residue modulo \(D/8\) suffices by (3). Keep the
external factor exact using the ordinary integer
\(nj=(x-n\epsilon)/2\). For even starts, modulo \(D/16\)
cannot suffice for the whole normalized series by
the equality in (3), since \(D/4<P\). This says
nothing about the necessity of that precision for
one projected bit. At \(x=0\) the unknown base value
itself contains the desired group coordinate.
The derivative alone gives no affordable base evaluator.

## Checks and price

The [replay](quadratic_line_radius_strip_singular_grid_cmevengrid.py)
matched 80 group projections and 120 pair differences,
including 20 with gap six. All 60 even-start differences
gave equality in (3). All 60 odd-start differences had
at least the extra digit. Omitting the tilt gave the
predicted earlier discrepancy in all 120 cases.
The two production exponents were reduced on short
units after removing the common power of \(z\).
Independent review checked the slope limit, the
gap-two exception and the precision of the external tilt.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmevengrid.py
~~~

One run took **.20 M4 CPU seconds**, .21 wall, peak
RSS 18,939,904 bytes. No production candidate powers,
training, accelerator or cloud.
