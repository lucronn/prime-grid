# Analytic interpolation after taking the whole slope tail

## Protocol · 2026-12-19

Test whether summing the true normalized powers at a
[slope cut](quadratic_line_radius_strip_singular_grid_cmcutpair.md)
could cancel the
[alternating quotient digit](quadratic_line_radius_strip_singular_grid_cmsecant.md).
Use positive \(n=1\bmod6\), including the production
lengths. Predict that the binary tail quotient retains
the alternation at the second possible digit, including
the odd starting indices for which the preceding digit
vanishes. Test whether a different geometric coordinate
with any leading degree could permit analytic interpolation
of the tails or the individual corrected roots.

Use \(n=1,7\), then 13, 19 and the two production
exponents reduced on short jets only. Compare starts
zero through three and gaps four and eight. Check the
binary tails directly through a short determinant at
starts zero through two. Drop later pairs as a control
on the full tails themselves. Reject the proposed quotient
law on any mismatch. Check the argument independently
on paper. No candidate powers, labels, GPU or cloud.

## The digit after summation and trace

Write \(B=1+z+z^3,\ G_i=B^{-i}\gamma_i\) and use the
coefficient trace from the four-element field. Normalize
the actual determinant derivative by
\[
 T_i=B^{-ni} z^{-n} L_i
     =\sum_{j\ge0} z^{2nj} B^{nj}
                          \operatorname{Tr}_{4/2}(G_{i+j}^n).
\]
This binary series has constant one since
\(\omega^n=\omega\). For a fixed integer start \(i\),
\(e=i\bmod2\) and sufficiently large dyadic \(L\),
\[
 \boxed{\displaystyle
 \frac{T_{i+L}}{T_i}
     =1+(1+e)z^{4L-2}+b_{i,L}z^{4L-1}\bmod z^{4L},
 \qquad b_{i,2L}+b_{i,L}=1.}                                \tag{1}
\]
Indeed the [four-block calculation](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
gives \(G_{u+L}/G_u=1+O(z^{4L-2})\) uniformly in
every integer \(u\ge0\). Thus the terms with \(j\ge1\)
in the difference of the two tails are invisible
modulo \(z^{4L}\), even for \(n=1\). For the first
term the ratio of the roots has coefficients
\(\omega+e,q_L(i)\) at the two displayed degrees.
Odd powering preserves both. The first coefficient
of the difference after taking the trace is
\(\operatorname{Tr}_{4/2}(\omega(\omega+e))=1+e\).
The next coefficient after dividing by \(T_i\) is
\(\operatorname{Tr}_{4/2}(\omega q_L(i))\) plus a
fixed bit from the linear coefficients of \(G_i^n,T_i\).
The secant theorem gives \(q_{2L}(i)+q_L(i)=1\)
eventually, proving (1) even at odd starts.

## No single analytic geometric coordinate

Let \(s\) be any fixed power of two and \(i\) any
fixed nonnegative integer. Let \(A\in1+z\mathbb F_4[[z]]\)
be nonconstant. For \(S=T\) or \(G\) there is no
power series \(H\) over \(\mathbb F_4((z))\), convergent
in a neighborhood of zero, and nonzero Laurent
series \(d\) satisfying
\[
                 H(A^J+1)=d^J S_{i+sJ}/S_i                 \tag{2}
\]
even just for all sufficiently large dyadic \(J\).
This covers arbitrary finite rescaling of the coordinate,
an arbitrary leading order for \(A+1\), and
unnormalized roots and slope tails by adjusting \(d\).
In particular switching the earlier fourth powers to
ordinary first or second powers cannot help. Re-centering
an analytic interpolation in \(A^j\) at any integer
start gives precisely the local form in (2).

Put \(V=A+1,\ \rho=v_z V\). Since \(A^J+1=V^J\),
factor the first nonzero power \(u^b\) out of \(H(u)\)
and replace \(d\) by \(d/V^b\). Comparison of orders
as \(J\) grows forces the resulting \(d\) to be a unit
and the new \(H(0)\) to have order zero. Its limiting
constant is one, since a nonidentity constant in \(d\)
would alternate under squaring.

Write \(H=\sum c_h u^h\). Local convergence implies
\(v_z c_h\ge-C h-C'\) for some fixed constants.
Set \(N=\lfloor4s/\rho\rfloor\). For large \(J\)
the terms \(h>N\) have order greater than \(4sJ\).
Expand the left side of (2) plus \(d^J\) by grouping
the surviving terms according to their powers \(z^{jJ}\).
Up to terms of order greater than \(4sJ\) this gives
\[
 \sum_{j=0}^{4s} z^{jJ}
  \left(([z^j]d)^J+
        \sum_{h=0}^N c_h\,([z^j] V^h)^J\right).              \tag{3}
\]
On each parity of \(\log_2 J\) the parenthesized
Laurent series are fixed, because the coefficients
raised to \(J\) belong to the four-element field.
The right side of (2) plus \(d^J\) has order at least
\(4sJ-2\). Therefore every block \(j<4s\) in (3)
must vanish identically on each parity. Otherwise
the first nonzero one dominates for large \(J\).
At \(j=h\rho<4s\), the nonzero leading coefficient
of \(V^h\) now forces \(c_h\) to be a field constant
by induction, starting at \(h=0\).

At the last block only \(h\rho=4s\) can contribute
either of the negative offsets \(-2,-1\). If there
is such an \(h\), the two digits are the corresponding
digits of \(c_h\) times the **same nonzero scalar**
\(([z^\rho]V)^{hJ}\). Multiplication by \(d^J\) on
the right has no effect there since its constant
is one and its next possible degree is \(J\).
For \(T\) the second digit alternates between zero
and one, which is impossible under this scaling.
For \(G\) the fixed nonzero first digit forces the
scalar to be constant, contradicting the change in
the second digit. This proves the exclusion.

For any finite list of **binary** geometric units
\(A_l\in1+z\mathbb F_2[[z]]\), even a multivariate
locally convergent series in \(A_l^J+1\) fails.
Discard constant units by setting the corresponding
variables to zero. Truncate at total degree \(4s\)
using the same convergence bound. In (3), replace
\(V^h\) by products of the binary inputs raised
to their indicated powers. Their coefficients are
binary, so the negative offsets at \(j=4s\) are fixed
on both parities, even if \(d\) has coefficients in
the larger field. This also contradicts the alternation.
The argument leaves open several simultaneous nonbinary
coordinates or explicit dependence on index digits.
An identity for a single selected bit need not
interpolate the entire series.

## Replay and cost

The [short-jet replay](quadratic_line_radius_strip_singular_grid_cmtailgrid.py)
checked 48 quotient pairs of digits over starts
zero through three and six lengths. All 24 comparisons
gave the next digits \(1,0\) at gaps four and eight.
The leading coefficient vanished at both odd starts.
Nine 16-digit determinant comparisons agreed, and
deleting later pairs changed 36 full tail inputs.
For both production exponents the computation reduced
the powers modulo 96 on 32-digit units only. The
eventual identity follows from the proof, independently
of the small starting gaps tested. Independent review
checked the trace, the analytic truncation, the
triangular coefficient comparison and removal of
a nonunit tilt for the one-variable statement.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmtailgrid.py
~~~

One run used **.13 M4 CPU seconds**, .15 wall, peak
RSS 19,103,744 bytes. No production candidate powers,
accelerator, cloud or training. The exclusion applies
to the whole tails underlying the
[rational-index calculation](quadratic_line_radius_strip_singular_grid_cmrays.md),
including both production lengths. It supplies no
timing improvement for their selected bits.
