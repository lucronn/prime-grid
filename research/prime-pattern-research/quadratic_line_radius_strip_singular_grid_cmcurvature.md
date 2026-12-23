# How accurately can the even slope predict the next scale?

## Protocol · 2026-12-19

The [first-order interpolation](quadratic_line_radius_strip_singular_grid_cmevengrid.md)
after projecting the even slots permits an eventual fixed
number of extra digits. For a locally analytic function
of \(u(j)=Y^{4j}\) its two-point slopes from gaps \(J\)
and \(2J\) would agree to \(4J-O(1)\) digits. Test that
stronger rule using the
[reflection of complementary slopes](quadratic_line_radius_strip_singular_grid_cmbilateral.md).
Write \(L=2J\). Predict an unavoidable discrepancy of
order at most \(L+1+2^{v_2(m-n)-1}\) somewhere among
the three starts \(-1,0,1\) for two distinct lengths
\(m,n=1\bmod6\), for all sufficiently large \(L\).

Check the reflected derivative defect and the two
lengths first at \(7,13\), then \(13,19\) and on
short units at the scheduled exponents. Use dyadic
\(L=4,8\), with a larger gap only if worth its cost.
Compute the negative-start change independently from
positive finite lifts on both sides where feasible.
Require exact agreement in the provable precision.
Test the effect of omitting the cubic multiplier's
reflection defect. Check whether a single length is
already forced to show the discrepancy by the leading
coefficient. No target-size powers, training or GPU.

## A two-length obstruction to a second-order expansion

Use \(Y=1+z,\ B=1+z+z^3,\ \sigma z=z/Y\),
and \(\iota F=\overline{F(\sigma z)}\), where the
bar conjugates coefficients over the binary field.
Let \(\Pi=1+Y\partial_z\) retain just the even group
powers, **without** halving exponents. This is linear
over the series in \(z^2\) with four-element coefficients,
commutes with \(\iota\), and loses at most one digit of
precision. On binary series it equals the square of
the even section.

For \(i=-1,0,1\), write \(i=\epsilon+2j\), with
\(\epsilon\in\{0,1\}\). Let \(S_{i,n}(J)\) be
the slope in (2) of the
[even-grid calculation](quadratic_line_radius_strip_singular_grid_cmevengrid.md)
for length \(n\) and gap \(J\). Take two distinct
positive odd lengths \(m,n\) equal to one modulo six,
both at least seven. Let \(b=2^{v_2(m-n)}\). For
dyadic \(L\ge4,\ J=L/2,\ 2L+2+b<4L-2\), one has
\[
 \boxed{\displaystyle
 \min_{\substack{i=-1,0,1\\d=n,m}}
 v_z\big(S_{i,d}(2J)+S_{i,d}(J)\big)
                 \ \le\ L+1+b/2 .}                            \tag{1}
\]
A second-order expansion with remainder bounded by a
constant times the square of the node distance would
require order at least \(4J-O(1)=2L-O(1)\) at each
of these finitely many starts. In particular local
analytic interpolation in the given variable cannot
hold at all three starts for both lengths. At most
one length in this entire congruence class can have
the stated second-order bound at all three starts.
This argument allows one exceptional length.

### The defect under reflection

Use \(E_L,D_i\) of the
[phase calculation](quadratic_line_radius_strip_singular_grid_cmphase.md).
Write \(H_L(i)=E_L(i)+E_{2L}(i)+D_i\) and
\[
                    K_i=\Pi\big(z\gamma_i H_L(i)\big).
\]
Here all \(K_i\) refer to the same gap \(L\).
For \(k=-1-i\) the exact reflection gives
\(\iota\gamma_k=Y^{-2i-1}\gamma_i^{-1}\).
Put \(C=Y^2 B(z)/B(\sigma z)\). One has
\[
 C=1+\frac{z^6+z^7+z^8}{1+z^2+z^3}.
\]
Substitute the reflection at the two endpoints of
the gap into the definition of \(E_L\). This gives
\[
 \iota E_L(k)=Y^{4L-2}\left(C^L E_L(i-L)
                                +z^{2-4L}(C^L+1)\right).
\]
The [period identity](quadratic_line_radius_strip_singular_grid_cmnextdigits.md)
allows replacement of \(i-L\) by \(i\) modulo
\(z^{4L-2}\). Also \(\iota D_k=Y^{-2} D_i\) by
differentiation. Since \(C^L+1\) starts at \(6L\),
the first discrepancy in
\(\iota H_L(k)+Y^{-2}H_L(i)\) occurs at \(2L+2\)
with coefficient one. The analogous term from gap
\(2L\) starts later. Multiplying by
\(\iota(z\gamma_k)\) raises that degree by one
to an odd number. The projection then lowers it by
one with leading coefficient \(\omega^{-1}\). The
other multiplier is a square. Therefore
\[
 \boxed{\displaystyle
 v_z\big(\iota K_k+Y^{-2i-4}\gamma_i^{-2}K_i\big)=2L+2 .}     \tag{2}
\]
Deleting the cubic reflection defect would miss this
entire digit. In particular at least one of \(K_0,K_{-1}\)
has order at most \(2L+2\).

### Recovering the four-element coefficient from two traces

For each length \(d\) write \(W_{i,L}^{(d)}\) for
the normalized whole-tail difference in the phase
calculation. Define the binary series
\[
 Q_i(d)=\Pi\left(z^{3-d}
                   (W_{i,L}^{(d)}+W_{i,2L}^{(d)})\right).
\]
By the slope identity,
\[
 Q_i(d)=\big(B^{dj}Y^{4j}(S_{i,d}(J)+S_{i,d}(2J))\big)^2.
\]
Cancel the common later pairs in two adjacent tails.
Since \(d\) is odd, the linear term of the powered
quotient gives
\[
 Q_i(d)+z^{2d}Q_{i+1}(d)
      =\operatorname{Tr}_{4/2}\big(\gamma_i^{d-1}K_i\big)
                                             \bmod z^{4L-2}.   \tag{3}
\]
Indeed the first term before projection is
\(z\operatorname{Tr}_{4/2}(\gamma_i^d(E_L+E_{2L}))\).
Terms quadratic in the error start at \(4L-1\) or
later before projection. Adding \(D_i\) does not change
the projected term: \(z\gamma_i^d D_i\) equals
\(Y(z^3\gamma_i^d)'\), killed by \(\Pi\).
The factor \(\gamma_i^{d-1}\) passes through \(\Pi\)
because it is a square.

The two trace forms on \(K_i\) in (3) have determinant
of order exactly \(b\). In fact after removing units this
is the order of \(\gamma_i^{m-n}+\bar\gamma_i^{m-n}\).
Assume \(m>n\) by interchange. At exponent \((m-n)/b\),
an odd multiple of three, the two constants agree
and the linear terms differ by one because
\(\gamma_i=\omega+z+O(z^2)\). Now raise to power \(b\).
The trace pairing on the constant field is nonsingular.
Thus inversion loses at most \(b\) digits by the
two-by-two adjugate formula. If all six \(Q_i(d)\)
had order greater than \(2L+2+b\), then (3) would
give both \(K_0,K_{-1}\) order greater than \(2L+2\),
contradicting (2). This proves (1).

For a single length the leading coefficients alone
allow cancellation. For instance \(K_0,K_{-1}\)
both starting at degree \(2L+2\) with coefficient
one satisfy the leading constraint \(1+\omega=\omega^{-1}\)
in (2) and both leading traces then vanish. This is
a possibility allowed by the leading equation.

One can specify the entire exceptional value required
for this cancellation. Put \(g=\gamma_i\),
\(P_i=\Pi(zg)\), \(A_L=z^{2-4L}(C^L+1)\).
Keeping the full precision in (2) gives
\[
 K_i+g^2 Y^{2i+4}\iota K_k=A_L P_i\bmod z^{4L-2},
\]
since \(A_L\) is a square. If both adjacent trace
forms in (3) at the reflected starts vanish modulo
\(z^p,\ p\le4L-2\), write \(K_i=g^{1-n}a\bmod z^p\)
with binary \(a\), using the kernel of the trace.
Substitute into the reflected trace condition to get
\[
 K_i=A_L g^{1-n}
       \frac{\operatorname{Tr}_{4/2}(g^{-n-1}P_i)}
            {\operatorname{Tr}_{4/2}(g^{-2n})}
                        \bmod z^p .
\]
The denominator is a unit. In particular a measured
order below \(2L+2\) in either \(K_i\) precludes
this cancellation for every length once \(p\)
exceeds that order. At any dyadic \(L\ge8\), at
most one residue class of lengths modulo \(2L\)
can have all three \(Q_i\) of order greater than
\(3L+2\). Otherwise \(b\le L\) and (1) contradicts
that claim.

## Measurements and price

For \(332192845,332981293\) the length difference
is \(788448=32\cdot24639\), so (1) gives **\(L+17\)**
for all dyadic \(L\ge32\). At \(L\) large this is
roughly half the number of digits required by the
proposed second-order bound. It concerns six nearby
slopes; the proof does not identify one particular
production bit that must be hard.

The [replay](quadratic_line_radius_strip_singular_grid_cmcurvature.py)
lifted the positive indices at both ends of each
needed gap, using reflection only to supply the
initial unit at \(-1\). The reflected discrepancies
at \(L=4,8\) had exact orders 10 and 18 with leading
coefficient \(1+\omega\). At both complementary
starts the actual \(K_i\) began at degrees two and
fourteen respectively, with leading coefficient
\(\omega\). All 20 adjacent-tail comparisons passed.
At the three starts and all five lengths the
compressed slope discrepancies had exact orders
one and seven at those two gaps. The pairs \(7,13\)
and \(13,19\) fall within (1) there. The two
production exponents were tested on short units;
the bound for their larger separation follows
from the proof. Independent review checked the
unit prefactors, the first reflected defect, the
nonlinear error and the determinant loss.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcurvature.py
~~~

One run used **1.06 M4 CPU seconds**, 1.08 wall,
peak RSS 20,119,552 bytes. No production candidate
powers, accelerator, cloud or training. Joint
identities using the original branches, or a
method for the single requested coordinate, remain
outside this interpolation test.
