# Opposite slopes of a completed transfer determinant

## Protocol · 2026-12-19

At each two-adic cut \(\xi\), extend the normalized
spectral roots to negative indices by the proved
dyadic congruences. Complete the finite left side of the
[Laurent determinant cut](quadratic_line_radius_strip_singular_grid_cmcutpair.md)
by an infinite product. Predict that one shift of \(\xi\)
corresponds to two Laurent positions after normalization
and that only two coefficient functions are needed.
Require the positive logarithmic derivative to match
the true slope tail. Check the negative derivative using
reciprocal roots. Compare both with deleting the added
negative factors, and check the shift on rational starts.

Test whether reflection replaces the reciprocal roots by
the original ones. Compare \(\gamma_{c-i}\) with
\(\gamma_i(\sigma z)^{\pm1}\) and its coefficient
conjugate, allowing a common unit and geometric multiplier
in \(i\). Use \(c=-1,0,1\) for the adjacent left slope,
negative index, and complementary overshoot. Test the
identity substitution, inversion of \(1+z\), and exchange
of the two small branches above \(z^2(1+z)\). Fit at
zero and one, reject at the first error on indices two
through seven and report the result on eight through
fifteen. Use at most 32 digits. For the determinant
and tail checks use small integer cuts, then rational
starts of odd denominators 3, 5, 7, 9 and 13.
Account for access to the normalized coefficients at
the alternate height, including any left tail lost by
a finite truncation. No target powers, new prime labels,
fitting of a predictor or accelerator.

## Exact reflection from a finite inverse transpose

Put \(Y=1+z,\ \sigma z=z/Y\), so \(\sigma Y=Y^{-1}\).
A bar conjugates the coefficients in the four-element
field. The [dyadic congruences](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
extend the normalized roots \(\gamma_i\) continuously to
all \(i\in\mathbb Z_2\). The reflection is
\[
 \boxed{\gamma_{-1-i}(z)\,\overline{\gamma_i(\sigma z)}
                       =Y^{2i+1}.}                              \tag{1}
\]
For integral indices, put
\(\lambda_i=z^{2i+1}\gamma_i\), allowing negative slopes.
Then \(\lambda_{-1-i}(z)\overline{\lambda_i(\sigma z)}=1\).
The powers of units congruent to one at noninteger
indices are defined by their continuous binary powers.

### The two branches

Use the [Möbius transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md)
on \(N=2^h\) states. For \(x,x+N/2\) the two destinations
coincide branch by branch. Each branch maps the first
half of the inputs bijectively to its own parity of the
outputs, since its difference at \(x,x'\) has valuation
\(1+v_2(x-x')\).
The first weight has exponent \(2\log_5(1+4x)\), so
the two exponents differ by \(N\bmod 2N\). The second
weight is constant.

Use a lift \(A\) of the transfer over binary power
series, with the following blocks at each pair of rows
and its pair of destination columns. Choose \(a,b\) to
be the true weights of the first row. Then
\[
        A:\ \begin{pmatrix}a&b\\Y^N a&b\end{pmatrix},
 \qquad
        \widetilde A=z^N A^{-{\rm t}}:\
          \begin{pmatrix}a^{-1}&Y^N b^{-1}\\a^{-1}&b^{-1}\end{pmatrix}.
                                                                    \tag{2}
\]
Indeed \(1+Y^N=z^N\) and all row and column pairs
are disjoint. The matrices retain the original state
labels. These are block descriptions of entries,
without a change of labels in the eigenvalue problem.
The lift \(A\) agrees with the true transfer on these
states modulo \(z^{2N}\).

Compare \(\widetilde A\) with \(A(\sigma z)\).
The difference is \(z^N\) times the second branch of
\(A(\sigma z)\) on the top half and its first branch
on the bottom half. In the binary Mahler basis
\(f_j(x)=\binom{x}{j}\bmod2\), the two selectors
are \(1+f_{N/2}\) and \(f_{N/2}\). Multiplication by
\(f_{N/2}\) sends \(f_j\) to \(f_{j\ {\rm OR}\ (N/2)}\),
increasing the index by at most \(N/2\).

### Fixed precision about two complementary slopes

Here are details ensuring that the finite inverse
comparison survives normalization. For a matrix \(B\)
in the Mahler basis use the scaled entries
\[
           B'_{mj}=z^{2\lfloor j/2\rfloor-2m} B_{mj}.
\]
They are integral branch by branch for the true
[scaled transfer](quadratic_line_radius_strip_singular_grid_cmslope.md).
Restricting state arguments to the first \(N\) integers
preserves the Mahler entries with \(m,j<N\), since
entry \(m\) uses just arguments zero through \(m\)
and the destination basis elements use only the low
\(h\) bits. Lifting the weights with error \(O(z^{2N})\)
preserves integrality throughout. Replacing \(z\) by
\(\sigma z\) changes the scaling by units. The extra
selector term for \(\widetilde A\) remains integral
after scaling, since \(z^N\) pays for the index increase
of at most \(N/2\). The row \(m\) errors relative to
the true scaled entries have orders at least
\(2N-2m\) for \(A\) and \(N-2m\) for \(\widetilde A\)
at the corresponding variables.

For a cut index \(k\ge0\), compare the determinants
normalized by \(z^{2k(k+1)}\) after substituting
\(t=u z^{-2k-1}\). Use \(\sigma z\) in both places
for the inverse comparison. A set \(S\) of principal
indices contributes its scaled minor with order at least
\[
       2k(k+1)+\sum_{j\in S}(2\lceil j/2\rceil-2k-1).
\]
The minimum is \(-1\), at \(S=\{0,\ldots,2k\}\).
For precision \(z^P\) one may omit every set reaching
\(2k+P+2\) or higher. On the other sets entrywise
agreement modulo \(z^{P+1}\) suffices. This comparison
also applies to the infinite determinant by passing
to larger finite sections.

Fix \(i\ge0\) and take
\[
       k=N/8+i,\qquad l=N/2-1-k,\qquad s=2k+1.
\]
For all sufficiently large \(N\) the inverse comparison
at \(k\) and the direct one at \(l\) meet those
precision bounds, since the largest retained row is
respectively \(N/4+O(P+i)\) and \(3N/4+O(P+i)\).
The normalized determinant modulo \(z\) at a center
\(k\) is \(u^{2k}(1+u+u^2)\). Its two nonzero roots
are simple, so their reciprocal units agree through
the claimed precision by lifting. Thus \(\widetilde A\)
has an eigenvalue \((\sigma z)^s\) times a unit
congruent to \(\gamma_k(\sigma z)\bmod z^P\).
The corresponding eigenvalue of \(A\) is \(z^N\)
divided by this eigenvalue. It has order
\(N-s=2l+1\) and leading unit \(\omega^{-1}\), so
its normalized unit agrees with \(\overline{\gamma_l}\).
Consequently
\[
             \overline{\gamma_l(z)}\gamma_k(\sigma z)
                         =Y^s\bmod z^P .
\]
Taking \(N\) through arbitrarily large powers of two
gives \(k\to i,\ l\to-1-i\) two-adically. Conjugate
and use continuity to obtain (1) first at integer
starts, then throughout \(\mathbb Z_2\).

## One shared coefficient sequence

Write \(C(t,z)=\det(1+t\mathcal A)\). At any
\(\xi\in\mathbb Z_2\) define the Laurent product
\[
 K_\xi(t,z)=\prod_{j\ge0}\prod_{\eta=\mathrm{id},\,\mathrm{bar}}
  (1+t z^{2j+1}\eta(\gamma_{\xi+j}))
  (1+t^{-1}z^{2j+1}/\eta(\gamma_{\xi-1-j})) .
\]
Only finitely many factors matter at each precision.
By (1),
\[
 K_\xi(t,z)=K_{-\xi}(Y^{2\xi}/t,\sigma z),\qquad
 K_0(t,z)=C(t,z)C(t^{-1},\sigma z).                           \tag{3}
\]
The positive logarithmic derivative is unchanged by
the entire negative half. For \(n>0\) put
\(\mathcal L_m(K)=[t^m]t\,\partial_t K/K\). Then
\[
 \mathcal L_n(K_\xi)=L_\xi
 =\sum_{j\ge0}z^{(2j+1)n}
                  \operatorname{Tr}_{4/2}(\gamma_{\xi+j}^n),
 \qquad
 \mathcal L_{-n}(K_\xi)=Y^{2n\xi}L_{-\xi}(\sigma z).
                                                                    \tag{4}
\]
At nonnegative integer starts \(L_\xi\) is exactly
the [original one-sided cut](quadratic_line_radius_strip_singular_grid_cmcutpair.md).
Its finite negative half omits the factors with
\(j\ge\xi\) in the second product. In particular
omitting them can change the negative derivative.

Let \(q(k)=\lceil k^2/2\rceil\). The coefficient at
\(t^k\) has exact order \(q(k)\). In either direction
the cheapest choice fills the consecutive costs
\(1,1,3,3,\ldots\) and an unpaired last term has
leading trace one. Using both directions increases
the order. Normalize
\[
 b_{\xi,k}=z^{-q(k)}[t^k]K_\xi/[t^0]K_\xi,\qquad
                     d_k=b_{0,k}.
\]
Moving one pair across the boundary gives
\[
 K_{\xi+1}(t,z)=
 \frac{z^2t^{-2}}{\gamma_\xi\overline{\gamma_\xi}}\,
                         K_\xi(z^{-2}t,z).
\]
The quadratic orders ensure that this substitution
converges coefficientwise. Since \(q(k+2)=q(k)+2k+2\),
one obtains \(b_{\xi+1,k}=b_{\xi,k+2}/b_{\xi,2}\).
Iteration in either direction gives
\[
 b_{a,k}=\frac{d_{2a+k}}{d_{2a}}\quad(a,k\in\mathbb Z),
 \qquad d_{-k}(z)=Y^{-q(k)}d_k(\sigma z).                      \tag{5}
\]

The sequence \(d\) itself has a continuous extension.
For dyadic \(M\ge2\), translating every index by \(M\)
multiplies positive root units by \(Y^M\bmod z^{2M}\)
and their reciprocals by \(Y^{-M}\) at the same
precision. Each product term for the coefficient
\(t^k\) costs at least \(q(k)\) before this change.
After normalization, (5) therefore gives
\[
             d_{j+2M}=d_{2M}Y^{Mj}d_j\bmod z^{2M}.            \tag{6}
\]
Here \(d_4=1\bmod z^2\) since the leading two
conjugate pairs each have norm \(1+z\bmod z^2\),
the next choice costs two more digits and
\([t^0]K_0=1\bmod z^2\). Using \(j=2M\) in (6)
proves \(d_{2M}=1\bmod z^M\) by doubling.
Thus the period modulo \(z^M\) divides \(2M\).
It cannot divide \(M\) for \(M\ge4\): use (6) at
\(M/2\), first at \(j=0\) and then \(j=1\), which
would force \(Y^{M/2}=1\bmod z^M\). At \(M=2\)
one has \(d_2=1+z\bmod z^2\). So the least period
is **exactly \(2M\)**. By continuity, for arbitrary
two-adic starts the normalized Laurent coefficients are
\[
 \boxed{\displaystyle
       \frac{[t^j]K_\xi}{[t^0]K_\xi}
                  =z^{q(j)}\frac{d(2\xi+j)}{d(2\xi)}.}         \tag{7}
\]
This describes the whole family with one sequence.
The period controls the required index digits. It
does not by itself supply those coefficient values.

## Two complementary starts from the same window

At the [fixed overshoot](quadratic_line_radius_strip_singular_grid_cmrays.md)
\(\xi=x/n\), the power of \(Y\) in the definition
of \(F_x\) cancels because \(n\xi=x\). For \(0<x<n\),
(4) gives
\[
 \boxed{\displaystyle
 F_x(z)=z^{2x}\mathcal L_n(K_\xi),\qquad
 F_{n-x}(\sigma z)=z^{2(n-x)}\mathcal L_{-n}(K_{\xi-1}).}        \tag{8}
\]
The second center is \(\xi-1\), since its negative
is \(1-\xi\). On the group ring, \(\sigma\) negates
the address, hence fixes zero and the half-period
coordinate. For the two requested low-zero sections
the same slot can be used on both sides. At \(x=0\)
the single positive half gives the original cone trace.

By (7), these two expansions use the same indices of
\(d\) shifted by two positions. For equal precision
their union needs only two extra positions beyond one
window, with scalar normalization immaterial to a
logarithmic derivative. The two Laurent inversions are
different. Moving between expansions crosses a pair of
slopes, so simply taking the negative derivative at
the first center can give the wrong answer.

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
let \(P=2^{165309973}\) for the two low arrays.
A complete window for (7) at this precision has
\(|j|\le 2^{82654987}-1\). Even the core
\(|j|\le 2^{82654986}\) leaves at least \(P/2\)
digits per normalized entry before the factor \(z^{q(j)}\).
The index period at that precision is \(P\). For
two core addresses \(2x/n+j,\ 2x'/n+j'\) to coincide
modulo \(P\) requires \(n(j-j')+2(x-x')=0\bmod P\).
The absolute value is below \(P\). Since \(n\) is odd
and \(0\le x,x'<n\), equality requires \(x=x',j=j'\).
Opposite addresses give precisely the complementary
pair with the index shift in (8), or a reflection
within the zero start. Thus these two symmetries
save about half the distinct addresses of the dense
construction. Even one bit at each position of one
core exceeds the \(2^{61}\)-bit traffic allowance.
This counts explicit coefficient windows, leaving
open a direct recurrence for the selected sections.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmbilateral.py)
checked 126 finite two-row blocks. Of 36 reflection
models, only the one in (1) matched both ranges.
The other 35 first disagreed in degrees 4, 6, 8 or
10 on each range. The exact multiplier then matched
all 32 residue classes to 32 digits. The completed
products passed 352 coefficient shifts, 64 reflections,
256 period checks, 192 direct cone slots and 1,024
complementary group slots. Removing the negative half
changed all 38 negative tails. Using the wrong center
changed 27 complementary series. An independent
review of (2) checked the selector degree bound, the
one-digit loss in determinant normalization and
the conjugate choice at the opposite slope.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmbilateral.py
~~~

The model pilot, multiplier identification and replay
used .33, .04 and .70 M4 CPU seconds. Total **1.07
M4 CPU seconds**, 1.12 summed wall, peak RSS
19,857,408 bytes. No production powers, model training,
GPU or cloud. A next test is whether the binary
sections of \(d\) close on a small set of functions
after the reflection and shift in (5)–(6).
