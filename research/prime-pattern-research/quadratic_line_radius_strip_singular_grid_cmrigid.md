# Interpolation on fourth powers of the cyclic coordinate

## Protocol · 2026-12-19

The spectral ratio at dyadic separation \(L\) starts
to depend on the index at order \(4L-2\) after division
by the cubic unit \(B=1+z+z^3\). A function of
\[
       u_i=\frac{(1+z)^{4i}+1}{z^4}
\]
changes argument at order \(4L-4\). Test whether
\(S_i=B^{-i}\gamma_i\) is given on these points by
a restricted power series over the four-element
coefficient ring with nonnegative \(z\)-orders.
A second proposed argument is
\(u_i=(B^{4i}+1)/z^4\). For either coordinate all
Newton divided differences would have to be integral.
The denominators are known exactly. Check the first
twelve coefficients at 64 digits, stopping when
relative precision is exhausted. Compare consecutive
windows beginning at 0 and 4 and test the (uncorrected)
linear-unit normalization as a negative control. Verify
any adverse leading digit by clearing all denominators
and by a separate short computation. If neither argument
works globally, inspect the two index parities separately
and determine whether adding finitely many negative
powers or changing the common unit could recover the
model. Do not infer that a few negative coefficients
exclude every convergent interpolation. No fitting,
large variables, accelerator or cloud.

### Low-order rejection after the pilot

For the cubic normalization both proposed variables
gave fourth and eighth divided-difference orders
\(-4\) and \(-17\). Splitting by parity and rescaling
the variable to \((Y^{8j}+1)/z^8\) still gave order
\(-1\) at the fourth divided difference on each parity.
Test a stronger obstruction allowing any common unit
of constant one in place of \(B\), even separately
on each parity. Vary the base \(Y\) in the argument
among arbitrary units with nonzero linear coefficient.
Use the odd digits 7, 15 and 31 of the small quotients
to try to defeat every such normalization. Check the
divided differences by an independent triangular
recurrence with explicit precision propagation.

## A necessary condition for the proposed interpolation

Write \(G_i=B^{-i}\gamma_i\). Allow \(A,d\) to be
arbitrary series over the four-element field with
\(A(0)=d(0)=1\) and \(v_z(A+1)=1\). The proposed
full-grid sequence, up to a common constant unit, is
\[
  S_i=d^iG_i/G_0,\qquad u_i=(A^{4i}+1)/z^4 .
\]
This includes dividing \(\gamma_i\) by the \(i\)-th
power of any series unit with constant one. On parity
\(p\in\{0,1\}\) allow instead
\[
  S_i=d^iG_{p+2i}/G_p,\qquad u_i=(A^{8i}+1)/z^8 ,
\]
with a new choice of both units on each parity.
This rescales each parity disc back to unit size.

If \(S_i=F(u_i)\) with \(F(U)=\sum a_j U^j\)
and \(v_z(a_j)\to\infty\), every divided difference
of \(S\) has order at least \(\inf_j v_z(a_j)\).
Indeed the divided difference of a monomial of degree
\(j\) at \(k+1\) nodes is zero for \(j<k\), otherwise
the complete homogeneous polynomial of degree \(j-k\)
in the nodes. This follows by differencing the
geometric series \(1/(1-UX)\) successively at the nodes.
All nodes here are integral and the bound passes
to convergent sums.

For either exponent \(b=4,8\) put \(Z=A^b=1+t\).
Let \(E\) advance the sequence index. The order of
the \(k\)-th divided difference starting at zero is
\[
 v_z\left(\left[\prod_{j=0}^{k-1}(E+Z^j)\right]S_0\right)
       - b\sum_{j=1}^k(2^{v_2(j)}-1).                       \tag{1}
\]
In this notation \(E^j S_0=S_j\). In the divided
difference recursion the denominator gap at start
\(i\) is \(Z^i(Z^k+1)/z^b\). Inductively after \(k\)
steps the prefactor at \(i\) is \(Z^{-ki}\) times
a unit independent of \(i\) and the common inverse
product of the \(k\) gaps at zero. This gives the
operator in (1), since at each successive shift the
two neighboring prefactors have ratio \(Z^{-k}\).

## Three finite quotient checks

Only the following digits of the actual roots enter
the argument. They can be verified by the
[normalized jet equations](quadratic_line_radius_strip_singular_grid_cmslope.md)
through 32 digits on indices zero through nine.
For \(p=0,1\) they are
\[
 \begin{aligned}
 G_{p+2}/G_p &=1+z^4+(\omega+p)z^6+z^7 \pmod {z^8},\\
 G_{p+4}/G_p &=1+(\omega+p)z^{14} \pmod {z^{16}},\\
 G_{p+8}/G_p &=1+(\omega+p)z^{30}+z^{31} \pmod {z^{32}} .
 \end{aligned}                                               \tag{2}
\]
The middle line also holds at \(p=2,3\) with the
coefficient taken modulo two in its integer part.
An independent depth-eight cone determinant through
degree 28 at precision 512 and direct coefficient
lifting reproduced these digits. At \(i\le9\)
the first omitted degree costs at least
\(\lceil29^2/2\rceil+180-19\cdot29=50\) at index
nine and more at smaller indices. Loss from the
512-digit truncation at included degrees leaves
at least \(512+180-19\cdot28=160\) digits.
In particular the terminating odd digits \(1,0,1\)
are independently resolved.

## An eighth divided difference that always has a pole

First take \(b=4\). Multiplication over the binary
field gives modulo \(t^8\)
\[
 \prod_{j<8}(E+(1+t)^j)=
 E^8+1+t^4(E^4+1)+t^6(E^6+E^2)
                  +t^7(E^3+E)(E^4+1).                       \tag{3}
\]
The [replay](quadratic_line_radius_strip_singular_grid_cmrigid.py)
also checks this polynomial by direct multiplication.
Since \(t\) is a fourth power, the remainder costs
at least 32. The coefficient at **degree 31** in
(3) acting on the normalized input is always one.

* \(S_8+1\) contributes one by (2). The factor
  \(d^8\) has no positive degree below eight, and
  contributes only multiples of eight.
* \(t^4(S_4+1)\) cannot contribute because \(S_4\)
  has no odd digit through 15.
* \(S_6+S_2=S_2(1+d^4 G_6/G_2)\). The bracket
  starts at order at least four and has no odd digit
  through seven. Also \(S_2\) has no odd digit below
  seven. Thus \(t^6(S_6+S_2)\) misses degree 31.
* Both \(S_7+S_3\) and \(S_5+S_1\) have order at
  least four by the middle line of (2) and \(d^4\).
  They cost at least 32 after multiplication by \(t^7\).

The denominator order in (1) is 48. Hence the eighth
divided difference has order **at most \(-17\)**
uniformly over all of these units. Any restricted
interpolant in this coordinate must spend at least
17 negative powers of \(z\) somewhere among its
coefficients.

### Separate parity classes

For \(b=8\), use
\[
 \prod_{j<4}(E+(1+t)^j)=
 E^4+1+t^2(E^2+1)+t^3(E^3+E)\pmod {t^4}.
\]
Here \(v_z t=8\). If \(v_z(d+1)<4\), the first
term has order \(4v_z(d+1)<16\), strictly lowest.
Otherwise \(S_4+1\) contributes one at degree 31.
The factor \(S_2+1\) has no odd digit through 15,
and \(S_3+S_1\) has order at least eight since
\(d^2+1\) does and \(G_{p+6}/G_{p+2}\) agrees with
one through degree 13. Thus the numerator has order
at most 31 against 32 in the denominator. Each
parity separately still requires at least one
negative degree. If \(d(0)\ne1\) the full and parity
numerators have nonzero constant \(d(0)^8+1\) and
\(d(0)^4+1\), giving the same exclusions immediately.
The proof excludes integral restricted
interpolation in these coordinates. Whether a fixed
finite pole allowance suffices for all orders remains
open.

## Replay and price

For both \(A=1+z\) and \(A=B\), \(d=1\), the first
eleven full-grid orders were
\(1,0,1,-4,-3,-4,-3,-17,-16,-17,-16\).
The first seven on each parity were
\(4,4,8,-1,3,3,7\). Dividing by the linear unit
instead of the cubic gave \(-2,-24\) at full-grid
orders four and eight. A separate recursion dividing
out only the unit part of each gap agreed on 442
orders, with no use of digits beyond the available
precision. All 81 changes of the parameter units
passed the universal numerator checks. Independent
review checked the operator by pairing factors
\(j,j+4\) in (3), and verified the pole argument
on the full grid and the two parities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmrigid.py
~~~

The two pilots used .61 M4 CPU seconds each, the
initial replay .63, the varied-unit replay .76 and
the independent cone check .27. Total **2.88 M4 CPU
seconds**, 2.99 summed wall, peak RSS 19,496,960 bytes.
No prime labels, GPU, production powers or fitting.
The next test is whether higher dyadic divided
differences keep losing precision after splitting
by parity. The failed integral model gives no saving
on the cost of a signed answer.
