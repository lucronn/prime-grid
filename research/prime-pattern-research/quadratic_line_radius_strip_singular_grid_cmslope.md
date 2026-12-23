# Can the closed transfer be summed by spectral pairs?

## Protocol · 2026-12-19

For the [closed transfer](quadratic_line_radius_strip_singular_grid_cmcycle.md)
write \(D=2^{h+1},\ [5]=1+z\) and \(C_j=[t^j]\det(I+t\mathcal A)\).
Pass to the compatible limit as \(h\) grows. Predict two
conjugate eigenvalues of each odd order \(2i+1\), with leading
coefficients the primitive cube roots in the field of four
elements. Test the following proposed shortcut. After dividing
out these odd powers of \(z\), are the pairs all identical,
or related by a single geometric ratio up to conjugation?
These laws would let all orders sum via geometric series.

Work first through \(h=5\), at low relative precision for
several pairs. If both laws fail, compare the coefficients
of the normalized pairs at successive and power-of-two
spacings. Use a separate higher depth and extra exponents
for confirmation. Compare the reconstructed powers against
direct closed walks on the two-coordinate transfer. Include
one power at the planned height \(n=332192845\) after
normalization. Require agreement of every visible coefficient
where the root calculation has sufficient precision.

Derive the cost for the actual lag-22 row at the new TF39
width. Count the terms needed at a given precision and test
the effect of the final projection to square classes and
to a single specified group element. Any obstruction should
be stated for the exact algorithm to which it applies.
Keep the calculation local, with tiny proof controls and
no large powers, new sieve, label fitting or accelerator.

### Follow-up on variation with the pair index

The first normalized reciprocal roots over the field of
four elements, with \(2=\omega,\ 3=1+\omega\) and
\(\omega^2+\omega+1=0\), began
\(2323,2312,2300,2331,2323\) through depth five.
Neither an identical pair nor an ordinary geometric
progression passes. The degree-two coefficient differs
after a shift of two, but the first four coefficients
agree after a shift of four. A depth-six extension
retained the pattern, with some extra agreements in
degree four. Predict that the entire normalized root
modulo \(z^L\) has period dividing \(L\) as a function
of the pair index, for every power of two \(L\).
Seek a proof by comparing the left eigenvectors in
polynomial coordinates. Try the stronger extra bit as
a negative control. Test with a separate implementation
on indices 0 through 23 at sixteen bits, using depths
through six only for the independent comparison. Include
full power traces and counts at odd lengths, the original
trace correction at small heights, and the parity
projection to a single class. Verify every digit used.

## Normalized roots and the result

Let \(C(t,z)\) be the limit of the characteristic
determinants in [cmcycle](quadratic_line_radius_strip_singular_grid_cmcycle.md).
Reduction from depth \(h+1\) to precision \(z^D\)
maps the space of functions to functions of the lower
\(h\) bits, by contraction and the weight precision.
The quotient operator is zero at this precision, proving
compatibility. We can use the two-dimensional transfer
in place of the cone one. Over the **integer** group
ring both operators have identical power traces, since
each closed word gives the same unit eigenvalue. Over
the rational group algebra the logarithmic derivative
and constant one determine the determinant. Reduce the
integer equality back modulo two.

Take \(\omega^2+\omega+1=0,\ \gamma_i(0)=\omega\)
and let a bar conjugate coefficients, fixing \(z\).
There are unique series \(\gamma_i\in\mathbb F_4[[z]]\)
giving
\[
 C(t,z)=\prod_{i\ge0}
 (1+z^{2i+1}\gamma_i t)(1+z^{2i+1}\bar\gamma_i t).
                                                               \tag{1}
\]
In fact \(v_z C_j=\lceil j^2/2\rceil\) gives the
three lowest terms of \(z^{2i(i+1)}C(z^{-2i-1}u,z)\)
as \(u^{2i}(1+u+u^2)\bmod z\). The two nonzero simple
roots lift uniquely, and their reciprocals give the
two normalized units in (1). To see that the factors
exhaust the series, one may work with finite truncations
in \(t\) at even degrees \(2m\). The \(2m\) distinct
lifted roots account for every factor there, for
\(0\le i<m\). For fixed \(i\) the omitted terms
have order tending to infinity after normalization, so
these lifts converge. Higher pairs do not affect any
fixed \(z\)-precision.

The main result for every \(i\ge0\) and every dyadic
\(L\ge2\) is
\[
              \boxed{\gamma_{i+L}+\gamma_i
                         =\omega z^L\bmod z^{L+1}.}            \tag{2}
\]
The proof uses the left eigenvector, with its coordinates
as coefficients of a polynomial. In particular the
normalized roots modulo \(z^L\) repeat in the pair
index even when that index is much larger than the
desired precision.

## A polynomial form of the two branches

Write \(Z=z^2\). Use \(X\) for the eigenvector variable
and \(t\) for the output variable within this section.
The two-dimensional slope transfer has inputs \(x\)
and normalized destinations \(2g_0(x),2g_1(x)+1\)
with weights \((1+z)^\delta,(1+Z)^{l(x)}\) respectively,
where
\[
 g_0(x)=\tau+\rho x,\quad \rho=c/2,\quad \tau=(c-2)/8,
 \qquad g_1(x)=-1+x/(1+4x),\quad l(x)=\log_5(1+4x).
\]
Here \(c=a/b\) is from the spin matrices, and
\(\delta=\log_5(b^2/5)\) is odd. Use the forward
difference \(\Delta\) in \(x\) evaluated at zero.
For \(P(X)=\sum p_m X^m\) put
\[
 H_e(P)(t)=\sum_m p_m Z^{-m}
       \left.\Delta^m\!\left(w_e(x)(1+Zt)^{g_e(x)}\right)\right|_{x=0},
 \quad O=H_1,\quad E=H_0+H_1 ,
\]
where \(w_e\) are the just displayed weights. Write
\(B_{2j}(P)=[t^j]E(P)\) and
\(B_{2j+1}(P)=[t^j]O(P)\). These are precisely the
columns of the scaled Mahler matrix, since the odd
destination contributes to both columns and the even
one only to the first. In particular
\[
 H_0(P)=(1+z)^\delta(1+Zt)^\tau
       P\!\left(((1+Zt)^\rho-1)/Z\right).
\]

For \(H_1\) put
\(U=(1+Z)^{l(x)-x}(1+Zt)^{g_1(x)-x}\),
\(U_k=\Delta^k U|_{x=0}\) and \(\theta=1+t+Zt\).
The coefficient of \(Z^j\) in \(U\) has degree at most
\(j\) in \(t\) and Mahler degree at most \(\lfloor j/2\rfloor\)
in \(x\). To prove the latter, the \(k\)-th difference
at zero of each exponent has valuation at least \(k\)
for \(k\ge1\). At one the differences are zero and
\(-4/5\), respectively. At \(k\ge2\) expand the
two-adic logarithm divided by \(\log 5\) or the rational
function, using \(k!\mid\Delta^k x^m|_0\) for \(m\ge k\).
The logarithm bound is
\(2m-v_2(m)-2+v_2(k!)\ge k\), and the rational bound
is \(2(m-1)+v_2(k!)\ge k\).
A Mahler term \(b_k\binom xk\) in an exponent can
therefore be expanded in powers of
\((1+Z)^{b_k}-1\) or its \(Zt\) analogue. Its \(r\)-th
term costs at least \(2^k r\ge2kr\) degrees while
\(\binom{\binom xk}r\) is an integer-valued polynomial
of degree \(kr\). Products preserve the claimed bound.

It follows that \(U_k\) is divisible by \(Z^{2k}\).
Using \(\Delta^m(\binom xk(1+Z\theta)^x)|_0
=\binom mk(1+Z\theta)^k(Z\theta)^{m-k}\) gives
\[
 H_1(P)=\sum_{k\ge0} U_k Z^{-k}(1+Z\theta)^k
                         P^{[k]}(\theta),
\]
with Hasse derivative \(P^{[k]}(y)=[v^k]P(y+v)\).
Thus the two branch series have no negative powers.
At order \(z^a\), the \(j\)-th output of a branch on
a constant polynomial uses only the coefficients of
\(P(e+X)\) in degrees \(j-\lfloor a/2\rfloor\) through
\(j+\lfloor a/2\rfloor\). Indeed an input of degree
\(b\) at one contributes the factor
\(((1+Z)t)^{b-k}\), and the coefficient of \(Z^d\)
in \(U_k Z^{-k}(1+Z\theta)^k\) has \(t\)-degree at
most \(d+k\) with \(k\le d\). The affine case is direct.
In particular
\[
 E(P)=P(t)+P(1+t)+zP(t)\bmod z^2,\quad
 O(P)=P(1+t)\bmod z^2 .
\]
For \(T=X(X+1),\ L\) dyadic, these formulas also give
\[
            H_e(T^L P)=(t^L+t^{2L})H_e(P)\bmod z^{2L}.         \tag{3}
\]
In the second branch all derivatives of order \(k\ge L\)
already vanish at this precision. Smaller ones pass
\(T^L\) through unchanged. In each branch the argument
of \(T\) is \(t+e\bmod Z\).

## A scalar equation with a simple derivative

Put \(s=2i+1,\ d_j=2\lceil j/2\rceil\).
For a trial unit \(u\), solve
\[
 \begin{aligned}
 B_j(P)&=u z^{s-d_j}p_j && (j<2i),\\
 p_{2i}&=1,\\
 p_j&=u^{-1}z^{d_j-s}B_j(P) && (j>2i).
 \end{aligned}                                                  \tag{4}
\]
These are the scaled left eigenvalue equations except
for the central column. Indeed conjugating the Mahler
matrix by the diagonal \(z^{2m}\) gives the scaled
matrix times the column factors \(z^{d_j}\). One can
first work with its finite leading sections. At any
fixed precision only finitely many columns and rows
matter after this scaling. In the full determinant
any minor using index \(j\) costs at least \(d_j\).

At each digit the high coefficients in (4) are already
determined from lower digits. The low ones are uniquely
fixed by prescribing the jets of \(P(X),P(1+X)\) through
degree \(i-1\), because \(X^i,(1+X)^i\) are coprime.
At zero this gives \(P_0=T^i\). The remaining equation is
\[
          F_i(u)=[t^i]E(P)-zu=0 .
\]
The digit \(P_1\) at \(z\) has degree at most \(2i+1\),
with top coefficient \(u(0)^{-1}\), and its two lower
jets agree by (4). Thus \(P_1(X)+P_1(1+X)=u(0)^{-1}T^i\).
Indeed this sum is invariant, divisible by \(T^i\),
of degree at most \(2i\), with the specified leading
coefficient. Hence \(F_i(u)/z=u+1+u^{-1}\bmod z\).
The derivative at \(u(0)=\omega\) is \(1+\omega^{-2}\ne0\).
Solving the missing equation gives precisely \(\gamma_i\).
In finite sections the noncentral system has a unit
determinant by the same interpolation. Its solution
with zero residual is equivalent to a zero of the
normalized characteristic determinant, and passage to
the limit preserves each digit.

### Bounds used in shifting the index

For the solution of (4) and its central equation one has
\[
  v_z p_j\ge j-2i\ (j>2i),\qquad
  v_z[X^j]P(e+X)\ge 2(i-j)-1\ (j<i).
\]
The high bound follows from (4), using \(E(P_0)=0\)
for even columns. The jet bound follows by induction
on the digit from the band of width \(\lfloor a/2\rfloor\)
proved above and the exponents on the low right sides.
For \(v\ge0\) the leading high coefficients are
\[
 [z^{2v}]p_{2i+2v}=\binom iv,\qquad
 [z^{2v+1}]p_{2i+2v+1}=\omega^{-1}\binom iv.                   \tag{5}
\]
For the odd columns use \(O(P_0)=T^i\). For the even
columns use \([z]E(P)=(1+\omega^{-1})T^i=\omega T^i\),
including the normalization at \(v=0\).

## Proof of the index shift

Take \(I=i+L,\ R=L/2\), first keeping the same
\(u=\gamma_i\). Try \(T^L P\) in (4) at \(I\).
By (3), its output at jet \(j\) is the sum of the old
ones at \(j-L,j-2L\) through order \(L+1\). Its input
coefficients at \(m\) are \(p_{m-2L}+p_{m-L}\);
negative subscripts give zero. The terms of matching
shift \(L\) in the jets and \(2L\) in the inputs
cancel by (4) and the central equation. The other jet
in column \(m\) is \(B_{m-4L}\). By the old homogeneous
equations this equals \(u z^{2I+1-d_m+2L}p_{m-4L}\)
if present. After scaling the high residuals this costs
at least \(2L\), and at low and central indices it costs
at least \(2L+1\). This simplification from independent
review includes the boundary \(L=2\).
Thus only \(p_{m-L}\) must be charged through \(L+1\).
Use the homogeneous central equation
\(B_{2I}=zu p_{2I}\) during this comparison. The
central input is \(1+p_{2i+L}=1+O(z^L)\). Divide
through by this unit after the corrections. It cannot
alter the first nonzero residual.

For clarity the remaining discrepancies are listed
below. Low even includes the central equation. Put
\(j=i+R+v\) in the original jet numbering at \(I\).
All discrepancies below order \(L\) vanish.

* At order \(L\) the only discrepancies are in the
  low odd columns, with value \(\binom iv\) for
  \(0\le v<R\). This is the odd term of (5) multiplied
  by the shifted low power and \(u\).
  Correct the trial polynomial by adding
  \(z^L T^{i+R}\). Its even output is zero at leading
  order, while its odd output agrees through \(j<I\)
  by \(\binom{i+R}v=\binom iv\bmod2\) for \(v<R\).
* At order \(L+1\) the remaining low even discrepancies
  through \(j=I\), as a polynomial in \(X\), are
  \[
              \omega T^i X^R+T^{i+R}\pmod {X^{I+1}}.
  \]
  The first term follows from the even term of (5).
  The second is the first even output of the correction.
  Its input side cannot contribute here, since the
  correction degree is \(2I-L\). The only high discrepancy
  is at \(2I+1\), equal to
  \(\omega^{-1}(\binom iR+\binom{i+R}R)=\omega^{-1}\).
  The low odd discrepancies need no explicit evaluation.

To restore (4) at that order, the next polynomial
correction \(Q\) has degree at most \(2I+1\) with
leading coefficient \(\omega^{-1}\). Consequently
\(Q(X)+Q(X+1)\) is a polynomial in \(T\) of degree
at most \(I\) with leading coefficient \(\omega^{-1}\).
Invariance implies this polynomial form by division
in the free basis \(1,X\) over \(\mathbb F_4[T]\).
The low even equations below \(I\) fix all its lower
coefficients. To test compatibility at \(I\), re-expand
the required polynomial in \(T\) using the inverse
\(X(T)=T+O(T^2)\). Its coefficient at \(I\) is \(\omega\)
because \(i+R<I\) and \(I=i+2R\). This leaves a scalar
discrepancy \(\omega+\omega^{-1}=1\) at \(z^{L+1}\)
in \(F_I\). The uniform derivative of \(F_I/z\) now
forces exactly the change \(\omega z^L\) in \(u\),
proving (2).

## What reaches a signed answer

Write \(\operatorname{Tr}\) for coefficientwise trace
from four elements to two. Differentiating (1) gives
\[
 \operatorname{tr}(\mathcal A^n)=
  \sum_{(2i+1)n<D} z^{(2i+1)n}\operatorname{Tr}(\gamma_i^n)
                                                    \pmod{z^D}.          \tag{6}
\]
At \(n=332192845=1\bmod6\) every normalized trace
begins with one. Its difference at displacement \(L\)
in (2) begins with \(z^L\), since
\(\operatorname{Tr}(n\omega^{n-1}\omega)=1\).
Hence even the trace retains enough information
to recover every bit of \(i\) above the low bit, if
that low bit is fixed. To recover the bit at place
\(L\), compare the degree-\(L\) coefficient with
that for the index reduced modulo \(L\). Higher bits
preserve this coefficient by (2), while the bit at
\(L\) toggles it. A table to relative precision
\(L+1\) thus has at least \(L\) distinct entries
even on just the even indices.

For (6) at absolute precision \(R\le D\), the
number of potentially contributing pairs is
\(\lfloor(\lfloor(R-1)/n\rfloor+1)/2\rfloor\).
When \(R>n\) only \(R-n\) relative digits of the
first pair can be used, and when \(R\le3n\) that
pair suffices. At the [TF39](quadratic_line_radius_strip_singular_grid_cmdeep.md)
root \(h=166096397,\ D=2^{h+1}\). The requested
group exponent is \(2\log_5 w\) modulo \(D\)
since the short-word correction vanishes. At the
final degree \(z^{D-1}=(1+Y)^{D-1}\) every group
coefficient is one, including this one.

**Precision obstruction with only the shift law.**
Allow a procedure to read individual normalized
series, assuming (2), the leading units and (6).
Let \(Q=2^{h-29}\), so \(D=2^{30}Q\).
For any \(0\le i<Q\) add
\[
 \omega z^{r_i},\quad r_i=D-1-(2i+1)n,
 \qquad\text{to every }\gamma_j\text{ with }j=i\bmod Q .
\]
Here \(r_i>Q\) since \(2n+1<2^{30}\).
Every dyadic displacement at least \(Q\) preserves
the perturbation, and smaller ones see no change
at their tested precision. In (6) only the first
modified index contributes a difference. The same
linearization as above gives exactly \(z^{D-1}\).
Every output slot flips, including every square class.
An exact algorithm for this class of inputs must
inspect at least one stream in each of the \(Q\)
residue classes. This exceeds \(2^{61}\) bits of
traffic even if each read costs only one bit.
The altered roots need not solve the full equations
(4). The argument leaves open a shortcut using the
actual transfer or computing a joint expression directly.

## Reproduction and controls

The [replay](quadratic_line_radius_strip_singular_grid_cmslope.py)
packs the two binary columns of \(a+b\omega\) as a pair
of integers. To obtain \(R\) relative digits, solve (4)
one digit at a time through degree \(R\) in its residual.
The high coefficient bound permits truncation beyond
index \(2i+R\). The first four normalized units begin
\(2113,2100,2132,2121\) in order of increasing degree.
In particular \(\gamma_0\gamma_2\ne\gamma_1^2\).
Allowing conjugation cannot rescue a geometric progression.
A ratio with nontrivial constant in the three-element
unit group would give a constant one among the first
three units. A ratio with constant one requires the
same branch orientation throughout.

The first depth-six reciprocal pilot read too many
digits after the substitution in (1). At index \(i\),
the truncated cone determinant at precision 128
guarantees only
\[
 \min_{j\ge0}\{\max(128,\lceil j^2/2\rceil)
                 +2i(i+1)-(2i+1)j\}
\]
relative digits. At \(i=6,\ j=16\) the omitted
leading term costs only \(128+84-208=4\). Extending
that comparison to five digits gave a spurious
discrepancy. Direct evaluation at the inverses of
the new units gave zero for every safe digit at
indices zero through six, checking respectively
34, 34, 34, 34, 24, 12 and 4 digits. The unsafe fifth
digit at six has nonzero residual \(1+\omega\).

The 24-unit pilot at 16 digits and the 40-unit replay
at 34 digits give 138 sharp shift checks on the latter
sample, at gaps 2, 4, 8, 16 and 32. All 138 also pass
after taking the normalized power trace at the planned
length. Relative precision 34 permits reducing \(n\)
modulo \(3\cdot64\) to 13 by Frobenius. The first 34
digits starting at \(z^n\), in increasing order, are
~~~
1001000011101111101100110010100111
~~~
The independent cone construction and Gaussian
elimination reproduced 13 units to nine digits,
including 11 shifts at gap two and 14 at four or eight.
Direct closed walks at depths zero to five matched
all 211 full traces at the available precision through
length 40. At depths zero to four the open tree
checked 403 signed slots, 125 odd. Omitting the
small-length correction broke 22 slots. Fifteen
perturbations respecting the shift law toggled all
448 tested group coefficients.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmslope.py
~~~

The reciprocal pilots used .03 and .14 M4 CPU seconds,
the two jet pilots .06 and .42, the independent audit
.11, and the combined replay .54. Total **1.30 M4 CPU
seconds**, 1.39 summed wall, peak RSS 27,623,424 bytes.
The target power was evaluated only on 34 normalized
digits. No full-size label, new sieve, ranking or
accelerator was used. The next test is to divide out
a common geometric factor before taking differences
and check higher-order cancellation on the actual
normalized series.
