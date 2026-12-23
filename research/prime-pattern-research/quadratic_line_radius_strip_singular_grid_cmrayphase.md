# Even addressed bits with the spectral phases fixed

## Protocol · 2026-12-19

The [phase identity](quadratic_line_radius_strip_singular_grid_cmphase.md)
adds a logarithmic derivative to the data in the
[ray obstruction](quadratic_line_radius_strip_singular_grid_cmraysection.md).
Use binary square multipliers on each index class and
inverse reflected factors on the opposite classes.
Preserve every shorter true power trace, both phases,
and the reflection. Test whether every new independent
even slot is still free in this relaxed model.

A pilot on odd powers through 23 at indices zero through
fifteen found that the two parity components of adjacent
trace units have determinant of order one in \(w=z^2\).
Predict that exact order always. Verify the two seed
units independently to four digits on the depth-three cone.
Hold out indices 16 through 31 and odd powers 25 through
47 for the local identity. Use lengths 5 and 7, then
11, 13 and 25 for the trace and ray system, including
nonunit overshoots. Require unit rank after paying the
one-digit transverse loss, and failure when omitting it.
Check against the true even group slots and the original
walk at zero. Test a nonlinear small lift with separate
checks on the phase derivative and reflection. Reject on
any discrepancy. No training, target powers or accelerator.

## What can still vary

Let \(n\ge5\) be odd with \(3\nmid n\), and take a dyadic
\(L>2n(n+1)\). Choose an even integer \(R\) with
\(R-(n-1)^2>4L\). Put \(Y=1+z,\ w=z^2\), and write
\(\mathcal E(A+zB)=A\) for \(A,B\in\mathbb F_2[[w]]\).
For the [rational ray](quadratic_line_radius_strip_singular_grid_cmrays.md)
at \(0\le x<n\) we use
\[
 F_x=z^{n+2x}\sum_{l\ge0}w^{nl}\operatorname{Tr}_{4/2}
                                (\gamma_{x/n+l}^{\,n}).
\]
For **arbitrary** binary series \(B_x(w)\) there are
formal perturbed normalized units with
\[
 \boxed{\displaystyle
 \mathcal E\!\left(Y^{-1}z^{-n-2x-R}
                (\widetilde F_x+F_x)\right)=B_x(w) .}          \tag{1}
\]
The series inside the projection are integral.
Simultaneously the following data agree with the true family.

* Every true power trace \(P_j\) for \(1\le j<n\), to
  unrestricted precision.
* The [reflection](quadratic_line_radius_strip_singular_grid_cmbilateral.md)
  and every individual logarithmic derivative
  \(\gamma_i'/\gamma_i\). Both limiting spectral phases
  and all the normalized spectral quotient series at
  gaps divisible by \(L\) agree exactly, including the
  ratios across conjugates within each class.
* Every root unit and the whole characteristic determinant
  modulo \(z^{R-(n-1)^2}\), all Newton orders, and the known
  quotient laws through degree \(4M\) at smaller dyadic
  gaps \(M<L\).

This is a statement about the information in these
constraints. The transfer equations fix the actual units.
The [earlier obstruction](quadratic_line_radius_strip_singular_grid_cmraysection.md)
fixed entire shorter characteristic columns but allowed
changes to the phases. Here the unrestricted shorter
data are power traces. In characteristic two the even
characteristic columns need additional information.

## The two independent coordinates of an odd trace

Put \(T_i^{(j)}=\operatorname{Tr}_{4/2}(\gamma_i^j)\) for
odd \(j\), and let \(V_i=(A_i,B_i)^{\rm t}\) where
\(T_i^{(j)}=A_i(w)+zB_i(w)\). The first two seeds are
\[
 \gamma_0=\omega+z+z^2+\omega^2z^3,\qquad
 \gamma_1=\omega+z\pmod {z^4}.
\]
Enumerating the lifts to four digits on the depth-three
determinant suffices by the coefficient bound of the
[translated seed check](quadratic_line_radius_strip_singular_grid_cmjetshift.md).
The gap-two law gives
\(\gamma_{i+2}=(1+z^2)\gamma_i\bmod z^4\). Thus at
\(e=i\bmod2\) one has
\[
 \gamma_{i+1}+\gamma_i=(1+e\omega)z^2+(\omega^2+e)z^3,
 \qquad
 \gamma_{i+1}/\gamma_i=1+(\omega^2+e)z^2\pmod {z^4}.
\]
Use the binary linear isomorphism
\[
 H_j(c)=(\operatorname{Tr}_{4/2}(\omega^j c),
         \operatorname{Tr}_{4/2}(\omega^{j-1}c))^{\rm t}.
\]
Its two trace functionals are independent because
\(\omega^j,\omega^{j-1}\) form a basis and the trace
pairing is nondegenerate. Raising the last quotient to
odd \(j\) preserves the displayed digits. Consequently
\[
 V_i(0)=H_j(1),\qquad
 \frac{V_{i+1}+V_i}{w}\bmod w=H_j(\omega^2+e),\qquad
                v_w\det(V_i,V_{i+1})=1.                       \tag{2}
\]
In particular every adjacent pair generates the same
module over \(\mathbb F_2[[w]]\), consisting of vectors
whose constant coefficient belongs to the line of
\(c=H_j(1)\). To use two coordinates on it, choose any
linear functional \(p\) with \(p(c)=1\), and put
\[
 q(V)=\det(c,V)/w+
                \big([w]\det(c,V_0)\big)p(V).
\]
Then \((p(V_i),q(V_i))=(1,i\bmod2)\bmod w\). These
coordinates are linear over the series ring and jointly
injective. Dividing by \(w\) costs exactly one transverse
digit. Multiplication by a square binary unit acts on
both coordinates by the same scalar, also beyond first
order.

## Classes and losses

Use free classes \(s_x=(x/n)\bmod L,\ 0\le x<n\),
and correction classes \(1,\ldots,n-1\). Representatives
lie in \([0,L)\). Distinct free classes have circular
distance at least \((L-n+1)/n>2n+1\) by multiplying a
signed difference by \(n\). In particular \(s_0=0\).
For each selected class \(s\) also use its reflection
\(s^*=L-1-s\). The reflection of \(s_x\) for \(x>0\)
is \(s_{n-x}-2\), while that of zero is \(L-1\).
The reflected correction classes occupy
\(L-n,\ldots,L-2\). The distance bound makes all
\(4n-2\) classes distinct.

Set \(S=R/2\). Multiply both conjugates in class \(s\)
by \(1+d_s\), where
\[
 d_{s_x}=w^S g_x(w),\qquad
 d_t=w^{S-\lambda_t}h_t(w),\quad
 \lambda_t=nt-\left\lfloor(t+1)^2/2\right\rfloor,\quad
                     1\le t<n .
\]
Write \(h_0=g_0,\ \lambda_0=0\). Successive increments
of \(\lambda_t\) are \(n-2a\) at \(t=2a-1,2a\), so
the maximum loss is \((n-1)^2/2\) in \(w\). On the
reflected class prescribe
\[
          1+d_{s^*}(w)=\frac{1}{1+d_s(w/(1+w))}.
\]
This is exactly reciprocal reflection under \(z\mapsto z/Y\).
All remaining factors are one. These class multipliers
extend continuously to the two-adic integers. Their
formal \(z\)-derivatives vanish since they are series
in \(w\). The two limiting phases in the phase theorem
are fixed termwise at every sufficiently large dyadic
gap, and their derivative identity still holds. All
factors agree with one through orders strictly below
\(R-(n-1)^2\), which proves the root, determinant and
small-gap precision assertions. The leading units and
slopes are unchanged.

## Lifting the shorter power traces

It suffices to fix odd \(j=n-2a\) for
\(1\le a\le(n-1)/2\), since \(P_{2k}=P_k^2\).
The change after division by \(z^j\) is
\[
    \sum_{i\ge0} w^{ji} T_i^{(j)}
                      ((1+d_{i\bmod L})^j+1).                 \tag{3}
\]
For \(0\le t<n\), the minimum of \(jt-\lambda_t\)
is \(-2a(a-1)\), attained exactly at
\(t=2a-2,2a-1,2a\). Indeed the excess above the
minimum is \(\lfloor(t+1-2a)^2/2\rfloor\). Divide (3) by
\(w^{S-2a(a-1)}\) as well. Each summand is integral
and its even and odd components still belong to the
module of (2). Every free class other than zero has
positive relative order. Reflected corrections have
strictly larger first indices than their originals,
and all reflected free classes have positive indices
and zero loss. Later occurrences have still higher order.

Apply \(p,q\) to each normalized sum. A nonlinear power
of an input has at least one extra factor
\(w^{S-\lambda_t}\) beyond the linear term. The two
coordinates preserve this extra factor by linearity
on the module. Thus the equations at the constant
digit are exactly
\[
       h_{2a-2}+h_{2a-1}+h_{2a}=0,\qquad h_{2a-1}=0
                                                   \pmod w .   \tag{4}
\]
After fixing \(g_0\), these rows successively determine
the two new correction digits in each pair. At every
higher digit the coefficient matrix is the same.
Substitution by \(w/(1+w)\) and inversion of a unit
preserve agreement through any specified precision,
so reflected terms at positive delay cannot involve
the current unknown digits.

## The ray rows and even addresses

For each ray divide its change by \(z^{n+2x+R}\).
The initial class contributes \(T_{x/n}^{(n)}g_x\bmod w\)
in its two components. Every later free or reflected
free class has positive delay. A correction class \(t\)
can first occur only at \(l\ge t\), by the separation
of free starts from zero. The same bound holds for
\(L-1-t\), since every positive start lies below
\(L-2n-1\). Its normalized order is therefore at least
\[
       nl-\lambda_t\ \ge\ \lfloor(t+1)^2/2\rfloor>0 .
\]
Projection by \(\mathcal E(Y^{-1}\cdot)\) is linear
over the series ring. The coefficient of \(g_x\) is
a unit with constant \(\operatorname{Tr}_{4/2}\omega^n=1\).
Thus (1) first prescribes the digit of each \(g_x\);
then (4) prescribes the correction digits. At fixed
precision the sums are finite. This triangular
construction to every precision proves (1).

Take a dyadic \(J>4L\) with \(J\ge3n+(n-1)^2\) and
set \(R=J+(n-1)^2\). The entire determinant and each
root unit then agree below \(J\). At width \(D=JB\)
for \(B=2,4,8,\ldots\), the group bit at \(r=JH\)
is \([z^{D-1}]Y^{-1-r}F_x\). Its change is
\[
     [w^{e_x}](1+w^{J/2})^{-H}B_x(w),\qquad
               e_x=(D-1-n-2x-R)/2.                            \tag{5}
\]
Here \(D-1-n-2x-R\) is even, precisely why (1)
suffices. For \(0\le l<B/2\) prescribe the coefficients
of \(B_x\) at \(e_x-lJ/2\). The smallest of these
indices is nonnegative even at the first width by
the bound on \(J\), and exceeds the preceding width's
largest index. The matrix is
\([v^l](1+v)^{-H}\) on \(H\bmod B/2\); its rows
permute the triangular basis of powers from zero to
\(B/2-1\) modulo \(v^{B/2}\). Hence each independent
lift is free. The opposite lift differs by the old
bit as in the [address identity](quadratic_line_radius_strip_singular_grid_cmraysection.md).
The disjoint successive choices work at all widths
simultaneously.

At the [alternate height](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(n=332981293\), use \(L=2^{58}\) and \(J=2^{165309972}\).
The distinct scheduled residues modulo \(B/2\) at
lag 22 still allow **\(2^{1180597}\)** independent
additional bits for \(x=0\) alone under these constraints.
The comparison is with an explicit table for all those
requests. It gives no runtime lower bound for a direct
calculation on the fixed cone.

## Evidence and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmrayphase.py)
found unique four-digit seed lifts on the depth-three cone
and verified all 180 held-out adjacent determinants.
Over eight relative \(w\)-digits, the combined system
has \(8(2n-1)\) independent columns. Removing the
transverse division loses one rank per odd shorter row.
The even projection at width 32 was compared with direct
group translation, using actual cone walks at \(x=0\).

| Length | Period | Rank | Without division | Even slots | Ones |
|---:|---:|---:|---:|---:|---:|
| 5 | 64 | 72 | 70 | 80 | 30 |
| 7 | 128 | 104 | 101 | 112 | 56 |
| 11 | 512 | 168 | 163 | 176 | 82 |
| 13 | 512 | 200 | 194 | 208 | 82 |
| 25 | 2048 | 392 | 380 | 400 | 36 |

All 976 slots agreed, including 64 at positive
nonunit overshoots. For a nonlinear control take
\(n=5,\ R=20,\ g_0=1\), all other free inputs zero.
This smaller \(R\) tests just the trace equations,
reflection and derivative. At ten relative \(w\)-digits
the linear solution left packed residuals
\((400,192,0,0)\). Recomputing the powers at each
digit gave \((h_0,\ldots,h_4)=(1,324,1011,696,813)\)
and zero residual. The trace products use at most
42 absolute \(z\)-digits, with at most 22 digits
required from each unit after the delays. All five
reflected pairs passed the reflection and derivative
checks through 32 digits. An independent paper review
checked the adjacent determinant, reflected classes,
transverse delay and first address width.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmrayphase.py
~~~

Pilot and replay used .13 and .43 M4 CPU seconds,
**.56 CPU seconds** total, .62 summed wall, peak RSS
20,021,248 bytes. A further constraint from the true
determinant \(K\) is visible already at column two.
For \(\rho=z^{2i+1}\eta(\gamma_i)\) with \(\eta\)
running over both conjugates, expanding
\([X^2](\partial_z K)/K\) shows that keeping the first
two columns requires
\(\sum_{i,\eta}\rho'\rho\,d_{i\bmod L}^2=0\), since
the multipliers have zero derivative. Testing the
additional rows from this identity is one way to ask
whether the earlier full-column obstruction and this
phase constraint can hold simultaneously. The cost
of computing the selected even projection from the true
transfer remains open.
