# A sharp translated shift through three dyadic blocks

## Protocol · 2026-12-19

At every dyadic gap \(L\ge4\) predict that the first
nonzero digit of \(\gamma_{i+L}+Y^L\gamma_i\) is
\(\omega z^{3L}\). Use symmetric corrections in the
two branches to extend the
[extra digit](quadratic_line_radius_strip_singular_grid_cmjetshift.md).
Check the proposed replacement for \(X^r\) in the odd
branch on monomial inputs of degree zero through six,
for dyadic \(r\) up to 16. Require at least one failure
on dropping the last term. Use fresh indices 57 through
65 for direct leading-digit checks at gaps four and
eight. Reject any discrepancy. No data fitting, prime
labels, production powers or accelerator.

## Result

For the [normalized roots](quadratic_line_radius_strip_singular_grid_cmslope.md)
with \(\gamma_i(0)=\omega,\ \omega^2+\omega+1=0\),
put \(Y=1+z\). For \(i\ge0\) and every dyadic \(L\ge4\),
\[
 \boxed{\gamma_{i+L}=Y^L\gamma_i+\omega z^{3L}
                              \pmod {z^{3L+1}}.}                \tag{1}
\]
In particular \(Y^{-i}\gamma_i\) has period dividing \(L\)
through degree \(3L-1\), and
\(\gamma_{i+L}/\gamma_i=(1+z+z^3)^L\bmod z^{3L+1}\).
The gap two has its own correction at degree four.

## An odd branch multiplier

Use the branch operators \(H_0,H_1\) of the normalized
root proof, with input \(X\), output \(t\), and \(Z=z^2\).
For every dyadic \(r\ge2\), and any polynomial series
\(P\) with nonnegative \(z\)-orders,
\[
 H_1(X^rP)=(1+t^r)(1+Z^r+Z^{2r})H_1(P)
                                      \pmod {Z^{2r+1}}.        \tag{2}
\]
For \(r=1\) the multiplier through degree one in \(Z\)
is \(1+t+Zt\).

To prove this write the kernel
\[
 f(x)=(1+Z)^{\ell(x)}(1+Zt)^{g(x)},\qquad
 \ell(x)=\log_5(1+4x),\qquad g(x)=-1+x/(1+4x).
\]
The branch on \(X^m\) is \(Z^{-m}\Delta_x^m f(0)\).
The \(r\)-th difference of the kernel is
\(f(x)(Q_r(x)+1)\) with
\[
 Q_r(x)=(1+Z)^{\ell(x+r)-\ell(x)}
                 (1+Zt)^{g(x+r)-g(x)}.
\]
Replacing \(Q_r(x)\) by \(Q_r(0)\) in the multiplier
costs an error of order at least \(3r-1\) in \(Z\),
uniformly in \(m\). Here are details of that bound.

For \(k\ge1\) the \(k\)-th Mahler coefficient of each
exponent of \(Q_r\) is divisible by \(r4^k\).
For the rational difference use
\(r/((1+4x)(1+4x+4r))\). For the logarithmic difference
the coefficient of \(x^j,\ j\ge1\), is
\[
 \frac{(-1)^{j+1}4^j}{j\log 5}\big((1+4r)^{-j}-1\big),
\]
of valuation \(2j+v_2(r)\). Taking differences kills
all degrees below \(k\) and preserves this divisibility.
A term of order \(a\ge1\) in the binomial expansion
from the \(k\)-th Mahler coefficient thus has \(Z\)-order
at least \(ar4^k\) and Mahler degree at most \(ak\).
The excess is at least \(4r-1\). Every term of
\(Q_r(x)+Q_r(0)\) contains at least one such factor.
Multiplying by \(f(x)\) preserves the excess since its
\(Z^j\) coefficient has Mahler degree at most \(j\),
by the nonnegative branch orders. Taking \(m\) differences
and dividing by \(Z^{m+r}\) leaves order at least \(3r-1\).

The constant replacement gives the multiplier
\((Q_r(0)+1)/Z^r\). For \(r\ge2\) dyadic the
[endpoint calculation](quadratic_line_radius_strip_singular_grid_cmjetshift.md)
gives \(\ell(r)=3r\bmod4r\), while \(g(r)-g(0)=r\bmod4r\).
Thus \(Q_r(0)=(1+Z^r)(1+Z^{2r})(1+Z^rt^r)\bmod Z^{4r}\).
This proves (2), since \(3r-1\ge2r+1\). At \(r=1\)
use \(\ell(1)=1\) instead.

## A symmetric correction of the trial vector

Use \(C=L/4,\ R=2C,\ w=z^R,\ U=X^C,\ T=X(X+1)\),
\(V=T^C=U+U^2\) and \(y=Y^L=1+w^2\).
Write \(I=i+L\), and let \(P=T^i+zP_1+\cdots\) be the
old normalized left eigenvector at \(u=\gamma_i\).
The new trial unit is \(yu\). Use
\[
 \begin{aligned}
 f_*(U)&=U+U^3+U^5+U^6=V+V^2+V^3,\\
 J(X)&=U^8+U^4+w^2(U^4+U^2)
                  +w^4(U^6+U^{16})+w^5 f_*(U),\\
 A(U)&=U^{16}+U^{12}+U^{10}.
 \end{aligned}                                                 \tag{3}
\]
The trial input before low corrections is
\((J+w^6 A)P\). The degree-zero part \(T^L P_0=T^I\)
has the required central coefficient one.

**Branch side.** Use \(U=t^C\) for output polynomials.
Through order \(6R+1\), \(H_0(JP)=J(t)H_0(P)\), since
the affine substitution differs from \(t\) by \(O(Z^3)\).
For the second branch the discrepancy from \(J(t)H_1(P)\)
is \(w^6D_0 H_1(P)\), where
\[
 D_0=1+f_*(U)+c(1+U^2+U^4),\qquad c=[C\ge2].
\]
For clarity, the following contributions are obtained by
applying (2) repeatedly to the displayed powers. A
discrepancy is the branch on the multiplier times \(P\)
plus the output multiplier times the branch on \(P\).
Each table entry multiplies \(H_1(P)\).

| Part of \(J\) | At \(w^4\) | At \(w^6\) |
|---|---|---|
| \(U^8+U^4\) | \(1+U^4\) | \(0\) |
| \(w^2(U^4+U^2)\) | \(1+U^2\) | \(U^4+U^2\) |
| \(w^4(U^6+U^{16})\) | \(U^4+U^2\) | \((1+U)^6\) |
| \(w^5 f_*(U)\) | \(0\) | \((U+c)(1+U^2+U^4)\) |

Indeed \(U^2=X^R\) has multiplier
\((1+U^2)(1+w^2+w^4)\) to the relevant orders, and
\(U^4=X^L\) has multiplier \((1+U^4)(1+w^4)\)
through order \(6R+1\). The last row uses invariance
of \(f_*\) and its derivative \(1+U^2+U^4\).
All undisplayed terms vanish through order \(6R+1\).
The discrepancy added by \(w^6 A P\) on the odd
branch, relative to common multiplier \(w^6A(t^C)\),
is \(w^6(1+U^2+U^4)H_1(P)\), since this is the sum
of the two translates of \(A\) times \(w^6H_1(P)\).
The combined odd branch discrepancy multiplier becomes
\[
                  w^6 D,\qquad D=c+V+cV^2+V^3.               \tag{4}
\]

**Input side.** Use homogeneous columns as in the
[translated proof](quadratic_line_radius_strip_singular_grid_cmrootcut.md).
The input matching the common output multiplier \(J(t)\)
is \(K(X)P\) with \(K=y^{-1}w^{-4}J(z^2X^2)\).
In \(U\) this substitution sends \(U\) to \(wU^2\).
Direct subtraction in characteristic two gives
\[
 \begin{aligned}
 J+w^6A+K
   &= y^{-1}w^4 U^4+w^5 U^6\\
   &\quad + y^{-1}\big(w^4U^2+w^6U^6+w^8(U^{16}+U^{10})
                   +(w^7+w^8)U^{12}+w^{16}U^{32}\big)\\
   &\quad +w^5(U+U^3+U^5).
 \end{aligned}                                                  \tag{5}
\]
The first line is the input matching the common output
multiplier \(w^6(U^2+yU^3)\). Replacing \(y\) by one
there costs at least \(8R\) on the output side.

For an input monomial \(z^a X^b P\), the cost on low
odd columns is at least \(a+\max(0,2L-b)\). Low even
columns, including the center, gain one more. High
columns cost at least \(a+\max(0,2L+1-b)\).
These follow from \(v_z p_m\ge\max(0,m-2i)\) and the
column delays. Thus the second and third lines of (5)
cost at least \(6R+2\) on low even and high columns,
and at least \(6R+1\) on low odd columns. The closest
case is \(w^5 U^5\) at \(C=1\). Any such low odd
error at \(6R+1\) can be prescribed by the last
invariant correction.

## The remaining two digits

Relative to the matching input, the residual at orders
\(6R,6R+1\) therefore has common branch multiplier
\(w^6B\) and additional second-branch multiplier \(w^6D\),
where \(B=A+U^2+U^3\). The low odd qualification above
applies only at the second digit. Since \(\deg_T D=3C<L\),
the even discrepancy \(DT^i\) at \(6R\) is removed
by adding \(w^6 Q\) to the input with
\[
         Q=XDT^i+W(T),\qquad \deg W<I .
\]
Its \(X\)-degree is below \(2I\). Choose \(W\) to
cancel the first \(I\) odd coefficients of
\((B+XD)T^i+W\), possible since \(T=X+O(X^2)\).
Write \(X(T)=\sum_{j\ge0}T^{2^j}\) and put
\[
 b=[T^L]B(X(T)),\qquad d=[T^L]X(T)D.
\]
The first remaining odd coefficient is \(b+d\), so
the sole high correction at order \(6R+1\) is
\(\omega^{-1}(b+d)X^{2I+1}\). The even output at
order \(6R\) was canceled globally, including the
other high column with delay one.

As in the [extra digit calculation](quadratic_line_radius_strip_singular_grid_cmjetshift.md),
the even discrepancy at \(6R+1\) before that high
correction is
\[
             DP_1(1+X)+\omega BT^i+Q(X).
\]
Here \(P_1=\omega^{-1}XT^i+W_1(T)\) with \(\deg W_1\le i\),
so \(DW_1(T)\) has degree below \(I\). After interpolation
the residual at the center is the coefficient at \(T^I\),
including the high correction. It is
\[
       \omega^{-1}d+\omega b+d+\omega^{-1}(b+d)=b+d .
\]
Indeed any polynomial in \(T\) of degree below \(I\)
can be removed in the even output by a low correction
of degree below \(2I\), whose invariant part then fits
the low odd outputs. Central normalization by a unit
of constant one leaves this first residual unchanged.

To evaluate \(b\), use \(U=X(T)^C=V+V^2+V^4+\cdots\).
Both \(U^2\) and \(U^3\) have coefficient one at \(V^4\),
and \(A\) has higher order. Thus \(b=0\).
In \(d\) the four terms of \(D\) contribute \(c,0,c,1\)
because \(3C\) is not a power of two. Hence \(d=1\).
Dividing the scalar residual by \(z\) gives a unit
derivative \(\omega^{-1}\) at the constant root.
The correction to the normalized unit is therefore
\(\omega z^{6R}\) at its first nonzero digit, proving (1).

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmjetthree.py)
matched all 924 odd branch coefficients. Dropping the
last multiplier term failed 28 comparisons. The six
fresh shifted pairs all had the predicted leading
coefficient. The checks use the existing scaled branch
matrix and eigenvector solver. A separate paper audit
verified the Mahler excess at \(r=2\), the input identity
(5), the \(C=1\) boundary and the two final digits.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmjetthree.py
~~~

Cost **.17 M4 CPU seconds**, .18 wall, peak RSS
19,054,592 bytes. The longer exact period range still
grows linearly with relative precision. A common
geometric correction can absorb its leading error.
The next test is to locate the first coefficient of
the corrected quotient that depends on the index.
