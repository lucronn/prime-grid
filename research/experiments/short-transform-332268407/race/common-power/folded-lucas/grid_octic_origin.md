# How consecutive squares lead to the octic grid

The point for **68,591,527** has coordinates \((8282,1,8101)\).
It comes from twelve positive moves in the [sphere tree](grid_sphere_tree.md).
On this path both the second coordinate and the difference between
the first two coordinates are perfect squares. That observation gives
the [octic construction](grid_octic.md) a way to select the two squares
using a free input.

On the original path every prime divisor is **1 or 7 modulo 48**.
Through 65,535 only 607 odd primes ever divide a value on this path.
An independent count checked 113,722,969 positions and each of the
2,186 blocked depth classes. [Replay](grid_octic_origin.py)

## The squares

Use \(G(x,y,z)=(2z,x-y,x+3y)\), starting at \((2,1,1)\).
At depth \(d\) put \(E=2d+3\), \(N_d=x^2+3y^2=2^E-z^2\).
The coordinate sum is \(2^{d+2}\). Eliminating \(z\) gives
\[
 y(2^{d+3}-7y)=(2x+y-2^{d+2})^2 .
\]
The two factors are odd and coprime. They have the same sign and
their weighted sum \(7y+(2^{d+3}-7y)\) is positive. Hence \(y\)
is a square, and \(x-y\) is the next one.

The signs come from a Lucas sequence
\[
 U_0=0,\quad U_1=1,\quad U_{n+2}=U_{n+1}-2U_n,\qquad
 A=U_{d+1},\quad B=U_{d+2}.
\]
In fact
\[
 (x,y,z)=(A^2+B^2,A^2,(B-A)^2+A^2),\qquad
 B^2-AB+2A^2=2^{d+1}.
\]
Both statements hold for \(A=B=1\), and \(G\) acts by
\((A,B)\mapsto(B,B-2A)\), doubling the last quadratic form.
The two odd entries stay coprime. The addition formula
\(U_{2n+1}=U_{n+1}^2-2U_n^2\) follows by multiplying the
recurrence matrices. Thus
\[
 N_d=B^4+2A^2 B^2+4A^4,\qquad
 B^6-8A^6=N_d(B^2-2A^2)=N_d U_E.
\]
Also \(\gcd(N_d,U_E)=1\), since the second factor being zero
modulo a prime would give \(N_d=12A^4\) there, and \(N_d\)
is prime to six.

## Why every factor lands in two residue classes

For \(p\mid N_d\) put \(r=B/A\bmod p\). Then
\(r^4+2r^2+4=0\), so \(\omega=2/r^2\) is a primitive cube root
and \(t=r/\omega\) satisfies \(t^2=2\). In particular \(p=1\bmod3\).
The norm identity gives
\[
 \frac{2^{d+1}}{A^2}=r^2-r+2=-(2+t)\omega\bmod p .
\]
Both two and \(\omega\) are squares. Writing \(\chi\) for the
Legendre symbol at \(p\), this forces
\(\chi(2+t)=\chi(-1)\). The other sign of \(t\) gives the same
symbol since \((2+t)(2-t)=2\).

In an algebraic closure take a primitive sixteenth root \(\xi\)
with \(\xi^2+\xi^{-2}=t\). Then \((\xi+\xi^{-1})^2=2+t\).
Frobenius fixes this square root exactly when
\(p=\pm1\bmod16\), since equal traces identify a reciprocal pair.
Combining this with \(\chi(2)=1\) and \(\chi(2+t)=\chi(-1)\)
leaves 1 and 7 modulo 16. The condition modulo three gives
1 and 7 modulo 48. This argument uses the square value of
\(B^2-AB+2A^2\bmod p\), so it extends to the
[free octic input](grid_octic.md) whenever the common factors
are excluded.

## Counting the blocked depths

For \(p>7\) with \(p=1,7\bmod24\), choose either \(t^2=2\bmod p\).
In the quadratic algebra with \(\delta^2=-7\), put
\[
 V=(1+\delta)/(2t),\quad T=V^2=(-3+\delta)/4,\qquad
 h=p-\chi(-7),\quad R=\operatorname{ord}(T).
\]
The norm-one group \(H\) is cyclic of order \(h\). In the split
case its elements are reciprocal pairs. In the field case it is
the kernel of the finite-field norm. We have \(V\in H\), so
\(R\mid h/2\). By the [all-plus identity](grid_record_ternary_quartic.md#the-all-plus-source),
\(p\mid N_d\) precisely when
\[
             \operatorname{Tr}(V T^d)=7\epsilon-3t,\quad
             \epsilon\in\{1,-1\}.
\]
Each trace gives a distinct reciprocal pair in \(H\). Indeed the
discriminant is \(21(t-\epsilon)^2\), and
\(\sqrt{21}=\delta\sqrt{-3}\) exists in the algebra.
Both members of a pair belong to \(V\langle T\rangle\) if one
does. Test one member \(v\) by \((v/V)^R=1\). This gives
zero, two or four classes modulo \(R\), paired by
\(d\mapsto-d-3\).

For \(v\in H\) other than \(-1\), it is a square in \(H\) exactly
when \(2+\operatorname{Tr}(v)\) is a square in the base field.
A square root is \((v+1)/\sqrt{2+\operatorname{Tr}(v)}\), and the
reverse implication follows by squaring the trace of a square root.
For the two target traces the ratios
\((2+\operatorname{Tr}(v))/(2+\operatorname{Tr}(V))\)
are \(3(2-t)\) and \(-(2+t)\). They are both squares at every
allowed prime. Thus if \(R=h/2\), both pairs lie in \(VH^2\)
and **all four classes occur**.

At seven, \(U_n=n4^{n-1}\bmod7\) for \(n\ge1\) by the repeated
root of the recurrence. The blocked depths are 0, 1, 3, 4 modulo
seven.

| Prime range | Zero classes | Two classes | Four classes |
|---|---:|---:|---:|
| All odd primes through 65,535 | 5,934 | 121 | 486 |
| Above seven, 1 or 7 modulo 48 | 206 | 121 | 485 |
| Same restriction with \(R=h/2\) | 0 | 0 | 452 |

The independent check uses integer \(G\) modulo each prime until the
point first returns to a scalar multiple of \((2,1,1)\). This is
equivalent to \(B=A\), or \(U_d=0\). For \(p\ne7\) the formula
\(U_d=(\pi^d-\bar\pi^d)/\delta\), \(\pi=(1+\delta)/2\), gives
the same period \(R\) even for primes where two is a nonsquare,
using \(T=\pi/\bar\pi\). The [aligned extension](grid_record_ternary_alignment.md)
of the visible prime lands at \(d=169513356\). It avoids every
blocked class through this cutoff.

## Higher powers of the same primes

The replay checked \(p\parallel U_R\) at all 6,541 odd primes,
taking \(R=7\) for seven. In this situation each blocked class
lifts uniquely modulo \(R p^{a-1}\) for divisibility by \(p^a\).

To see this let \(J=\left(\begin{smallmatrix}1&-2\\1&0\end{smallmatrix}\right)\)
act on \((B,A)^t\). The recurrence gives
\(J^R=U_R J-2U_{R-1}I\). The scalar coefficient is a unit.
For \(k>0\), expanding the \(k\)-th power shows the coefficient of
\(J\) has valuation \(1+v_p(k)\). The linear term has this valuation,
and the terms of degree \(i\ge2\) have valuation at least
\(i+v_p(k)-v_p(i)>1+v_p(k)\). Since
\(\det[(B,A)^t,J(B,A)^t]=2^{d+1}\), the ratio \(B/A\) changes
by exactly this valuation between depths \(d\) and \(d+kR\)
in a blocked class. The polynomial \(r^4+2r^2+4\) has simple
roots there for \(p>3\). Thus each successive set of \(p\)
extensions runs through every next digit of \(N_d/A^4\) once.
The replay directly checks each selected lift at \(p^2\) and
\(p^3\).

## A predicted cubic character of two

Let \(W=B^2/(2A^2)\bmod N_d\), an explicit primitive cube root.
For prime \(N_d\),
\[
 2^{(N_d-1)/3}=W^c\bmod N_d,\qquad
 c=(1,1,2,0)_{d\bmod4}.
\]
In the Eisenstein integers with \(\omega^2+\omega+1=0\), take
\(\rho=x+y\sqrt{-3}=(x+y)+2y\omega\) of norm \(N_d\).
It reduces to 1 modulo two. Multiplication by \(\omega^j\)
makes it primary up to sign for \(j=2,2,1,0\), respectively.
Indeed the coefficients of \(\omega\) for \(j=0,1,2\) are
\(2y,\ x-y,\ -(x+y)\), and \(U_n=0\bmod3\) exactly when
\(4\mid n\), by the recurrence. Cubic reciprocity with the inert
prime two now gives \((2/\rho)_3=\omega^j\).
Modulo \(\rho\), \(\omega=-1-W=W^2\), proving the formula.
Two is a quadratic residue, so the shorter exponent \((N_d-1)/6\)
must give \(W^{2c}\).

On the aligned depth the required cubic residue is \(W\).
The replay checked depths 0 through 127 and the cubic test passed
exactly the 13 prime cases verified by FLINT, including the two
initial occurrences of seven. The congruence is necessary.
Certifying a full-size survivor still requires a sufficient test.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_origin.py
~~~
