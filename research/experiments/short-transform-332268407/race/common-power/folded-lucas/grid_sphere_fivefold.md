# The first binary period of the row divisible by five

For the [new sphere](grid_sphere_oddprobe.md), the power-of-two
width P has exact eventual period \(P/2\) in depth on row \(5\mid t\).
One quarter of P steps rotates the row by half its columns. The
period starts at **\(P-(h\bmod 2)\)** where \(P=2^h,\ h\ge2\).

This computes **129 odd columns at width 256** after removing
lower ideal orders at the 100-million-digit exponent. One is
\(t=1\bmod1024\). Each gives a different prime factor exceeding
\(2^{52}\) somewhere on that sphere. The fifteen groups selected
in the earlier [joint table](grid_sphere_oddprobe.md) admit the
stronger bound \(2^{54}\). [Replay](grid_sphere_fivefold.py)

The actual strip needs \(P=2^{166096391}\) even before splitting
its odd offsets. Its depth \(166096419\) lies far before the
first period. Even the single column \(t=1\bmod4P\) has exact
eventual binary recurrence order \(P/2-1\). This rules out
shortening the search by this period or a fixed linear recurrence
of those raw answers. It leaves open a calculation at one depth.

## What the row counts

Put \(E=2m+3\). For each odd signed \(t=1\bmod4\) with
\(5\mid t,\ N=2^E-t^2>0\), let \(b(t)=\tau(N)/2\bmod2\).
Write \(\ell(u)=\log_5 u\) on \(1+4\mathbf Z_2\),
\(Y=1+W,\ \chi(u)=Y^{\ell(u)}\) in binary series and
\[
                    G_m=\sum_t b(t)\chi(t).
\]
The coefficient of \(Y^i\) modulo \(W^P=Y^P-1\) is precisely
the parity at \(t=5^i\bmod4P\). The signed representatives
correspond bijectively to the columns by
\(v_2(5^j-1)=2+v_2(j)\) for nonzero j.

We prove there is a common unit series
\(\lambda=1+W^2+O(W^4)\) with the following sharp first difference
\[
       G_{m+1}+\lambda G_m =
             [m\ne1\bmod3]W^m+O(W^{m+1}).                 \tag{1}
\]
All power series in this calculation have characteristic two.

## A three-color operator

Use the two branches on \(x^2+5y^2+2t^2=16\cdot4^m\) from
the [tree proof](grid_sphere_oddprobe.md). Modulo five carry
\(2^{-m}(x,t)\) up to a common sign. The representatives in
order are \((1,0),(2,1),(3,1)\). The two branch pullbacks on
color vectors are
\[
    P_+(u,v,w)=(v,w,u),\qquad P_-(u,v,w)=(v,u,w).
\]
Thus \(A=P_++P_-\) sends \((u,v,w)\) to \((0,u+w,u+w)\),
an idempotent of rank one. Let \(K=I+A\).

Use slope coordinates \(z=t/y=1+4q,\ a=4^m/y^2\),
and set \(\rho=x/y=\sqrt{16a-5-2z^2}=5\bmod8\).
These formulas define the normalized root on all
\((q,a)\in\mathbf Z_2^2\). Put
\[
 h_s=s(\rho-1)/2-z,\qquad F_s(q,a)=
 \left(\frac{z-s}{2h_s},\frac{4a}{h_s^2}\right).
\]
Here \(y'=y h_s\), \(h_s=1\bmod4\), and \(F_s\) gives the actual
new slopes. Define the operator on vector functions by
\[
          Lf=\sum_{s=\pm1}\chi(h_s)P_s f(F_s).
\]
For \(f_0=\chi(z)(1,0,0)^t\), the desired \(G_m\) is component
one, indexing from zero, of \(L^m f_0\) at \((q,a)=(0,1)\).
Indeed the seed is \((-3,1,1)\) and the factors \(\chi(h_s)\)
telescope to \(\chi(y)\).

## Removing one power of W at each depth

Use the module \(\mathcal F\) of functions whose variation between
arguments congruent modulo \(2^n\) has order at least \(2^n\) in W
for every \(n\ge0\). The constant coefficient \(c(f)\) is therefore
a fixed vector. In particular \(f_0\in\mathcal F\).

Changing q or a by a multiple of \(2^n\) changes \(\rho\) by a
multiple of \(2^{n+3}\), by differencing the two squares. Thus
\(F_s\) gains at least one binary digit and \(h_s\) changes by
a multiple of \(2^{n+2}\). For a change in q alone the latter
gains one further digit since
\[
 \Delta h_s=-\left(1+s\frac{z+z'}{\rho+\rho'}\right)\Delta z .
\]
The ratio \(h_+/h_-=(z-u)/(z+u)\), \(u=(\rho-1)/2\), changes
by a multiple of \(2^{n+3}\). For a q change of exact valuation n
at fixed a this is exact, since \(v_2(\Delta u)=n+2,\ v_2(u)=1\).
A difference of valuation j between character inputs has W-order
\(2^{j-2}\) after applying \(\chi\).

It follows that \(L\mathcal F\subset\mathcal F\) and
\(c(Lf)=Ac(f)\). If \(Ac(f)=0\), then
\[
                              Lf/W\in\mathcal F.              \tag{2}
\]
In fact variation from changing the arguments of f has order at
least \(2^{n+1}\). In the weight variation applied to \(f-c(f)\)
there is an extra W. For the remaining constant vector,
\(P_+c=P_-c\), so the combined weight is
\(\chi(h_-)(1+\chi(h_+/h_-))\). The second factor is divisible
by W and has variation of order at least \(2^{n+1}\). This
proves (2).

We can now choose \(\lambda\) coefficient by coefficient so that
for every \(f\in\mathcal F\)
\[
         Z_m(f)=W^{-m}L^m(L+\lambda)f\in\mathcal F,
                 \qquad A c(Z_m(f))=0.                       \tag{3}
\]
The constant term one works at \(m=0\) by idempotence. Suppose
the conditions hold through \(m-1\). Membership at m follows
from (2). The obstruction \(A c(Z_m(f))\) vanishes whenever
\(Ac(f)=0\), by replacing f with \(Lf/W\) at step \(m-1\).
It therefore factors linearly through the one-dimensional image
of A. Changing the coefficient of \(W^m\) in \(\lambda\) adds
exactly \(Ac(f)\) to the obstruction. This gives the unique
choice and proves (3). At widths four, the tree directly gives
\(G_4=1+W+W^2,\ G_5=1+W+W^3\bmod W^4\). Their ratio proves
the asserted first terms of \(\lambda\).

## Which leading discrepancy survives?

Abbreviate \(Z_m=Z_m(f_0)\), \(c_m=c(Z_m)\) and
\(d_m=[W](Z_m(1,0)+Z_m(0,0))\). We claim
\[
 c_{m+1}=K P_+(c_m+d_m),\qquad
 d_{m+1}=P_+c_m\quad(m\ge1).                                \tag{4}
\]
The first equality holds also at zero. In the W coefficient of
\(LZ_m\), the two changed arguments modulo two are \((0,0)\)
and \((1,0)\), respectively. The two weight coefficients add to one
since \(h_+-h_-=\rho-1=4\bmod8\). Applying K kills any common
argument term multiplied by A, gives \(KP_-=KP_+\), and
preserves \(c_{m+1}\) by (3).

For the second equality, q-only changes of valuation n in \(Lf\)
give order at least \(2^{n+1}\), by the stronger weight bound.
Hence a change divisible by two in q at fixed a in \(Z_m\),
\(m\ge1\), gives order at least three. In comparing \(LZ_m\)
at \((1,0)\) and \((0,0)\), the arguments have exactly this
relation. The weight differences start at order two and the
difference of their sum has coefficient one there by the exact
ratio valuation. This proves the formula. At \(m=0\) the term
\(\lambda f_0\) in \(Z_0\) adds \(A(1,0,0)^t\) to that second
formula, since each new q changes by exactly two modulo four.

Here are the resulting vectors, with rows 1 through 3 repeating.

| m | \(c_m\) | \(d_m\) |
|---:|---|---|
| 0 | 111 | 100 |
| 1 | 101 | 100 |
| 2 | 010 | 011 |
| 3 | 010 | 100 |

Taking the middle entry proves (1).

## Sharp periods and fixed-column recurrence

For \(P=2^h\ge4\), modulo \(W^P\) we have
\(\lambda^{P/4}=1+W^{P/2}=Y^{P/2}\) and
\(\lambda^{P/2}=1\). Thus (1) gives the half-rotation and the
period from depth P, or depth \(P-1\) when h is odd because
\(P-1=1\bmod3\) then. At the immediately preceding depth the
leading discrepancy is nonzero and all later discrepancies vanish
to precision P. Advancing \(P/2\) steps preserves that discrepancy
up to a unit. This proves the exact starting depth of the period.

On this tail the forward difference \(\Delta\) acts by multiplication
by \(1+\lambda\). At order \(P/2\) it annihilates the row. At
\(P/2-1\) it gives \(W^{P-2}(1+W)\), since
\(G_m=1+W+O(W^2)\) on the tail and \(1+\lambda=W^2+O(W^4)\).
The result is one at all odd columns and zero at all even columns.
At order \(P/2-2\) it gives \(W^{P-4}G_m\), by the even exponent.
Modulo \(W^4\) the two alternating patterns of \(G_m\) have
Y-coefficients 1110 and 1011 in increasing order. Multiplication
by \(W^{P-4}\) repeats these patterns, giving one on every even
column. Therefore the minimal recurrence orders are \(P/2-1\)
for even columns and \(P/2\) for odd ones. The period of either
type is \(P/2\) for \(P\ge8\) by the multiplicity of one in
\(X^n-1\). For width four the even columns are constant.

## At the full exponent

For \(D=332192839,\ m=(D-1)/2\) the width-256 row has 125 ones.
When [removing lower orders](grid_sphere_oddprobe.md), each
\(k\mid D\) is coprime to 24. Powering preserves and reflects
trace zero modulo five, since the eigenvalue ratio lies in
\(\mathbf F_{25}^\times\) and powering fixes the value \(-1\)
with unique preimage. The source degree \(D/k=1\) has no such
trace. All others are at least 11 so their traces power directly
modulo 1024. The column map is \(i\mapsto ki\bmod256\).
XOR over all eight divisors gives 129 ones, including bit zero.
The replay also verified the result by integer trace recurrences.
In increasing column order from the low bit the exact-order word is

~~~text
d9c34760219a9862407d18fae3fa75f64038c2bf20cbd8b4ed4a7df488b89eaf
~~~

For a marked \(N=pc^2\) at exact order, the class number of
discriminant \(-p\) is at least D. Here five is inert since
\(N\bmod5\) is a nonsquare. In the [form bound](grid_sphere_order.md),
sum \(2^{\omega(a)}\) only over leading coefficients prime to five.
The sum through \(\lfloor\sqrt{2^{52}/3}\rfloor=38745320\) is
305,224,463, below D. For the fifteen earlier groups also coprime
to three in the trace, three is inert too. With both exclusions
the sum through \(\lfloor\sqrt{2^{54}/3}\rfloor=77490641\) is
329,047,353. The script uses
\(2^{\omega(a)}=\sum_{d^2\mid a}\mu(d)\tau(a/d^2)\) and
excludes inert divisors from both factors in the divisor sum.

These coarse answers leave many off-strip terms. For
\(r=166096393,\ P=2^{r-2}\), the column \(t=1\bmod4P\)
requires \(t=1+2^r j,\ j=2\bmod5\). Its smallest absolute
offset is two, or three for odd offsets. The Hasse bound
\(|t|<2^{m+3/2}\) leaves only 27 depths up through the target
where this column can be populated, 26 with odd offsets. All
those depths lie far before the periodic region. The even-column
recurrence order for this width is \(2^{166096390}-1\).

The low-priority replay checked 768 depth increments, 256 leading
discrepancies, seven sharp period boundaries, the earlier eight-column
reader at every tested depth, and direct divisor counts through
depth 12. Its Python CPU time was about 0.82 seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_fivefold.py
~~~
