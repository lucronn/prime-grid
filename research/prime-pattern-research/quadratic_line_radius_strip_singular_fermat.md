# A fixed target kernel from the Fermat coordinate

## Protocol · 2026-12-19

In the [elliptic coordinate](quadratic_line_radius_strip_singular_curve.md)
try to combine the four target terms before passing
through further cubes. Predict that two steps collapse
to one center-independent generalized binomial. Test
whether an equally small binary automaton can represent
the kernel of an arbitrarily long top block, including
only its finite range in the required cone. Price
the readout against the lower coefficients.

* Compare the two-step binomial and its finite-state
  evaluator with individual Lucas transitions at
  4,096 consecutive orders. Determine the exact
  reachable linear dimension by closing under both
  binary sections. Test the kernel transformed back
  to an odd-square count for the first 64 entries
  at heights 2, 3, 4 and fresh height 5. Drop the
  fractional unit exponent as a negative control.
* For \(s=3,5\), then fresh \(s=7\), use
  \(32\mid A,\ A=1\bmod27,\ J<32\). Use the first
  six such centers at or above \(3^s+5\) for \(s=3,5\)
  and \(9\cdot3^s+5\) for \(s=7\). Compare the scalar
  and every neighboring vector entry against complete
  Lucas composition on the same rows. Compare the
  scalar also with both direct odd-square counts.
  Reject a formula on any mismatch. Test an exact
  lower bound for a long homogeneous binary automaton
  by ramification and the height of a modular lift.
  Use one low-priority local thread and small powers.

## Two steps give one binomial

Use the [one-pole inputs](quadratic_line_radius_strip_singular_port.md).
Let \(s=209590315,\ B=3^s,\ 2^K>A,\ 2^K\mid L\),
\(L=A\bmod B,\ M=(L-A)/B\). Write \(F(q)\) for the
odd-square series, \(\psi\) for its inverse and
\(\phi_d(X)=F(\psi(X)^d)\) over the binary field.
The scalar and its neighbors are
\[
 C_l=[X^{L-5}]\phi_B(X)^{b_l},\qquad
 b_l=M+1+8l,\qquad 0\le l\le J=\lfloor(A-B-5)/(8B)\rfloor .
\]
Here \(2^{48}\mid A\) and \(A=1\bmod3^{69863447}\).
For the small tests only \(32\mid A,\ A=1\bmod27\)
are needed.

In the Fermat coordinate take \(W=P^3\) and
\(g(P)=P(1+P)^8(1+P^3)\). The first two images are
**both polynomials** in \(W\):
\[
   \phi_3(g(P))=W(1+W)^3,\qquad
   \phi_9(g(P))=W^3(1+W).
\]
For the second identity, substitute \(v=W/(1+W)\)
in the one-edge parametrization
\((v/(1+v)^4,v^3/(1+v)^4)\). Equivalently the
two polynomials sum to \(W+W^2\), the fourth
power of which is their product, and the second
has order three in the first. The four surviving
prefactor terms are \(P^8(1+P^3)^{12}\). Thus for
\(d=(L-13)/3,\ G=\phi_{B/9}^{b_l}\),
\[
             C_l=[W^d](1+W)^{12}G(W^3(1+W)).
\]
The replacement of the large target unit by one
is valid at each \(l\) since \(L-5-Bb_l<2^K\).

The term \(X^u\) of \(G\) contributes
\(\binom{u+12}{d-3u}\bmod2\). Its support has
\(u=3\bmod8\) since \(s\) is odd. Thus
\(u=(L-37)/9-8j\), with \(d-3u=8(3j+1)\)
and \(j\ge0\). The top after removing its three
low bits is
\[
      \lfloor(u+12)/8\rfloor=(L/8+1)/9-j .
\]
Lucas therefore gives the fixed kernel
\[
              K_2(j)=\binom{1/9-j}{3j+1}\pmod2 .
\]
A rational upper argument with odd denominator
means its binary integer residue modulo any power
of two larger than the lower argument. Here
\(3j+1<2^{K-3}\) throughout the cone, so the
\(L/8\) term vanishes at the required precision.
This random-access formula takes one mask test
after residue calculation. It includes all passing
[four-bit packets](quadratic_line_radius_strip_singular_section.md)
without listing them.

### Exact dimension at height two

Represent a section by the sequence
\(S_{p,c}(n)=\binom{p/9-n}{3n+c}\bmod2\), initially
\((p,c)=(1,1)\). On input \(n=2m+e\), let
\(a=(p-9e)\bmod2,\ d'=3e+c\). If \(d'\bmod2>a\)
go to zero. Otherwise go to
\[
       \left((p-9e-9a)/2,\ \lfloor d'/2\rfloor\right).
\]
The output at zero is the Lucas test for
\(\binom{p/9}{c}\), using the low two bits of \(p\)
since \(c\le2\) and \(9=1\bmod4\).
The [finite closure](quadratic_line_radius_strip_singular_fermat.py)
reaches 27 pairs besides the zero sink. Start with
their column of outputs and close its binary span
under both transition matrices. Every column is a
combination of columns from actual inputs, and the
closed span contains every such column by induction
on the input length. The rank is **24**, the dimension
of the span of the reachable residual sequences.

## The target kernel at any permitted height

Take \(r=3^h,\ 1\le h\le69863447\), so \(L=1\bmod r\).
Put
\[
 u_j=(L-1)/r-4-8j,\qquad
 \delta_l=\frac{u_0-(B/r)b_l}{8}
          =\frac{A-B-1-4r}{8r}-(B/r)l .
\]
The congruences and support modulo eight force this
progression of intermediate orders. The difference
\(L-5-ru_j=4r-4+8rj\) excludes negative \(j\).
Write \(K_h(j)=[X^{L-5}]\phi_r(X)^{u_j}\) on the
admissible range. With
\(\phi_{B/r}(X)=X^{B/r}V(X^8)\) the exact contraction is
\[
 C_l=[x^{\delta_l}]K_h(x)V(x)^{b_l},\qquad
         K_h(x)=\sum_{j\ge0} K_h(j)x^j .
\]
A negative \(\delta_l\) gives zero. Here and below
the infinite continuation of the kernel is fixed
independently of the center. The formula uses only
its indicated finite prefix.

For example another step can be absorbed by
\[
 K_h(j)=\sum_{i=0}^{3j+1}
      K_{h-1}(i)\binom{4(j-i)-1/r}{3j+1-i}\pmod2 .
\]
Indeed \(u_i\) at height \(h-1\) exceeds \(3u_j\)
at height \(h\) by \(8(3j+1-i)\). In the one-step
Lucas formula the top is \((L-1)/r+4(j-i)\), where
the \(L/r\) term again drops out. Direct iteration
needs up to \(3j+2\) input positions per output.

### A projection identity for the whole kernel

Over algebraically closed constants put
\[
 H_h(Y)=\sum_{\omega^r=1}\omega^{-1}
                  F\big(\omega\psi(Y)^{1/r}\big)^5 .
\]
Use the leading-coefficient-one branch of the odd
root and write \(Y=W^r\). Then
\[
                 H_h(Y)=Y^{4+1/r}K_h(Y^8).
\]
To prove it, change coordinate from \(X\) to
\(W=\phi_r(X)^{1/r}\) in the defining coefficient.
The inverse is \(X(W)=F(\psi(W^r)^{1/r})\), equal to
\(W\) times a unit in \(W^8\). Thus \(dX/X=dW/W\)
and the unit in \(X^{-L}\) contributes only its
constant term for \(4r-4+8rj<2^K\). This gives
\[
              K_h(j)=[W^{1+4r+8rj}]X(W)^5 ,
\]
which also defines the promised continuation.
Replacing \(W\) by \(\omega W\) and summing with
weight \(\omega^{-1}\) projects onto exponents
\(1\bmod r\). The support is \(5\bmod8\), so
these exponents are precisely \(1+4r+8rj\).

The projected series is nonzero. Choose an odd
\(a\) prime to 13 with \(13a^2=1\bmod r\).
The root modulo three lifts since its derivative
is a unit, and two successive odd lifts differing
by \(2r\) cannot both be divisible by 13. At
\(n=13a^2=5\bmod8\) the number of positive odd
solutions of \(x^2+4y^2=n\) is odd. Indeed the
two-squares formula gives \(r_2(n)/8\) such
solutions, since sign and swap account for eight
and neither coordinate vanishes. The prime 13
supplies the sole even factor \(2\) in
\(\prod_{p\equiv1\bmod4}(v_p(n)+1)\).
Thus \(F^5\) has a nonzero coefficient in the
projected class. The invertible change of coordinate
preserves nonvanishing.

## Why a long block needs many binary states

### A fractional order at infinity

Normalize \(v_\infty(Y)=-1\). Every summand of
\(H_h\) belongs to the splitting field of the
nonreversing ternary paths from \(Y\). Indeed
successive cubings of the argument of \(F\)
lead to \(Y\), and the orders preclude reversal.
At a geometric place above infinity *all paths
together* have orders in \(\frac1{12}\mathbb Z\).
For the first edge use \(Y=v/(1+v)^4\) and
\(d=1+v\). All four roots of the quartic are in
\(\overline{\mathbb F}_2((d^{1/3}))\). The first
root is rational in \(v\), and the differences of
distinct roots are cube roots of \(Y=(1+d)/d^4\).
For every root its corresponding \(1+v\) has
order \(1/4\) by the same parametrization.
For a subsequent edge write \(d_i=1+v_i\).
The [nonreversing cubic](quadratic_line_radius_strip_singular_curve.md)
gives \(z_i^3=d_i\) and
\[
                 d_{i+1}=d_i(1+z_i)/(1+d_i).
\]
All cube roots exist in that same local field,
since order \(1/4\) is three times its uniformizer
order and every unit has three cube roots by Hensel.
The new order remains \(1/4\), proving the claim.

Consequently for \(h\ge2\) the denominator of
\[
       v_\infty(K_h(Y^8))=v_\infty(H_h)+4+1/r
\]
in lowest terms is divisible by \(r\). No nonzero
polynomial in \(K_h(Y^8)\) with rational-function
coefficients and exponents distinct modulo \(r\)
can vanish. Its terms have distinct fractional
orders. In particular a nonzero linearized relation
using powers \(2^i\), \(0\le i\le t\), needs
\[
                  t\ge\operatorname{ord}_{3^h}(2)
                     =2\cdot3^{h-1},
\]
by \(v_3(4^n-1)=1+v_3(n)\).

### A finite precision bound

Suppose a nonzero binary polynomial \(Q(x,Z)\)
with \(x\)-degree at most \(D\) and \(Z\)-degree
at most \(E\) uses \(Z\)-exponents distinct
modulo \(r\), and
\[
                 Q(x,K_h(x))=O(x^N).
\]
Then
\[
                    8N\le r^3(8D+6E).
\]
To see this, take the product over \(\omega^r=1\) of
\[
             Y^{5E} Q\big(Y^8,\omega Y^{-4-1/r}H_h(Y)\big).
\]
Every factor is nonzero by the valuation argument,
and the product is a binary polynomial in \(Y,H_h\).
Indeed multiplication permutes the phases and the
coefficients are fixed by binary Frobenius. Only
terms whose combined \(H_h\)-exponent is divisible
by \(r\) survive. Each individual \(Y\)-exponent
before combining is at least \(5E-(4+1/r)E\ge0\).
Giving \(Y,H_h\) weights one and five, the product
has weighted degree at most \(r(8D+6E)\).

Now put \(Y=F(q^r)\). Then \(H_h\) is simply the
projection of \(F(q)^5\) onto \(n=1\bmod r\).
Lift \(Y\) by \(\Delta(rz)\) and \(H_h\) by this
same projection of \(\Delta(z)^5\), in classical
weights 12 and 60. The latter projection is a
Fourier combination of rational translations,
modular on \(\Gamma_1(r)\cap\Gamma_0(r^2)\), of
index at most \(r^3\). Both lifts have integral
coefficients. Bring every term to the common
weight \(12r(8D+6E)\) with powers of \(E_4\),
which reduces to one. By the
[coset-product form of Sturm's bound](quadratic_line_radius_strip_singular_curve.md)
the nonzero reduction has order at most
\(r^4(8D+6E)\). The identity phase alone gives order
at least \(8rN\), proving the inequality.

### Applying the bound to fixed transitions

Let a binary linear representation of dimension \(t\)
use the same two transition matrices \(A_0,A_1\) at
each position, and permit extra high zeros. For a
low-bit-first representation with final vector
\(\beta=A_0\beta\), let \(f(x)\) collect the series
for each initial basis vector and set
\(A(x)=A_0+xA_1\). The output \(g(x)=\alpha f(x)\)
satisfies \(f(x)=A(x)f(x)^2\), with entrywise
squares. For \(0\le i\le t\),
\[
       g(x)^{2^i}=\alpha
            \left(\prod_{i\le j<t} A(x^{2^j})\right)
                                  f(x)^{2^t}.
\]
The \(t+1\) coefficient rows of length \(t\) and
degree below \(2^t\) have a nontrivial polynomial
dependence with degrees at most \(t2^t\), using
cofactors of a maximal minor and one additional row.
Thus \(g\) has a linearized relation with
\(D\le t2^t,\ E\le2^t\). Reading the other way
uses the transposed representation. With canonical
positive words only, the recursion acquires the
term \(x A_1\beta\) for the last digit. A constant
coordinate absorbs it and any separate value at zero,
costing at most one extra dimension.

For the actual cone take
\[
     h=19,\quad r=1162261467,\qquad N=2^{332192700}.
\]
Every \(l<J\) has \(A-5-Bb_l\ge8B>8rN\), using the
[bit bound on \(B\)](quadratic_line_radius_strip_singular_curve.md).
Thus all \(N\) positions lie in the cone for the
scalar and each such neighbor. The last entry may
have a smaller cone. If \(t\le332192581\), the
powers \(2^i\) are distinct modulo \(r\), but the
[integer check](quadratic_line_radius_strip_singular_fermat.py)
gives \(r^3(8t+6)2^t<8N\). Matching the first \(N\)
outputs would contradict the finite bound. Hence
**at least 332,192,582 dimensions** are needed in
the high-zero-compatible model. One dense binary
transition at that dimension occupies 12.25 PiB.

If the representation need only work on words of
one fixed length \(d=\log_2 N\), a weaker bound
still follows without assuming \(A_0\beta=\beta\).
For \(p=t^2<d\) and \(0\le i\le p\), the length-\(d\)
output polynomial satisfies
\[
  g(x)^{2^i}\equiv
  \alpha\left(\prod_{i\le j<p}A(x^{2^j})\right)
  \left(\prod_{p\le j<d}A(x^{2^j})\right)
     A_0^i\beta\pmod{x^N}.
\]
Use the \(t^2\) entries of the common middle product
as the unknowns in the same minor argument.
It gives \(t^2\ge332192582\), or \(t\ge18227\).

A separate consequence at just \(h=2\) concerns
ordinary recurrences in \(j\). A recurrence with
coefficients independent of position, starting after
at most \(D\) seeds and of span at most \(D\), gives
\(a(x)K_2(x)+b(x)=O(x^N)\) with degrees at most
\(D\). The finite bound with \(E=1,r=9\) forces
\(D>2^{332192689}\) at the same \(N\). The 24-dimensional
binary formula accesses an index by its digits.
It avoids advancing through those indices in order.

## Controls and remaining cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_fermat.py
~~~

All 4,096 two-step coefficient comparisons passed,
with 179 ones. For \(U(x)=\sum_{n\ge0}x^{n(n+1)/2}\),
the projection identity gives
\[
  \sum_{j\ge0}[q^{1+(4+8j)r}]F(q)^5\,x^j
             =U(x)^{4+1/r}K_h(xU(x)^8).
\]
All 256 entries at heights 2 through 5 matched the
independent odd-square counts. Dropping \(1/r\)
changed 29, 32, 27 and 37 entries respectively.
At both top-block heights two and three the complete
contraction matched the following Lucas results.

| Ternary height | Scalars | Ones | Neighbors | Ones |
| --- | ---: | ---: | ---: | ---: |
| 3, 5 | 12 | 5 | 70 | 30 |
| 7 | 6 | 5 | 6 | 3 |

The scalar also matched both odd-square markers
on every row. One M4 run used .10 CPU seconds,
.12 wall seconds and 20,070,400 bytes peak RSS.
No production powers, training, cloud or GPU.
These are deterministic coefficient identities
and tests. They provide no ranking or yield uplift.

The [current model](quadratic_line_radius_strip_singular_descent.md)
allows 16,144,112–17,158,332 seconds for 50 scalars
plus a vector, with a day for decoding, 1 ms per
visit, 75 days of reserve and 90.23–101.97 T4-days
for proof and independent replay. Explicitly visiting
the \(N\) positions is infeasible. The bounds above
apply to intermediate kernels, with the dense price
conditional on dense transitions. They leave open
sparse or position-dependent updates and methods
that impose the opposite function during extraction.
The decisive remaining test is to compute just the
coefficient of \(K_h(x)V(x)^{b_l}\) with both
factors present and charge all required inputs.
