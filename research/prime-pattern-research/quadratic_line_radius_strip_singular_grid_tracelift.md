# An explicit series for the unit root

## Protocol · 2026-12-19

Seek an independent [trace matrix](quadratic_line_radius_strip_singular_grid_tracewitt.md)
derivation which also calculates the unknown coefficients
\(c_i\). Use the 2-isogeny of \(y^2+xy=x^3+B x\).
Set \(G\) to the compositional inverse at zero of
\(T(1+8T)/(1+24T)^2\), \(P_0=T,\ P_{j+1}=G(P_j^2)\),
\(L(T)=\log(1+24T)/(2\log5)\). Fold \(L(P_j)\) onto
odd exponents by removing powers of two. Predict the
limit gives the needed \(c_i\), with \(c_1\) odd and
\[
 v_2(c_i)\ge\lfloor\log_2 i\rfloor+3\quad(i>1\text{ odd}),
 \qquad v_2(c_{2^h+1})=h+3\quad(h\ge1).
\]
In particular the first deviation from the single
Artin–Hasse factor has order 16 in \(z\).

Compute through eight exponent bits. Check every
predicted lower bound, every sharp case in view and
the stabilization with an extra iterate. Independently
evaluate the rule on all parameters at odd field
degrees 3, 5, 7 and then 9, 11 with direct curve
traces held out of the construction. Require agreement
with the Frobenius polynomial modulo \(2^{10}\), using
lifted roots of unity. Compare with the rule using
only \(c_1\), and dropping the last iteration. Check
the resulting first nonlinear term against direct
dyadic words or a separate character evaluation.
Use one low-priority thread and small fields. Quantify
the precision and work needed at the actual target.

### Follow-up after the eight-bit control

The only surviving indices were 1, 3, 5, 9 and 17. The
absence of 7 suggested counting nonzero binary digits.
An independent reviewer supplied the equality argument
in the associated graded ring. Predict at 10, 12 and
15 bits, for **every** odd index \(i\),
\[
             v_2(c_i)=\lfloor\log_2 i\rfloor+
                                  3(\operatorname{popcount}(i)-1).
\]
Require equality of the complete support and of each
valuation. Reject the simpler conjecture that the entire
support consists of 1 and \(1+2^h\). Derive an exact
count recurrence and bound the corresponding table cost.

## A convergent construction independent of ramification theory

Let \(\mathcal E(B):y^2+xy=x^3+Bx\) over an unramified
2-adic ring, \(B\) a unit. Its discriminant
\(B^2(1-64B)\) is a unit. Its reduction is isomorphic
to \(E_{B^2}\) by translating \(y\) by \(B\). Write
\(B=b^2,\ C=1/4,\ v=y+x/2\). Quotient by the point
\((0,0)\) of order two via
\[
 X=x+C+b^2/x,\qquad Y=v(1-b^2/x^2).
\]
Substitution gives \(Y^2=X(X-r)(X-s)\) where
\(r=C+2b,\ s=C-2b\), and \(dX/(2Y)=dx/(2v)\).
Translate \(X=r+\lambda^2 x'\), \(Y=\lambda^3(y'+x'/2)\),
using the unique \(\lambda=\sqrt{1+24b}=1\bmod4\).
The target is \(\mathcal E(\phi(b))\) with
\[
       \phi(b)=\frac{b(1+8b)}{(1+24b)^2}.
\]
The pullback of its invariant differential multiplies
the source differential by \(\lambda\). Indeed
\(2r-s=C+6b=\lambda^2/4\) and \(r(r-s)=b(1+8b)\).

Here the maps reduce with the correct sign. Off \(x=0\),
\(x'=(x-b)^2/(x\lambda^2)\) and
\[
 \lambda^3y'=y(1-b^2/x^2)+(1-\lambda)x/2
                  -(1+\lambda)b^2/(2x)+\lambda b .
\]
Thus the reduction is \((x+b^2/x,\ y(1+b^2/x^2)+b^2/x+b)\).
Precomposing with relative Frobenius from \(\mathcal E(b)\)
gives doubling, directly by the tangent slope
\((x^2+y+b)/x\). This identifies the reduction as
Verschiebung. The formula on the dense open set determines
the morphism on the smooth reduction.

Write \(G=\phi^{-1}\) at zero and \(F(T)=G(T^2)\).
Since \(8\phi(T/8)=T(1+T)/(1+3T)^2\) has linear
term one, inversion gives
\(G(T)=Tg(8T)\), \(g\in1+T\mathbb Z_2[[T]]\),
\(G(T)=T+40T^2+\cdots\). Thus \(F\) maps the residue
of \(a\) to that of \(a^2\), gaining at least one
bit on differences of congruent arguments. For
\(a\in\mathbb F_{2^n}^*\) the unique fixed point of
\(F^n\) above \(a\) gives a cycle
\(b_{i+1}=F(b_i)\) with \(b_i\bmod2=a^{2^i}\).
Uniqueness makes these Galois conjugates.

Now \(\phi(b_{i+1})=b_i^2\). Compose the \(n\)
isogenies from \(\mathcal E(b_{i+1}^2)\) to
\(\mathcal E(b_i^2)\) around the cycle. The reduction
is the dual of the \(2^n\)-power Frobenius, with trace
\(x_a\) since the initial parameter is \(a^4\).
Consequently the endomorphism satisfies
\(T^2-x_aT+2^n=0\). Here one uses good reduction:
maps extend over the smooth elliptic model and
specialization is injective on endomorphisms, since
prime-to-two torsion specializes injectively and a
nonzero endomorphism has finite kernel. Taking the
differential gives the unit root
\(\alpha_a=\prod_i\lambda(b_i)\). At zero assign the
formal factor one.

### Computing the coefficients by binary folding

Let \(\mathcal R\) send \(T^j\), \(j>0\), to
\(T^{j/2^{v_2(j)}}\), adding coefficients with the
same odd exponent. It is bounded on restricted series
with zero constant term, and unchanged on replacing
\(T\) by \(T^2\). Write
\[
 L(T)=\frac{\log(1+24T)}{2\log5},\qquad
 P_h=F^h(T),\qquad
 \sum_{i\ {\rm odd}} c_i T^i
       =\lim_{h\to\infty}\mathcal R L(P_h).
\]
Here \(F^h\) means composition. The coefficient of
degree \(j\) in \(L\) has valuation \(3(j-1)-v_2(j)\).
As \(F(T)-T^2\) is divisible by eight, contraction
gives \(P_{h+1}(T)-P_h(T^2)=0\bmod2^{h+3}\) in the
coefficient ring. This proves convergence after applying
\(L\) and folding, with error divisible by \(2^{h+3}\).

At the Teichmüller lift \(\widehat a\), \(P_h(\widehat a)\)
approaches \(b_h\) to at least \(h+1\) bits. Taking the
unramified trace is invariant under squaring the lift.
Therefore
\[
         \alpha_a=5^{\sum_{i\ {\rm odd}}
                     c_i\sum_{j=0}^{n-1}\widehat a^{\,i2^j}}.
\]
This also proves uniqueness of these coefficients over
all finite fields. For two different restricted odd series
divide their difference by the least coefficient valuation
power of two and reduce modulo two. There is a nonzero
odd-supported polynomial of degree below \(2^M\). For
\(n>2M\), all its exponents times \(2^j,\ 0\le j<n\)
are distinct modulo \(2^n-1\). Rotate a purported equality
in the shorter direction by at most half a turn, so there
is no wrap and a positive shift of an odd exponent is even.
The trace polynomial cannot vanish on all nonzero elements.
Thus these are also the coefficients obtained by the
[conductor argument](quadratic_line_radius_strip_singular_grid_tracewitt.md).

## Exact support by binary digit count

Fix \(h\), let \(D=2^h\), and put
\[
 w_D(m)=\lfloor m/D\rfloor+\operatorname{popcount}(m\bmod D).
\]
This is the minimum number of powers of two at most \(D\)
summing to \(m\), by carrying. The series whose coefficient
at \(m\) has valuation at least \(3w_D(m)\) form a ring
by subadditivity. It contains \(8T^{2^j}\) for \(j\le h\).
For every \(j\le h\), \(P_j/T^{2^j}\) belongs to it with
constant one, by \(G(T)=Tg(8T)\).

Let \(J(U)=UG'(U)/G(U)=1+8U g'(8U)/g(8U)\).
By the chain rule
\[
 Q_h=\frac{T}{D}\frac{d}{dT}L(P_h)
  =\frac{12}{\log5}\frac{P_h}{1+24P_h}
             \prod_{j<h}J(P_j^2).
\]
Consequently \(Q_h/T^D\) is in the same ring. For
odd \(i\) put \(t=\lfloor\log_2 i\rfloor\) and choose
\(h>t\). The first possible term folded onto \(i\) is
\(m=i2^{h-t}\), with \(D\le m<2D\). Its valuation in
\(L(P_h)\) is at least
\[
         t+3w_D(m-D)=t+3(\operatorname{popcount}(i)-1).
\]
At each doubling \(m\mapsto2m\) the lower bound increases
by at least two. Indeed \(w_D(2m-D)-w_D(m-D)=\lfloor m/D\rfloor\)
and the derivative correction drops by one.

**Attainment.** Below degree \(D\), divide coefficient
\(j\) of a series in the ring by \(8^{\operatorname{popcount}(j)}\)
and reduce modulo two. Multiplication now takes place
in the algebra on \(e_0,\ldots,e_{h-1}\) with \(e_r^2=0\),
where \(8T^{2^r}\) maps to \(e_r\). A carry raises the
valuation and vanishes. Every series with constant one
therefore squares to one in this algebra.
The images of \(P_h/T^D\) and \((1+24P_h)^{-1}\)
are one, using the last squaring and the fact that
the argument of the final \(g\) starts at degree \(D\).
Since the linear coefficient of \(g\) is five,
\(J(P_j^2)\) maps to \(1+e_{j+1}\) for \(j+1<h\)
and one for \(j+1=h\). The scalar \(12/\log5\) is odd.
The product \(\prod_{\ell=1}^{h-1}(1+e_\ell)\)
contains precisely all the even offsets below \(D\),
including \(m-D\). Thus the first term attains its
bound and cannot be cancelled by later ones. Passing
to the limit proves
\[
 \boxed{v_2(c_i)=\lfloor\log_2 i\rfloor+
                     3(\operatorname{popcount}(i)-1)}
                   \quad (i\ge1\text{ odd}).
\]
An independent researcher verified the isogeny, convergence
and uniqueness, and supplied this equality argument from
the derivative bound.

### Cost of using every surviving factor

In the [splitting product](quadratic_line_radius_strip_singular_grid_tracewitt.md)
the \(i\)-th factor first contributes at degree
\(2^{v_2(c_i)}\) in \(z\). For \(i>1\) the two outside
binary ones cost four in valuation. Each interior zero
costs one and each interior one costs four. Hence
\[
 \sum_{i\ {\rm odd}} X^{v_2(c_i)}
     =1+\frac{X^4}{1-X-X^4}.
\]
The number \(N_B\) surviving modulo \(z^{2^B}\) is
\([X^{B-1}](1-X-X^4)^{-1}\), so \(N_1=\cdots=N_4=1\)
and \(N_B=N_{B-1}+N_{B-4}\). For \(\rho>1\) satisfying
\(\rho^4=\rho^3+1\), induction gives
\(\rho^{B-4}\le N_B\le\rho^{B-1}\). At the lag-21
root \(B=166096398\), interval arithmetic gives
\[
             2^{77227916}<N_B<2^{77227919}.
\]
Even generating one bit for every surviving factor
is infeasible. This counts the individual nonconstant
factors before summing field elements. It gives no
lower bound on computing a particular output coefficient
after cancellations. The actual \(P_h\) iteration also
has degree at least \(2^h\) before folding.

## Independent finite checks

The [replay](quadratic_line_radius_strip_singular_grid_tracelift.py)
uses the integral inverse equation
\(G=T(1+24G)^2-8G^2\) and checks its residual exactly
at each working precision. At eight bits the complete
nonzero \(c_i\bmod256\) are
\[
       (i,c_i)=(1,137),(3,208),(5,160),(9,64),(17,128).
\]
Omitting all but the first factor changes the exponent
modulo 32 by \(16\operatorname{Tr}(a^3)\). This bit
flipped on 1,364 inputs. The replay lifts each field
element by repeated powering in the unramified polynomial
ring modulo 256, verifies the Teichmüller relation, and
checks the degree-two Frobenius polynomial modulo 1,024
against the [affine point count](quadratic_line_radius_strip_singular_grid_alltheta.py).
All 2,723 nonzero parameters at \(n=3,5,7,9,11\)
passed. Keeping just \(c_1\) failed 2,631 times and
stopping at iterate four failed 1,364 times.
These reused fields test a new identity independently
of fitting or prediction.

| Precision \(B\) | Nonzero | Largest index | At least three ones | \(c_7\bmod2^B\) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 5 | 17 | 0 | 0 |
| 10 | 10 | 65 | 3 | 768 |
| 12 | 19 | 257 | 10 | 2,816 |
| 15 | 50 | 2,049 | 38 | 19,200 |

All supports and valuations matched. At 10 bits already,
the single-extra-one guess misses three terms.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_tracelift.py
~~~

The initial and extended runs used .17 and .21 M4 CPU
seconds and .21 and .23 wall seconds. Peak RSS 43,614,208
bytes. No full-size powers, training, accelerator or cloud.
