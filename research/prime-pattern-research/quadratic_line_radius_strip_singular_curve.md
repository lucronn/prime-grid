# An elliptic coordinate and the fields of actual prefix states

## Protocol · 2026-12-19

Test whether removing the reverse root of each
ternary quartic lets the actual low-bit Cartier
states descend to proper subfields. Use the whole-row
input with \(2^{48}\mid A\), then the unfixed higher
exponent bits. Predict full degree through a positive
fraction of the input. Seek explicit witnesses on
the reverse branch and a bound on how far to search
for a witness. A single missing class or a failed
branch identity rejects the proposed argument.

* For \(k=3,\ldots,7\), then \(k=8\), test all odd
  \(0<b<2^k\) and all \(c=b\bmod8\) modulo \(2^k\).
  In the first \(2^{16}\) coefficients of \(F^b\)
  require a nonzero coefficient in class \(c\) at
  an index prime to three. Track failures of the
  simpler rule of just using the first occurrence.
* Use the elliptic coordinate to compute the entire
  scalar on miniature centers \(32\mid A,\ A=1\bmod9\)
  with \(0\le A-3^s-5\le1024\) and \(J<32\).
  Use \(s=1,3,5\) then fresh \(s=7,9\). Compare
  with both direct odd-square counts on exactly the
  same rows. Omit the logarithmic derivative as a
  negative control. Reject any disagreement in the
  corrected answer. Keep the production calculation
  symbolic and use one low-priority local thread.

## The nonreversing cubic gives a Fermat curve

Use the [one-pole coordinates](quadratic_line_radius_strip_singular_port.md).
Over \(\mathbb F_2\) put \(F(q)=\sum_{t>0,\ t\text{ odd}} q^{t^2}\),
\(\psi=F^{\langle-1\rangle}\), \(y_i=F(\psi(X)^{3^i})\),
\(m=3^s\), \(Z=y_s\). Write \(v_i=\sqrt{y_i/y_{i-1}}\).
This square root already lies in the field by the
[adjacent-ratio identity](quadratic_line_radius_strip_singular_cartier.md).
Then
\[
 y_{i-1}=\frac{v_i}{(1+v_i)^4},\qquad
 y_i=\frac{v_i^3}{(1+v_i)^4}.
\]
Equating two descriptions of \(y_i\) and dividing out
the reversal \(1+v_iv_{i+1}=0\) gives
\[
 (1+v_i v_{i+1})^3=(1+v_i)^4.
\]
Set \(z_i=(1+v_i v_{i+1})/(1+v_i)\), \(P_i=1+1/z_i\).
Thus \(z_i^3=1+v_i\) and
\[
 1+v_{i+1}=\frac{(1+v_i)(1+z_i)}{1+(1+v_i)},\qquad
 (1+P_{i+1})^3=1+P_i^3.
\]
The latter plane cubic is smooth. At the forward cusp
choose the cube root with constant term one. With
\[
 T(P)=1+(1+P^3)^{1/3},\qquad
 g(P)=P(1+P)^8(1+P^3)=P+P^4+P^9+P^{12},
\]
the edge identity becomes
\[
   \phi_3(g(P))=P^3(1+P^3)^3=g(T(P)).
\]
This identity by itself suffices for the substitution,
including at the last step. It follows also by checking
the quartic and choosing its unique root of order three.

For \(2^K>A\), choose a positive multiple \(L\) of
\(2^K\) with \(L=A\bmod m\), and let
\(M=(L-A)/m,\ a=L-5,\ b=M+1\). Assume
\(A=1\bmod3\), \(0\le a-mb=A-m-5<2^K\).
The constant term for \([X^a]Z^b\) changes variables
by \(X=g(P)\) with logarithmic derivative
\(Pg'/g=1/(1+P^3)\). The unit \((g(P)/P)^{-L}\)
can be replaced by one through the required precision.
Hence the exact scalar is
\[
 [P^a](1+P)^{40}(1+P^3)^4\,g(T^{\circ s}(P))^b .
\]
The last factor is supported at multiples of three,
so \(a=2\bmod3\) leaves just \(P^8+P^{20}+P^{32}+P^{44}\)
from the prefactor. This is a small boundary description.
The inner substitutions and their coefficient extraction
still require evaluation.

## Actual binary states

Let \(U_{2^k}\) keep degrees divisible by \(2^k\)
and divide them by \(2^k\). For \(1\le k\le K\), put
\[
 b_k=(M+1)\bmod 2^k,\qquad
 C_k=U_{2^k}(X^5 Z^{b_k}).
\]
The remaining answer is
\([X^{L/2^k}]C_k Z^{\lfloor(M+1)/2^k\rfloor}\).
Absorbing \(X^5\) into the input moves the target from
\(L-5\) to \(L\). At \(k\ge3\) this multiplies the
usual low-bit state for target \(L-5\) by \(X\).
The actual \(s=209590315\) is odd, so \(m=3\bmod8\).
Since \(2^{48}\mid M\), \(b_k=1\) through bit 48 and
\(b_k=1\bmod8\) at every later bit.

The [separable tower](quadratic_line_radius_strip_singular_port.md)
has geometric degree \(d=4\cdot3^{s-1}\) over \(X\).
Its degree proof by ramification works over algebraically
closed constants. Since \(X\) is separating, every element
has the form \(f_0^2+X f_1^2\) uniquely in this field.
The operation \(U_2\) on the forward series returns
\(f_0\). Equivalently it acts by Cartier on the
differential \(f\,dX/X\). On the reverse branch
\[
       X=F(t^m),\qquad y_i=F(t^{3^{s-i}}),\qquad Z=F(t),
\]
the quartics and nonreversal hold, giving an embedding
by the same tower degree proof. Here \(X\) is supported
on odd powers of \(t\), so the even section again
returns \(f_0\) in that coordinate. In particular
\[
     C_k\big|_{\mathrm{rev}}
       =U_{2^k}\big(F(t^m)^5 F(t)^{b_k}\big).
\]
All these expansions have binary coefficients.

## A witness coprime to three

For \(k\ge3\), \(0<b<2^k\) odd and \(c=b\bmod8\),
there exists \(u\equiv c\bmod 2^k\) with \(3\nmid u\)
and \([q^u]F(q)^b=1\). Two bounds proved below are
\[
            u<2^{5k-8},\qquad u\le18k\,2^{3k}.
\]
Both bounds also hold for a nonzero polynomial in \(F\)
of degree \(b\) with all exponents in the same odd
class modulo eight.

Write \(P_*(F)\) for this polynomial, \(j_0\) for its
least exponent, and \(H_c(F(q))\) for the projection
of its series to \(n=c\bmod 2^k\). We use the
[dyadic field and its action](quadratic_line_radius_strip_singular_separation.md)
over the algebraic closure of the constant field.
For \(\ell=2^{k-1}\) the normalized signed classes
\(R_{r,\ell}(X)\) generate a cyclic extension \(K_X\)
of degree \(\ell/4\). The action takes \(H_c\) through
all \(H_{c'}\) with \(c'=c\bmod8\), by multiplying
the residue by an odd square. Indeed in each term
\(X^j\) the signed decomposition is a product of \(j\)
factors \(R_{r,\ell}^8\), selecting \(\sum r^2=c\bmod2^k\).
Every \(H_{c'}\) has order at least \(j_0\) at the
formal branch and \(H_{j_0}\) has order exactly \(j_0\).

Take a primitive cube root \(\omega\) in the constants.
As the odd squares divisible by three are exactly
the odd squares divisible by nine,
\[
 W=F(\omega q)=\omega X+\omega^2\phi_9(X),\qquad
 X=\omega^2 W+\omega\phi_9(W).
\]
Here \(X=F(q)\). The field \(E=\overline{\mathbb F}_2(X,W)\)
has degree 12 over either rational field, by the
two-edge ternary tower. Over \(W\) it has **no quadratic
intermediate field**. The first quartic has an index-three
place at \(W=0\), impossible through two quadratic
steps. A quadratic subfield outside the first quartic
would give degree two after adjoining that quartic,
impossible in the remaining cubic. Thus \(E\) and
the cyclic two-power extension \(K_W\) are linearly
disjoint over the rational field in \(W\).

If every selected index were divisible by three, then
\(H_c(X)=H_c(W)\) as elements in the compositum defined
by the original series. Now embed \(E\) at the reverse
branch \(X=F(t^9)\), \(W=\omega X+\omega^2 F(t)\),
with orders nine and one. By disjointness we may choose
the embedding of \(K_W\) by substituting this \(W\)
in the formal branch after sending \(H_c\) to \(H_{j_0}\).
Extend to the whole compositum. On the \(X\) side
every conjugate has order at least \(9j_0\), while on
the \(W\) side the order is \(j_0\). This contradicts
equality. The series \(H_c(X)+H_c(W)\) therefore has
a first term, exactly at the least selected index
coprime to three.

### Elementary height bound

The signed classes are integral over \(X\), with pole
order at most \((\ell^2-16)/96\) relative to that of
\(X\) at infinity. This follows from the
[quadratic splitting formula](quadratic_line_radius_strip_singular_section.md)
by adding \(\ell^2/128\) to the bound at \(\ell/2\).
Hence the corresponding bound on \(H_c\) is
\(b(1+8(\ell^2-16)/96)=b(\ell^2-4)/12\).
Each ternary quartic is monic and a root cannot have
a larger pole than its input, so the same bound applies
to \(H_c(W)\) relative to \(X\). The norm of their
nonzero sum is a polynomial of degree at most
\[
   12(\ell/4)^2 b(\ell^2-4)/12
    = b\ell^2(\ell^2-4)/16 < 2^{5k-8}.
\]
At \(X=0\) the chosen original series branch contributes
at least its order to the norm, and every other
contribution is nonnegative. This proves the first bound.

### A stronger bound by a low-weight modular lift

Use the classical modular discriminant \(\Delta(z)\)
with \(q=e^{2\pi iz}\), reducing to \(F(q)\) by Jacobi's
identity. For each \(j\) of the polynomial, let \(t_j\)
count its set bits and \(t_*=\max t_j\le k\).
Lift the monomial \(F^j\) by
\[
 E_4(z)^{3(t_*-t_j)}
          \prod_{i:\,j_i=1}\Delta(2^i z).
\]
All terms have weight \(12t_*\), level dividing
\(2^{k-1}\), and the required binary reduction by
Frobenius and \(E_4=1\bmod2\). Sum these lifts.
Project its integral expansion onto \(n=c\bmod 2^k\)
with \(3\nmid n\). This is a finite Fourier combination
over characteristic zero of translations \(z\mapsto z+r/N\)
with \(N=3\cdot2^k\). The resulting form has integral
coefficients and nonzero reduction by the preceding
argument.

Each translate is modular on
\(\Gamma=\Gamma_1(N)\cap\Gamma_0(N^2)\).
Indeed conjugating a matrix with entries \(a,b',c',d'\)
by this translation preserves the lower left entry and
gives upper right \(b'+r(d'-a)/N-r^2c'/N^2\), integral
along with both diagonal entries. Holomorphy holds at
all cusps by rational change of variables.
The subgroup is conjugate to \(\Gamma(N)\) by a
diagonal rational matrix, with index
\(N^3\prod_{p\mid N}(1-p^{-2})=18\cdot 2^{3k}\)
in \(\mathrm{SL}_2(\mathbb Z)\). Sturm's bound now
gives \(u\le18t_*2^{3k}\).

For clarity at the even level, one proof uses the
product over slash translates by coset representatives.
At every cusp each rational change in a factor of
the lift decomposes into a level-one integral modular
transformation and an upper triangular rational matrix.
This leaves a constant times a series in fractional
powers with roots of unity in the coefficients.
Thus the finitely many translates have bounded
denominators at a chosen prime above two. Scale each
to integral coefficients with nonzero reduction,
keeping the identity translate unscaled. Their product
is a level-one form of weight \(12T\), with
\(T=t_*[\mathrm{SL}_2(\mathbb Z):\Gamma]\). Its
reduction is nonzero and has order at least \(u\).
The level-one triangular basis
\(\Delta^j E_4^{3(T-j)}\), \(0\le j\le T\), starts in
orders \(j\) with unit leading coefficients, proving
\(u\le T\). This also avoids division by \(N\) in
characteristic two.

## Consequence for the actual input

Take \(b=b_k\), \(c=-5m\bmod2^k\), so \(c=1\bmod8\).
The [integer checks](quadratic_line_radius_strip_singular_curve.py)
give \(332192789<\log_2 m<332192790\).
The elementary bound ensures \(u<m\) through
\(k=66438559\), and the modular bound through
**\(k=110730919\)**. In the reverse series the term
at exponent
\[
                     j=(5m+u)/2^k
\]
survives uniquely, since the next exponent of
\(F(t^m)^5\) after \(5m\) is \(13m\). As \(3\nmid j\),
the substitutions \(t\mapsto\zeta t\) for \(\zeta^m=1\)
give \(m\) distinct conjugates fixing \(X\). This
argument works even if the witness is not the leading
term. The degree of \(C_k\) is at least \(m\) and
divides \(4m/3\), whose proper divisors are smaller
than \(m\). Therefore **each of these states generates
the whole ternary tower**. For \(k=1,2\) the same
conclusion follows directly with \(u=1\).

Normalize the valuation by \(v(X)=1\). For \(k\ge3\)
in the indicated range the leading order lies strictly
between \(5/2^k\) and \(6/2^k\). These intervals are
disjoint inside \((0,1)\). At \(k=1,2\) the fractional
parts are \(1/2+1/(2m)\) and \(1/4+1/(4m)\).
Together with \(C_0=X^5\) this gives **110,730,920
linearly independent functions over \(\mathbb F_2(X)\)**
by distinct fractional valuations. The obstruction
concerns whole functions, proper subfields and fixed
linear spans. A short nonlinear representation can
still have full degree, as illustrated by \(Z\) itself.
The single requested scalar may allow more cancellation.

## Finite replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_curve.py
~~~

The direct odd-square products gave the following
least indices coprime to three. A failure of the
first-hit rule means the unrestricted first index
was divisible by three.

| \(k\) | Classes checked | First-hit failures | Largest least index |
| ---: | ---: | ---: | ---: |
| 3 | 4 | 1 | 11 |
| 4 | 16 | 6 | 95 |
| 5 | 64 | 20 | 203 |
| 6 | 256 | 87 | 1,189 |
| 7 | 1,024 | 334 | 3,721 |
| 8 | 4,096 | 1,378 | 15,625 |

The normalized cube-root computation matched all
11 initial rows and six fresh rows, with three and
four ones respectively. Dropping the Jacobian broke
six initial and four fresh answers. Two M4 runs used
.75 CPU seconds and 1.01 summed wall seconds, with
19,578,880 bytes peak RSS. The final run took .29 CPU
and .32 wall seconds. These finite controls check
exact identities. They fit no predictor, test no
production labels and supply no prime-yield estimate.

The [family budget](quadratic_line_radius_strip_singular_witness.md)
allows 238,684–253,599 seconds per balanced answer
or 15,277–16,235 per unweighted answer after 75 days
reserved for preparation, decoding and other overhead,
1 ms per visit and 90.23–101.97 projected T4-days
for proof and independent replay. The direct model
requires 838,160–944,619 T4-years for half odds.
The full scalar cost remains open. The next test
is a representation that contracts the final
coefficient during the cubic substitutions, with
the cost of boundary factors and readout included.
