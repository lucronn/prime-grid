# A polar transfer for complete rows at finite quotient height

## Protocol · 2026-12-19

For the [complete rows](quadratic_line_radius_strip_singular_budget.md),
seek a change of variables which compresses the long ternary
section before its triangular sum. Work over the binary field.
Use \(F=\Delta=qE(q^8)^3\), write \(\psi\) for its compositional
inverse and \(\phi(X)=F(\psi(X)^3)\). Test a polar transfer
by one power of three, the finite terminal conversion by
iterating \(\phi\), and reuse under the divisor and balanced
queries. Count surviving intermediate coefficients, including
the cost of producing the initial vector.

* Predict the first transition is a singleton in the required
  cone at \(A=1\bmod9\), but the second has at least two
  distinct choices per four-bit block. Test exact Lucas
  extraction through exponent 511 and complete packet families
  through ten blocks. Bound the count at production precision.
* Compare the full chain and all weights with direct square
  markers at \(B=3^s,\ s=1,3,5\) on small centers, then
  use fresh \(s=7,9\) centers. Include nonzero and zero
  answers and the same wheel on both sides. Test the inverse
  conversion by an independent Euler-product calculation.
  Reject an identity on any disagreement. Use one low-priority
  thread, no fitting and no production-sized series.

After the direct-weight tests, predict that bisecting
odd signed residue classes will replace the weighted
composition by a binary Artin–Schreier recurrence.
Check every child through modulus 256 at degree 256
against direct triangular sections of the Euler product.
Reject on one disagreement. Check that the least
balanced weight has the sparse factor
\(\sum_{i\ge0} X^{2^i}\).

## Exact polar transfer

For the original centers assume \(A\equiv8\bmod16\),
\(A\equiv1\bmod9\), \(B=3H^2\) odd and \((A,B)=1\).
Write \(E(q)=\prod_{n\ge1}(1+q^n)\), so
\(F(q)=\sum_{u>0,\ {\rm odd}}q^{u^2}=qE(q^8)^3\)
by Jacobi. Put \(P=2^K>A\), choose \(0<c<B\)
with \(L=Pc\equiv A\bmod B\), and put
\[
 M=(L-A)/B,\qquad J=\lfloor(A-B-5)/(8B)\rfloor .
\]
Here \(M>0\) and \(M\equiv8\bmod16\).
Let \(U_d\) select the coefficients at multiples of
\(d\) and divide their exponents by \(d\), also on
Laurent series. Frobenius gives
\(F^{-L}=q^{-L}(1+O(q^{8P}))\), whence
\[
 R(A,B)=[q^A]F(q)^5F(q^B)
       =[q^{-M}]F(q)\ U_B(F(q)^{5-L}).
\]

Use \(X=F(q)\) as the coordinate, with inverse
\(q=\psi(X)\). Since \(qF'(q)/F(q)=1\) in the
binary field, formal residue substitution preserves
the constant term. In particular the coefficient of
\(X^{-b}\), \(b>0\), in \(U_d(F^{-a})\) is
\[
  {\rm CT}_q F(q^d)^b F(q)^{-a}
       =[X^a]\phi_d(X)^b,\qquad
  \phi_d(X)=F(\psi(X)^d).
\]
The substitutions compose by multiplying the indices.
Only poles
\[
       (B/d)(M+1)\le a\le \lfloor (L-5)/d\rfloor
\]
after \(U_d\), \(d\mid B\), can contribute. Indeed each
remaining section divides the maximum pole order by
its index, and the outside \(F\) starts with \(q\).
At \(d=B\) all poles are \(1\bmod8\), since the input
orders are \(3\bmod8\), \(B=3\bmod8\), and the change of
coordinate preserves the residue. The required entire
terminal vector is therefore
\[
       C_j=[X^{L-5}]\phi_B(X)^{M+1+8j},
             \qquad 0\le j\le J .
\]
This is a finite vector of fewer than \(2^{36}\) bits
at the stated width. Its construction is the open cost.

### One step and the obstruction at two steps

The ternary substitution \(\phi=\phi_3\) satisfies
\((X+\phi)^4=X\phi\). To see the identity before
substitution, count \(x^2+3y^2=4m\) for positive odd
\(x,y\). Give \(y\) the unique sign making
\(x=y\bmod4\). Then
\((a,b)=((x+3y)/4,(x-y)/4)\) parametrizes signed
opposite-parity solutions to \(a^2+3b^2=m\) modulo
simultaneous negation. The inverse is
\((x,y)=(a+3b,a-b)\). Reversing the sign of \(b\)
pairs the nonaxes, leaving \(m=z^2,3z^2\) for odd \(z\).
This gives \(F(q)F(q^3)=F(q)^4+F(q^3)^4\).

Parametrize by \(X=t/(1+t)^4,\ \phi=t^3/(1+t)^4\).
The parametrization satisfies the equation and selects
the unique branch of order three. Its logarithmic
derivative is again one. Thus
\[
 [X^a]\phi(X)^b
 =[t^{a-3b}](1+t)^{4(a-b)}
 = [\,a=3b+8j,\ j\ge0,\ j\mathbin{\&}(b+3j)=0\,].
\]
Indeed \(a-3b\) must be divisible by four, which
forces \(a-b\) even, hence divisibility by eight.
The resulting binomial is \(\binom{b+4j}{j}\bmod2\).

Write \(x=b+3j=(a+j)/3\). From \(a=L-5\) one has
\(j\equiv3x+5\bmod P\), \(j\mathbin{\&}x=0\).
In the cone, \(j\le(A-B-5)/8<P\).
Read bits low first with initial carry \(h=5\) and
update \(h\gets(h+3x_i-j_i)/2\). Even \(h\) forces
both bits zero. From 5 the two choices lead to
4 or 2, then to 1. From 1 one either cycles through
2 or enters the absorbing state 0. Absorption would
give \(j=3x_{\rm low}+5\equiv2\bmod3\), whereas
\(a=3b+8j\) forces \(j\equiv1\bmod3\).
Without absorption, the only possibilities are 0 and
1. Consequently \(j=1\), giving exactly the pole
\(a_1=(L-13)/3\) whenever \(A-B\ge13\). It passes
Lucas since \((a_1+3)\) is even.

For the second step assume \(9\mid B\). Now
\(3j\equiv9x+13\bmod P\), with initial carry 13 and
update \(h\gets(h+9x_i-3j_i)/2\). Starting with the
two bits \(j=3,x=0\) reaches 1. Each four-bit packet
\((j,x)=(1,2)\) or \((10,5)\) returns 1 to 1, with
disjoint set bits. Hence all
\[
      j=3+4\sum_{i=0}^{r-1}16^i b_i,\qquad
      b_i\in\{1,10\},\qquad r\equiv1\bmod3
\]
pass. Indeed \(j\equiv1\bmod3\) gives an integer
\(x=(a_1+j)/3\) since \(L\equiv1\bmod9\). Its low
bits agree with the packets by invertibility of nine
modulo powers of two. The higher bits of \(j\) vanish.
For \(r=83{,}048{,}200\) the packet length fits \(K\),
and \(24j<2^{4r+7}=2^{332192807}<A-B-13\)
for either original complete-row scale. All these
orders lie in the cone. They come from a single
first pole, so **at least \(2^{83048200}\) distinct
nonzero poles** survive the second step. This rules
out enumerating each intermediate support. It leaves
symbolic packet manipulations and cancellation across
later steps open.

## Terminal conversion at quotient height

Put \(T_i=i(i+1)/2\) and \(G_w(t)=\sum_i w_i t^{T_i}\).
The answer for arbitrary binary weights is
\(\sum_{j=0}^J C_j W_{w,j}\), where
\[
\begin{split}
 W_{w,j}
  &= [t^j]G_w(t) E(t)^{-3(M+1+8j)} \\
  &= [X^j]\left(\frac{\psi(X)}X\right)^{M/8}
               \frac{G_w(\psi(X))}{E(\psi(X))^3}.
\end{split}
\]
The first line expands the outside \(qG_w(q^8)\)
against \(F(q)^{-M-1-8j}\). The second uses
\(X=tE(t)^{24}=F(t)\) in the constant term.
For the whole row \(G_w=E^3\), leaving just the
first factor \(W(X)\), supported at multiples of eight.
For \(d\mid(2i+1)\), odd \(d\), the extra factor is
\((\phi_{d^2}(X)/X)^{1/8}\) by the odd-square
expansion. All weights reuse the same \(C_j\).

There is a short evaluation of \(W\) itself. Write
\(x=X^8\) and
\(Y_i(x)=\phi_{3^i}(X)/X^{3^i}\). The modular
equation gives \(\phi(X)=X^3 S(X^8)\), where
\[
 S(t)=1+tS(t)^4=\sum_{h\ge0}t^{(4^h-1)/3},\qquad
 Y_0=1,\quad Y_{i+1}=Y_i^3 S(x^{3^i}Y_i^8).
\]
In particular the extra factor for \(d=3^h\) is
\(X^{(d^2-1)/8}Y_{2h}(X)\). Compute the whole-row
factor in compressed degree \(Q=\lfloor J/8\rfloor\).
For the least \(\ell\) with \(3^\ell>Q\),
\[
 Y_\ell(x)=\left(\psi(X)/X\right)^{3^\ell}
              \pmod{x^{Q+1}}.
\]
Indeed the next odd-square term in \(F(\psi(X)^{3^\ell})\)
is at relative order \(8\cdot3^\ell\) in \(X\).
Raise \(Y_\ell\) to
\((M/8)(3^\ell)^{-1}\) modulo the least power of
two greater than \(Q\). This is valid for units with
constant one by Frobenius.

At \(Q<2^{33}\) there are at most 21 levels. Evaluate
\(S\) from the inside out by repeated fourth powers
and multiplication by the argument. Counting two
products for the cube and final multiplication per
level, one per nonconstant term of \(S\) in range,
and at most 32 for the final exponent gives **at most
260 truncated binary polynomial products**. Each
packed operand fits in 1 GiB. This count excludes
bit dilations for powers of two, shifts, and the
workspace of the multiplier. It is an arithmetic bound
for the terminal weights alone, with no target timing.

### Balanced weights by signed residue classes

Let \(T(u)=(u^2-1)/8\) for odd \(u\) and let
\[
 G_{r,m}(q)=\sum_{u\in\mathbb Z,\ u=r\bmod m}q^{T(u)},
 \qquad R_{r,m}(X)=G_{r,m}(\psi(X))/E(\psi(X))^3.
\]
Negation identifies \(r\) and \(-r\), and
\(R_{1,4}=1\). For \(m=2^k\ge8\), odd \(0<r<m/4\),
put \(a=R_{r,m},\ b=R_{m/2-r,m},\ c=R_{r,m/2}\)
and \(d=R_{m/4-r,m/2}\). Then
\[
         a+b=c,\qquad ab=X^{m^2/64}d^2 .
\]
For the product, take \(u=r,\ v=r+m/2\bmod m\).
Set \(p=(u+v)/2,\ z=(u-v)/2\). Then \(z=(m/4)h\)
for odd nonzero \(h\) and
\(T(u)+T(v)=2T(p)+m^2h^2/64\). For each positive
\(|h|\) the two signs allow exactly the two lifts
of \(p=r+m/4\bmod m/2\), one sign for each lift.
Summing gives \(G_{r+m/4,m/2}^2 F(q^{m^2/64})\).
The latter theta is \(F(q)^{m^2/64}\) by Frobenius.

Since \(b\) has higher order than \(c\), the unique
positive-order solution is
\[
 \frac bc=\sum_{i\ge0}
        \left(X^{m^2/64}(d/c)^2\right)^{2^i}.
\]
Remove leading monomials before unit division. The
order inside parentheses is \(T(m/2-r)-T(r)>0\).
At modulus eight the least balanced bit thus gets
the sparse factor \(\sum_i X^{2^i}\).
At modulus \(2^{j+3}\) the residue of \(T(u)\)
modulo \(2^{j+1}\) is fixed on each signed class,
so sum classes with bit \(j\) set.

The full depth-18 expansion has \(n=2^{18}\)
leaves. At the first occurrence of each higher
child the leading orders are exactly \(T_i\) for
\(1\le i<n\), each once. Even at \(J=T_{n-1}\),
storing each such child densely from its leading
order through \(J\) gives a **cumulative** volume of
\((n-1)(J+1)-n(n-1)(n+1)/6=
6{,}004{,}730{,}784{,}120{,}831\) bits before
arithmetic. This counts explicit outputs across the
tree, with reuse possible across centers. It gives
no peak-memory bound or lower bound on computing
selected combinations without expansion.

## Reproduction and limits

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_section.py`.
The [control](quadratic_line_radius_strip_singular_section.py)
compares direct odd-square composition, binomials and
Lucas masks through degree 511. All 86,870 transition
coefficients agreed, including 1,232 ones. All 1,170
packet targets at lengths 1, 4, 7 and 10 passed.
All 1,799 whole-weight coefficients through degree
256 agreed with Euler products at seven \(M\) values.
Stopping a ternary step early changed 24 compressed
bits and omitting the inverse exponent changed 56.
For the extra balanced test, recomposing 126 children
with \(F\) and multiplying by \(E^3\) matched all
32,382 direct triangular coefficients, with 76
nonempty children.

The paired rows use \(A=136\bmod144\), nonzero
squares modulo five and seven, so every label passes
both primes on both sides. Direct odd-square markers
for \(x^2+4y^2\) and \(x^2+12y^2\) agree at the
required residue. At \(s=1,3,5\) there were 13
centers, 56 positions and 75 answer bits, 30 ones.
At fresh \(s=7,9\) there were eight centers, 13
positions and 29 bits, nine ones. All whole-row,
divisibility by three or five, and triangular bit
answers agreed. Maximum intermediate support grew
from eight to 160. The direct marker uses a separate
implementation. These are deterministic identities
and finite checks, with no fitted model or inference
about prime enrichment.

The final M4 run used .73 CPU seconds, 1.15 wall
seconds and 20,348,928 bytes peak RSS. Including the
initial run before the balanced extension gives 1.31
CPU seconds, 1.89 wall seconds and 20,414,464 bytes
peak. No production powers, cloud, GPU, training or
primality tests. The [original estimate](quadratic_line_radius_strip_singular_budget.md)
allows 238,684–253,599 seconds per answer after
reserves and 90.23–101.97 T4-days for proof and
independent replay. The costs of obtaining \(C\)
and producing full-scale weights have no measured
bound inside this allowance. A decisive next test
is whether the repeated ternary substitution can
contract the four-bit packets directly to the
requested scalar before enumerating their indices.

