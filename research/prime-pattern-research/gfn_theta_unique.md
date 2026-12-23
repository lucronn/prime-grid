# Uniqueness of a polynomial after selecting one square class

## Protocol before measuring · December 21, 2026

The [odd-block trace](gfn_theta_tower.md#projecting-to-a-polynomial-in-the-odd-squares)
and [odd reflection](gfn_theta_odd.md#the-odd-block) give
polynomials over the series of odd squares \(\Delta\) at
\(N\equiv1\bmod2^{r+2}\). Test whether restriction to that
progression, or to arbitrarily many further low bits of this
same form, permits a replacement with fewer monomials or
lower degree. Consider **every** positive integer in the
progression. A result about this domain does not impose a
bound on a family with additional arithmetic exclusions.

* Predict uniqueness in the span of \(\Delta^{1+8j}\)
  by splitting the odd squares and using the cyclic action.
  Seek an explicit degree cutoff for a finite witness by
  taking the product of all the resulting restricted series.
  Check the actual first prefix of full rank for \(r=2,\ldots,5\)
  at moduli \(2^{r+2},2^{r+3}\). Include every exponent from
  one through \(1+2^{2r+2}\) in the stated span. Require
  full rank by index 262,145 or record a failed finite
  prediction. Use the same targets at both moduli. Check an
  adjacent choice of residue \(9\bmod 2^{r+2}\) where the
  two classes differ. Include a disallowed exponent and
  a residue three modulo eight as zero controls.
* For the entire four-level panel directly reconstruct the
  unique polynomial for the signed divisor bit in the
  [previous note](gfn_theta_odd.md#the-odd-block) using
  only the observed rows of the matrix. Require exact
  agreement with the trace recurrence and its leading term.
  Cross-check the denominator bit using direct trial
  divisors without the Lambert formula. Withhold the last
  quarter of the rows when the first three quarters already
  have full rank. Report any lack of independent confirmation.
* Test how the conclusion changes on the restricted stratum
  \(E_r=0\), using **all** of those same rows. Predict at
  least one rank loss at every level. Require a nonzero
  signed correction in the unrestricted panel for every r.
  Masks and rows are mathematical controls. There are no
  physical prime labels, learning or population inference.

## Extension before the norm check

All eight matrices reached full rank. On the first four
moduli the last pivots were 129, 1,025, 8,321 and 65,665.
The prime-researcher proposes the exact degree
\(g(d+H_r-1)\) for the product of all projected series,
where \(g=2^{r-1}\), \(H_r=(4^r-1)/3\) and d is the
highest degree in the input polynomial. Check the sharper
bound after subtracting all compulsory initial orders from
the other classes. Test \(r=2,3,4\) for every nonzero
combination of \(\Delta,\Delta^9,\Delta^{17},\Delta^{25},\Delta^{33}\),
with monomial \(\Delta^{65}\) and the divisor representative
at each r as extra cases. Multiply the restricted series
directly through the predicted degree plus 128, recover
their product in powers of \(\Delta\) and reject any term
above that degree or a missing leading term. Use a simpler
bit slice for the earlier rank tests and require identical
results.

## A polynomial is determined by a single odd-square class

Work over \(\mathbb F_2\) with \(\Delta=\sum_{x>0,\ x\ {\rm odd}}z^{x^2}\).
Let \(r\ge2,\ g=2^{r-1},\ H_r=(4^r-1)/3\). Use the
[cyclic tower](gfn_theta_tower.md#the-degree-is-exact)
\(K_{r+1}/\mathbb F_2(\Delta)\) of degree g.
For \(0\le i<g\), let \(\mathcal P_i\) keep just the
coefficients at exponents \(1+8i\bmod8g\).

**Each \(\mathcal P_i\) is injective on polynomials supported
in degrees one modulo eight.** In fact
\(F_r[i]=\mathcal P_i\Delta=F_{r+1,m}\) in the tower notation,
where the odd m satisfies \(m^2\equiv1+8i\bmod8g\). The
pair of signs modulo \(2^{r+1}\) is unique. Split each
factor of every monomial into the g choices \(F_r[i]\).
A product goes into the class given by the sum of the
corresponding square residues. Multiplication of all the
indices m by five acts on that total residue by multiplication
by 25. This action permutes the g classes transitively,
since \(\nu_2(25^{2^j}-1)=j+3\). Hence the g projections
are conjugate under the cyclic action. If one vanishes then
all vanish, and their sum is the original polynomial.
Its lowest nonzero degree would give a nonzero coefficient
of exactly that order in z.

Every power of \(\Delta\) is supported on its degree modulo
eight. Thus powers outside this span have no effect on the
selected class. In particular the
[trace representative](gfn_theta_tower.md#projected-checks-and-consequences)
of the signed divisor bit,
\[
                    A_r+\Delta^{1+2^{2r+2}},
\]
has **least possible degree and support** among polynomial
answers valid on the entire progression. This holds even
if one requires agreement only on \(N\equiv1\bmod 2^b\)
for any fixed \(b\ge r+2\), by applying the argument at
level \(b-2\). Use zero at \(N=1\), as for the strict
divisor count. A rule allowing an arbitrary value at one
still cannot save a term, by the pole argument below or
the impossibility of a projected polynomial equal to z.
The special stratum with \(E_r=0\) already provides an
example of additional information that breaks injectivity.

## Pole calculation and a finite witness

Here are the prime-researcher's sharper pole calculation
and a finite consequence. Use pole orders in units where
\(\Delta\) has pole one, at any place over infinity.
Each \(F_r[i]\) is integral over \(\mathbb F_2[\Delta]\)
by the monic split quadratic. Its pole order is exactly
\(H_r\). This holds for \(F_1[0]=\Delta\). The two lifts
have product of pole order \(2H_{r-1}+2\cdot4^{r-1}\)
and sum of order \(H_{r-1}\), forcing both orders to equal
\(H_{r-1}+4^{r-1}=H_r\).

If \(i\equiv j\bmod2^a\) and \(0\le a\le r-2\), then
\[
           \operatorname{pole}(F_r[i]+F_r[j])
                    \le H_r-4^{a+1}.
\]
At \(r=a+2\) these are equal or the two lifts of the same
series. In the induction step the split quadratic gives
\[
 (F_{r+1,m}+F_{r,m+2^{r-1}}\Delta^{4^{r-1}})^2
                 = F_{r+1,m} F_{r,m}.
\]
The error from using the coarser term has pole at most
\(H_r-4^{r-1}/2\). The shifted coarser indices still
have equal square residues modulo \(2^{a+3}\), since the
original m agree up to sign modulo \(2^{a+2}\) and
\(r\ge a+3\). The induction bound on their difference
proves the claim.

For any positive odd n write \(V_{r,n}[i]\) for the part of
\(\Delta^n\) on \(n+8i\bmod8g\). We claim its pole is exactly
\(H_r+n-1\). The case \(n=1\) was just proved. For \(n>1\)
write \(n=1+2^t b\) with b odd. If \(t\ge r-1\), the
component is \(F_r[i]\Delta^{n-1}\). Otherwise
\[
 V_{r,n}[i]
 =\sum_{j\bmod 2^{r-1-t}}
      F_r[i-2^t j]\, V_{r-t,b}[j]^{2^t}.
\]
Replace j in the F index first by zero, then by the
successive truncations \(j\bmod2^a\), adding each difference.
The zero choice gives \(F_r[i]\Delta^{n-1}\). The change
from a to \(a+1\) saves at least \(4^{t+a+1}\) in the F pole.
Group j by its \(a+1\) low bits. The sum of the other factors
in each group is \(V_{a+2,b}[j\bmod 2^{a+1}]^{2^t}\),
of pole \(2^t(H_{a+2}+b-1)\) by induction on n. Since
\(2^t(H_{a+2}-1)<4^{t+a+1}\), every correction has strictly
lower pole than the zero choice. This proves the claim.

For nonzero P of degree d in the stated span, the top power
therefore dominates every projection. Their product is the
field norm, a polynomial in \(\Delta\) of **exact degree**
\(g(d+H_r-1)\). Integrality and invariance give polynomiality.
The order in z of a nonzero polynomial in \(\Delta\) is
its least degree. The other \(g-1\) projections start no
earlier than their respective residues \(1+8i\). Consequently
\[
 \operatorname{ord}_z(\mathcal P_0 P)
 \le g(d+H_r-1)-(g-1)(4g+1)
 =1+8g\left(\frac{d-1}{8}+\frac{(g-1)(g-2)}6\right).
\]
Thus agreement through this finite index is decisive for
two polynomial proposals of degree at most d. This bound
uses the whole progression, including the first index.

To justify also the isolated first-index claim, if a
projection were z then z would be algebraic over
\(\mathbb F_2(\Delta)\), making \(\Delta\) algebraic over
\(\mathbb F_2(z)\). By the finite-kernel direction of
Christol's theorem its coefficients would have finitely
many distinct binary sections. The sections at
\(2^b j+1\), \(b\ge3\), have first positive mark at
\(j=2^{b-2}-1\), from \((2^{b-1}-1)^2\), by the four
roots of one modulo a power of two. They are all distinct.
The same reasoning excludes any nonzero finite polynomial
in z as a projection. Agreement only beyond a fixed finite
cutoff therefore gives the same uniqueness.

## A divisor description of the finite matrix

There is also an exact geometric interpretation of the
number \((g-1)(g-2)/6\). Use ordinary integral orders at
places here. The place at infinity is unique and rational,
with ramification index g. Indeed the first quadratic
\(U^2+U=\Delta\) is ramified there. In the cyclic tower a
proper inertia subgroup would lie in the subgroup fixing
this quadratic, which is impossible. The places above
\(\Delta=0\) are the g distinct valuations obtained by
composing the order in z with the g automorphisms. Each has
order one on \(\Delta\), residue field \(\mathbb F_2\)
and a different order \(m_i^2\) on \(F=F_r[0]\), where
\(m_i\) is the least positive odd number whose square is
\(1+8i\bmod8g\). These \(m_i\) permute the odd numbers
from one to \(2g-1\). Call the places \(P_i\). The orders
sum to \(gH_r\), the pole order of F, so F has no other
zeros. Set
\[
 t_i=(m_i^2-1-8i)/(8g),\qquad
 \mathcal D=\sum_i t_i P_i,\qquad
 \deg\mathcal D=(g-1)(g-2)/6 .
\]

For \(d=1+8n\) the polynomial space above is isomorphic as
a binary vector space to the Riemann–Roch space
\(L(\mathcal D+n\infty)\). The correspondence is
\[
                \mathcal P_0 P=F\,B^{8g}.
\]
To see existence of B, divide by F. The resulting series in
z has exponents divisible by \(8g\). In this one-variable
function field, the kernel of \(d/dz\) on its Laurent
expansions is the square subfield. Indeed the square
subfield has index two by separability over the rational
field in \(\Delta\), and the derivative of \(\Delta\)
is nonzero. Iteration gives the required root in the field.
At \(P_i\) the numerator has order at least \(1+8i\).
The denominator has order \(m_i^2\). At infinity use the
pole difference bounded by \(g(d-1)\). These are precisely
the required bounds on B.

Conversely take any such B. The product \(F B^{8g}\) has
no finite poles and has pole at infinity at most
\(g(H_r+8n)\). Its field trace is a polynomial in \(\Delta\).
Each conjugate has Laurent support in its own class modulo
\(8g\), as raising to \(8g\) scales all exponents. Thus the
trace is supported on one modulo eight and its projection
recovers the product. Powers outside that span cannot occur,
by considering the first power in each other residue. The
exact pole formula now gives degree at most \(1+8n\).
The maps are inverse, including at zero. The dimension is
therefore \(n+1\) for every \(n\ge0\). Taking n large in
Riemann–Roch proves that the genus is exactly
\((g-1)(g-2)/6\). Equivalently a dependency after testing
the first k rows is a nonzero function in
\(L(\mathcal D+n\infty-kP_0)\), since \(t_0=0\).
This is an alternative formulation of the rank problem,
with the cost of the function field still to be paid.

### A stricter bound from the elliptic quotient

For \(g\ge4\), put \(k=n+(g-1)(g-2)/6\). Equality at
\(1+8gk\) in the finite bound requires **\(k\equiv4\bmod5\)**.
Otherwise subtract at least \(8g\). Two prime-researchers
checked the quotient argument.

In the degree-four subfield \(K_4\) put \(U=T+T^2\) and
\(y=L_2+U^2+U\). The
[second-level formula](gfn_theta_odd.md#independent-second-level-derivation)
gives \(y^2+y=U^3+U\). This is a smooth elliptic curve
with its point at infinity O and four finite rational points
over \(\Delta=0\). Its group over the binary field has order
five. Label the finite points by \(i\bmod4\) as above,
composing the z-order with the square-index automorphism.
Precomposing with multiplication by five on the odd indices
sends i to \(25i+3=i-1\bmod4\). The inverse advances i by
one and fixes O. Thus in the rational point group the
successive finite points are \(\alpha^i P_0\) for
\(\alpha=2\) or 3 modulo five. The function \(F_{4,1}\)
in the tower notation has finite zeros of orders
\((1,9,49,25)\) and its only pole at O. Their weighted sum
must vanish in the group. It equals 415 modulo five for
the powers of two and 1,144 modulo five for the powers of
three, selecting \(\alpha=2\).

At equality the orders of \(\mathcal P_0 P\) at the g
finite places are \(o_i=1+8i+8gk[i=0]\), exhausting the
pole. Norm down to \(K_4\). Orders add by \(i\bmod4\)
because the places are rational and split. The resulting
principal divisor requires
\(\sum_i2^i o_i\equiv0\bmod5\). Since four divides g,
\(\sum_i 2^i\equiv0\) and \(\sum_i i2^i\equiv g\bmod5\).
Hence \(8g(1+k)\equiv0\bmod5\), as claimed. For \(r=3\)
and \(d=257\), \(k=33\), so the upper bound drops from
1,057 to 1,025, which is also forced by dimension. At genus
one the group condition is sufficient for saturation as
well. In higher genus this proof only gives a necessary
condition.

More generally the difference between the largest vanishing
order at \(P_0\) among the B and n is periodic in n. For
an excess j the test is whether
\(L(\mathcal D+n(\infty-P_0)-jP_0)\) is nonzero.
The degree-zero class of \(\infty-P_0\) has finite order
in the finite rational Jacobian. At multiples of that order
the excess is zero, since \(L(\mathcal D)\) consists of
constants and \(t_0=0\). This gives no bound on the work of
finding or using the period at large r.

## Reconstruction and controls

The [exact checker](gfn_theta_unique.py) builds the columns
by multiplying the compressed series for \(\Delta\) by
\(\Delta^8\) repeatedly. It pivots on the earliest row,
recovers the polynomial from the first three quarters of
the rows by binary elimination and checks every remaining
row. The truth vector comes directly from signed trial
divisors. The bound column uses the norm before the elliptic
refinement. The modulus is for the class of one. The last
pivot is the actual exponent N, inclusive.

| r | Modulus | Columns | Last pivot | Bound | Withheld rows | Terms | Marks in full panel |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 9 | 129 | 129 | 4,097 | 4 | 8,324 |
| 2 | 32 | 9 | 289 | 289 | 2,049 | 4 | 2,567 |
| 3 | 32 | 33 | 1,025 | 1,057 | 2,049 | 9 | 4,278 |
| 3 | 64 | 33 | 2,113 | 2,497 | 1,025 | 9 | 825 |
| 4 | 64 | 129 | 8,321 | 8,641 | 1,025 | 21 | 2,129 |
| 4 | 128 | 129 | 16,513 | 20,865 | 513 | 21 | 216 |
| 5 | 128 | 513 | 65,665 | 70,017 | 513 | 60 | 1,049 |
| 5 | 256 | 513 | 131,585 | 170,753 | 257 | 60 | 48 |

The reconstructed polynomials matched the independent trace
rule, including all 11,528 withheld comparisons with overlapping
progressions. All eight full matrices and the four neighboring
classes attained full rank. **Restricting to E equal to zero
lost exactly one dimension in every matrix.** Thus on each
of these eight restricted panels, up through the stated degree,
the unique nonzero relation is exactly the signed divisor
polynomial. Additional restrictions on the actual physical
supply could allow additional relations. The direct series
controls passed on nine columns, both off-class zero tests
and all 99 norm degrees through the extra 128 coefficients.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_unique.py
~~~

On the Apple M4 with Python 3.14.6 the first run used 1.09
CPU / 1.11 wall seconds, then the simpler bit extraction with
all norm controls used .49 CPU / .51 wall, combined peak
22,921,216 bytes RSS. The independent mathematical audits
used no further measured runs. No GPU or cloud work.

## A route to one coefficient

For a target \(N=1+8gM\), the selected part is
\(F B^{8g}\), with \(F=z\Theta_{2^r}^{8g}\). Its answer
is \([z^M]\Theta_{2^r} B\). If M is even, shift to
\(r+1,M/2\) using
\[
          C^2=B+\frac{D B}{1+L_r},\qquad D=z\,d/dz .
\]
Indeed \(1+D\) keeps even exponents and
\((1+D)\Theta_{2^r}=\Theta_{2^{r+1}}^2=(1+L_r)\Theta_{2^r}\).
The product rule gives
\((1+D)(\Theta_{2^r} B)=\Theta_{2^{r+1}}^2 C^2\).
Uniqueness of the selected projection identifies C with the
next function for the same polynomial, with the same pole
order n at infinity. For explicit arithmetic write
\(B=a^2+\Delta b^2\) in the preceding field. Then
\(C=a+\Delta J_r b\), where
\(W_r=L_r/(1+L_r)=\Delta J_r^2\) and
\[
 J_r=\Delta^{2^{r-1}-1}\prod_{i=1}^r(1+W_i).
\]
This follows by induction from \(W_r=(D L_r)(1+W_r)^2\)
and the [level recursion](gfn_theta_tower.md#a-recursion-at-every-level).
The split of B exists since the derivative of \(\Delta\)
is nonzero and the square subfield has index two.

The descent removes one known low bit but doubles the ambient
extension degree. A direct basis for that field is already
infeasible at the [physical scale](gfn_circle_large_shift.md#candidate-supply-and-proof).
Next test whether one can keep the arithmetic circuit
for the selected B small through many steps. The results
here earn zero savings against the
[revised price](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
