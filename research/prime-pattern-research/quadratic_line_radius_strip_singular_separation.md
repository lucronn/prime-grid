# Separation at the actual binary input

## Protocol · 2026-12-19

Test a shortcut suggested by the [factored Cartier update](quadratic_line_radius_strip_singular_cartier.md).
If each intermediate function were a short sum of
products on opposite sides of one ternary level, the
two sides could be computed separately. Require an
exact statement for the actual inputs, including the
48 fixed bits and the subsequent variable bits.
Test whether an algebraic simplification of the
formal tensor can give a small separation rank. Try
both the full function and a truncation just long
enough to extract the answer. Keep the conclusion
specific to the representation being priced.

* Predict exact rank \(2^{k-3}\) at a middle cut after
  \(k\) bits. For the first 48 bits use odd squares
  on two branches at a cusp. To extend beyond 48,
  show that every nonzero polynomial in \(\Delta\)
  supported on powers \(1\bmod8\) has every possible
  odd-square residue class in its support, at bounded
  index. Test this via the signed-class recursions
  and cyclic permutation of their square residues.
* For \(m=16,32,64,128\), check all cross identities
  for signed odd classes with distinct parents by
  independent truncated series. Test every nonzero
  polynomial through exponent 57 in the stated class
  for levels \(k=4,\ldots,9\), using a longer fresh
  test at \(k=10\). Check linear independence by
  elimination in each residue. Reject any missing
  class or mismatched identity.
* On short paths compute the projected matrix at
  the two cusp branches independently by direct
  coefficient counts and by matching residues. Look
  for a nonsingular minor at \(k=3,\ldots,7\),
  including non-monomial inputs. Check the concrete
  height needed. Test the pole calculation for a
  finite truncation against the local equation at
  infinity. Use small integer bounds only for target
  scales, one local thread, no training or GPU.

## Result for the actual endpoint

Put \(s=209590315,\ B=3^s,\ F(q)=\Delta(q)=\sum_{t>0,\ t\ {\rm odd}}q^{t^2}\).
Use \(y_0=X=F(q),\ y_j=F(q^{3^j}),\ Z=y_s\).
Work in the function field of this chain over
\(\overline{\mathbb F}_2\). The [degree proof](quadratic_line_radius_strip_singular_port.md)
applies over these constants as well. A cut at
\(i=69863438\) separates the subfields
\[
 K_L=\overline{\mathbb F}_2(y_0,\ldots,y_i),\qquad
 K_R=\overline{\mathbb F}_2(y_i,\ldots,y_s).
\]
For a function in the full field define its separation
rank as the least number of products of one function
from each of these subfields whose sum equals it.
Both factors may use the shared middle variable.

Write \(Q=2^k\). Let \(\mathcal C\) select the even
coefficients in the local variable \(X\), halve their
indices and take the coefficient square roots. For
**every nonzero binary polynomial** \(P\) of degree
less than \(Q\) with exponents \(1\bmod8\), the
separation rank of
\[
               V_k=\mathcal C^k\!\left(X^5 P(Z)\right)
\]
is exactly
\[
                   2^{k-3},\qquad 3\le k\le55365450 .
\]
For the [one-pole row](quadratic_line_radius_strip_singular_port.md)
take \(P(Z)=Z^{b_k}\) where \(b_k=(M+1)\bmod Q\).
Here \(b_k=1\) through 48 bits. The factor \(X^5\)
accounts for the target index \(L-5\) with \(Q\mid L\).
It differs from reading those low target bits directly
only by multiplication of the state by \(X\), a unit
in the left field. Higher bits of the input exponent
multiply the state by a power of \(Z\) in the right field.
Neither changes its rank.

This gives **\(2^{45}\)** products at the 48 fixed
bits, and **\(2^{55365447}\)** at the far end of the
proved range. The statement includes the actual
localization weights for \(k\ge48\). Indeed then
\(b_k=1\bmod2^{48}\), and \(8j<2^{39}\) on the
entire terminal vector, so no carry across bit \(k\)
occurs in \(b_k+8j\). A nonzero weighted query gives
a polynomial with distinct permitted exponents.

This is a lower bound for representing the entire
intermediate function as a sum of separated products.
It allows arbitrary algebraic simplifications inside
each side. Below is a finite version at 39 bits.
Evaluating just the final scalar, crossing the cut
inside a product, or using an implicit sum can avoid
forming the table of products.

## Every dyadic class appears

For the proof, a more general statement is convenient.
Let \(P\ne0\) be a binary polynomial of degree \(b\)
whose exponents are all congruent to one fixed odd
number modulo eight. In the expansion \(P(F(q))\)
every residue \(c=b\bmod8\) modulo \(Q\) contains
a nonzero coefficient, at some index at most
\[
                 \frac{m}{4}\frac{b(m^2-4)}{12},
                   \qquad m=Q/2 .
\]
This is less than \(2^{4k}\) for \(b<Q\).
All powers in a polynomial can participate in
cancellation. The assertion holds for the combined
polynomial.

### The signed-class field

Use \(H(q)=\sum_{u>0,\ u\ {\rm odd}}q^{(u^2-1)/8}\),
so \(F=qH^8\). For powers of two \(m\ge4\), put
\[
 G_{r,m}(q)=\sum_{u\in\mathbb Z,\ u=r\bmod m}q^{(u^2-1)/8},
 \qquad R_{r,m}(F(q))=G_{r,m}(q)/H(q).
\]
Identify classes up to sign. Choose the representatives
\(r=1\bmod4\) modulo \(m\). There are \(m/4\) of them.
Different classes have different first powers, and
\(R_{1,4}=1\).

The field over \(\overline{\mathbb F}_2(X)\) generated
by the \(R_{r,m}\) is cyclic of degree \(m/4\), with
the action \(R_{r,m}\mapsto R_{u r,m}\) for units
\(u=1\bmod4\). To prove this, recall the
[sibling identities](quadratic_line_radius_strip_singular_section.md)
with \(r'=r+m/2\):
\[
 R_{r,m}+R_{r',m}=R_{r,m/2},\qquad
 R_{r,m}R_{r',m}=X^{m^2/64}R_{r+m/4,m/2}^2 .
\]
At \(m=8\) the equation is \(z^2+z=X\), irreducible
by the simple pole at infinity.

For \(m\ge16\) take representatives \(r,s'\) of
distinct parents. In this paragraph write \(v=s'\)
and \(v'=v+m/2\). Set \(e=v_2((r-v)/4)\) and
\(d=(r-v)/2^{e+2}\). The additional relation is
\[
 R_{r,m}R_{v,m}+R_{r',m}R_{v',m}=
 R_{(r+v)/2,m/2}^2\, X^{4^e}
             R_{d,m/2^{e+2}}^{8\cdot4^e}.
\]
For the two input integers \(a,b'\) put
\(p=(a+b')/2,\ z=(a-b')/4\). Taking both lifts
with the same shift means precisely
\(p=(r+v)/2\bmod m/2,\ z=(r-v)/4\bmod m/4\),
independently. The inverse is \(a=p+2z,\ b'=p-2z\).
The exponent sum is \(2(p^2-1)/8+z^2\). After
dividing by \(H^2\), factor \(2^e\) from \(z\) and
use \(F=qH^8\). The remaining signed modulus is
at least four. This proves the displayed formula.

Eliminating the siblings by the sum turns the
left side into a linear relation between the two
children, with nonzero coefficients given by their
opposite parents. Thus adjoining just \(R_{1,m}\)
to the previous level suffices, with degree at most
two. Extend the previous level's automorphism
multiplying subscripts by five to an algebraic closure.
The two possible images of \(R_{1,m}\) have subscripts
\(5\) and \(5+m/2\) modulo \(m\). Whichever image
occurs, the cross relations force the same multiplier
on all children. Indeed either multiplier preserves
the valuation \(e\) and acts as five on the two
lower subscripts on the right. The image is therefore
an automorphism of this level. Both possible
multipliers have exact order \(m/4\), by repeated
squaring of a number \(5\bmod8\). Since all the
children are distinct, this proves the degree and
the full cyclic action by induction.

### Class projections and the finite order bound

The part of \(F(q)\) in exponent class \(r^2\bmod Q\)
is \(X R_{r,m}(X)^8\) at \(X=F(q)\). Indeed the
signed classes modulo \(m=Q/2\) correspond bijectively
to the odd squares modulo \(Q\). Squaring the
multipliers \(u=1\bmod4\) gives all units \(1\bmod8\)
modulo \(Q\). In each power of \(F\) multiply
the class pieces and group by the sum of their
exponent classes. The cyclic action permutes these
projections of \(P(F)\) by \(c\mapsto u^2 c\),
transitively on the prescribed odd class modulo
eight. At least one projection is nonzero because
\(P(F)\ne0\), hence all are nonzero.

Every \(R\) is integral over the polynomial ring in
\(X\), by the monic sibling equation. With \(X\)
of pole order one, a uniform upper bound on pole
orders at infinity satisfies
\[
 H_4=0,\qquad H_m=H_{m/2}+m^2/128=(m^2-16)/96 .
\]
A root exceeding that bound would leave its square
as the unique highest pole. The field norm of each
nonzero projection is thus a nonzero polynomial
of degree at most \((m/4)(b+8b H_m)\).
All the conjugates are ordinary power series at
\(X=0\), so the order of any one of them is at most
this norm degree. Substituting \(X=F(q)\) preserves
order, proving the stated bound. For a single power
one can divide the projection first by \(X^b\) and
obtain \(b+(m/4)8bH_m\) instead.

## Two branches give a nonsingular matrix

### Upper bound

Use \(Y=y_i\) as separating variable. On the original
branch \(Y=F(q^d)\), \(d=3^i\) odd. Each side has a
unique expansion \(\sum_{r=0}^{Q-1}Y^r f_r^Q\) in its
own field. This is the separating-variable basis
for a one-variable function field over perfect constants.
In particular the \(Y\)-even section coincides with
the \(X\)-even section since \(Y\) has only odd powers
of \(X\). Iteration selects \(f_0\).

In \(X^5\), only residues \(dr=5\bmod8\) occur in
that basis. Indeed \(Y^r\) only has exponents
\(dr\bmod8\) in \(q\), and the \(Q\)-th powers
only have exponents divisible by eight. The basis
makes each omitted sum independent. In \(P(Z)\) the
corresponding condition is \(dr=3^s\bmod8\).
These classes add to zero modulo eight. On multiplying
the expansions and taking \(\mathcal C^k\), only pairs
of residues summing to zero or \(Q\) contribute,
with an extra shared factor \(Y\) in the latter case.
This gives \(Q/8\) products.

### Lower bound

Let \(d=3^i,\ e=3^{s-i}\), with \(d,e\) both at
least three. Write \(Y=F(q)\) at a different cusp
and allow the two terminal values
\[
          X=F(\zeta q^{1/d}),\qquad
          Z=F(\eta q^{1/e}),\qquad
          \zeta^d=\eta^e=1 .
\]
The left path runs backwards by successively cubing
the argument of \(F\) from \(X\) to \(Y\). Likewise
the right path runs from \(Z\) to \(Y\). Fix distinct
cube roots \(\zeta^{d/3}\) and \(\eta^{e/3}\).
This ensures the two neighbors of \(Y\) differ,
so no immediate reversal occurs. Every pairing
is an embedding of the same function field. Indeed
the first edge satisfies the irreducible quartic,
and each further edge the irreducible cubic after
removing the previous root. Each side of a separated
product depends only on its own root choice. Thus
the matrix rank on this rectangle lower bounds
the number of separated products.

In the common variable \(t=q^{1/(de)}\), \(X\) is
supported on odd powers. Thus the even selection on
an element \(f_0^2+X f_1^2\) still returns \(f_0\)
with square roots of coefficients. Raise every
matrix entry to \(Q\) after the \(k\) selections,
preserving rank. With \(a_u=[q^u]F(q)^5\) and
\(b_v=[q^v]P(F(q))\), the resulting entries are
\[
 \sum_{Q\mid eu+dv} a_u b_v\,\zeta^u\eta^v t^{eu+dv}.
\]
Take finite Fourier transforms on both cosets,
of odd sizes \(d/3,e/3\). They are invertible.
A transformed cell isolates \(u\bmod d/3\) and
\(v\bmod e/3\), up to nonzero phases. This is a
proof by rank, with no need to execute a large transform.

For each of the \(Q/8\) classes \(u=5\bmod8\)
modulo \(Q\), choose \(u=5w^2\) in the class with
\(w\) odd and \(5\nmid w\). A square root exists
because the required unit is one modulo eight.
Use a representative below \(Q\) or add \(Q\)
if necessary, giving \(u<2^{2k+5}\). Then \(a_u=1\).
Indeed each inert divisor of \(5w^2\) has even
valuation, the split prime five occurs exactly once,
and all other split exponents are even. The number
of positive representations by \(x^2+4y^2\) with
both \(x,y\) odd is odd by the sum-of-two-squares
formula. This argument works also when three divides
\(w\).

For each row choose \(v=-eu/d\bmod Q\), in the
class one modulo eight, with \(b_v=1\). The preceding
theorem gives \(v<2^{4k}\). On the actual cut
\[
 \lfloor\log_2(d/3)\rfloor=110730927,\qquad
 \lfloor\log_2(e/3)\rfloor=221461858 .
\]
Thus \(u<d/3,\ v<e/3\) throughout the claimed range.
They select distinct rows and columns in the
transformed matrix. Remove \(t^{eu}\) from each
chosen row and \(t^{dv}\) from each chosen column,
and divide by the corresponding root phases.
The remaining entries have no negative powers.
Their constant coefficients form a permutation
matrix because exactly the requested row-column
matches pass the dyadic congruence. The determinant
is nonzero. This gives the matching lower bound.

The [independent modular lift](quadratic_line_radius_strip_singular_curve.md)
gives a stronger right-hand witness bound
\(18k\,2^{3k}\) and even ensures \(3\nmid v\).
The stated cut and rank use only the elementary
norm bound above. The two arguments share the
signed-class field proof.

## A finite version at 39 bits

A long formal expansion may overstate what a finite
query needs. At \(k=39\) we can restrict to the
precision actually used under an explicit height
condition on the reconstructed function.

All poles of \(V_{39}=\mathcal C^{39}(X^5 Z)\) lie
over infinity and have order at most three. The
total allowed polar degree with this restriction
is \(B/3\). For \(k\le48\) the remaining factor
\(Z^{M/2^k}\) has first degree \(B M/2^k\), so
the requested coefficient at \(L/2^k\) uses the
state only through degree \(A/2^k\). At \(k=39\)
this exceeds \(B/3\) for every admitted center.
Consequently even a representation required to
match **just this initial segment** has rank at
least \(2^{36}\) if the resulting function lies
in the same pole bound. Indeed the difference would
otherwise have more zeros at the ordinary cusp than
its entire polar degree. The ordinary cusp has local
parameter \(X\), directly from the forward series.

Here are details of the polar degree. Away from
zero and infinity each successive quartic
\(T^4+yT+y^4\) has unit derivative, so the tower
is unramified there. Above zero, at any stage a
root has order three times or one third the positive
order of its input. More explicitly \(y=F(q)\)
gives the roots \(F(q^3)\) and \(F(\omega q^{1/3})\)
for the three cube roots \(\omega\). This gives
tame ramification over zero and \(dX/X\) has only
simple poles there.

At infinity use the [adjacent variables](quadratic_line_radius_strip_singular_curve.md)
\(t_j=\sqrt{y_j/y_{j-1}}\), \(p_j=1+t_j\).
The first field is rational with
\(X=(1+p_1)/p_1^4\). The cubic step gives
\[
 z_j^3=p_j,\qquad p_{j+1}=p_j(1+z_j)/(1+p_j).
\]
At \(p_1=0\) the first cubic has index three.
Then \(p_2\) has order three and each further
cubic splits in the completed geometric field
by lifting the three roots of a unit. All \(p_j\)
have order three there. Thus both \(X\) and \(Z\)
have pole order 12, \(dX/X\) has order two
from \(X=(1+z_1^3)/z_1^{12}\), and there are
\((4B/3)/12=B/9\) places above infinity.

Cartier on differentials sends \(f\,dX/X\)
to \(\mathcal C(f)\,dX/X\). This follows by the
even-square decomposition or coefficient selection
in a local parameter. The resulting order is at
least the floor of the old order divided by two
at each step. At finite places the initial differential
is regular. At infinity its order is \(-70\), so
after at least seven steps the order is at least
\(-1\). Removing \(dX/X\) leaves pole order at
most three. This proves the finite comparison.
At 40 bits the initial segment is shorter than
this polar degree, so the same argument stops there.
There is no such height restriction on a general
algorithm for one scalar.

## Replay and cost

The [small replay](quadratic_line_radius_strip_singular_separation.py)
passed all 620 signed cross products through degree
1,023, as well as the permutation orders. For the
eight powers \(1,9,\ldots,57\) each tested dyadic
class gave column rank eight. All 255 nonempty
combinations passed in every class.

| \(k\) | Polynomial and class pairs | Largest first exponent |
| ---: | ---: | ---: |
| 4 | 510 | 121 |
| 5 | 1,020 | 281 |
| 6 | 2,040 | 625 |
| 7 | 4,080 | 1,209 |
| 8 | 8,160 | 4,001 |
| 9 | 16,320 | 16,129 |
| 10 | 32,640 | 65,025 |

On lengths \(i,i+1\) the 15 cusp minors for
\(P=Z,Z^9,Z+Z^9\) at \(k=3,\ldots,7\) have
1,023 entries. All projected constant terms matched
the required identity matrix. An initial check
expected some terms shifted by one coset period.
The exponent classes force shifts in multiples
of eight. Testing the first possible shifts where
the finite cap allowed them gave eleven nonzero
entries. Five successive local cube-root updates
at infinity passed through precision 96.
A prime-researcher independently checked the
cross identity, cyclic-order argument, two-cusp
minor and local pole calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_separation.py
~~~

The final M4 run used .48 CPU seconds, .90 wall
seconds and 30,588,928 bytes peak RSS. Including
a missing dependency in the default interpreter,
the initial shift check and the general polynomial
bound replay, the four runs used 2.15 CPU seconds,
3.71 summed wall seconds and 34,652,160 bytes
peak RSS. No production powers, GPU or cloud.

One explicit bit per separated term at 48 bits
already totals 4 TiB, and a term is generally
a function. At the later rank limit, streaming a
bit each at 320 GB/s exceeds \(2^{55365380}\)
years. These counts apply to explicit expansions.
The [direct comparison](quadratic_line_deep.md)
and [conditional annual budget](quadratic_line_radius_strip_singular_witness.md)
receive no speedup from the rank calculation.



