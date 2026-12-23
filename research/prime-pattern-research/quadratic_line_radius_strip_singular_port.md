# One terminal coefficient and the cost of contracting inner steps

## Protocol · 2026-12-19

In the [pure ternary family with eight witnesses](quadratic_line_radius_strip_singular_witness.md)
replace \(A=8\bmod16\) by \(A=0\bmod2^{48}\).
Check the exact center supply, local sieve, proof,
and previous finite probability inequalities. Predict
that every unweighted dilation will have a single
terminal coefficient, with the same number of queries.
Compare the ordinary and changed center residues using
the [polar transfer](quadratic_line_radius_strip_singular_section.md)
and an independent direct row count. Check powers
\(3^s,\ s=1,3,5\) and fresh \(s=7,9\), including
zero and nonzero results. Test ordinary centers as
a negative control where removing the conversion
would discard a nonzero contribution.

Seek a direct bitwise contraction of an inner block
of \(h\) ternary steps. Even after subtracting the
minimum possible output exponent and fixing 48 low
bits of the input exponent, test whether the coefficient
table across a binary cut can be represented with
small linear dimension. Predict an exponential rank
obstruction for the full cone. Prove a finite precision
result by algebraic degree and the resultant bound.
Check reduced kernels through \(h=4\), compare direct
Lucas transitions against composition and test ranks
by elimination. Separate this table requirement from
the cost of a single contracted answer. Include the
alternative of first repeatedly halving the center.
Use one low-priority thread, no large labels or powers.

## A single requested pole

Use the [eight-residue construction](quadratic_line_radius_strip_singular_witness.md)
with \(X_0=3^{209590328}, B=3^{209590315}\),
\(D=3^{69863447}\) and \(P=P_{19}\). Choose the
center uniformly on the same open interval with
the same odd congruences, but now take
\[
                  2^{48}\mid A,\qquad m=2^{48}DP .
\]
The changed step has bit ceiling
\(48+110730944+774905=111505897\).
Thus \(X_0/(2m)-1>2^{220686900}\), and the
upper population bound \(2^{222000000}\) still holds.
The inverse wheel factor is identical. Every label is
\(5\bmod8\) and \(1\bmod D\), passes the entire wheel,
has an applicable cubic witness and is below \(D^3\).
The two-adic change preserves all proof hypotheses.
Pair and triple gaps are unchanged. Hence the
[50-row calculation](quadratic_line_radius_strip_singular_budget.md)
and the [302-row calculation](quadratic_line_radius_strip_singular_divisors.md)
give floors **.500198216063** and **.500265783465**
respectively under Dirichlet GRH, conditional on
exact affordable answers. Both include the finite
randomness and composite mark debits.

For any queried odd dilation \(d\), let \(B'=Bd^2\)
and take \(P_2=2^K>A\). Choose \(0<c<B'\) with
\(L=P_2c=A\bmod B'\), possible since \(A\) is a unit
at three. Write \(M=(L-A)/B'\) and
\(J=\lfloor(A-B'-5)/(8B')\rfloor\).
Skip the query with answer zero if \(J<0\).
Then \(2^{48}\mid M\) and \(J<2^{36}\). Use
\(F(q)=\Delta(q)\), its inverse \(\psi\) and
\(\phi_e(X)=F(\psi(X)^e)\) over the binary field.
The [polar terminal factor](quadratic_line_radius_strip_singular_section.md)
is
\[
     (\psi(X)/X)^{M/8}=1+O(X^{2^{48}}),
\]
since the unit \(\psi(X)/X\) has no terms in degrees
one through seven. Consequently
\[
 \boxed{R(A,B')=[X^{L-5}]\phi_{B'}(X)^{M+1}.}
\]
This removes all other terminal poles in an unweighted
query. In particular the main query uses just the
\(209590315\)-fold composition of \(\phi_3\).
For \(d>1\) price the additional \(\phi_{d^2}\)
composition if taking this route. The 18 balanced
localization queries still require their weight factors.
The simplification removes the unweighted conversion,
previously bounded by 260 truncated polynomial products.
There is no measured time saving on the full evaluator.

### The single pole still has many predecessors

The first two steps from the opposite end still have
the [four-bit packets](quadratic_line_radius_strip_singular_section.md)
since \(L=1\bmod9\), \(2^K\mid L\), and the same
size inequalities hold. The second step has at least
\(2^{83048200}\) distinct nonzero poles before contraction
with later steps. From the requested terminal pole \(M+1\)
the coefficients after \(h\) reverse steps are
\[
 [X^{8j}]\left(\frac{\phi_{3^h}(X)}{X^{3^h}}\right)^{M+1},
 \qquad 0\le j\le\left\lfloor
                    \frac{3^h(A-B-5)}{8B}\right\rfloor .
\]
For \(j<2^{48}\) only the first power of the unit
matters. This removes dependence on the particular
center except for the endpoint. The [reverse count](quadratic_line_radius_strip_singular_reverse.md)
uses this threshold explicitly.

## An exponential rank inside the admissible size range

One approach to the interior is to build a reusable
binary linear representation for a whole block of
ternary transfers. The following obstruction applies
even after subtracting the known minimum exponent,
allowing both exponents to vary in the bounded cone.
It concerns the full table, including entries that
may vanish after either outside vector is applied.

For \(h\ge1,\ m_h=3^h\), put \(Z=\phi_{m_h}(X)\)
and \(V(X)=Z/X^{m_h}\). The block maps the exponent
\(b\) to \(a=m_h b+j\) with entry
\[
             [X^a]Z^b=[X^j]V(X)^b .
\]
Below, \(j\) is the full exponent difference and
therefore includes the factor eight. Write
\(w=48,\ r=110725000,\ h=69860000,\ n_0=2^r\),
\(W=2^{w+r}\), \(N_0=2^{332192800}\). Use rows
\((k,l)\), columns \(u\), and entries
\[
 C_{(k,l),u}=[X^{Wu+l}]\,V(X)^{b_0+2^w k},
 \quad 0\le k<n_0,\quad 0\le l<W,\quad
                0\le u<N_0/W .
\]
For **every** \(b_0>0\) the rank over the binary
field is at least **\(2^{110725000}\)**. This also
bounds the dimension of any exact binary linear state
passed from the low digits and \(k\) to the high digits
of the offset in this representation. A deterministic
finite-state table would need at least this many
distinct states, which is a count of states and
gives only its logarithm as a bit-storage lower bound.

The rectangle fits after the first two ternary steps.
Choose \(b_0=(M+1)B/(9m_h)\), using the main query.
Then the minimum top order in the block is \(m_h b_0\)
and the available slack to \((L-5)/9\) is
\((A-B-5)/9>2^{332192805}\). All added offsets fit
because \(m_h W<N_0\). Only multiples of eight in \(j\)
give nonzero rows, and those have the prescribed
exponent residues at both ends. The inequality is
for arbitrary intermediate indices in this range.
No lower bound on a special scalar with both outside
vectors already imposed follows from this argument.

### Algebraic degree of the chain

Let \(y_0=X,\ y_i=\phi_{3^i}(X)\), so that
\((y_{i-1}+y_i)^4=y_{i-1}y_i\).
At the power-series branch the orders \(3^i\) are
strictly increasing. Thus \(y_{i+1}\ne y_{i-1}\),
and after the first step the latter, already known
root can always be removed from the quartic.

The first field is rational. In
\(X=t/(1+t)^4,\ y_1=t^3/(1+t)^4\) one recovers
\(t=X(1+(y_1/X)^2)\). The rational map to \(X\)
has degree four. At \(t=\infty\) normalize the
valuation by \(v(X)=1\), giving \(v(y_1)=1/3\)
with value group \((1/3)\mathbb Z\).
Suppose in the field through \(y_i\) the chosen
place has group \(3^{-i}\mathbb Z\) and
\(v(y_i)=e=3^{-i}\). For the next root the Newton
polygon of \(T^4+y_iT+y_i^4\) has vertices
\((0,4e),(1,e),(4,0)\). The one root of valuation
\(3e\) is \(y_{i-1}\). The three other roots have
valuation \(e/3\), outside the group. Thus the
remaining cubic has no root in the field and is
irreducible. Extending the place gives exactly the
new value group by the degree-three ramification bound.

The full field therefore has degree
\(d_h=4\cdot3^{h-1}\) over \(\mathbb F_2(X)\).
The terminal valuation \(3^{-h}\) forces the degree
of \(Z\) to be at least \(3^h\). This degree divides
\(d_h\), whose proper divisors are all smaller.
Hence \(Z\) has degree \(d_h\). By walking the same
path backwards, the degree over \(\mathbb F_2(Z)\)
of the entire field is at most \(d_h\) as well.
A primitive irreducible relation \(F_h(X,Z)=0\)
thus has both degrees at most \(d_h\). This last
bound uses the unnormalized series \(Z\).

### A finite precision certificate

Suppose the table has rank \(t<n_0\). Express each
row as a binary combination of \(t\) basis rows.
Reassemble the low coefficients into polynomials
of degree less than \(W\). For every \(k\),
\[
 V^{b_0+2^w k}
   \equiv\sum_{i=1}^{t} Q_{ki}(X) H_i(X^W)
             \pmod{X^{N_0}},\qquad \deg Q_{ki}<W ,
\]
where \(H_i\) packs the corresponding high row.
A nonzero left relation among the rows of \(Q\)
has polynomial coefficients \(p_k\) of degree
at most \(t(W-1)\). To obtain it, take a largest
nonzero minor and one additional row, using cofactors
on the chosen columns. Those columns span the column
space over the fraction field. If the rank is zero
take just one coefficient equal to one.

Cancel the common unit \(V^{b_0}\) from the resulting
congruence, put \(E=2^w(n_0-1)\), and form
\[
 T(X,Y)=\sum_{k<n_0}p_k(X)
              X^{m_h(E-2^w k)}Y^{2^w k}.
\]
It is nonzero, and \(T(X,Z)\) vanishes modulo
\(X^{N_0}\). Its degree in \(Y\) can exceed \(d_h\),
so a degree comparison alone would be insufficient.
The powers \(1,V^{2^w},\ldots,(V^{2^w})^{n_0-1}\)
are independent over \(\mathbb F_2(X)\). Indeed
the extension generated by \(V\) is separable by the
quartic derivatives, so the purely inseparable
extension from \(V^{2^w}\) back to \(V\) is trivial.
The degree remains \(d_h>n_0\). Thus \(F_h\) and
\(T\) have no common factor over the fraction field.

By the polynomial Bézout identity their resultant
in \(Y\) is a nonzero polynomial in \(X\) divisible
by \(X^{N_0}\). Its degree is bounded above by
\[
      d_h\big(t(W-1)+m_h E+E\big)
        < d_h W(n_0+m_h+1) < N_0 .
\]
The [integer checks](quadratic_line_radius_strip_singular_port.py)
use \(110725480<\log_2 m_h<110725481\).
This contradiction proves the finite rank claim.
An independent prime-researcher checked the tower,
flagged the cost of normalizing the algebraic relation,
and proposed the equivalent reduction by separating
residue classes of \(p_k\) modulo \(2^w\).

## A direct halving alternative

For \(S=\Delta_1^5\Delta_B\) the first 166,096,393
series \(U_2^k S,\ 0\le k\le166096392\), are linearly
independent. Their first exponents lie in the disjoint
intervals \((B/2^k,2B/2^k)\). To see the upper bound
for \(k\ge3\), solve \(y^2=-B/13\bmod2^k\). The unit
on the right is one modulo eight, so an odd root
exists by successive lifting. Adding \(2^{k-1}\)
preserves the square modulo \(2^k\). Among three
consecutive positive representatives starting at the
least one, choose \(y\) prime to 39. Each of 3 and 13
excludes at most one. Hence \(13y^2<30\cdot4^k<B\).
For \(k<3\) use \(y=1\). At \(A'=B+13y^2\) only
the first parameter contributes and its divisor mark
is one. The strict lower bound follows from the
support of the product. This rules out a short fixed
linear dependence between these entire series. The
witnesses for the leading powers use different
centers from the desired family.

## Finite controls and cost

Take \(A=1792\bmod2304\) so \(A=1\bmod9\) and
\(256\mid A\), with \(J<256\). Compare the Lucas
composition with direct counts of odd representations
by \(x^2+4y^2\), independently checked by \(x^2+12y^2\).
Use small sieved primes to distinguish additional marks.
The miniature check tests the coordinate change and
does not require the production sieve residues.

| Initial \(s\) | Centers | Answers | Dilated answers | Ones | Position visits | Prime visits | Extra marks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, 3, 5 | 10 | 24 | 14 | 10 | 94 | 35 | 7 |
| 7, 9 | 8 | 10 | 2 | 5 | 12 | 5 | 0 |

The initial negative control at \(B=3,\ A=136\bmod144\)
through 2,400 gave no mismatch. Its one possible pole
has odd index \((A-16)/24\), outside the support of
the original terminal factor. Changing to \(B=27\)
and extending through 6,000 gave 16 failures of
the one-pole shortcut on the old centers, first
at 1,864. Full conversion recovered all answers.

At \(w=3,\ b_0=1,11\) and \(h=1,2,3,4\) the
reduced tables had \(n_0=2,8,16,32\) respectively
and \(2n_0\) high columns. Their observed ranks
were 2, 16, 32 and 64 for both starting orders.
All 7,200 independently computed Lucas entries agreed.
The tiny ranks illustrate the cut and do not establish
the target-size bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_port.py
~~~

The three M4 runs cost .09, .13 and .15 CPU seconds,
.43 summed wall seconds and at most 29,523,968 bytes
RSS. No large powers, training, GPU or cloud.
The [original costs](quadratic_line_radius_strip_singular_witness.md)
require 90.23–101.97 projected T4-days for proof
and replay, 75 days of reserve and 1 ms per visit.
The respective answer budgets remain 238,684–253,599
and 15,277–16,235 seconds. Pricing one pole still
requires a method of contracting its interior.

