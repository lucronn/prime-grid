# Cyclic action on the complete tilted product and clipped sums

## Protocol · 2026-12-19

[The unary calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
gives a cyclic tower for one input. Test whether
the mixed product loses most of those levels
after the substitution at three, height restriction
and a contiguous geometric mask. In the same
calculation seek an exact identity expressing
all even-address factors in terms of the odd one.

* Check a cross-scale identity between sections at
  \(q,q^3,q^9\) for every odd residue up to sign
  at dyadic moduli 4 through 128, through energy
  16,383. Compare the predicted cyclic action on
  both factors to direct signed enumeration.
* On moduli 8 through 128, through energy 2,047,
  form the product both from the sections and
  directly from integer addresses. Keep precisely
  \(h=\pm1\bmod8\) at energy \(2h\), and impose
  the physical selector at three. Compare the
  coarse traces and binary ranks of both orbits.
  Drop the address multiplier three or keep the
  origin at three as controls. Test the even-factor
  telescoping identity by clearing all inverses
  at moduli 4 through 32. Count every exact bit.
* For covers up to period 256, test the actual
  clipped mask against its cyclic translates.
  Predict the dimension of their span from the
  stride and the length including even lengths.
  Recheck after the dyadic norm condition using
  small \(D=16,32\), retaining the two height
  branches and selector at three. Compare an
  omitted carry and zeroing the high word with
  direct integer outputs on a miniature block.
  Reject an exact identity after one discrepancy.
* Separately replay the [third-bit formulas and
  normalized ladder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdmoment.md)
  at both scales through energy 4,096, checking
  all residues for periods 8 through 128. Compare
  both chart products against raw signed coefficients
  through height 511. Omit the new split scalar,
  drop the cube and replace the twisted group law
  by addition at four bits as negative controls.
  No training or selection of labels. Use one
  low-priority arithmetic job at a time.

The proposed test is for identities of formal
series and linear reductions. Require an actual
coefficient algorithm and a separate cost bound
before crediting any improvement in time.

### Additional protocol after the first rank replay

The finite runs found maximal ranks even after the
small norm filters. Test whether a high rank can be
proved under the **full** dyadic norm filter, without
a prime-density hypothesis. Use witnesses of the form
\(\alpha(u+v\sqrt2)^2\), whose slopes range over
one class modulo four. Check the slope bijections
for \(D=16,\ldots,4096\) at both height branches,
joint residue orbits, a reduced-basis construction
with one fixed odd modulus and the count of short
vectors, including vectors with even first coordinate.
At miniature periods 64, 128 and 256 check a
scaled-down version with prime 31 or 79 by comparing
its claimed odd witnesses with the direct four-variable
product. Compare to skipping the common prime divisor
test and using only odd first coordinates to detect
bad lattices. Require a bound valid simultaneously
for all nonempty clipped descendants of 90 draws.
Scope the claim to the formal series used to answer
a sum, before the extraction of a single height.

## A common field for all three scales

Use \(q\) for the energy variable. Write
\(U_c(m)=\sum_{n\equiv c\bmod m}q^{n^2}\) on all integers,
\(F=U_1(4),\ G=F(q^3),\ H=F(q^9)\) over the binary field.
Here \(m\) is always a dyadic period and \(M\) denotes the
odd wheel. For odd \(c\) and \(m\ge4\),
\[
 U_c(m;q)U_c(m;q^3)
 = U_c(m;q)^4 + U_{c+m/4}(m/2;q)^4 G^{m^2/4}.                \tag{1}
\]
Rotate \((x,y)\) to \(((x+3y)/2,(x-y)/2)\), preserving
\(x^2+3y^2\). For \(x,y\equiv c\bmod m\) the images are
exactly
\((2c+j m/2,jm/2)\bmod2m\) for \(0\le j<4\).
In units of \(m/2\) the two increments agree modulo four,
and the integer matrix of increments has determinant
of magnitude four. The \(j=0\) term gives the first
fourth power by even scaling. The \(j=2\) term vanishes
by sign pairing in the second coordinate. For the other
two, the second section is \(G^{m^2/4}\) and the first
sections together give the stated fourth power.

At \(m=4\) this yields \(FG=F^4+G^4\).
Both \(F,H\) solve \(x^4+Gx+G^4=0\), so
\((F+H)^3=G\) by their unequal orders. The
[unary proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
gives \(\mathbb F_2(F,G)=\mathbb F_2(w)\) with
\(F=w^3+w^4,\ G=w(1+w)^3\). The latter has
a simple zero at zero, so adjoining \(H\) has degree
three. This odd extension is disjoint from the cyclic
dyadic tower. With
\[
 E=\mathbb F_2(F,G,H),\qquad
 E_m=E(U_c(m):c\ {\rm odd})
\]
we still have \([E_m:E]=m/4\), generated as a
Galois group by \(\sigma U_c(m)=U_{5c}(m)\).
Even indices follow by scaling, with \(U_0=1\)
and \(U_{m/2}=0\). Divide (1) by the nonzero
odd section, then apply it again with \(q^3\) in
place of \(q\). All sections at the two additional
scales belong to the **same** \(E_m\). In both
cases \(\sigma\) multiplies their subscripts by
five since \(5m/4\equiv m/4\bmod m/2\).
This step matters when the product is restricted
at three.

## Full products, including the selector at three

Use the [tilted product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
\[
 C(q,V)=\sum_{b>0\ {\rm odd},\,a\in\mathbb Z}
              q^{b^2+2a^2}V^{ab},\quad P=C(q,V)C(q^3,V^3),
 \qquad P_*=P+P(q^3,V^3).                                   \tag{2}
\]
For \(2h=b^2+2a^2+3g^2+6f^2,\ t=ab+3fg\), the
condition \(3\mid h,t\) is equivalent to \(3\mid a,b\).
The norm is zero modulo three then, and one otherwise,
as follows by taking \(b^2,a^2\) in \(\{0,1\}\)
modulo three. Dividing \(a,b\) by three turns the
removed series into \(C(q^9,V^9)C(q^3,V^3)\). This
explains the plus in (2).

In \(C\) modulo \(V^m-1\) choose \(b_0=1,3,\ldots,m/2-1\)
and \(a_0\) arbitrary modulo \(m\). A term
\[
                U_{b_0}(m) U_{a_0}(m)^2 V^{a_0 b_0}
\]
gives all inputs in these classes after allowing the
simultaneous change of sign of both variables. Exactly
one sign of the original odd coordinate occurs, and
the address is invariant under that sign change.
Thus \(\sigma\) multiplies addresses by 25 in each
factor and in their additive convolution, even with
the factors of three and nine.

For \(m\ge8\), a square residue modulo \(2m\) is fixed
by its input modulo \(m\). Thus \(h\bmod m\) is known
from the input residues, and the same automorphism
multiplies **both** \(h,t\) by 25. Here the action
is on a sum of complete sections, not on the
individual monomials in its expansion. In particular
it need not commute with evaluation of a single
energy coefficient. Define
\[
 B_c(m)=\sum_{h\equiv\pm1\bmod8}q^{2h}
             \sum_{t\equiv c\bmod m}[q^{2h}V^t]P_* .
\]
Then \(B_c=B_{-c}\) and \(\sigma B_c=B_{25c}\).
This signed definition takes just one residue, not
the sum of two identical series.

There are two odd orbits up to sign, indexed by
\(\pm1,\pm3\bmod8\), of length \(L=m/8\). Their sums
are \(B_1(8),B_3(8)\), respectively. At \(h=9,t=1\)
and \(h=7,t=3\) the norms are the primes 79 and 31.
The support \(|t|<h/\sqrt2\) excludes a second
representative in the corresponding signed class.
For the other branch at each height one must check
the other addresses as well. At \(h=7\) the only
competing magnitude is 1, of norm 47, zero by the
selector at three. Thus the coefficient at \(h=7\)
separates the two sums, and \(h=9\) gives a nonzero
first sum. Equivalently enumerate the four squares
in (2) at these two energies.

Each orbit is a **normal basis** of \(E_{m/2}/E\)
for \(m\ge8\). The order-two subgroup fixes each
member, and the orbit size equals the degree of this
subextension. For the independence assertion, any
nonzero invariant space of relations would contain a
nonzero fixed vector, since \((\sigma-1)^L=0\) on
the orbit. That would force its sum to be zero.
Over the binary field even the two orbits together
are independent by the same argument and the two
distinct trace witnesses. Thus the complete mixed
product keeps the full odd-factor degree. This
also transfers the [individual upper-half Dickson
moment proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunarytower.md)
to \(P_*\) at the specified height branches.

## Even factors from the odd factor alone

In the group algebra of odd residues modulo \(m\)
up to sign, use coefficients in \(E_m\), and write
\[
 W=\sum_c U_c(m)[c],\qquad
 \phi\left(\sum a_c[c]\right)=\sum a_c^2[c],\qquad
 A=W\phi(W).
\]
Here \(\phi\) squares **coefficients only**. The
augmentation of \(W\) is \(F\ne0\), so \(W\) is a
unit, since the augmentation ideal of the binary
cyclic group algebra of power-of-two order is
nilpotent. For \(j\ge1\),
\[
 W\phi^{2j+1}(W)=
 \frac{\prod_{k=0}^{j}\phi^{2k}(A)}
      {\prod_{k=0}^{j-1}\phi^{2k+1}(A)} .                    \tag{3}
\]
Expanding both products cancels every internal
factor. At period \(2^r\), for \(v_2(a)=j\) apply
(3) at \(m=2^{r-j}\) and then multiply the address
by \(2^j\). The exponent on the second positive odd
square is \(2^{2j+1}\), exactly as required. The
zero coordinate contributes \(F\). All nonzero
terms with \(j\ge r-1\) cancel with their opposite
signs, including the self-opposite address. This
derives every nontrivial even sector from odd data
at a lower period. An inverse in the group algebra
still has a potentially long coefficient vector.

## Exact cost of the geometric mask in a cyclic basis

For an orbit of period \(L\) under \(\gamma\) let
\(Y=\gamma-1\). If its initial element \(f\)
generates a span of dimension \(R\) over the fixed
field, then \(Y^R f=0,\ Y^{R-1}f\ne0\) when \(R>0\).
This follows from the minimal polynomial dividing
\((X-1)^L\). Over any smaller field of constants
the same dimension holds by the identical annihilator.
A polynomial in \(\gamma\) with order \(\nu\)
at 1 therefore changes the span to
\(\max(0,R-\nu)\). When this exceeds \(L/2\)
the element has degree \(L\) over the fixed field
in the cyclic extension of degree \(L\), since
\(\gamma^{L/2}-1=Y^{L/2}\) and every nontrivial
subgroup contains the involution.

Take \(m=2^k\). First let \(D_0=8,\ \gamma=\sigma\)
on \(E_{m/2}\) and \(f=B_c(m)\), \(c\) odd.
More generally let \(D_0\mid m,\ D_0\ge8\)
be dyadic and \(\gamma=\sigma^{D_0/8}\), acting
on a joint height and slot class with the height
fixed modulo \(D_0\). Then \(L=m/D_0\) and
\(\gamma\) multiplies the address by
\(g=25^{D_0/8}\), a generator of the units
congruent to one modulo \(D_0\). The elementary
identity \(v_2(25^i-1)=3+v_2(i)\) proves both
claims. The fixed field in \(E_{m/2}\) is
\(E_{D_0/2}\).

Take a signed progression \(c+jS\bmod m\),
\(0\le j<n\), with \(v=v_2(S)<k,\ 2v\ge k\)
and \(D_0\mid S\). This allows negative starts
and shifted subarrays. Since \(S^2=0\bmod m\),
\[
 c+jS=c(1+S/c)^j=c g^{bj}\pmod m,\qquad
             v_2(b)=v-\log_2 D_0 .
\]
Consequently the requested sum over the whole
energy stream is obtained with
\(\sum_{j<n}\gamma^{bj}\). Its order at one is
\[
 \boxed{\nu=(2^{v_2(n)}-1)\,2^v/D_0,\qquad
           R_{\rm block}=\max(0,R-\nu).}                    \tag{4}
\]
Indeed the numerator \(X^{bn}-1\) of the
geometric polynomial has order \(2^{v_2(bn)}\)
and its denominator has order \(2^{v_2(b)}\).
One can choose a positive representative for \(b\).
The formula holds with multiplicities if the
progression wraps. In particular a clipped odd
length loses no dimension at all. The operator can
be written as a product of binomials for a dyadic
length, or as a sum of such products for arbitrary
length, without computing a discrete logarithm:
the substitution for a shift of \(2^i\) slots is
multiplication of the address by \(1+2^i S/c\).
This is a short description of operations, not a
bound on their application to a scalar coefficient.

For the actual signed step \(S=3M v_i2^{166442916}\)
and \(k=K=166490646\), the integer width satisfies
\(1\le v_i\le65536\). Thus \(v\le166442932\)
and \(n\le180224<2^{18}\). Every nonempty interval
loses a fraction
\[
               \nu/L < 2^{166442932+17-K}=2^{-47697}.       \tag{5}
\]
Before the dyadic norm filter the dimension is
exactly \(m/8-\nu\), and the degree is \(m/8\)
for **every** such progression. Below we check
what survives of this conclusion with that filter.

## A witness for the full dyadic graph

Use \(D=2^{111490646}\) and put \(D_0=D\).
For odd \(c\) prescribe the height branch
\(a\bmod8\) in \(\{1,7\}\). There is exactly one
\(a\bmod D\) in that branch satisfying
\[
                      a^2-2c^2=D-1\bmod2D .
\]
The right side of the square equation is one
modulo 16. The two square roots up to sign modulo
\(2D\) differ by \(D\), and the sign selects
the branch. Define
\[
 J_{a,c}(m)=\sum_{h\equiv a\bmod D} q^{2h}
            \sum_{t\equiv c\bmod m}[q^{2h}V^t]P_* .
\]
We also use this definition for arbitrary \(a,c\)
without requiring the graph. The action already
proved gives
\(\sigma J_{a,c}(m)=J_{25a,25c}(m)\). In particular
\(\gamma=\sigma^{D/8}\) respects the graph. At
a sampled height in this branch the full series
and its restriction to \(a\) give the same answer
on the chosen block, because the stride is a
multiple of \(D\).

We prove that except on an extremely small fraction
of the starts,
\[
 \boxed{R(J_{a,c}(m))>\frac{m-m_0}{D},\quad
          m=2^K,\qquad m_0=2^{165100000}.}                   \tag{6}
\]
The following argument uses no prime-density
assumption. The odd wheel determines the allowed
starts and the step. The formal series has the
selector at three, with no extra wheel filter on
its *other* heights.

### Uniform ratio and small lifting lattice

Choose the sign of \(c\) so that \(r=c/a\equiv1\bmod4\).
Sign symmetry preserves the series, reversing the
step as needed. As \(c\) ranges over odd residues
up to sign modulo \(D\), \(r\) ranges bijectively
over \(1\bmod4\). For the inverse solve
\(a^2=(D-1)/(1-2r^2)\bmod2D\) in the prescribed
branch and set \(c=ra\bmod D\). The quotient is
one modulo 16. The [uniform low-word argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry.md)
applies conditionally on sign, slice, branch,
wheel pair and classes at three. In particular
the two lifts from \(D/2\) to \(D\) occur equally
often. Thus this ratio is uniform, without
conditioning on a single exact height.

Take \(p=524287\) as in the [angular check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelbilinearsection.md)
and use
\[
 \alpha=h_0+t_0\sqrt2=
 \begin{cases}
 1023+511\sqrt2,&a=7\bmod8,\\
 1025+513\sqrt2,&a=1\bmod8 .
 \end{cases}
\]
Both have norm \(p\) and slope \(1\bmod4\).
The slope of \(\alpha(1+w\sqrt2)^2\) is
\[
 R(w)=\frac{t_0(1+2w^2)+2h_0w}
             {h_0(1+2w^2)+4t_0w}.
\]
Its difference at \(w,w'\) has numerator
\(2p(w-w')(1-2ww')\) over the two odd denominators.
On even \(w\bmod N_0=D/2\), it therefore gives
a bijection onto \(r=1\bmod4\) modulo \(D\).
Write \(w\) for the unique preimage, uniform on
the even classes.

Let
\[
 \Lambda_w=\{(u,v)\in\mathbb Z^2:v=wu\bmod N_0\},
                 \qquad B=2^{29000000}.
\]
Outside probability at most \(16 B^2/N_0=2^{-53490641}\)
this determinant-\(N_0\) lattice has no nonzero vector
shorter than \(B\). In fact such a vector has
\(0<|u|<B\) because \(B<N_0\). At \(v_2(u)=j\),
\(2^{j+1}\mid v\). There are at most \(2B/2^j\)
choices each of \(u,v\) in the box, and a given
pair has probability \(2^{j+1}/N_0\). Summing this
geometric upper proves the claim, including short
vectors with an even first coordinate.

Take a Gauss-reduced basis \(e,f\) in increasing
order of length. Their angle has sine at least
\(\sqrt3/2\), so both lengths are below \(2N_0/B\)
on the good event. Put \(C_0=3pM<2^{47714}\).
The basis matrix is invertible modulo \(C_0\)
since its determinant is a power of two up to
sign. Prescribe \((u,v)=(1,0)\bmod C_0\) and
\(u\) odd. The latter is possible since the lattice
contains \((1,w)\). Center the two basis coefficients
modulo \(2C_0\), yielding
\[
             \|(u,v)\|\le 4C_0 N_0/B < 2^{82538361}.
\]
This is an existence proof. No large lattice is
constructed by the search.

### Nonzero section and transport

Put \(h'+t'\sqrt2=\alpha(u+v\sqrt2)^2\).
Then \(h'>0,\ h'\equiv h_0\bmod8\) since \(u\)
is odd and \(v\) even, \(t'/h'=r\bmod D\), and
\[
 h'<2^{165076735}<m_0/2,\qquad
        h'^2-2t'^2=p(u^2-2v^2)^2 .
\]
For the bound use \(h'\le (2h_0+2|t_0|)\|(u,v)\|^2\).
The norm is one modulo three and coprime to
the wheel. The \(p\) factor occurs once. All other
ideal exponents are even, and the ideal of the
tilted element differs from the original one
by a unit and possibly conjugation. By the
[integer representation formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
the weight is odd: the local sum at the prime
over \(p\) is two, canceled by the global half,
and every other local sum is odd. These witnesses
serve only to show nonvanishing. Their norms
may be composite.

At energy \(2h'\) all addresses satisfy
\(|t|<h'/\sqrt2\), so the chosen section modulo
\(m_0\) contains exactly the one represented address
\(t'\) at that energy. Thus
\(J_{h'\bmod D,t'}(m_0)\ne0\). Choose \(i\) with
\(25^i h'=a\bmod D\), possible by the matching
branch. Applying \(\sigma^i\) gives a nonzero
joint series with address \(c\bmod D\), by the
slope equation. The group generated by \(\gamma\)
is transitive on its lifts modulo \(m_0\), so
\(J_{a,c}(m_0)\ne0\) at **every** lift. The witness
itself need not have the final norm residue. The
transport assertion is about nonzero series, not
a known coefficient at the transported height.

Finally the sum over lifts of \(c\bmod m_0\) to
\(m\) is
\[
 J_{a,c}(m_0)=
 \sum_{j=0}^{m/m_0-1}\gamma^{j m_0/D} J_{a,c}(m)
       =(\gamma-1)^{(m-m_0)/D}J_{a,c}(m).
\]
The last identity is the geometric sum in
characteristic two at two power-of-two lengths.
This proves (6). The initial bad event depends
only on the branch and the class modulo \(D\);
all positions of a block share that class. Across
90 draws its probability is below \(2^{-53490634}\),
simultaneously for all adaptively selected
nonempty descendants. Equations (4)–(6) give
\[
 \frac{R_{\rm block}}{m/D}>
       1-2^{-1390646}-2^{-47697},\qquad
 [E_{D/2}(\text{block}):E_{D/2}]=2^{55000000}.               \tag{7}
\]
These are statements about representing an entire
energy series in a field or invariant linear space.
They do not bound a circuit that keeps high-degree
elements implicitly or computes only a coefficient
at the supplied height. The unary ladder is itself
an example of the distinction.

### Single-height follow-up protocol

At a single height the preceding field bound
allows a more selective cost. Test an exact
two-carry addition of the two signed factors by
splitting each address **before** forming a
product. Use the original \(a=b=1,n=2,M=1\)
miniature law with \(d=4,5,6\), giving height
limits 192, 384, 768. Check every start, both
children, the actual signs and the action at
three against direct integer weights. Count
energy-compatible raw pairs, pairs remaining
after the low match, distinct occupied low
indices and nonzero states after joining at
fixed height. Test omitting the carry, ignoring
the high word and setting all requested high
indices to zero. Grant no speedup unless the
time and material needed to obtain both inputs
are priced. Separately check a simultaneous
descent for all even sectors by a recursive
inverse in the odd group algebra at period 128,
through energy 2,047 after normalization. Compare
the resulting sectors to the original positive
odd squares. A single mismatch rejects either
recurrence.

## Simultaneous even descent and a direct two-carry join

Use \(W_m/q\) in place of \(W\) for this
calculation, dividing out one initial power
of \(q\) from every unary section. Write
\(A_m=W_m\phi(W_m)\) with \(W_m\) now normalized.
Let \(\pi\) reduce labels from \(m\) to \(m/2\),
adding siblings. Let \(\iota([c])=[c^2\bmod m]\)
send a label modulo \(m/2\) up one level.
This is a well-defined group embedding since
the two lifts have the same square and the
kernel consists only of the sign class of one.
For an arbitrary vector \(X\) in the group
algebra, its actual square equals
\(\iota\phi(\pi X)\). Hence
\[
 A_m^{-1}=A_m\,\iota\phi(A_{m/2}^{-1}).
\]
Initialize at \(m=4\) with the single scalar
unit \((F/q)^{-3}\). In particular no generic
group-algebra inverse is required.

For \(D_j(m)=W_m\phi^{2j+1}(W_m)\) start at
\(D_0(m)=A_m\). Then
\[
 D_{j+1}(m/2)=A_{m/2}\,\phi(A_{m/2}^{-1})
                      \,\phi^2(\pi D_j(m)).                  \tag{8}
\]
Substitution of \(W\) cancels the intermediate
terms, proving (8). Project both the odd data
and the inverse along with the current sector.
The number of group products is linear in
the number of levels, on lengths decreasing
geometrically. Normalization removes the initial
energy \(1+2^{2j+1}\) in sector \(j\). This
is useful for truncation and permits checking
the last sector even when its initial energy
would otherwise lie beyond the cap. It leaves
the largest input vector to be obtained.

For a positive dyadic base \(B\) dividing the
step, write \(x=ab=x_0+B X\) and
\(y=3fg=y_0+B Y\) with lows in \([0,B)\),
including for negative addresses. For a
target low word \(r\), join only
\(y_0=r-x_0\bmod B\) at complementary energies.
The high index is exactly
\[
                  X+Y+[x_0>r].                              \tag{9}
\]
Every clipped query is now a high-index
membership test against the same two cases.
This carry is for addition of the two true
addresses. The [binary Dickson carry](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry.md)
operates instead on signed monomials of the
already multiplied polynomial. Both give
the correct signed result.

### Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdcheck.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedwitness.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedcarry.py
~~~

The [normalized ladder and third-bit replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelthirdcheck.py)
agreed on 2,114,052 ladder bits, 131,104
factor bits, 2,048 address classes and 256
height polynomials. Ladder counts include
the two coordinates at each target and their
symmetric duplicates. Dropping the scalar
changed 2,224 bits, dropping the cube changed
996 classes, and untwisted four-bit addition
changed 346 bits on 759 pairs.

The [mixed replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.py)
matched 2,064,384 rotation bits, 92,160
cleared even-sector bits, 1,523,712 signed
factor bits and 507,904 signed product bits.
For the periods 8 to 256 the joint binary
ranks were 2, 4, 8, 16, 32, 64. The 248
trace tests and 440 cyclic span predictions
passed, including 206 even lengths. At
\(D=16,32\) the miniature base orbits also
had full rank. The controls omitting the
second rotation term, dropping the cube and
keeping the origin changed 943, 14,716 and
4,024 bits. Of 528 auxiliary subarrays,
omitting the Dickson carry failed on 106,
and keeping only the low half of the
polynomial failed on 161.

The [slope replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedwitness.py)
checked 4,088 joint classes, 2,044 shortest
vector comparisons, 137 odd witnesses, 32
isolated coefficients and 64 transport cosets.
Checking only odd first coordinates missed
34 short vectors. Skipping the common-prime
test admitted four even-weight examples.

The [carry replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedcarry.py)
verified all 63 inverse classes and 129,024
normalized bits in (8). For (9), a state is
a surviving \((x_0,\text{carry},X+Y)\) at
one height and target low word after parity.
The counted input terms are the appearances
on energy pairs with two nonempty factors.
The join uses the union of requested low
words at each height, before selecting
individual high addresses.

| Height limit | Input terms | Raw pairs | Matched pairs | States | Peak occupied low indices per word | Signed queries |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 192 | 1,474 | 1,886 | 477 | 419 | 8 | 576 |
| 384 | 5,454 | 7,592 | 953 | 905 | 14 | 1,152 |
| 768 | 20,239 | 30,286 | 1,930 | 1,882 | 18 | 2,304 |

All 4,032 signed queries agreed. Dropping
the carry changed 1,272 answers, ignoring
the high index changed 1,988, and setting the
target highs to zero changed 1,596. The
[fixed-height support argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedprivate.md)
addresses scaling of the surviving indices
on the actual law. Explicit acquisition and
storage of the energy inputs are still required
by this implementation.

The four runs took respectively .19, .21,
.14 and .17 M4 CPU seconds, .85 summed wall
seconds and 38,207,488 bytes peak RSS. All
were exact checks at miniature size. The
production plan still allows 144,563–163,078
T4 seconds per call after its existing reserve,
setup, proof and replay charges. No trial
timing at that scale or enrichment follows
from the recurrences.
