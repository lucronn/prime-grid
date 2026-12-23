# Lowering a dyadic determinant level at three

[Protocol and angular notation](quadratic_angular_hecke.md) ·
[Finite group and direct controls](quadratic_hecke_rotations.py)

## Scalar identity

For \(s=2^h,\ h\ge1\), the scalar series satisfy
\[
                         T_3^s G_h=G_{h-1}
                         \quad\text{over }\mathbb F_2 .
\]
The proof below came from the prime-researcher rotation
argument and a check of the noncommuting terms. It uses
the determinant condition before the angular expansion.

Take signed Gaussian \(x,y\), with \(x\) horizontal
and \(y\) unrestricted. Write
\[
 N=|x|^2+2|y|^2,\quad z=b+id=x\bar y/N,\qquad
 e=(|x|^2-2|y|^2)/N .
\]
At two, \(e^2=1-8(b^2+d^2)\), \(e=1\bmod4\).
Thus \(e=1+4g\), with \(g+2g^2=-(b^2+d^2)\).
The solution \(g\) is integral and 1-Lipschitz since
the difference of the left sides factors as the
difference of the inputs times an odd unit.

Use the rational count
\(\Theta_f(N)=\frac18\sum_{|x|^2+2|y|^2=N}f(b,d)\).
At \(N=7\bmod8\), \(x\) has norm five modulo eight
and \(y\ne0\). The two independent signs and simultaneous
conjugation give free orbits of size eight. A function
invariant under the two coordinate signs therefore gives
an integer. For \(f_h=[d=2s\bmod4s]\), \(y\) is
automatically horizontal on the support. The parity
of this count at those indices gives \(G_h\), by the
[angular pairing](quadratic_angular_hecke.md).

### The four moves

Let
\[
 M(a,c)=\begin{pmatrix}a&-2c\\ \bar c&\bar a\end{pmatrix},
 \qquad n(a,c)=|a|^2+2|c|^2 .
\]
Act on the column \((x,y)^t\). For \(M(1,\eta)\),
\(\eta=1,-1,i,-i\), the norm triples and
\[
 z'=(z-2\eta^2\bar z+\eta e)/3,\qquad
 e'=(-e-8\Re(\bar\eta z))/3 .
\]
Write \(S\) for the action at \(\eta=1\) and \(R\)
for that at \(i\). Opposite signs induce the inverse
moves. \(S\) changes \(b\) to \((-b+e)/3\), fixing
\(d\). The analogous \(R\) changes \(d\) and fixes
\(b\). Write \({\cal T}=R+R^{-1}+S+S^{-1}\) for
the operator on functions by substitution.

On a target \(X,Y\) the inverse column is
\(((X+2\eta Y)/3,(Y-\bar\eta X)/3)\).
Modulo three, nonzero \(X,Y\) have equal norm in
\(\mathbb F_9\), so there is exactly one admissible
\(\eta\) by the four norm-one units. If either is
zero modulo three both are, and all four choices work.
The horizontal condition on the first row is preserved
in both directions. This gives the rational identity
\[
 \Theta_{{\cal T}f}(N)=\Theta_f(3N)+3\Theta_f(N/3),
\]
with zero off integral indices. Iterate **before**
reducing modulo two. At even step count \(s\) and
\(N=7\bmod8\), every remaining input index is again
seven modulo eight. The operator preserves the sign
invariances. One can now take orbit counts modulo two
and replace the coefficient three by one. Multiplication
or division by three swaps residues seven and five,
so the scalar identity has no further output residues
to check.

### Controlling mixed paths

Give \(\binom b i\binom d j\bmod2\) degree \(i+j\).
These binomials form a basis on any finite binary
rectangle of residue classes, by Lucas' theorem.
Use \(u=R-1,\ v=S-1\) of weight one. For the matrices
\(H_\nu\) congruent to the identity modulo \(2^\nu\)
in the parameters \(a,c\), \(\nu\ge2\), give
\(H_\nu-1\) weight \(2^\nu\). Products add weights.
An operator of weight \(t\) lowers degree by at least
\(t\).

Here are the degree details. Each of the two basic
moves increments its moving coordinate by \(c_0+4F\),
with \(c_0\) constant and \(F\) integral 1-Lipschitz.
A matrix in \(H_\nu\) changes each coordinate by
\(2^\nu(c_0+2F)\). This follows from
\[
 z'=(ac e+a^2z-2c^2\bar z)/n(a,c)
\]
since \(a^2-n(a,c)\) is divisible by \(2^{\nu+1}\).
For \(2^r\le j<2^{r+1}\) the binary coefficient
\(\binom{c_0+2F}j\) depends only on the low \(r\)
bits of both inputs, hence has degree at most
\(2(2^r-1)\le2(j-1)\). With \(4F\) the bound is
\(j-2\) for \(j\ge2\), and the first coefficient is
constant. The shift by a multiple of \(2^\nu\) has
zero coefficient except at indices \(2^\nu j\), where
the coefficient is that of the unscaled shift at \(j\).
Vandermonde's formula, subtracting the unchanged term,
proves the weight claim. For \(u,v\) the part lowering
degree by exactly one just decrements the corresponding
binomial index, since the moving coordinate increment
is odd.

The matrix product in these parameters is
\((at-2c\bar w,aw+c\bar t)\). This algebra is commutative
modulo two, and \(R,S\) commute modulo four. Hence group
commutators of the two basic moves lie in \(H_2\),
those of a basic move and \(H_\nu\) lie in \(H_{\nu+1}\),
and those of \(H_\nu,H_\mu\) lie in \(H_{\nu+\mu+1}\).
Consequently interchanging any two difference factors
in an operator commutator gains at least two weights
beyond their sum. Remaining invertible factors preserve
the filtration. The product rule gives the statement
for words.

In characteristic two put
\(P=R+R^{-1}=u^2+u^3+\cdots\), and similarly \(Q\)
using \(v\). All expansions truncate on bounded
degrees. Since \(\mathrm{ad}(u^2)=\mathrm{ad}(u)^2\),
commuting \(P\) or \(Q\) past an operator raises its
weight by at least four. In particular \([P,Q]\)
has weight at least eight, by applying the squared
commutator rule to the terms with exponent two
and the ordinary bound to exponents at least three.
For powers of two define
\(E_s=(P+Q)^s-P^s-Q^s\). Then \(E_2=[P,Q]\) and
\[
 E_{2s}=E_s^2+[P^s,Q^s]+[P^s+Q^s,E_s].
\]
The middle commutator has weight at least
\(8+4(s-1)+4(s-1)=8s\) by iterating the two adjoint
actions on \([P,Q]\). The other terms have weight
at least \(8s\) if \(E_s\) has weight at least \(4s\).
This proves the induction. In particular all mixed
terms combined annihilate \(f_h\) of degree \(4s-1\).

The pure \(Q^s\) kills functions of \(d\) alone.
The pure \(R\) action multiplies \(e+\sqrt{-8}d\)
by \((-1+\sqrt{-8})/3\). Write its \(s\)-th power
as \(a_s+\sqrt{-8}b_s\). Squaring gives \(v_2(b_s)=h\)
and \(a_s=1\bmod4\) for \(h\ge1\). The norm identity
\((1-a_s)(1+a_s)=8b_s^2\) implies \(a_s=1\bmod4s\).
Thus the two arguments \(a_s d\pm b_s e\) are
\(d\pm s\bmod4s\) in some order. The two values of
\(f_h\) sum to \([d=s\bmod2s]\), proving the identity.
The final translation formula works on every function
of \(d\bmod4s\) at the local level.

## A counterexample even when the pure period closes

At \(h=2,m=7\), the fourth power of the rotation
multiplier is \((17+28\sqrt{-8})/81=-1\bmod7\).
Nevertheless at index 31, \(T_3^4\) takes the sum
of the input bits at 2,511 and 279. The former has
positive determinants \(56,168,168,728,728,840,840\)
at the requested level, the latter none. The desired
lowered count at 31 is zero. Thus the scalar identity
fails on the actual series with this odd factor.

## No polynomial of the four-move sum lowers the local test at seven

This stronger statement is about equality of local
functions, prior to summing integral representations.
On the 42 points \(e^2+8(b^2+d^2)=1\bmod7\), use
\(w=[d=0\bmod7]\). Work on their 21 antipodal pairs,
since the sign of the triple is irrelevant to \(w\).
Couple the same four moves to the dyadic variables.
For every \(s=2^h,\ h\ge1\), no binary polynomial
in this coupled \({\cal T}\) sends
\[
  w[d=2s\bmod4s]\quad\text{to}\quad w[d=s\bmod2s].
\]

**Finite certificate.** On the odd component alone
write \(A=R_7+R_7^{-1}+S_7+S_7^{-1}\), with
\(B_d=R_7+R_7^{-1},\ C_d=R_7^{-1}\) and the
corresponding \(B_b,C_b\) from \(S_7\).
Start \(w\) in grade zero and close nested binary
spaces \(V_i\) under these maps, allowing changes
of grade \(-1,0,+1\) for \(A,B,C\) respectively.
Cap the spaces at grade two. The function
\(\texttt{odd_filtration}\) in the [replay](quadratic_hecke_rotations.py)
constructs them by binary elimination and verifies
that grade \(-3\) stays zero. Dimensions in grades
\(-2,-1,0,1,2\) are \(1,4,8,11,12\).

Combine odd grade and binary degree by addition. The
coupled operator is
\[
 A+B_d u+B_b v+C_d u^2/(1+u)+C_b v^2/(1+v).
\]
It drops this total by at least one. On a leading term
depending only on dyadic \(d\), the part dropping it
by exactly one has symbol
\(A+B_d D+C_d D^2\), where \(D\) decrements the
binomial index. It preserves this one-variable form.
After \(j\) leading steps the component in
\(V_i/V_{i-1}\) has binomial index \(4s-1-j-i\).
Keep a vector of the five quotient coordinates.
At \(j=0,\ldots,5\) the nonzero grades are respectively
\[
 \{0\},\quad\{-1,1\},\quad\{-2,0\},\quad\{-1\},
 \quad\{0\},\quad\{-1\}.
\]
The sixth vector is exactly the second, counting from
zero. The fourth vector differs from the initial vector
in \(V_0/V_{-1}\). These are equalities and inequalities
of quotient vectors checked by the finite certificate,
independently audited by the prime-researcher agent.

Until \(j=2s\) the indicated components all have valid
indices. The first nonzero power of a polynomial
therefore fixes its leading degree if this power is
at most \(2s\). The desired output has degree \(2s-1\)
and leading odd coordinate \(w\) in grade zero.
Only first power \(j=2s\) could give that degree,
but \(2s\) is a positive multiple of four, so its
coordinate is the fourth vector. Higher powers have
strictly lower degree. This proves the obstruction.

### Invariant selectors and other wheel factors

The rotations generate a group of order 336 on the
normalized seven-shell and act transitively. Exactly
eight points have \(d=0\). Thus no predicate on this
shell invariant under the individual moves distinguishes
the required plane. At fixed \(d\), \(S_7\) gives
the order-eight circle rotation, with singleton
fibers at \(d=\pm1\). The same holds for \(R_7\)
at fixed \(b\). The finite orbit check uses both.

Even retaining other **invertible** CRT components
cannot make the plane condition invariant. Here is
the group argument for that narrower claim. At an odd
prime \(p\ne3\) the quaternion algebra above reduces
to two-by-two matrices over the field. For example
take \(i\) to the quarter turn and the element
\((0,1)\) to the symmetric traceless matrix with first
row \(a,b\) and \(a^2+b^2=-2\). The four basis images
are independent. The projective action on the norm
shell is by conjugation, with scalar kernel, as can
also be seen on the three trace-zero coordinates.
The order at seven is the full \(\mathrm{PGL}_2(7)\).
Its simple subgroup \(\mathrm{PSL}_2(7)\) of order 168
is already transitive since the stabilizer contains
an element of order eight, impossible in that subgroup.

No group generated on the other factors has this
simple group as a composition factor. The dyadic
and higher congruence kernels are solvable. For
\(H\le\mathrm{PGL}_2(p)\), if \(p\mid |H|\) then
either its Sylow \(p\)-groups have the same fixed
point and it is triangular, or two distinct fixed
points give, after conjugation, both full unipotent
subgroups and hence \(\mathrm{PSL}_2(p)\). If \(p\)
does not divide the order, each nonidentity element
fixes two projective points over the algebraic closure
and nontrivial point stabilizers are cyclic. Double
counting fixed pairs gives
\(\sum(1-1/e_i)=2-2/|H|\) over exceptional orbits
of stabilizer orders \(e_i\). This gives a cyclic
group, a cyclic subgroup of index two, or order at
most 60 by the signatures \((2,3,3),(2,3,4),(2,3,5)\).
Iterating the coordinate kernels gives the assertion
for subgroups of the product.

The image at seven of the kernel fixing all the
other factors must therefore contain
\(\mathrm{PSL}_2(7)\), since otherwise the common
quotient would have it as a factor. This already
moves a detector point off the plane modulo seven,
including when a higher power of seven is required.
An extra three-factor lies outside this invertible
argument.

The **sum** of the moves poses a different question.
One cannot simply drop an additional wheel factor
by an equivariant average. For example modulo 17 the
two rotations have order 16, as the fourth power
above has real part zero. Their two split tori
have disjoint fixed point pairs and different axes.
Thus they preserve neither a common point nor a
common unordered pair. The preceding subgroup argument
gives the full \(\mathrm{PGL}_2(17)\), since its
index-two subgroup has no element of order 16.
The kernel fixing the other prime components contains
\(\mathrm{PSL}_2(17)\) in projection by the same
reasoning. This subgroup acts transitively on the 153
antipodal unit directions, since a point stabilizer in
the full group contains an order-16 rotation. The
sum over those 153 translated detector planes is
zero in characteristic two, as each point occurs
eight times. A linear map intertwining individual
moves and forgetting 17 would give the same image
for all translates, forcing that image to vanish
at this squarefree component. A map intertwining
only the summed operator is a separate question.
The seven-only polynomial obstruction leaves this
larger coupled problem open.

## Measurements and decision

The [replay](quadratic_hecke_rotations.py) used the
[one-core command](quadratic_prefix.md) and tested
5,440 dyadic input pairs against **every** indicator
of the \(d\) coordinate at their respective precisions.
On 2,688, 10,752 and 43,008 mixed states at \(h=1,2,3\)
the simple power disagreed on 448, 3,712 and 16,640
states. The successive powers on the starting vector
had minimal polynomials \(t^9,t^{17},t^{33}\) there,
and \(t^3\) on the odd detector alone. All three
full elimination tests excluded the desired output.
The finite grading proof needs only the 21-point
calculation. The final run on one low-priority M4
thread used 0.28 CPU seconds, 0.33 wall seconds
and 51,363,840 bytes peak. Pilots were extra.

The scalar lowering identity alone also relates a
coefficient at \(N\) to one as far out as \(3^sN\).
At target \(h\ge55365473\), even the binary length
of that index exceeds \(2^{55365473}\). Direct
iteration or expansion cannot meet the
[selection budget](quadratic_single.md). No target
speedup is credited.

