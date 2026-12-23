# Exactly which smaller denominators occur?

[Protocol and fraction](quadratic_fraction.md) ·
[Three-square and lift replay](quadratic_denominator.py)

For **each** original wheel-admissible first coordinate
\(A\), before the determinant condition, the fraction
of smaller odd denominators occurring in at least
one integer representation differs from
\[
                      \frac{5\pi\sqrt A}{12T}
\]
by less than **\(3.881\cdot10^{-10}\)**. Here
\(T=2\sqrt X\). This gives approximately **56.68123%**
in the original interval. It counts the occupied
denominators without listing them, with no prime
distribution assumptions. It leaves more than
\(2^{83048209}\) at the target. The same percentage
does not describe the retained prime labels.

## One real coordinate and one three-square norm

Write \(S=T/2,\ u=Np<S,\ v=Nq=T-u\) and use
\(\lambda p=q+Sd\) from the fraction. Indeed
\(\lambda p=(1+S)q\bmod T\), so \(d=q\bmod2\).
Put \(\eta=\lambda p\bar q=v+S d\bar q\).
Then \(N\eta=Auv\) and its imaginary coordinates
are multiples of \(T\). With \(M_0=(A+1)/T\),
taking the norm of \(\lambda p\) gives
\[
 \Re(d\bar q)=M_0u-1-(T/4)Nd,\qquad Nd=v\bmod4 .
\]
Since \(|\Re\eta|\le\sqrt{Auv}<T^2/4\), the real
coordinate is forced. With brackets denoting centered
reduction the formula is
\[
 c=[S+((A-1)/2+T^2/8)u]_{T^2/2},\qquad
 L_u=(Auv-c^2)/T^2,\qquad
 \eta=(c,Tw_1,Tw_2,Tw_3),\quad |w|^2=L_u .
\]
The expression for \(c\) comes from substituting the
congruence for \(Nd\), so it also determines that
norm. The expanded formula below proves integrality
of \(L_u\) on the original law. More generally the
square of the displayed representative for \(c\)
is \(Auv\bmod T^2\) for \(2T\mid A+1,\ T\ge8\),
by direct expansion.

Conversely take any such ternary point. Split
\(\eta=\lambda h_0\) at norms \(A,uv\), allowing all
left divisors up to right units. Then split
\(h_0=p\bar q\), unique up to simultaneous right
units since \((u,v)=1\). The real congruence gives
\(\eta=(1+S)v\bmod T\). Multiplication on the
right by the inverse of \(\bar q\) gives the exact
fraction condition. Thus this construction recovers
all four-square points up to right units.

### Counting the content branches

For a fixed \(\eta\) the number of right-unit classes
of \(\lambda\) is exactly
\[
             \sigma\big(\gcd(A,uv,\mathrm{content}(\eta))\big).
\]
To prove this, count the right ideals of norm \(A\)
containing \(\eta\) in the integer Hamilton order.
At an odd prime the order is the matrix order, with
ideals corresponding to column lattices. All ideals
of odd norm \(A\) are principal by the same
[ideal count](quadratic_neighbor_rank.md) using
\(8\sigma(A)\) points and eight units. Write \(a,b\)
for the valuations of \(A,uv\) at a prime and \(c_0\)
for the valuation of the content. In Smith coordinates
the two columns generate the diagonal lattice with
exponents \(c_0,a+b-c_0\). We need subgroups of
index \(p^a\) containing this lattice. Equivalently
count subgroups of order \(p^b\) in its finite
quotient. Duality lets us count order \(p^l\)
where \(l=\min(a,b)\le a+b-c_0\). If the intersection
with the first cyclic factor has order \(p^i\), the
projection to the second has order \(p^{l-i}\).
For each \(0\le i\le\min(c_0,l)\) the graph into
the first factor modulo the intersection has
\(p^{\min(l,c_0)-i}\) choices. The sum gives the
claimed divisor factor. This includes imprimitive
points. The existence criterion for \(u\) alone
is precisely Legendre's three-square test on \(L_u\),
including zero.

When \((A,\mathrm{content}(\eta))=1\) the ideal is
\(\eta\mathcal H+A\mathcal H\), where \(\mathcal H\)
denotes the integer Hamilton order. At every prime
of \(A\) the smaller Smith exponent is zero. Find
a shortest vector as in the [two-shell inverse](quadratic_neighbors.md).
Otherwise a genuine multiplicity can occur. At
\(T=16,A=63,u=7,\eta=(-63,0,0,0)\) the two canonical
vectors \((-7,-1,2,3)\) and \((1,-5,-6,-1)\)
both give determinant 32. Their pairs at 1,921 are
\((43,3),(11,15)\). This control precedes the wheel.

### Read a proposed label on a primitive residue

For a true signed value \(z\) divisible by eight
and coprime to \(A\), set \(W=\lambda j\bar\lambda\).
For each \(h=i,j,k\) take \(Y_h=\eta h\bar\eta\).
Modulo \(A\) these are parallel to \(W\). In fact
the cross product of two pure vectors after
conjugation by \(\lambda\) gains the factor \(A\)
in addition to the conjugation. When the content
of \(\eta\) is a unit at \(A\), at every prime
of \(A\) its reduction is a nonzero rank-one matrix.
The map \(h\mapsto\eta h\bar\eta\) there has nonzero
image on the pure space, since it has rank one
on the full matrix algebra and kills scalars.
As \(W_i+W_k=2z\) is a unit, the outer-coordinate
sums of the three images together generate the unit
ideal modulo \(A\). Combine them by Bézout to get
a vector \(Y\) of outer sum one. Then \(W=2zY\bmod A\).

The odd \(W_j\) and even \((W_i-W_k)/2\) each have
a unique parity-compatible lift in \((-A,A)\) for
a true label. Reject a missing lift. Their squares
with weights 1 and 2 must sum to \(A^2-2z^2\).
Taking absolute values and halving the second gives
a positive square pair. This is a necessary check
and a way to recover a pair at a supplied label.
The full inverse and normalization are needed for
an exact labeled stream, including content cases.

## Uniform density on the original law

Use \(F=2^{110730950},\ A=F\alpha-1,\ P=T^2/F=2^{55365474}\),
\(J=F/2,\ K=\alpha+P/4,\ g=(K,P),\ P'=P/g\).
The original interval gives
\(0<\alpha-3P/16\le P/2^{32}\), hence
\(2^{32}\le P'\le P\). For odd \(0<u<S\) put
\(\ell=[Ku]_P,\ n=(Ku-\ell)/P\). Then
\[
 \begin{split}
 c&=S-u+J\ell,\\
 L_u&=(u^2-1)/4-un+S(\alpha u/P-u/4+n)
                         -F\ell^2/(4P).
 \end{split}
\]
The first expression is centered because \(\ell\)
is an odd multiple of \(g\) strictly inside the
half-period and \(J>S\). Each of the \(P'/2\)
possible residues fixes one progression of \(S/P'\)
denominators. On \(u=u_0+P'j\) the quotient \(n\)
increments by the odd integer \(K/g\). The displayed
quadratic in \(j\) has integral coefficients, odd
linear term and even quadratic term. In particular
the difference between its values at two indices
has exactly the valuation of the index difference.
This is a permutation modulo every power of two.

Write \(x=u/S,\ y=\ell/P,\ a=\sqrt A/T\).
Nonnegativity is exactly
\[
           |y+(1-x)/T|\le a\sqrt{x(2-x)}.
\]
At fixed \(y\) this cuts one interval in \(x\).
Replacing its progression count by length has
absolute error at most one per residue. The \(y\)'s
form the midpoint grid of step \(2/P'\) on
\([-1/2,1/2]\). At fixed \(x\) the interval is
inside that range since \(a<0.434\). Replacing
the grid by length costs at most \(2/P'\) in
fraction. The continuous area is
\(\int_0^1 2a\sqrt{x(2-x)}\,dx=\pi a/2\).

Within each nonnegative interval, every forbidden
shape \(4^j(8b+7)\) excludes exactly one residue
of progression indices modulo \(2^{2j+3}\).
The excluded densities sum to \(1/6\). Only
\(j<\log_2 T\) can occur since \(L_u<T^2\).
Rounding costs at most \((\log_2 T)P'/S\) plus
a tail below \(T^{-2}\), together less than
\(2^{-27682709}\). This proves the stated bound
from \((5/6)(2/P'+P'/S)+2^{-27682709}\).

### How often might a denominator require branching?

For a nontrivial multiplicity an odd prime \(p\mid A\)
must divide both the content and \(uv\). If it
divides the content and avoids \(uv\), then the
cofactor \(h_0\) in the inverse is locally
invertible, forcing all coordinates of
\(\lambda\) to vanish at this prime. The desired
coprime determinant excludes such points.
For each of the two choices
\(u=0,T\bmod p\), the equation \(c=0\bmod p\)
fixes one residue of \(\ell\). The fraction of
all denominators subject to that pair of conditions
is at most \((1/p+2/P')(1/p+P'/S)\), first on the
grid and then on the progression. Summing both
choices and using [the reciprocal bound](quadratic_fiber.md)
\(\sum_{p\mid A}1/p<0.086219609\) gives **less than
\(5.22\cdot10^{-9}\)**. This bounds the fraction
of denominators where the branch may be needed.
All their actual records and costs must still be
counted.

## Checks and cost

Run [the ternary checks](quadratic_denominator.py)
with the [one-core command](quadratic_prefix.md).
At 15 norms, 72 of 170 denominators occurred.
The 4,521 ternary points included 89 with a
nontrivial divisor factor and gave exactly 6,944
unit orbits. The direct pair check recovered 780
labels with 880 Bézout steps, keeping 256 content
labels separate. All matched. The progression test
covered 97,920 denominators and 896 progressions
through \(T=65536\). Prime-researcher independently
derived the forced real coordinate, content example,
permutation argument and area estimate.

The formula eliminates about 43.32% of denominator
visits if the survivors can be generated directly.
Even one bit per remaining denominator exceeds
the entire [selection budget](quadratic_neighbors.md).
Ternary generation, the inverse and filtering are
additional. No change to the direct 50% estimate.
