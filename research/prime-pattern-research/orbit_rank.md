# Can a compact digit rule describe a multiplicatively invariant set?

## Protocol · 2026-12-16

The [split study](splits.md) uses a weighted subset stable
under multiplication by a proposed nonresidue. Short unions
of intervals are obstructed by vanishing moments. Test much
more general representations and seek a composite diagnostic.
For a prime \(p=1+nk\) in the plus interval,
\(n=2^m,\ m=166096404\), let \(H\) have order \(n\) in
\(\mathbb F_p^\times\). A multiplier of Jacobi symbol
\(-1\) generates a group containing \(H\).

* Permit arbitrary complex weights constant on \(H\)-cosets
  and nonconstant across them. After centering off zero, try
  bounding all correlations with a simultaneous translation
  and additive phase. Average the operators over \(H\)
  and test a sixth trace moment on \((x,x^{-1})\). Bound
  the energy by a polynomial multiplicity argument for
  intersections of \(H\) with fractional linear images.
  Separate all degenerate maps and zero coordinates.
* Demand complex rank above \(2^{300000}\) on a cut
  in every ordering of the input bits, even if only the
  first half of the nonzero residues is represented.
  Try nonnegative column weights from differences of
  independent digit strings to control the Fourier error.
  Price a deterministic or linear digit representation.
  Look for disproof by an inexpensive low-rank invariant
  on a composite and identify the cost of obtaining it.
* Use the first prime in the plus interval for each
  \(s=3,4,5,6,9\). At \(n=2^s\) test all translations
  and the invertible fractional linear maps with coefficients
  in \(\{-2,-1,0,1,2\}\) except scalings and reciprocal
  scalings. Through \(s=6\), count the second and third
  energies exactly. At \(s=3,4\) independently count
  the last pairs by the two sum equations. Compare the
  exact sixth trace bound to the computed spectrum of
  the averaged unitary operators at \(s=3,4\) for
  nonzero parameter pairs from \(1,2,3\). Use numerical
  tolerance \(10^{-8}\) only for these spectral controls.
* For the digit masks check every partition of the lowest
  \(2s-2\) bits at \(s=3,4,5\) with at least one free bit.
  Compare the allowed supports and Fourier norms to direct
  transforms on the small fields. For indicator functions
  of individual cosets at these primes record the minimum
  rank of the balanced cuts, proving lower bounds by exact
  reduction modulo an auxiliary prime. Negative controls
  should include a constant and a composite with a known
  proper divisor. Reject any failed identity or threshold
  before claiming a target bound. No fitting or reserved
  prime-ranking data.

### Additional controls before measurement

An independent review suggested a stronger third-energy
bound using the entire simultaneous fiber of three elements
on a plane cubic. Check the reduction to the cubic and its
singular points on the same small triples, and check the
multiplicity and degree inequalities at the target by
integer powers. A second refinement mixes translated
triangular masks. Check the exact mixture and its bit-loss
distribution for all run lengths 1 through 10 against
direct counts. Seek a lower bound on global squared error
in addition to exact rank. Include sign eigenvectors for
the [cycle test](cycle_bit.md).

## Statement

Let \(n=2^m,\ n^2/2<p=1+kn<n^2\) with \(p\) prime
and \(k\) odd. Write \(H\) for the subgroup of order
\(n\). Let \(f\) be any complex function on
\(\mathbb F_p^\times\), nonconstant and invariant under
\(H\). This includes the symmetric indicator of every
nonempty proper half-set stable up to sign under a
quadratic nonresidue. The bounds also hold for a nonzero
weight transforming by a nontrivial unit-modulus character
on a subgroup \(H'\subseteq H\) of index at most \(2^{79}\).
In the half-interval conclusions assume \(f(-x)=f(x)\).

Represent the values by the binary digits of the integer
index. A cut uses the digits before it as the row index
and those after it as the column index, in any fixed bit
ordering. On either all nonzero residues or just the
first half, with arbitrary entries elsewhere, the
following hold.

* Some cut has complex rank greater than
  \(2^{4429199}\). In ordinary high-to-low or low-to-high
  order the bound is \(2^{7381999}\).
* At a fixed cut depending only on the bit ordering, every
  approximation of rank \(J\) has squared error divided
  by the centered squared norm at least
  \[
   1-\frac{J+1}{2^{3100000}}-2^{-2044}.
  \]
  Both sums are over the specified domain. This normalization
  charges errors against the actual variation of the signal.

These are bounds on ordinary complex linear representations.
They apply to integer and real matrix products on the digits
and to deterministic reading of those digits once in the
specified order. They leave open special scalar algorithms
and representations over finite fields. Even the weaker
approximation bound precludes a literal list of the required
states at one bit per state.

## The correlation estimate

Let \(w=f-\overline f_{\rm av}\) off zero, subtracting
the average over nonzero inputs, and set \(w(0)=0\).
In the character case the average is already zero. Write
\(e_p(u)=\exp(2\pi i u/p)\), and
\[
 (W_{a,b}w)(x)=e_p(bx)w(x+a).
\]
We will show that for \((a,b)\ne(0,0)\)
\[
 |\langle w,W_{a,b}w\rangle|
 \le 2^{80} n^{-1/15}\|w\|_2^2.
 \tag{1}
\]
For the full \(H\) alone the constant can be two. This
simultaneous estimate lets us choose a restricted set of
columns without a separate character expansion for each
coset.

### Intersections and the two single-coordinate cases

Put \(z=n^{1/3}\), an integer power of two here. If
\(F(X)=(aX+b)/(cX+d)\) is invertible and is neither
a scaling nor a reciprocal scaling, at most \(4z^2\)
elements of \(H\) map into \(H\). Invert \(F\) in
the multiplicative sense if necessary to put its zero
at a finite nonzero point. Use the auxiliary function
\[
 \sum_{0\le i<z^2,\ 0\le j,k<z}
       c_{ijk} X^{i+nj} F(X)^{nk}.
\]
Apply \(X(aX+b)(cX+d)\partial_X\) successively.
At each step the multiplier of a summand gains at
most two in polynomial degree. On the intersections
\(X^n=F^n=1\). Making the first \(T=z^2/2\) expressions,
including order zero, vanish there by polynomial
identities costs at most \(z^2T+T(T-1)<z^4\) linear
constraints. A nonzero coefficient choice gives a nonzero
function. At the zero of \(F\), the first occupied
\(k\) has as coefficient a nonzero polynomial with
at most \(z^3=n\) terms and distinct exponents below
\(p\). By the [Vandermonde argument](splits.md) it
cannot vanish to order \(n\), so higher groups cannot
cancel it. After clearing denominators its degree is
below \(2z^4\). Each common point has multiplicity at
least \(T\), proving the bound.

In particular if \(r(u)=|H\cap(H+u)|\), then
\(E_2=\sum_u r(u)^2\le n^2+4n^{2/3}n^2\le5n^{8/3}\).
Write \(H_0=H\) or \(H'\), of order \(n_0\). Its
energy is at most \(E_2\). For any \(b\ne0\) a Fourier
coefficient of its indicator repeats at every frequency
in \(bH_0\). The fourth moment therefore gives
\[
 \left|\frac1{n_0}\sum_{h\in H_0}e_p(bh)\right|
 \le(pE_2/n_0^5)^{1/4}
 \le 5^{1/4}2^{5\cdot79/4} n^{-1/12}.
\]
This is below the bound in (1) at the target. Averaging
over \(H_0\) leaves the correlation unchanged since the
two character factors cancel. For pure modulations use
the bound pointwise away from zero, since \(w(0)=0\).
For pure translations use the same argument on the
additive Fourier transform, whose zero mode vanishes
by centering.

### The mixed case reduces to a plane curve

For \(ab\ne0\), average the operators
\(W_{a/h,bh}\) over \(H_0\), obtaining \(A\).
Products of these operators have their two indices
added up to a scalar of modulus one, and their trace
vanishes unless both indices vanish. Expanding the
unnormalized trace gives
\[
 \|A\|^6\le\operatorname{Tr}((A^* A)^3)
 \le p E_3/n_0^6,
\]
where \(E_3\) counts pairs of triples from
\(\{(x,1/x):x\in H\}\) with equal vector sums. Enlarging
from \(H_0\) to \(H\) only increases this count. Since
\(-1\in H\), one can equivalently count sextuples with
sum zero.

An elementary first bound fixes three elements with
sums \(S,T\), then a fourth \(u\). The two remaining
elements must have sum \(-(S+u)\) and reciprocal sum
\(-(T+1/u)\). Except when both vanish, their product
must be \(u(u+S)/(1+Tu)\) when a pair exists. For
\(ST\ne1\) the fraction \((u+S)/(1+Tu)\) is subject
to the intersection bound. The case \(S=T=0\) is
impossible. The three elements would have the same
cube and cubing is injective on \(H\), contradicting
their sum for \(p>3\). Also \(ST=1\) is equivalent to
one opposite pair, by
\[
 xyz(ST-1)=(x+y)(y+z)(z+x).
\]
There are at most \(3n^2\) exceptional triples, each with
at most \(3n\) completions. Other triples have at most
\(8n^{2/3}\). This gives \(E_3\le8n^{11/3}+9n^3\),
already enough for a large rank bound.

### Stronger bound from the whole triple

Fix \(ST\ne1\) and take \(S\ne0\), exchanging the
coordinates if necessary. Set \(Z=S-X-Y,\ M_0=XYZ\) and
\[
 C=XY+YZ+ZX-TXYZ
   =(1-TX)Y(S-X-Y)+X(S-X).
\]
This curve is absolutely irreducible. As a quadratic in
\(Y\) its coefficients have no common factor and the
discriminant
\((1-TX)(S-X)((1-TX)(S-X)+4X)\)
has a simple zero at \(X=S\). Its degree is at most
three, allowing the conic case \(T=0\).

Let \(B=\lfloor(2n)^{1/5}\rfloor,\ L=\lfloor B^3/9\rfloor\).
Form
\[
 \Psi=\sum_{0\le i,j,k<B} P_{ijk}(X)\,g_{ijk},
 \qquad
 g_{ijk}=(X^iY^jZ^k)^n,\quad \deg P_{ijk}<L .
\]
Use the tangent derivation
\(\partial=C_Y\partial_X-C_X\partial_Y\).
For each summand \(Pg\), the expression
\[
 R_\ell=M_0^\ell g^{-1}\partial^\ell(Pg)
\]
is polynomial of degree at most \(L-1+4\ell\).
Indeed the recurrence applies \(M_0\partial\) and adds
the multiple \(M_0(\partial g)/g-\ell\,\partial M_0\),
whose degree is at most four. Impose
\(\sum R_\ell=0\bmod C\) for \(0\le\ell<L\).
Polynomials of degree at most \(d\ge1\) modulo this
curve have dimension at most \(3d\) by subtracting
multiples of \(C\). Thus the number of conditions
is at most \(9L(L-1)<LB^3\).

**Nonvanishing.** At the three smooth points with coordinates
\((0,0,S)\) and permutations, the valuations of
\((X,Y,Z)\) are \((1,1,0)\) and permutations. This
follows from the linear terms of \(C\) in local coordinates.
The three pair sums of \((i,j,k)\) distinguish its entries.
Suppose the nonzero summands \(P_{ijk}g_{ijk}\) admit a
linear dependence on the curve. Take a minimal dependence
over the algebraic closure, and choose one of these
points where the slopes \(\operatorname{ord}(g_{ijk})/n\)
differ. The least slope group is independent by minimality
and has \(l\le B^2\) members.

The Wronskian of this group using derivative orders
\(0,\ldots,l-1\) is nonzero. Any nonzero combination on
the curve has order at most \(3(L-1+3n(B-1))<p\)
by plane Bézout. Change basis to give distinct local
orders. The leading determinant is a falling-factorial
Vandermonde, nonzero since the orders are distinct
modulo \(p\) and the tangent derivation is a unit times
the local derivative at this smooth point.

Normalize the determinant by multiplying row \(\ell\)
by \(M_0^\ell\) and dividing each column by its \(g\).
The result is a nonzero polynomial on the curve of
degree at most \(l(L-1)+2l(l-1)\). Bézout bounds its
order at this point by \(3B^2 L+6B^4<n\). On the
other hand, before normalizing, replace one column by
the combination of the least slope terms in the
dependence. Its function equals a combination of higher
slopes and has order at least \(n\) above their common
minimum \(n\) times the least slope. Each derivative
costs at most one in order while \(M_0\) has order two.
After normalization the determinant must vanish to order
at least \(n\), a contradiction. In particular the
auxiliary function obtained above is nonzero on the curve.

At an \(H\)-triple all \(g_{ijk}=1\) and \(M_0\ne0\).
At a smooth point the imposed conditions therefore give
multiplicity at least \(L\), as \(L<p\). In the torus
a singular point requires \(X^2=Y^2=Z^2\), by differentiating
\(C/M_0\). Mixed signs force \(ST=1\), leaving at most
the all-equal point. Another application of Bézout bounds
the fiber size by
\[
 1+3(L-1+3n(B-1))/L \le 4+81n/B^2.
\]
Including the exceptional fibers gives
\[
 E_3\le n^3(13+81n/B^2)<64 n^{18/5}
\]
using \(B\ge0.99(2n)^{1/5}\). The trace bound and
\(p<n^2,\ n_0\ge n/2^{79}\) prove (1).

## Exact rank from a translated difference

Use only the prefix \(0\le x<2^{2m-2}\), fixing any
higher digits to zero. In the chosen reading order cut
after the first \(r\) of these low digits. There are
\(R=2^r\) row values \(u\). Column values are integers
with zeros on the row digits, so \(u+j\) is ordinary
addition with no carries. The column digits come in
\(s\le r+1\) consecutive runs in positional order.
Reserve the highest bit of each run to form a positive
center \(c\). Let \(Y\) vary freely on the other column
bits. For uniform independent \(y,y'\in Y\) the law
\(\mu\) of \(j=c+y-y'\) uses only allowed positive
columns. Each run of length \(\ell\) contributes an
integer in \([1,2^\ell-1]\). For the unnormalized
Fourier transform of this probability measure,
\[
 \sum_{b\bmod p}|\widehat\mu(b)|
 =\sum_b|\mathbb E_{y\in Y}e_p(by)|^2
 =p/|Y|<2^{2+r+s}.
\]

Normalize the weighted Gram by
\[
 G_{uv}=\frac{p}{\|w\|^2}\mathbb E_{j\sim\mu}
        w(u+j)\overline{w(v+j)}.
\]
Fourier inversion and (1) give
\(\lvert G_{uv}-1_{u=v}\rvert\le
 \varepsilon=2^{82+r+s-m/15}\).
Only the zero-frequency diagonal term is excluded
from (1). In particular \(\|G-I\|_F^2\le R^2\varepsilon^2\),
which bounds its nullity since each kernel direction
contributes one. For \(r=4429200\) one has
\(R\varepsilon^2<2^{-20}\). For either natural order
there is just one run, allowing \(r=7382000\).
Centering costs at most one rank on these entries.
This proves the two exact bounds.

## Approximate rank on the whole domain

Fix the highest 2,048 bits, padding leading digits
if needed. Choose the cut after the first \(r=3100000\)
remaining digits in the given order. For each complete
prefix block of length \(W=2^{2m-2048}\) this restricts
the same cut, and block translation only changes Fourier
phases. To treat the unweighted error on such a block,
write the uniform measure on its free column digits
as a mixture of translated differences.

For a free run of size \(L=2^\ell\) use the triangle
\(\tau_C(x)=\max(1-|x-C|/C,0)\). On integer inputs,
\[
 1_{[0,L)}(x)=\tau_{L/2}(x)
 +\tfrac12\sum_{C=L/4,L/8,\ldots,1}
      (\tau_C(x)+\tau_C(L-x))+1_{x=0}.
\]
The two sides agree by summing the geometric series
on each dyadic interval. A normalized triangle is a
translated difference of two uniform strings of length
\(C\). The loss \(\log_2(L/C)\) in bits per component,
counting the singleton as \(C=1\), is a geometric
waiting time for one fair-coin success truncated at
\(\ell\). The sum \(K\) of independent losses over at
most \(r+1\) runs is dominated by the waiting time
for \(r+1\) successes. Discard \(K>6350000\).
Hoeffding's inequality for the equivalent binomial
experiment costs less than \(2^{-2500}\) mass. The
all-singleton term is discarded, so the retained
columns exclude zero even in the first block.

For each retained distribution the Fourier norm is
below \(2^{2048+r+K}\). Its Gram error satisfies
\(\sqrt R\varepsilon\le
2^{2048+3r/2+K+80-m/15}<2^{-70000}\).
For a matrix approximating \(f\) with rank at most
\(J\), subtracting the same mean gives rank at most
\(J+1\). Project off its column space in the \(R\)
row coordinates, using an orthogonal projection \(P\).
The normalized squared loss on the retained distribution
is at least
\[
 \operatorname{Tr}(PG)/R
 \ge 1-(J+1)/R-\sqrt R\varepsilon,
\]
by Frobenius Cauchy–Schwarz. Multiplying back by
\(W\|w\|^2/p\) gives the bound on the block sum of
squared errors after mixing, with the retained mass
factor. Sum over all complete prefix blocks. The
length lost is below \(W\), or a fraction at most
\(2^{-2046}\) using \(p/2\) for the half case.
The even symmetry gives exactly half the centered
norm squared on that half. Combining the losses gives
the stated global approximation bound.

## Checks and a composite contrast

Run [python3 -B orbit_rank.py](orbit_rank.py) and
[python3 -B orbit_check.py](orbit_check.py). For group
orders 8, 16, 32, 64 and 512 the first primes were
41, 241, 673, 2113 and 133633. The 464 fractional
linear presentations per field gave maximum intersections
6, 2, 4, 10 and 10. The four smaller third energies
were 5120, 50560, 446720 and 3842560. Separate last-pair
counts agreed at the two smallest orders. The largest
computed sixth traces were 0.563958 and 0.599223,
below 0.80078125 and 0.72628022 from exact counts.
All 333 mask transforms and 2,046 triangular-mixture
positions passed. The 1,800 balanced indicator matrices
had ranks over the binary field in ranges 1–3, 1–6
and 4–10. These are lower bounds on their complex ranks
by reduction of integer minors. The tiny orders are
outside the target numerical thresholds.

On \(N=145=5\cdot29\), the indicator of multiples of
five is stable under the Jacobi-negative multiplier
seven and has rank five on the tested cut. A constant
has rank one. The example uses a known factor. More
generally a nonconstant periodic binary function of
period \(d\mid N,\ d<N\), has total \(S=(N/d)s\)
with \(0<s<d\). Computing \(\gcd(S,N)\) gives a
proper factor. A compact exact integer digit rule would
also permit this sum by contracting its digits over
\([0,N)\). Finding such a rule remains open.

Two independent reviews verified the intersection and
trace method and supplied the cubic and mask refinements.
Apple M4, 0.34 CPU seconds combined, 0.41 s summed wall
time and peak RSS under 42 MiB. These bounds exclude
a route to representing an invariant. No per-test or
prime-yield discount to the TF26 estimate follows.
