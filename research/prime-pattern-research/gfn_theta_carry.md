# The two high indices left by a full low-residue test

## Protocol before checking the bound · December 21, 2026

At a single [shift-48 input](gfn_circle_large_shift.md#candidate-supply-and-proof)
test separating the two square exponents after filtering their sum
on **all** trailing bits of \(N-1\) and the complete 32-bit odd
progression screen. Use the actual clipped 64-bit aggregate, with
any nonzero evaluation point. Allow summation of both low carries
inside a high-index cell. Restrict to points very close to the
target radius near the direction \((3/5,4/5)\). The hypothesis
is that even the restricted two-index coefficient array requires
more than \(2^{39000000}\) separated products at relative radius
error below \(2^{-9999996}\). Seek also a bound at the narrower
relative width \(2^{-14999996}\). This concerns methods forming
a sum of products in two high indices. An algorithm asking only
for the final total on its one or two diagonals could avoid
this intermediate array.

* Count the edges at \(\nu_2(a)=3\) in a small rectangle by
  complete Fourier sums. Use exact rotations preserving the
  full modulus and the low mask. Check the tangent constraint,
  square-root counts and AP discrepancy on small powers of two.
  Compare explicit Fourier sums with the stationary bound and
  verify the main term on every translated full period.
* Bound losses from repeated pairs in one cell by the
  midpoint equation, allowing both possible low carries.
  Count possible chords, handle even square roots and require
  agreement of actual multiplicities with the projection proof.
  Use a row-basis support count to convert surviving singleton
  cells to rank. Test arbitrary binary extension weights and
  ordinary binary parity with exact elimination. Challenge
  the assumption that a repeated cell has a single norm.
* For the Fourier checks use k = 6 through 12, every
  conductor and a deterministic grid of both frequencies.
  Use AP steps 1, 3, 5 and 15. For the geometric checks use
  h = 5 through 9, X an odd multiple of \(2^h\) between
  \(2^{2h}/16\) and \(2^{2h}/2\), W = 1 or 3. Restrict
  the intervals to center plus or minus \(X/16\). Use
  a smaller and a larger diagonal window when needed to
  expose actual collisions. If the matched finite boxes
  have no jump by Q, retain that outcome and supply a
  separate constructed example. This is a representation
  test with no training, search or physical prime labels.

## A bound for the combined high-index array

Fix one of the [screened shift-48 inputs](gfn_clipped.md#supply-and-independent-checks).
Write \(X=(2^{48}D_0)^{2^{21}},\ N=X^2+1\),
\(2^{166096403}\le X<2^{166596420}\),
\(M=2^{201326592}\) and \(Q=MW\), where W is **any** positive
odd integer at most \(2^{1600}\). In particular the product
of all 44 progression primes through 32 bits fits. For positive
even a and positive odd b with \(a^2+b^2\equiv N\bmod Q\),
form the matrix with rows \(i=\lfloor a^2/Q\rfloor\) and
columns \(j=\lfloor b^2/Q\rfloor\). In each cell add the
[clipped weight](gfn_circle_large_shift.md#a-single-output-word)
\(\lambda^{\min(\nu_2(a),55532141)}\) for every such pair
in the region, in a field of characteristic two. Here
\(\lambda\ne0\) is arbitrary. Combine both possible low carries.

Put \(R=10000000\) or \(15000000,\ \delta=2^{-R}\).
Use intervals centered at \(3X/5,4X/5\) with halfwidth
\(\delta X\). The matrix restricted to this rectangle has rank
greater than \(2^{40399425}\) or \(2^{30399425}\), respectively.
The same lower bounds hold if we select the rows and columns
touching those intervals and include **all** points in their
cells. In fact their coordinates remain between \(X/2\) and X,
within \(2\delta X\) of their centers. Indeed a change within
a high square bucket changes the square by less than Q and
the coordinate by at most \(2Q/X\) from an inner point.
Here \(D=\lceil Q/X\rceil\le2^{35231789}\ll\delta X/2\).
The distance from the target radius \(\sqrt N\) is less
than \(16\delta X\) by the triangle inequality. The endpoint
is absent.

### Many points in the inner box

Count just the points with \(a\equiv8\bmod16,\ a\equiv X\bmod W\)
and \(b\equiv1\bmod W\). The last two conditions give two
arithmetic progressions with lengths \(n_a,n_b\) between
\(\delta X/W\) and M. Modulo M we need membership in
\[
 S=\{(a,b):a\equiv8\bmod16,\ a^2+b^2\equiv1\bmod M\}.
\]
There are \(M/4\) points, since each allowed a gives four
odd square roots. The main term \(n_a n_b/(4M)\) is at
least \(2^P\) where
\[
 P=2(166096403-R-1600)-201326592-2.
\]
The error is at most \(320\sqrt M(1+\log M)^2<2^{100663361}\),
where log is natural. This is smaller than the main term
even at the narrower cut, where \(P=100863012\).

To see the error bound, consider a frequency \((u,v)\) of
exact conductor \(K=2^k>1\), at least one component odd,
with phase \((ua+vb)/K\). Its complete exponential sum over S
has absolute value at most \(32M/\sqrt K\). The trivial bound
covers \(k<6\). For the other k put \(c=\lfloor k/2\rfloor+1\).
Rotation with cosine and sine
\[
 \frac{(1-t^2,2t)}{1+t^2},\qquad t=2^{c-1}l
\]
permutes S modulo M by its exact norm and its residue modulo 16.
Modulo K this pair is \((1,2^c l)\) since \(2c-1\ge k\).
Average over \(l\bmod 2^{k-c}\). The only terms left have
\(ub=va\bmod 2^{k-c}\). Thus v must be odd, and substituting
\(a=(u/v)b\) in the norm leaves at most four b classes and
their corresponding a classes modulo \(2^{k-c}\).
Each class lifts to at most \(4M/2^{k-c}\) points by choosing a
and taking square roots. This gives the stated bound.

In Fourier inversion normalized on M the mass of the nonzero
progression coefficients on the K grid is at most
\((K/M)L\) with \(L=1+\log M\). Multiplication by W permutes
the grid, and a geometric sum at distance \(j/K\) from the
nearest integer has magnitude at most \(K/(2j)\) before
normalization. Each zero coefficient is at most one.
The two-variable mass at conductor K is therefore at most
\(2LK/M+L^2(K/M)^2\). Multiplying by the complete sum
bound and summing over dyadic K through M gives the claimed
error, using \(\sum\sqrt K<4\sqrt M\) and
\(\sum K^{3/2}<2M^{3/2}\).

### Loss from repeated cells

Two distinct points in one cell have norm difference
\(\epsilon Q\) for \(\epsilon\in\{-1,0,1\}\).
Both coordinates must change since a change in just one
square has magnitude less than Q. The differences \((u,v)\)
are even and have magnitudes less than D, since each pair of
corresponding coordinates sums to more than X. Put
\(g=\gcd(u,v),\ (r,s)=(u,v)/g,\ A=r^2+s^2\). For the
integer midpoint C define \(B=C\cdot(r,s), Z=C\cdot(-s,r)\).
The norm difference fixes \(B=\epsilon Q/(2g)\). Averaging
the two norms gives
\[
 Z^2\equiv A(1-(u^2+v^2)/4)-B^2\pmod{M/2}.
\]
The term \(B^2\) vanishes modulo \(M/2\), since either B
is zero or \(\nu_2(B)\ge201326592-1-35231789\).
If A is even, both r and s are odd and A is two modulo four.
Then \((u^2+v^2)/4=(g/2)^2 A\) is even, contradicting
the square congruence modulo four. Thus A is odd.

The integer \(1-(u^2+v^2)/4\) is nonzero since both
differences are nonzero even integers. Its magnitude is at
most \(D^2<M/2\). Therefore \(2^e\le D\) with
\(e=\nu_2(Z)\). Removing \(2^{2e}\) and taking odd square
roots leaves at most four classes of Z modulo \(M/2^{e+1}\).
The two projections determine C modulo that same modulus
because the determinant A is odd. On the exact B-line one
coordinate is injective, so each class gives at most
\(1+2DX/M\le5W\) possible locations, using \(X<M\).
There are fewer than \(4D^2\) directed differences and three
jumps. Deleting both ends of every repeated pair removes
at most \(480WD^2<2^{70465187}\) points. This bound permits
a second point of any valuation, even outside the original
inner rectangle when the whole cell is used.

### From support to rank

More than \(E=2^{P-2}\) selected singletons remain. Each
contributes a nonzero entry at any nonzero evaluation point.
For fixed b there are at most 32 possible selected a, since
division of \(a^2\equiv1-b^2\bmod M\) by 64 leaves four
odd roots modulo \(M/64\), each with eight lifts for \(a/8\)
modulo \(M/8\). Here \(X<M\). Each column has at most D
choices for b, so there are more than \(E/(32D)\) nonzero
columns. A row has at most D choices for a and at most four
choices of odd b for each a. A row basis must cover every
nonzero column. The rank thus exceeds \(E/(128D^2)\), giving
the two exponents above.

This rules out a short sum of separated products representing
these two high indices, including a representation that splits
the low carries and then adds them, by subadditivity of rank.
The final answer uses only specific diagonals with the matching
carry. The bound leaves open algorithms specialized to those
diagonals, other pruning, and direct evaluation of the scalar.

## Checks and cost

The [replay](gfn_theta_carry.py) uses exact cyclotomic coefficient
differences to check the complete sums. It verified 2,793
frequencies and 84 progression rectangles. The geometry panels
had 72,713 pairs, 14,158 selected singletons and 1,302 exact
eliminations at the three nonzero points of the four-element
field, with maximum rank 619. No repeated cell appeared in
those boxes. A wider independent search supplied both chord
controls now in the replay.

* \(X=448,\ W=3\), points \((424,287),(428,281)\)
  have equal norm, \(A=13,\ Z=1846\).
* \(X=3712,\ W=11\), points \((3008,2047),(3016,2079)\)
  have a positive jump by Q, \(A=17,\ Z=-9985\).

The prime-researcher separately checked 208 exact rotation
permutations and 840 primitive frequencies for six through
eleven modulus bits. Reducing c by one failed the diagonal
congruence on all 21 conductor panels. Its first geometry
check covered 1,813 points and 275 progression checks with
no doubles. The wider search used \(5\le h\le9,\ X=2^h U\le25000\),
odd \(3\le U<2^{h-2}\), odd \(1\le W<\min(40,\lfloor2U/3\rfloor)\),
and found the positive jump after 2,565 points. These finite
checks challenge the proof steps without extrapolating rank.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_carry.py
~~~

On the Apple M4 the successful run used .30 CPU / .32 wall
seconds, peak RSS 46,088,192 bytes. An initial numerical
assertion subtracted R only once from the two-interval
exponent. Correcting it to \(2R\) gives the displayed bounds.
Including that run gives .42 CPU / .48 wall seconds. The
independent audit used .23 CPU / .26 wall seconds and
18,972,672 bytes peak. No GPU or cloud work. Zero savings
credited against the [matched projection](gfn_wave.md#projected-cost-at-matched-odds).
Next test an identity specialized to the single required sum.
