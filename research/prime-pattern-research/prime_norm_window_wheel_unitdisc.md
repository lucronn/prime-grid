# Can the quadratic-unit square support a dense reciprocal line?

## Protocol · December 20, 2026

Try the [distributed-unit representation](prime_norm_window_wheel_unitfold.md)
on the [leading line](prime_norm_window_queueprice.md)
\(N=L^2+uL+1,\ u=3+6(o+2^{2048}i)\), where the
start \(o\) is uniform on 2,048 bits and \(0\le i<2^{27}\).
A positive result needs the same dense labels and
small integer coefficients in each coordinate with
the existing carry and two-field parity lift. The
competing hypothesis is that the field discriminant
obstructs any local change of basis.

1. Prove a discriminant identity for a nonzero scalar
   times quadratic multiplication in arbitrary rational
   input and output bases with integral product tensor.
   Account for larger orders and fractional ideal bases.
   Bound the discriminant by the largest entry and
   by a row norm. Check all \(3^8\) signed ternary
   tensors and all three slice directions, including
   singular cases. Look for sharpness. Exercise
   different bases, scaling, a strictly larger order
   and nontrivial index on every odd trace through 255.
2. For a diagonal square, translate a uniform bound
   on the centered lift into a coefficient restriction
   using legal one-site digit tests. Include explicit
   counterexamples if the two mixed terms can cancel.
   Keep integer rational-coordinate products separate
   from representations requiring equality only modulo
   the candidate or a coupled carry decoder. Compare
   the 6M origin and the weakest unit-size inputs at
   two fields below \(2^{64}\).
3. Bound the count of traces using the positive norm-one
   units of each real quadratic field, then the probability
   any trace qualifies on a single direct line before
   sieving. Test an independent count of traces by
   squarefree parts and by trace recurrences on a
   complete small grid up to \(2^{14}\). Check explicitly
   the 2,076-bit Lucas exception from the previous study.
   No time credit without coverage and device evidence.
   One low-priority M4 thread with a two-second target,
   no production powers, GPU or cloud.

### Extension after the initial checks

The prime-researcher agent suggested summing the
off-diagonal obstruction over a complete output site.
Test site zero at \(n=3\cdot2^{20}, r=166096404\),
allowing two different input bases and a different
output tensor at each unordered pair but retaining
the ordinary integer pair multiplication, scalar
binary weights and the single unadjusted parity lift.
Use the exact symmetric radii \(B_j/2-1\), omit the
two fixed points and derive a rational lower bound
for the full sum. Also price absorbing the weights
and the factor two into the integral tensor. Check
each simplification independently on small periods.

For a two-by-two slice \(P\) write
\(M(P)=\max_{x_i,y_i=\pm1}|x^TPy|\).
Use the resulting bound on \(M(P)+M(Q)\) to
enumerate all possible nonzero integral slice pairs
for the smallest budget. Filter by nonsingular
slices and positive nonsquare discriminant with
squarefree part \(5\bmod24\). Compare with the
Lucas field and check whether other fields survive.
Treat the result only as a necessary condition.

### Consequences to check before closing

Only field five survived the signed slice enumeration.
Check every trace in that field through the actual
direct-line limit using the fundamental norm-one
unit, including its residue, decomposition into a
start and an index, and possible divisibility by five
at the fixed direct exponent. Also test a stronger
obstruction from the prime-researcher agent for local
decoders using both residue coordinates jointly.
Require an exact counting argument for three disjoint
pairs of free balanced digits and an integer bound on
the discriminant after a rational coordinate change.
Use the product-set estimate at \(2^{47}\), check
the elementary counting inequalities through 64,
and include a small example of a joint ambiguity.
Keep the conclusion limited to local arithmetic.

## Result and scope

At the leading fixed exponent **no prime on the direct
line can use the proposed 6M square under the ordinary
integer pair and centered-lift assumptions**. The
only possible quadratic field is \(\mathbb Q(\sqrt5)\).
All 499 allowed traces in it give a multiple of five.
This includes changes of rational bases and orders.
For a weaker rule allowing arbitrary joint local
decoding of two exact coefficients from their two
field residues and parities, the probability that
any trace on a uniform line escapes the obstruction
is below \(2^{-1285}\).

These results require two free balanced coordinates
per input digit and exact local reconstruction before
carrying. The model permits nonsingular rational
basis changes in the characteristic-zero field.
Coupled decoding across sites, extra channels, restricted
reachable inputs and identities solely in a modular
quotient would need separate arguments. The earlier
[successful 6M Lucas panel](prime_norm_window_wheel_unitfold.md)
varies the exponent and explicitly removes multiples
of four.

## An invariant of the multiplication table

Write \(u^2-4=D f^2\) with \(D\) squarefree.
Here \(u=3\bmod6\), so \(u^2-4=5\bmod24\),
\(f\) is coprime to six and \(D=5\bmod24\).
The field \(K=\mathbb Q(\sqrt D)\) has discriminant
\(D\). Use the basis \(1,\eta\) where
\(\eta^2-u\eta+1=0\). Let \(A,B,C\) be independent
invertible rational coordinate matrices for two
inputs and the output. For a nonzero \(\beta\in K\)
consider
\[
 T(x,y)=C^{-1}(\beta(Ax)(By)).
\]
Require the eight entries of \(T\) to be integers.
This covers fractional ideal bases and a change to
the maximal order whenever the resulting table is
integral. The determinant of the map in \(y\) is
\(\mathrm{Norm}(\beta)\det(B)\mathrm{Norm}(Ax)/\det(C)\).
Its binary quadratic discriminant is
\[
 \delta=(u^2-4)
 \left(\mathrm{Norm}(\beta)\det(A)\det(B)/\det(C)\right)^2 .
\]
Since this is an integer and \(D\) is squarefree,
\(\delta=D h^2\) for some nonzero integer \(h\).
The denominator of a reduced rational square would
otherwise require a square divisor of \(D\).

For either input slicing or the output slicing,
write the two matrices as \(P,Q\). The discriminant
of \(\det(XP+YQ)\) is the same under all three
choices. One direct check writes
\(T_{000},T_{001},\ldots,T_{111}=a,b,c,d,e,f,g,h\).
With \(s=(ah,bg,cf,de)\) this discriminant is
\(\sum s_i^2-2\sum_{i<j}s_i s_j+4(adfg+bceh)\),
unchanged by axis permutation. Each output slice
is nonsingular. A nonzero linear functional on
\(K\) applied to \(\beta xy\) gives a nondegenerate
pairing since multiplication by a nonzero element
is invertible.

The prime-researcher agent supplied the sharp norm
bound. Stack the vectorizations of \(P,Q\) as columns
of \(V\). Let \(J\) be the orthogonal signed permutation
sending \((a,b,c,d)\) to \((d,-c,-b,a)\).
Then \(v^tJv=2\det(P)\) for \(v=\mathrm{vec}(P)\).
Taking the determinant of the quadratic form gives
\[
 |\delta|=|\det(V^tJV)|\le\det(V^tV)
 \le\|P\|_F^2\|Q\|_F^2\le16\|T\|_\infty^4 .
\]
The first inequality is Cauchy–Schwarz on the two
exterior products of the columns, with the second
product obtained by the orthogonal map \(J\).
Here the infinity norm means maximum entry magnitude.
Every output pair thus has
\(\|P\|_F\|Q\|_F\ge\sqrt D\), and one row has
entrywise one-norm at least \(D^{1/4}\).

## How many traces can use a small field?

Each trace \(3\le u<2^{2078}\) gives a positive
norm-one unit \((u+f\sqrt D)/2>1\) with positive
conjugate. The ratio of two distinct such units
in increasing order is another unit of this kind.
Its integer trace is at least three, so the ratio
is at least \(\rho=(3+\sqrt5)/2\). As
\(\rho^{1500}>2^{2078}\), there are at most 1,499
eligible traces per field, counting even the ones
that fail the congruence restriction. The
[integer replay](prime_norm_window_wheel_unitdisc.py)
checks this power via its Fibonacci coordinates.
For a field bound \(D\le D_*\) there are at most
\(1499(1+\lfloor(D_*-5)/24\rfloor)\) traces.
Each trace identifies at most one pair \((o,i)\)
on the direct lines by Euclidean division. Divide
the count by \(2^{2048}\) for a bound on the chance
that any slot at a random start qualifies, before
any sieving. The count has already included every
index on every line.

A first test uses just one active digit at the
origin. A symmetric square table with values
strictly below \(2^{128}\) in magnitude over
the box of radius \(H\) has maximum entry at most
\(\lfloor(2^{128}-1)/H^2\rfloor\). Evaluate on
each single axis and subtract the values at
\(H(1,1)\) and \(H(1,-1)\) for the mixed entry.
At 6M the origin has width 53 so \(H=2^{52}-1\)
gives an entry limit \(2^{24}\), \(D\le2^{100}\)
and panel probability below \(2^{-1942}\).
Even \(H=1\) gives a bound below \(2^{-1526}\).
An arbitrary nonsymmetric map can have an invisible
alternating part. This test uses the same input
basis for both copies of the active digit.

## Complete site at 6M

At site zero, set the origin, midpoint and top
correction to zero. All remaining unordered pairs
\(j,n-j\) are disjoint. Use ordinary weights
\(w_j=2^{e_j+e_{n-j}-r}\in\{1,2\}\) and free digits
of radius \(h_j=2^{e_{j+1}-e_j-1}-1\).
Require the two ordered contributions of each pair
to be equal after interchanging their arguments.
For each pair use any integral tensor above before
the scalar weight. Absorb signs into its output.
For a slice \(P\) define
\(M(P)=\max_{x_i,y_i=\pm1}|x^t P y|\).
Its root mean square on these endpoints equals
\(\|P\|_F\). At either chosen output coordinate
independently choose the signs of each pair to
attain its maximum there with positive sign.
If both coordinates always lift strictly below
the field product \(Q_*<2^{128}\), summing their
two separate extrema forces
\[
 \sum_{\{j,k\}}2w_j h_jh_k
 \big(M(P_{jk})+M(Q_{jk})\big)<2Q_* .
\]
This argument needs no common maximizing input
for the two rows.

Put \(S=\sum_{\{j,k\}}2w_j h_jh_k\). With the
unshrunk half-radices the [cycle formula](prime_norm_window_wheel_narrowfold.md)
at zero gives \((n+v-g)2^{a-1}\), where
\(2r=an+v,\ v>0,\ g=\gcd(n,r)\).
Subtract the exact two fixed terms and multiply
by \((1-2^{-51})^2\) to lower-bound \(S\).
At \(r=166096404,\ n=3\cdot2^{20}\) this yields
\(S\ge.30023348\cdot2^{128}\). Thus some pair
has \(M(P)+M(Q)\le6\), since the weighted average
is below 6.661483. Before integrality of the
maxima the geometric mean bound alone gives
\(D\le123\). If only the weighted pair tensor is
integral, dropping the scalar weights loses at most
a factor two in \(S\), giving \(D\le1969\).
If only the doubled weighted term is integral,
the total factor four gives \(D\le31506\).

For the original bound each nonsingular integer
slice has \(M\ge2\). Enumerate every slice with
\(M\le4\) from the two vectors \(P(1,1),P(1,-1)\).
Their one-norms are at most four and they agree
coordinatewise modulo two. Half their sum and
difference recover the columns. Of 304 slices
and 15,872 admissible ordered pairs, **only field
five** survives the discriminant test. There are
128 surviving tables of cost five and 832 of cost
six. The enumeration permits a superset of all
compatible tables, which suffices for exclusion.

In field five the smallest positive norm-one unit
greater than one is \(\rho\). Dividing another
unit by a suitable power leaves one in \([1,\rho)\),
which must equal one by the trace argument. Hence
the only traces are \(V_{2m}\). Up to the exact
direct limit \(6\cdot2^{2075}-3\), \(m\) runs
through 1,496. Exactly 499 values have \(u=3\bmod6\),
all at \(m=\pm1\bmod6\) and \(u=-2\bmod5\).
They give 499 distinct starts. Because the leading
exponent is a multiple of four, \(L=1\bmod5\)
and \(N=(L-1)^2=0\bmod5\) in every case. This
eliminates all ordinary 6M exceptions at that
exponent, including the 2,076-bit \(V_{2990}\).

## Joint local decoding

The agent also derived a counting obstruction without
the centered interval rule. Use three disjoint pairs
feeding a single site. Absorb all weights and doubling
into each exact integral pair map. Suppose that the
only observations for that site are its two output
coordinates modulo the field product and their two
parities. Choose one coefficient vector \(v\) from
the first tensor and an independent \(w\) from the
second. Each tensor spans the rational output space
by nonsingularity of multiplication by any nonzero
input. Put \(H=2^{94}\).

If every coefficient vector \(z_i\) of the third
tensor admits \(n_i z_i=h_i v+k_i w\) with
\(0<|n_i|<H,\ |h_i|,|k_i|<H\), use \(v,w\) as
output basis. In these coordinates multiply the
binary determinant of the third tensor by
\(\prod_{i=1}^4 |n_i|\). Each minor uses two
distinct columns, so this clears all denominators.
Its three coefficients have magnitudes bounded
by \(2H^4,4H^4,2H^4\). Its integral discriminant
is a rational square times \(D\), hence at least
\(D\) and at most \(32H^8=2^{757}\).

Otherwise choose a vector \(z\) failing this relation.
The outputs \(a v+b w+c z\) are all distinct as
\(a,b,c\) independently range through products of
two integers in \([1,2^{47}]\). A collision would
give a relation with all differences strictly less
than \(H\), with the zero third difference impossible
by independence. These products are legal by using
one negative coordinate in each of the six digits
and setting the others to zero. Both 6M and 6.3125M
have digit widths at least 48.

For \(X=2^{47}\), the number of equal-product
quadruples \(ab=cd\) is
\(\sum_{(i,j)=1}\lfloor X/\max(i,j)\rfloor^2\)
over \(1\le i,j\le X\) by cancelling \(\gcd(a,c)\).
It is at most \(2X^2(1+\log X)\). Cauchy–Schwarz
gives more than \(2^{87}\) distinct products.
The three pairs thus realize more than \(2^{261}\)
different output vectors, but the observations
have fewer than \(2^{258}\) possible values.
For \(D>2^{757}\) this proves ambiguity of exact
local recovery even for an arbitrary joint decoder.
The small-field counting bound gives the stated
\(2^{-1285}\) probability for any escape.

## Checks and cost

All 19,683 slices over 6,561 ternary tensors obeyed
the Gram bound and discriminant symmetry. There
were 1,665 zero discriminants and eight nonzero
alternating examples invisible to the diagonal.
The maximum-entry constant 16 is attained by
slices with rows \((-1,-1),(-1,-1)\) and
\((-1,1),(1,-1)\). All 127 odd traces through 255
passed the basis checks, including 42 proper order
enlargements. Both small counts found 81 odd traces
in 51 fields through 1,024, including 18 admissible
traces. All 1,254 site bounds and 64 product-set
checks agreed. At toy trace 27 with \(X=5\), 14
products gave 2,744 exact output pairs and only 225
observations modulo 30. For example \((-48,1352)\)
and \((-48,1382)\) agree in both residues modulo
15 and both parities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unitdisc.py
~~~

Three M4 runs used .63 CPU and .87 wall seconds on
one low-priority thread, peak RSS 24,363,008 bytes.
No target powers, GPU or cloud. The direct reference
remains about 138,000 years for .50 including proof
and independent replay. The new obstruction rules
out transferring the narrow local square under the
stated assumptions.
