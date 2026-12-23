# How sparse can the two-square evidence for a quartic prime be?

## Protocol · December 20, 2026

The [prime-modulus alternatives](prime_norm_window_wheel_quarticprogression.md)
leave a test of the full integer open. Adapt the
[primitive parity argument](quadratic_scaled_class.md)
to \(N=f(2^a)=X^4+tX^3+vX^2+1\) on the
[full signed panel](prime_norm_window_wheel_quarticdual.md).
Count positive integer \(A,B\) with \(A\) odd, \(B\) even,
\(A^2+B^2=N\) and \(\gcd(A,B)=1\). A proof that the parity
detects primes would still need an inexpensive way to read it.
A short sum-of-squares formula at primes would offer a natural
restricted search space. Test that premise before any search.

1. Check the exact parity statement and its square and higher
   power exceptions. Repeat the agent's toy grid at \(a=6\)
   through 9 with \(v=-55,-21,-8,-5,1,5,6,25,94\) on all
   allowed signed rows. Compare direct enumeration with FLINT
   prime labels. Include the ordinary-count control and a
   primitive odd prime power outside the grid. The prior 56
   cases and two known prime examples at \(a=70\) have been
   seen. Also test fresh \(v=-17,-10,3,7,19\) at the same
   exponents. This is a correctness check without training.
2. Test whether even a rational norm
   \(A^2+B^2=N C^2,\ C\ne0\), can have a common set of 16
   arbitrary binary shifts with signed coefficients of magnitude
   below \(2^{64}\). Use a separation argument on the expanded
   exponents and a deformation to the irreducible quartic.
   Bound determinants by incidence minors. Try to raise the
   necessary number of shifts for \(C=1\) with signed unit
   coefficients by isolating the single large coefficient of
   \(f\). Include adaptive shifts and coefficients.
3. Check the independent prediction that after multiplying the
   shift locations by any small positive integer, their residues
   modulo \(a\) must span close to half a period on the circle.
   Verify dyadic prefix estimates for every subset of positions
   0 through 9, all possible cuts, and all projected incidence
   minors up to order three on four locations. Use the two
   supplied coordinate pairs at \(a=70\) and their products with
   \(1+2^{13}\) and \(2^{70}-1\) as exact controls. Require
   tightness examples for the determinant and failure of the
   argument on a reducible two-square polynomial. A single
   counterexample invalidates the corresponding bound.

One low-priority M4 thread, aiming below three CPU seconds.
No GPU, cloud, full target calculation or heuristic exclusion.
Price any discovery improvement only after obtaining a method
that can evaluate the required bit on the target population.

### Correction after the first replay

The first replay used \(t=(-1)^a s\) with the row gate on \(s\).
It found eleven primes in the first 56 cases and one ordinary
false positive. The agent's count used \(t=s\) at every exponent
with the same gate. Its extra example 270,614,529 has \(a=7\),
\(v=5\), \(t=1\) and fails the physical gate on \(s=-1\).
Evaluate both conventions on both grids and keep the physically
gated set as primary. The first run stopped on the aggregate
mismatch before trying the fresh rows. Record how much the
labels overlap. Require primitive parity in both conventions.

## Result

Primitive parity is an exact primality bit on the target panel.
Every representation, even with a rational denominator, needs
**at least 17 common binary shifts** if the signed coefficients
have magnitude below \(2^{73}\). With \(C=1\) and signed unit
digits it needs **at least 21**. These unconditional bounds
allow the positions and coefficients to be chosen after seeing
the integer. They rule out a sparse search confined to the
stated limits. They leave implicit parity computation open.

### Why the count gives the right bit

For \(X=2^a\ge256\), \(N\equiv1\bmod X^2\) and
\(X^2-X<\sqrt N<X^2+X\). If \(N\) were a square, its
positive square root would equal \(1\) or \(-1\) modulo
\(X^2/2\), by the consecutive even factors of its square
minus one. Only \(X^2\pm1\) are in range. Both would force
\(tX+v=\pm2\), impossible since \(|v|\le239\). If
\(N=b^r\) with odd \(r\ge3\), exponentiation by \(r\) is
bijective on the unit group modulo \(X^2\) of power-of-two
order. Thus \(b\equiv1\bmod X^2\), making \(b^3>N\).
This excludes all proper powers.

A prime divisor \(3\bmod4\) forces both coordinates of any
representation to be divisible by it. Otherwise each distinct
prime divisor splits in the Gaussian integers. Primitivity
puts its full multiplicity on one of the two conjugate
factors. The unit and the conjugate choice for the entire
product are fixed by requiring \(A,B>0\) with \(A\) odd,
\(B\) even. There is no zero coordinate because \(N\) is
nonsquare. Hence in the split case the number is
\(2^{\omega(N)-1}\), odd exactly for one distinct divisor.
Every prime on the panel is \(1\bmod4\), proving the claim.
The external control \(5^3\) has odd primitive count too.

### A bound on binary support

The prime-researcher agent proposed the following deformation.
A second agent checked it and sharpened the prefix estimate.
Write \(A=\sum_i A_i2^{e_i}\) and similarly \(B,C\) on
one set of \(k\ge1\) distinct integer shifts, with integer
coefficients bounded in absolute value by \(H\ge1\).
Clear a common dyadic denominator. Assume \(C\ne0\) and
\(A^2+B^2=f(2^a)C^2\), where
\(f(Y)=Y^4+tY^3+vY^2+1\). Put
\[
 L=\left\lfloor\log_2\big((2k-1)(|v|+5)H^2\big)\right\rfloor .
\]
Then
\[
                         a\le kL2^{k-1}.                 \tag{1}
\]

Expand the difference as signed terms with exponents
\(h a+e_i+e_j\), keeping coincident terms. For a fixed \(h\)
and integer cut \(u\), the sum of the weights
\(2^{ha+e_i+e_j-u}\) over pairs at or below the cut is at
most \(2k-1\). For each \(i\) the geometric sum over \(j\)
is below two. If \(ha+e_{\min}+e_{\max}<u\), the row at
the minimum contributes at most one. Otherwise the row
at the maximum contributes at most one. Summing absolute
coefficient bounds over the two ordinary squares and the
four terms of \(f C^2\) gives the constant in \(L\).
A gap above \(u\) larger than \(L\) makes the lower sum
strictly smaller in magnitude than the next power of two
that divides it. It must vanish. Split at every such gap.
Every resulting cluster sums to zero separately.

Record adjacent exponent differences within each cluster as
linear equations in \((a,e_1,\ldots,e_k)\). The right sides
are between zero and \(L\). A homogeneous rational solution
with nonzero displacement of \(a\) could be cleared and
oriented to an integral displacement \((d,d_1,\ldots,d_k)\)
with \(d>0\). Replace \(2^a\) by \(2^a T^d\) and each
\(2^{e_i}\) by \(2^{e_i}T^{d_i}\). Every cluster acquires
just one Laurent monomial factor. This gives an identity
\[
 (A(T)+iB(T))(A(T)-iB(T))=f(2^aT^d)C(T)^2 .
\]
Here \(C(1)\ne0\). By the [power and scaling argument](prime_norm_window_wheel_quarticorbit.md)
with the [extended signed rows](prime_norm_window_wheel_quarticdual.md),
\(f(2^aT^d)\) is irreducible over \(\mathbb Q(i)\), and
remains a nonunit prime in the Laurent ring. Conjugation
fixes it, so its valuation on the left is even. The right
side has odd valuation. The displacement is impossible.

Thus the \(a\) column is independent of all the shift columns
together. Their sum is zero. Choose a basis of \(r\le k-1\)
shift columns and absorb the rest into their coordinates.
Use \(r+1\) independent rows on these columns and the \(a\)
column. The nonzero determinant has magnitude at least one.
Each shift row is the sum of two directed incidence rows
\(\mathbf e_i-\mathbf e_j\) after projection. An incidence
minor is zero or \(\pm1\), by expanding at a row with at most
one entry, or by the zero row sums when all have two entries.
Multilinearity bounds an \(r\)-row minor by \(2^r\).
Cramer's rule expanded along the right side now gives
\(a\le(r+1)L2^r\), proving (1).

At \(k=16,\ H=2^{64}-1\), \(L\le140\) and the exponent
ceiling is 73,400,320, below the minimum 83,048,202.
For a simple bound valid for \(|A_i|,|B_i|,|C_i|<2^b\)
use \(L\le2b+\lfloor\log_2((2k-1)244)\rfloor\).

| Maximum shifts | 4 | 8 | 12 | 14 | 15 | 16 | 17 | 18 | 19 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Excluded through \(b\) | 1,297,623 | 40,545 | 1,683 | 356 | 162 | 73 | 31 | 11 | 1 |

For an integer representation with signed unit coefficients
at nonnegative shifts, append \(C=1\) at shift zero, already
present since \(N\) is odd. At \(k\le20\) the two coordinate
squares contribute at most 78 in the normalized prefix. For
\(u\ne2a\), the remaining terms contribute at most
\(3+239/2\), giving a total below 256. At \(u=2a\) it is
below 512. Split at gaps above seven except immediately
above \(2a\), where eight is allowed. Only one positive
adjacent difference can use that exception. Cramer's
numerator is at most
\((19\cdot7+8)2^{19}=73,924,608\). This proves the
21-location bound. If negative exponents are allowed in
a signed unit expansion of an integer, its lowest nonzero
digit already forces its two-adic valuation, so it too must
be at a nonnegative position.

### An obstruction to concentration

For any integer \(q\ge1\), let \(w\) be the shortest circular
arc width containing \(qe_i\bmod a\) for every \(i\). Then
\[
                          2w+qL\ge a.                     \tag{2}
\]
Indeed write \(q e_i=a d_i+\delta_i\) with all residuals
in one interval of width \(w\). Sort the expanded terms by
\(qh+d_i+d_j\). If (2) fails, different groups are separated
in actual exponent by more than \(L\), so each group vanishes.
This gives the prohibited displacement with \(d=q\).
For example all 16 locations with 64-bit coefficients would
need width at least 41,524,031 at \(q=1\).

There is an independent energy bound when \(q=1\). Write
\(e_i=u+a d_i+r_i,\ 0\le r_i\le w\) and clear common
shifts. Form the integer polynomial with coefficients
\(\sum_{i:d_i=j} A_i2^{r_i}\) in degree \(j\), and similarly
for \(B,C\). Within a block of \(n\) positions the normalized
weight is at most \(2(1-2^{-n})\). Its square is at most
\(n+\lfloor n/2\rfloor/4\), by checking \(n=1,2,3\)
and using the bound four thereafter. Cauchy bounds each
square coefficient by the sum of the squared coefficients.
The difference polynomial vanishes at \(2^a\). If all its
coefficients had magnitude below \(2^a\), repeated reduction
at that radix would force the zero polynomial, again impossible.
Consequently
\[
  2^a\le (|v|+5)H^2\big(k+\lfloor k/2\rfloor/4\big)4^w.
\]
The outside control \(X^4+1=(X^2)^2+1\) has just one residue
class of shifts and splits over \(\mathbb Q(i)\).

## Measurements

The [checks](prime_norm_window_wheel_quarticgaussian.py)
found no primitive parity errors among 100 distinct toy
integers, with 48 and 28 shared labels between the two
conventions on the first and second grids respectively.
The physical first grid gave eleven primes. The other
convention reproduces the nine originally supplied. Counting
all representations gave false positives on 4,276,813,825
and 16,969,729 in the physical samples, and additionally
270,614,529 under the fixed sign convention.

| Grid | Convention | Labels | Primes | All positive pairs | Primitive pairs |
|---|---|---:|---:|---:|---:|
| First | Physical | 56 | 11 | 56 | 51 |
| First | Fixed | 56 | 9 | 47 | 39 |
| Fresh | Physical | 32 | 4 | 37 | 32 |
| Fresh | Fixed | 32 | 3 | 32 | 27 |

At the [two known primes](prime_norm_window_wheel_quarticpairs.md)
with \(a=70\), ordinary binary representations of the two
coordinates together used 114 and 110 locations for \(v=-55,25\).
Nonadjacent signed digits used 79 and 83. The first three
ordinary arc widths were 68 each at both primes. All 12 tests
including both scalings and both encodings passed (1), (2) and
the energy inequality. All 19,437 prefix checks and 1,023 block
checks passed. Across the projected minors of orders one through
three the 8, 216 and 11,700 cases up to sign and row order
attained their respective limits 2, 4 and 8.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticgaussian.py
~~~

Including the stopped first comparison, .60 M4 CPU and .75 wall
seconds, peak 31,244,288 bytes. The agents used separate
unmetered arithmetic. No target tests, GPU, cloud or new
screening decisions. The [2,179,159-slot queue](prime_norm_window_wheel_quarticsteps.md)
retains its full proof, fallback and replay costs and conditional
.500090630 estimate at 278,386.15 years. Direct enumeration
takes about \(2^{2a-1}\) even-coordinate trials per candidate.
Next test a parity computation that works on complete families
of representations without writing the individual coordinates.
