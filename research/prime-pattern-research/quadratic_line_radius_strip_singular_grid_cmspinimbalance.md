# Signed child differences and the precision of one final parity

## Protocol · 2026-12-19

Take \(r\) free signs before a fixed nonempty suffix and
\(Y=\log_5 z\) in the [signed tree](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).
For one target \(y\bmod2^m\) let \(n_j\) count the words
matching its first \(j\) log digits. Let
\(D_j=2n_j-n_{j-1}\) be the child difference. Compare
direct counts to reconstructing the final bit from
\(n_0+\sum_{j=1}^m2^{j-1}D_j\bmod2^{m+1}\). Predict
that \(m-j+2\) bits at level \(j\) suffice and are
necessary if the other differences and the total are the
only data. Check whether constraints on the actual signed
words pay for many fewer bits.

For ordinary raw words and \(\xi\) of exact order \(2^j\)
let \(\pi=\xi-1\), with \(v_\pi(2)=2^{j-1}\). Test the
prediction \(v_\pi\sum_w\xi^{Y(w)}\ge r\) at \(j\ge2\)
with equality when \(r\ne2\bmod3\). Use the mixed
difference law and the coefficient of the full sign
monomial. At \(j\ge4,\ r=3a+2\ge5\) predict the digit
at order \(r+1\) is \(a+[c_r=3\bmod4]\bmod2\) after
division by the reference phase. Test whether a bounded
excess through three settles the remaining cases, using
the [three-bit phase](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).
Compare directly with the individual child differences
and their common power of two. Test what survives weighting
by primitive content and screening through seven and 23.

Use \(r=4,\ldots,8\), then 9 through 12, with all suffixes
of lengths one and two and directed longer checks if needed.
Test all targets through \(j=6\) with direct small spin
folds, keeping nonempty and empty children. Check the edge
values of the digit limits and the actual one-bit-short
reconstruction. Use the wrong linear phase and omitting
all overlaps as controls on the excess formula. Reject an
exact identity on one discrepancy. Price a level-by-level
reconstruction at \(m=166490621\) using only small integer
exponents. Charge computing the differences separately
from storing or combining them. No production powers,
accelerator, fitted predictor or new search labels.

### Refinement after the first transfer

Excess three left unresolved cases. A six-digit pilot gives
a maximum excess of five and suggests period 24 once the
two terminal linear coefficients are fixed. Predict this
for all \(r\ge4,\ j\ge4\). Check that a consecutive triple
has zero log coefficient modulo sixteen by the local
increment rule. Test the finite transfer by exact repetition
of its complete boundary state. Use independent arithmetic
on the child differences to check the valuation. Compare
the odd-coordinate support to the binary weight bound at
every depth and price the number of bits needed by a
direct combination that uses only the common divisibility.
The first pilot omitted the current vertex when introducing
an edge. Its zero excess on all lengths failed the
Fibonacci prediction. Include that vertex in every edge.

## Exact recovery with signed differences

The two children of the prescribed parent at step \(j\)
have counts \(n_j\) and \(n_{j-1}-n_j\). For any integer
weights on words their difference \(D_j\) gives
\[
       2^m n_m=n_0+\sum_{j=1}^m 2^{j-1}D_j.                   \tag{1}
\]
Use \(n_0\bmod2^{m+1}\) and \(D_j\bmod2^{m-j+2}\) for
the final parity. In particular the last two differences
require residues modulo four and eight. The contribution
is signed, including at levels at which the preferred
child has the high bit set.

For unrestricted nonnegative histograms an individual
modulus cannot be halved given only the total and the
other differences, provided the total is at least \(2^{m-j}\).
Put one unit on each leaf under the chosen child or one
on each leaf under its sibling. In both cases all deeper
differences on the path vanish. The total and earlier
differences agree, but \(D_j\) changes by \(2^{m-j+1}\)
and the final parity flips. Add any identical residual
histogram in both cases. This argument alone says nothing
about which histograms can arise from signed words.

## The order of every ordinary high character

Let \(r\ge4\) free signs precede a fixed nonempty suffix.
Write them as \(1-2b_i\) and set
\[
 S_j=\sum_{\mathbf b}\xi^{Y(\mathbf b)},\qquad
 \xi\text{ primitive of order }2^j,\quad
 \pi=\xi-1,\quad e=2^{j-1}.
\]
In the two-adic cyclotomic ring \(\pi\) is a uniformizer
and \(v_\pi(2)=e\), by the Eisenstein polynomial
\((1+T)^e+1\). For \(j\ge2\) one has
\(v_\pi(S_j)\ge r\), with equality for \(r\ne2\bmod3\).
For **every \(j\ge4\)** the exact order is
\[
                       v_\pi(S_j)=r+\delta .                  \tag{2}
\]
For \(r\ne2\bmod3\) take \(\delta=0\). Otherwise read
\(\delta\) by \(r\bmod24\) and the last two linear
coefficients modulo eight from the [signed phase](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).

| \(r\bmod24\) | \((5,1)\) | \((5,5)\) | \((1,3)\) | \((1,7)\) |
|---:|---:|---:|---:|---:|
| 5 | 1 | 1 | 5 | 3 |
| 8 | 5 | 3 | 1 | 1 |
| 11 | 1 | 1 | 2 | 2 |
| 14 | 2 | 2 | 1 | 1 |
| 17 | 1 | 1 | 4 | 3 |
| 20 | 4 | 3 | 1 | 1 |
| 23 | 1 | 1 | 2 | 2 |
| 2 | 2 | 2 | 1 | 1 |

### A covering expansion

Use the unique multilinear expansion of \(Y\) on the bit
cube with two-adic coefficients \(c_I\), substituting any
integer representatives at the required precision. The
[mixed log difference](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
at positions \(i<k\) has valuation exactly \(k-i\)
for every setting of the other signs. In particular
\(v_2(c_{\{i,k\}})=k-i\). Differencing in another variable
subtracts two odd multiples of \(2^{k-i}\), so
\(v_2(c_I)\ge\max I-\min I+1\) for \(|I|\ge3\).
Singleton coefficients are odd.

Strip the constant phase. For each nonempty \(I\) use the
factor
\[
             1+(\xi^{c_I}-1)\prod_{i\in I} b_i .
\]
Expanding the product, a collection of subsets covering
\(u\) vertices gains \(2^{r-u}\) from summing the other
bits. The cost of a chosen subset is
\(v_\pi(\xi^{c_I}-1)=2^{v_2(c_I)}\) when the factor is
nonzero, by successive squaring through order two.
Hence the order of the term minus \(r\) is
\[
 (e-1)(r-u)+\sum_{I\text{ chosen}}
      \big(2^{v_2(c_I)}-|I|\big)
                     +\sum_{I\text{ chosen}}|I|-u.            \tag{3}
\]
Every contribution is nonnegative. Only disjoint singletons
and adjacent pairs covering the entire path can have zero
excess. Each gives leading coefficient one in the residue
field. Their number is the Fibonacci number \(F_{r+1}\),
odd exactly for \(r\ne2\bmod3\).

### The next five digits

At \(j\ge4\) the ring modulo \(\pi^6\) is
\(\mathbb F_2[t]/(t^6)\) with \(t=\pi\). Use it **after**
removing \(\pi^r\) term by term. By (3), uncovered vertices
cost at least seven. Pairs of distance at least three cost
at least six. Sets of size at least three and diameter
\(d\ge3\) cost at least \(2^{d+1}-(d+1)\ge12\).

For a consecutive triple the coefficient is zero modulo
sixteen. To verify this last local fact, take a triple
beginning at \(i\). A step's log increment modulo sixteen
depends only on its current sign and four preceding signs
once there is a positive-height state before those four,
by the [ratio recurrence](quadratic_line_radius_strip_singular_grid_cmspinprefix.md).
The increments depending on all three signs run from
step \(i+2\) through \(i+4\), truncated at the last sign.
Set all other free bits to zero. It suffices to check
\(1\le i\le6\), since later starts have the same local
increments as six. There is at least one sign after the
triple. The [integer check](quadratic_line_radius_strip_singular_grid_cmspinimbalance.py)
computes all 36 eight-term differences with one or two
arbitrary following signs. They vanish modulo sixteen, giving
excess at least thirteen for the triple.

Thus the only chosen sets needed are singletons, adjacent
pairs and pairs at distance two. Divide each factor by
\(\pi^{|I|}\), charging a further \(t\) for each repeated
coverage. The three weights in order are
\[
        ((1+t)^{c_i}-1)/t,\qquad 1,\qquad t^2\bmod t^6 .
\]
Here the quotient is expanded before truncation. Changing
\(c_I\) by a multiple of eight changes the numerator at
order at least eight, enough for both pair types. The
[three-bit formula](quadratic_line_radius_strip_singular_grid_cmspinprefix.md)
gives \(2,4\bmod8\) for those pairs and the linear list
\(5,1,5,\ldots,5\) with the final pair replaced as in the
table. At excess one the final singleton can contribute
its linear correction. The two ways of overlapping an
edge with a singleton cancel. The double edge meeting
at one vertex leaves two disjoint tilings outside its
three vertices. For \(r=3a+2\) the number modulo two is
\(\sum_{i=1}^{r-2}F_i F_{r-1-i}=a\bmod2\), as exactly
the \(i=2\bmod3\) summands are odd. The combined digit
is \(a+[c_r=3\bmod4]\bmod2\).

For the full table sweep the path from left to right.
Keep four polynomials according to whether the current
and following vertices have already been covered. At a
step choose any subset of the available singleton and
two forward pairs. Require the current vertex covered.
Charge the displayed weights and the repeated incidences
from (3), then shift the mask. Start in state \((1,0,0,0)\)
and remove edges past the end. The first two steps have
linear coefficients \(5,1\), followed by \(r-4\) bulk
steps at five. The vector just after the first two steps
recurs exactly after 24 bulk steps by the finite comparison.
The last two steps are the four column choices. Taking
the lowest nonzero coefficient gives the table, including
all previously unresolved entries. This computation is
independent of the character order from \(j=4\) onward.

## Which child differences can be shortened?

For the \(e\) possible parents let \(d_x\) be the count
at \(x\) minus the count at \(x+e\), modulo \(2^j\) in
the address. Then \(S_j=\sum_{x<e}d_x\xi^x\). The change
of basis to \(1,\pi,\ldots,\pi^{e-1}\) is integral and
unitriangular. The orders of its nonzero terms have distinct
residues modulo \(e\). Therefore
\[
              \min_x v_2(d_x)=\lfloor v_\pi(S_j)/e\rfloor .     \tag{4}
\]
After dividing all the differences by this common power
of two, their parity polynomial has exact multiplicity
\(h=v_\pi(S_j)\bmod e\) at one. It has at least
\(2^{\operatorname{popcount}(h)}\) nonzero coefficients.
Indeed write the polynomial \(A(X)+X^{e/2}B(X)\) in two
halves. For \(h<e/2\), \(A+B\) has multiplicity \(h\)
and weight at most the original weight. For \(h\ge e/2\)
one has \(A=B\), doubling the weight at multiplicity
\(h-e/2\). Induction proves the assertion for exact
multiplicity, including the one-coefficient base case.

At \(K=166490646=6\bmod24\) sum over the two choices of
the last sign as well. With \(r=K-1\) they give the
columns \((1,7)\) and \((5,1)\) of row five. Their orders
are \(r+3\) and \(r+1\), so the full ordinary order is
**exactly \(K\)** for every \(j\ge4\). Every difference
at a level through 28 is even, using also the lower bound
at two and three and exact balance at one. From \(j=29\)
onward the common saving in (4) is zero and at least
**16,384 parents per level** have an odd difference. This
does not locate those parents relative to a prescribed
sparse target.

For the lag-22 address \(m=166490621\), writing one
uncompressed modular residue per difference in (1) at
levels 29 through \(m\) costs
\[
           (m-27)(m-26)/2-1
             =13{,}859{,}559{,}028{,}481{,}714\text{ bits}.
\]
Those levels alone occupy about 1.73 decimal petabytes
if stored simultaneously. Streaming can discard individual
residues. The cost figure describes this particular encoding,
with no lower bound on a joint calculation, especially at
one fixed address. The ordinary estimate applies before
content and trial selection. Those restrictions prevent
the free summation of the uncovered vertices in (3).

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinimbalance.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinimbalance.py)
checked 49,056 direct folds, 1,080 valuations including
vanishing sums, 162 exact raw orders from level four and
27,216 reconstructed bits. Across the 96 transfer entries,
dropping overlaps changed 90 polynomials and using the
same final pair changed 70. The sharpness construction
passed all 36 depth and level combinations through eight.
An independent implementation kept integer multiplicities
on states modulo 64 and used the integral binomial basis
change. It matched all 606 order-16 sums at free lengths
4 through 104. The replay includes that method.

| Weight | Orders below \(r\) out of 270 | Errors with one fewer bit at every level out of 6,804 |
|---|---:|---:|
| Raw | 0 | 3,064 |
| Primitive | 240 | 3,254 |
| Primitive, trial through seven | 266 | 3,358 |
| Primitive, trial through 23 | 262 | 3,332 |

These are exact comparisons on overlapping small trees.
They refute universal transfer of the raw order to the
screened counts. The pilots, direct runs and independent
check took **1.03 M4 CPU seconds**, 1.18 summed wall,
peak RSS 19,791,872 bytes. No production powers, GPU,
cloud or trained model. The [conditional schedule](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
still requires a method to obtain the screened scalar
within the per-answer budget.
