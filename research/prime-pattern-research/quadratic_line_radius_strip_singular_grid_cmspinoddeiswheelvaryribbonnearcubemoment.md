# One or two visits on a binary cube

## Question · 2026-12-19

For the [24-shift construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md)
let \(d=24,\ n=2^d\). Each vertex \(v\in\{0,1\}^d\)
has a prime indicator \(Y_v\), and \(Z=\sum_vY_v\).
Count occurrences, even if distinct vertices happen
to address the same integer. Test whether a lower
bound for \(1\le Z\le2\) clears .502002 before
charging any other losses. The only probability
estimates required here are for sets of \(r\le5\)
vertices whose augmented vectors \((1,v)\) are
independent over the rationals. Assume for these
sets the joint all-prime probability is between
\[
         (1-\epsilon)p^r\quad\hbox{and}\quad(1+\epsilon)p^r,
         \qquad p=5.47076066\cdot10^{-8},\quad
         \epsilon\le .0001 .                                   \tag{1}
\]
In fact the third moment is unused. The rate is
for the [common wheel through 1129](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md),
motivated by \(m/(\varphi(m)\log X)\) with the
full step \(m\) of that law. The [earlier unsieved
near-square density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonneardraw.md)
would give less than .27 expected visits at this
size, already ruling out half by the first moment.
The joint estimates and their transfer to a short
grid are separate inputs to this finite calculation.

For an independent set take a nonsingular minor
containing the all-ones column. Replacing each
other column \(C\) by \(2C-1\) shows by Hadamard
that its original absolute determinant is at most
\(r^{r/2}/2^{r-1}\), hence at most three. This
explains why no rank drop modulo primes above
three occurs. The determinant check alone does
not establish (1).

## Exact exceptional counts

All counts below are unordered. A real affine
subspace of dimension \(j\) meets the cube in
at most \(2^j\) points, by projecting to \(j\)
coordinates of full rank on the direction space.
Thus three distinct vertices are affinely independent,
and every five have augmented rank at least four.

The number of dependent quadruples is
\[
               D_4=\frac n8(3^d-2\cdot2^d+1).                \tag{2}
\]
Each is a parallelogram. Indeed project its plane
injectively to two binary coordinates. The four
images are the four corners, and the inverse on
the plane is affine. Choose a base vertex and the
two ordered adjacent vertices. The latter flip
two disjoint nonempty coordinate sets, since the
fourth vertex is their sum minus the base. Each
coordinate has three choices and inclusion–exclusion
removes empty sets. Each parallelogram is counted
eight times.

A dependent quintuple has exactly one relation
up to scaling. If its support has size four, the
extra vertex lies outside the plane, giving exactly
\[
                         D_{54}=(n-4)D_4 .                    \tag{3}
\]
For a full-support relation let the coefficients
be \(c_1,\ldots,c_5\). Their sum is zero. Each
nonconstant binary coordinate row or its complement
is the indicator of a pair with \(c_i=-c_j\).
Singletons and their complements are impossible.
At least three different pair types must occur to
reach rank four with the constant row.

Group the coefficients by absolute value. Within
each group the opposite pairs form a complete
bipartite graph. Five equal magnitudes cannot sum
to zero. A partition \(3+2\) supplies three pairs
only when the two-element group balances and
the three-element group cannot. Every remaining
partition except \(4+1\) supplies at most two
pairs. In \(4+1\), balance of the four would force
a zero fifth coefficient, and a common sign would
supply no pairs. Thus the magnitudes and signs
are proportional to
\((1,1,1,-1,-2)\) up to permutation. There are
20 such relations. All three pair types must
occur and suffice. Their rows and the constant
row are independent by the singleton coordinate
and the three separate positive coordinates. The
resulting five vertices are distinct since no
second relation is possible.

There are two constant rows and two choices per
pair type. Requiring all three types at least once
and dividing the ordered count by \(5!\) gives
\[
        D_{55}=\frac{8^d-3\cdot6^d+3\cdot4^d-2^d}{6}.       \tag{4}
\]
In particular the exact ordered exceptional count
is \(120(D_{54}+D_{55})\). Define
\(I_4=\binom n4-D_4,\ I_5=\binom n5-D_{54}-D_{55}\).
For every exceptional quintuple its all-prime event
implies that of a fixed independent four-subset,
giving the upper \((1+\epsilon)p^4\). No extra
power of \(p\) is assumed for the fifth vertex.

## A stronger pointwise minorant

Begin with the degree-five polynomial
\[
 Q(z)=z-\binom z2+2\binom z4-5\binom z5
    =-\frac{z(z-3)}{24}\big[12+(z-1)(z-2)(z-6)\big].
\]
It agrees with \([1\le z\le2]\) at \(0,\ldots,5\)
and is negative from six onward. At exact binomial
moments no polynomial in the count alone through
degree five improves its expected lower. Indeed
a law on counts \(0,\ldots,5\) with masses
\[
   \binom nj p^j\sum_{s=0}^{5-j}(-1)^s\binom{n-j}s p^s
                  \qquad(0\le j\le5)
\]
has those same factorial moments by binomial
inversion. The masses are nonnegative since
\(np<1\) makes the alternating terms decrease.
The polynomial attains the indicator throughout
this law's support. This comparison concerns a
moment problem on abstract counts.

For a given prime mask let \(B_4\) count the
all-prime parallelograms. The cube permits the
pointwise strengthening for the expectation
calculation
\[
             Q(Z)+2(Z-5)B_4\ \le\ [1\le Z\le2].              \tag{5}
\]
At \(Z\le5\) the extra term is nonpositive.
A triple has at most one completion to a
parallelogram. If either of two vertices could
be the base, at a coordinate where they differ
the third vertex would have to agree with both.
Thus \(B_4\le\binom Z3/4\). At \(Z=6\) each vertex
belongs to at most \(\lfloor\binom52/3\rfloor=3\)
parallelograms, by counting the triples containing
it. Hence \(B_4\le4\) and \(Q(6)+2B_4\le-1\).
For \(Z\ge7\) the factorization of \(Q\) and
\((Z-3)(Z-6)\ge2(Z-5)\) absorb the correction.

The number of all-prime quintuples of type (3) is
exactly \((Z-4)B_4\). Thus (5) removes the coefficient
of dependent quadruples and changes the coefficient
of these quintuples from \(-5\) to \(-3\). Taking
expectations gives the lower
\[
 \begin{split}
 L={}&(1-\epsilon)\left(np+2I_4p^4\right)\\
     &-(1+\epsilon)\left[
       \binom n2p^2+5I_5p^5+(3D_{54}+5D_{55})p^4
                                      \right].              \tag{6}
 \end{split}
\]
The improvement here is in the conservative expected
bound. The correction in (5) changes sign as the
number of prime visits changes.

## Margins

Put \(\lambda=np\), so \(.91784<\lambda<.91785\).
Using \(\lambda^2<.84245,\ .7096<\lambda^4<.71\)
and \(\lambda^5<.6515\) gives
\[
 D_{54}p^4<\lambda^4(3/4)^{24}/8<.00009,\qquad
 D_{55}p^4<\lambda^4/(6n)<7.1\cdot10^{-9}.
\]
Also \(D_4p^4<6\cdot10^{-12}\) and
\(24\binom n4/n^4\ge1-6/n\). The two unsigned
brackets in (6) are respectively above .976973
and below .448641. Therefore **\(L>.52818\)**,
leaving more than **.52617** after .002002 and
before any other charges. Keeping the original
\(Q\) and simply dropping the positive dependent
quadruple contribution still gives more than .52800.
The improved bound even clears .502002 at
\(\epsilon=.018\) if the same two-sided assumption
is available with that tolerance at each order.

For the [cube replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md)
use the tighter symmetric tolerance \(2^{-25}\)
in (6). The same rounded brackets give \(L>.5283319\).
Deduct the [ordinary false-mark charge](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
of .00028, the .002002 execution allowance and
the additional \(2^{-50}\) debit. This leaves
**more than .52604** before prior exclusions,
conditional on those estimates and their transfer
to the stated seed law. No coefficient acquisition
time is inferred from this paper bound.
