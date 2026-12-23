# Shared Jacobi windows and two answers on a single TF25 draw

## Protocol · 2026-12-20

Work with the [same dyadic population](prime_norm_window_permutations.md)
and its full proof depth. Test a direct character mask on the
slot labels in place of acquiring the whole signed-norm bitmap.
Give no annual credit without a priced acquisition, a recovered
position, a deterministic proof and a separate signed replay.
Use small exact integer instances on one low-priority Apple M4
thread offline and directed bounds for the physical prices.
Keep the predictive confirmation labels sealed.

* The half-range sum of the Jacobi character has parity
  \(\varphi(N)/2\bmod 2\). The prime-researcher agents found
  the shorter window \(2N/5<a<13N/30\) independently.
  Verify signed values, the parity and the prime-power
  exception on all \(N=7\bmod60\) through 12,000 and a
  panel including repeated prime factors and powers.
  Check the stronger exact-prime conclusion on the physical
  sampler using its dyadic residue. Compare this signal to
  the earlier norm parity and identify every difference.
* Test shorter fixed masks and ones selected after the draw.
  On a grid require the prime-power parity to work on all
  products in one residue class, including repeats. Check
  square-class invariance, toggling, nonlinear masks and a
  control using only squarefree products. Search all interior
  endpoint pairs in the lower half at \(M=120,840,1680,3360\)
  and deeper dyadic refinements with the actual residues.
  Verify the 120-grid multi-cell optimum and try to beat it.
  Price all explicit interval lists, including unions of
  up to \(2^{67}\) intervals, and the effect of deleting
  repetitions and cancellations. Separately charge the
  character computation at each surviving point.
* Use a common denominator to form a single weighted sum
  for all active slots. Test the shifted half-window, its
  1/30 replacement, the Fourier support and the scalar
  after grouping by additive order. Retain arbitrary
  cancellations between slots and exact endpoints. Try
  reduction by unit actions or repeated frequencies. Test
  every shift on miniature overlapping moduli, repeated
  prime powers, a zero mark and a composite false norm
  mark. Require a counterexample to ignoring the moving
  endpoint and to treating the scalar cost as the rank of
  all its translates.
* To reduce recovery to one parity and one 22-bit tag
  use a **single** permutation with
  \(x_i=a+bi+2\sum_{j=2}^5 d_j i^j\bmod J\), with odd
  \(b\) and other coefficients uniform. Try to make up
  to six distinct high addresses independent by conditioning
  on at most 105 common low bits per address. Use the
  smoothed GRH bound on the entire common class. Test all
  short tuples on small words, and a deliberately bad
  conditioning depth. Compare two groups of \(2^{22}\)
  and shorter ones. If the first group has odd parity,
  decode its XOR of position words, otherwise use the
  second. Only credit a singleton. Seek a pointwise
  degree-six factorial-moment minorant by expanding the
  exact success function and controlling the remainder by
  reflection. Test lower degrees separately. Target net
  probability above .50 with the same reserves and four
  or more charged operations per position. Account for
  all seed words, state updates, CRT, setup, acquisition,
  rejected inputs, decoder and the two proof paths.

### After the first grid scan

The common 1/30 interval is the unique shortest connected
one in the six grids. At 120 there are 135 shortest
four-cell masks, 43 nonadditive. Test the Fourier
conductor cancellation for all such masks. A nonlinear
mask could have a nonzero window transform on a mixed
order, but its product with the aggregate transform
also needs a slot supported there. Try to use the
square classes of that slot to force the product to
zero. Test a strict difference between the two statements.

For the two-answer law an independent prime-researcher
found a total-degree-five obstruction by thinning a
six-point distribution on the total mark count. Use an
exact hypergeometric version on the physical finite number
of slots. Confirm the six-moment price and the two adjacent
integer totals by directed rational arithmetic. Require
a proof for the best split of each total and that smaller
totals cannot do better at this fixed lower bound. The
threshold is for the stated credit function and proof.

## Result

Two common sums suffice as observations. First ask for the
parity of group A. If odd, obtain the XOR of the local
positions of the primes in A. Otherwise obtain that XOR in
group B. Each group fits in 22 address bits. The two answers
together cost 23 bits. Address zero is a possible singleton.

With 3,483,207 and 3,751,495 positions on a single polynomial
permutation, the net lower estimate is **.500000015475** under
Dirichlet GRH **if the sums can be acquired within budget**.
With \(2^{22}\) positions per group it is .52344785. A
degree-five moment argument alone cannot give .50 for this
credit rule on the full-size groups. The sixth moment
suffices. The result includes a method to recover one
particular label. The explicit calculation of the sums
fails the annual budget by an exponential factor.

## Character parity in a short common interval

Use the [TF25 parameters](prime_norm_window_permutations.md).
Write \(E=332192840=2k,\ H=2^{k-19}\). Let \(W\) be the
odd primorial through \(2^{25}\), \(w\) its bit length,
\(\ell\) the least odd integer at least \(w+457\),
\(d=k-\ell,\ D=2^d,\ J=2^\kappa=2^{k-18-w}\),
\(m_0=32HW,\ Y=m_0J\). Draw \(c\) uniformly among the
classes below \(m_0\) that are \(D-1\bmod 2D\), equal to
\(1,2,3\) at \(3,5,7\) and units at the other wheel primes.
Every label
\[
          N=Y+c+m_0 x,\qquad 0\le x<J
\]
is \(31\bmod96,\ 7\bmod60\) and exceeds \(10^{99999999}\).
We have \(2^{E-33}\le Y<2Y<2^{E-31}\) and
\(d\ge117521799\). The [power exclusion](prime_norm_half.md)
is particularly useful here. A proper prime power \(p^e\)
would have odd \(e\ge3\), whence \(D\mid p+1\) by factoring
\(p^e+1\) with odd cofactor. But \((D-1)^3>2^E\).

Let \(\chi_N(a)=(a/N)\) be the Jacobi character. Modulo
two this is the unit indicator. Reflection shows that its
sum \(H_N\) on \(0<a<N/2\) has parity \(\varphi(N)/2\).
For \(N=3\bmod4\) this is one exactly at prime powers.
Thus we have the **exact** prime indicator on this population.

For a signed shortening let \(S(t)=\sum_{0<a<Nt}\chi_N(a)\).
Odd symmetry gives \(S(1-t)=S(t)\) at the interior nonties.
Substitution \(y=ra-jN\) gives
\[
 \sum_{j=0}^{r-1}\left[S((j+t)/r)-S(j/r)\right]=\chi_N(r)S(t)
\]
for the unit multipliers and nontied boundaries here.
Since \(\chi_N(2)=1,\ \chi_N(3)=-1\), successively use
\((r,t)=(2,1/2),(2,1/3),(3,1/2)\) to obtain
\(S(1/4)=H_N,\ S(1/6)=H_N,\ S(1/3)=2H_N\).
Hence \((N/4,N/3)\) returns the full signed value.

For parity an even shorter interval works. On all units
modulo 60 the bit
\[
 f(m)=\lfloor13m/30\rfloor-\lfloor2m/5\rfloor\bmod2
       = [ (3/m)=-1]
\]
by the 16-entry table. It is additive on multiplication.
The required bit is
\[
 \boxed{\displaystyle
    \sum_{2N/5<a<13N/30}\chi_N(a)
       \equiv\sum_{s\mid\operatorname{rad}N} f(N/s)
       \equiv [N\ \text{prime}]\pmod2 .}                    \tag{1}
\]
The middle equality follows from inclusion-exclusion.
At two or more distinct prime factors every linear term
occurs an even number of times. For a prime power the bit
is \(f(p)=f(N)=1\), with proper powers excluded as above.
For \(N=30v+7\) the endpoints in integers are \(12v+3\)
through \(13v+3\), length \((N+23)/30\). This is a 15-fold
shortening up to endpoint rounding. The signed integer
value usually changes.

The [old norm mark](prime_row_lambert.md) is instead
\(\tau(N)/2\bmod2\). It can also report \(p u^2\) with
\(u>2^{25}\). For an exact norm answer, replace the middle
expression of (1) by its sum over all \(N/t^2,\ t^2\mid N\),
using the prime-power form of the test on these quotients.
Indeed if the unique odd exponent is \(e\), the number of
prime-power quotients is \((e+1)/2\). With more than one
odd exponent it is zero. For discovery the exact prime
flag avoids this square correction.

## All fixed masks on a residue class

For a grid of denominator \(M\) consider a union of cells
in \([0,1)\), ignoring integer ties, and let \(f(r)\)
be the parity of the number of its positive grid tests
\(a/r\) in the mask. Use endpoints strictly below one,
or reflect into the lower half. This bit depends only on
\(r\bmod 2M\) by the floor differences, and \(f(1)=0\).
Take \(G=(\mathbb Z/2M)^\times\) and a fixed class \(C\)
with a nonsquare component. For a population with no
proper powers we use the following stronger design rule.
Require the prime-power bit on **all products** in class
\(C\), including repeated factors with arbitrary positive
exponents. This property holds exactly when
\[
       f(xy^2)=f(x),\qquad f(Cx)=1+f(x)
                      \quad(x,y\in G).                       \tag{2}
\]

For necessity put \(l(x)=f(C/x)+f(C)\). A nonempty list
of distinct prime factors with residues \(x_i\) gives the
XOR of \(l(\prod_{i\in S}x_i)\) over all subsets by
inclusion-exclusion. Repeated residue classes are allowed.
Any list whose generated subgroup contains \(C\) is possible
by choosing positive exponents and distinct primes in those
classes by Dirichlet's theorem. The singleton \(C\) gives
\(l(C)=1\). The pair \(C,x\) gives \(l(Cx)=1+l(x)\).
The pair \(x,Cx\) then gives \(l(x^2)=0\). In the triple
\(x,Cx,y\), the four terms without \(y\) cancel, so
\(l(x^2 y)=l(y)\). This is (2) after translating back.

Conversely in \(G/G^2\) the subset of primes with odd
exponent multiplies to \(C\). It is nonempty. Pair every
subset with its symmetric difference with that subset.
Each pair contributes one by (2), giving \(2^{\omega(N)-1}\)
modulo two. Nonlinear functions on the square classes
can therefore work. For squarefree products alone pairing
complementary divisors needs only \(f(x)+f(C/x)=1\).
The three cells numbered 4, 24 and 35, starting at zero
on the 120-grid, pass this weaker test at \(C=127\bmod240\).
Every one gives a false positive on the formal repeated
pattern \(p^2q\) with \(p=11,\ q=3127\bmod3360\).
The replay uses a prime representative for \(q\). Such
residues can be realized above the wheel. This is a
residue control, with no claim of a particular prize-size
composite in the finite interval.

For an endpoint store its vector of floor-bit differences
at \(x,Cx\) and \(x,\min(xG^2)\). Two endpoints work if
their vectors differ by ones in the first coordinates and
zeroes in the second. The replay first filters on a subset,
then verifies every surviving pair on the whole group.
At grids 120, 840, 1,680, 3,360, 6,720 and 13,440 the
unique lower-half interval of width at most \(1/30\)
passing (2) is (1). At \(M=120\) combining cell vectors
in pairs rules out one through three cells, and gives
135 four-cell masks including 43 nonadditive ones.

### A lower bound even for a mask chosen after the draw

Allow any mask obeying (2) at the selected class, on any
rational grid supported by wheel primes, even at arbitrary
prime powers. Write it after cancellation as at most
\(2^{67}\) disjoint intervals. Square invariance makes
\(f\) depend at most on \(r\bmod 8W\) on wheel units,
since every unit congruent to 1 at an odd prime has a
square root at all its powers, as does 1 modulo eight
at powers of two. Take \(r_0=N\bmod 8W\). Then all
\(r=r_0+8Wt\) have \(f(r)=1\).

There are more than \(2^{67}\) pairwise coprime such
integers below \(2^{48574438}\). To prove this greedily
use \(0\le t<2^{272}\). Each earlier integer has fewer
than \(2^{21}\) prime factors, all above \(2^{25}\).
At each step fewer than \(2^{88}\) old primes each
exclude one residue of \(t\). Their reciprocal sum is
below 1.35. Up to \(2^{94}\) use the logarithm of the
[product upper](quadratic_line_radius_strip_square_budget.md)
times the [TF25 survival upper](prime_norm_split.md).
Larger primes cost at most \(2^{-6}\). The independent
product exceeds \(1/4\) since
\(1.35\cdot2^{25}/(2^{25}-1)<2\log2\).
Bonferroni through order three on the actual interval
therefore leaves a fraction exceeding
\[
     1/4-1.35^4/24-4\cdot2^{3\cdot88-272}>.09 .
\]
Here the fourth elementary symmetric sum controls the
product truncation, and each CRT count costs at most one
in rounding. This proves the greedy step.

Each such integer forces a positive proper fraction in
the mask. Two must occur in one interval, and their
coprime denominators force separation above
\(2^{-97148876}\). Thus an explicit evaluation on a
physical label has an interval longer than
\(2^{235043931}\) before endpoint rounding. Even one bit
per tested integer exceeds the annual traffic budget.
This bound requires the universal property (2). It also
allows masks varying with the chosen residue and full draw.
A faster implicit interval calculation remains open.

## A common shifted sum and the cost of one scalar

Use any nonempty active set of panel positions with
nonzero weights \(w_j\) in a binary extension field.
Weights for a flag are 1. A 22-bit code uses a vector-space
identification with \(\mathbb F_{2^{22}}\), omitting zero
weights. Put \(L=\operatorname{lcm}_j N_j\). On the cyclic
group of order \(L\) form the measure
\[
 \mu=\sum_j w_j\sum_{a\in(\mathbb Z/N_j)^\times}
                        [aL/N_j].
\]
The sum of the measure in \((2L/5,13L/30)\) is the
requested weighted XOR. Operationally we can even take
\(L=\prod_jN_j\) to avoid forming the lcm. Either choice
is a common integer period with wheel-unit prime support
in the sense that all prime divisors lie above the wheel.
No target product or measure was materialized.

Write \(B(s)=\sum_{u=1}^{(L-1)/2}\mu(s+u)\).
Reflection, odd period, total mass zero and invariance
under doubling give
\[
 B(s)+B(-s)=\mu(s),\qquad
 B(s)+B(s-1)=\mu(2s-1)+\mu(2s).
\]
They propagate a bit without fixing \(B(0)\). On a
single label the second difference on the right vanishes
through positive shifts \(2^{24}\) by the wheel.

### All shifts

Fourier transform at a primitive \(L\)-th root in the
algebraic closure of the binary field. By summing over
units at each prime power (subtract multiples of the
prime), the transform is
\[
 \widehat\mu(k)=\sum_j w_j
       [\gcd(k,N_j)=N_j/\operatorname{rad}N_j].
\]
In particular \(\widehat\mu(0)=0\). For a single interval
on a grid \(q\le2^{25}\) with endpoint numbers \(a<b\)
and \(0<b-a<q\), its discrete length \(h\) satisfies
\(0<|qh-(b-a)L|<q\). This follows from the distinct
endpoint residues modulo \(q\). Hence \(\gcd(h,L)=1\).
Its transform is nonzero at every nonidentity frequency
by geometric summation. This includes the 1/30 mask and
the half-window. Their complete shifted-answer rank is
therefore the support size of \(\widehat\mu\).

That size is at least \(\varphi(N_i)\) for **every**
active \(i\). Restriction of \(\mu\) to the subgroup
of order \(N_i\) retains exactly its own unit measure
because no distinct labels in \([Y,2Y)\) divide each
other. A character restricts to one character. The unit
measure has exactly \(\varphi(N_i)\) nonzero frequencies.
Since there are at most \(E/25\) prime divisors and
each exceeds \(2^{25}\), this rank exceeds
\(.60Y>2^{332192806}\).

Another lower bound is \(L/N_i\). For each \(p^e\parallel
N_i\) vary the frequency residue modulo \(p^e\) between
0 and \(p^{e-1}\), holding higher digits fixed. Vary
all such coordinates independently. XOR over this cube
kills every other label because it lacks at least one
required prime power. The \(i\)-th contribution is \(w_i\)
at exactly one vertex. The free higher digits and remaining
CRT coordinates give \(L/N_i\) disjoint cubes.

### Collapse at the requested unshifted scalar

The rank overstates the necessary work for the one
scalar. Group \(k\) by additive order \(R=L/\gcd(k,L)\).
The transform of the measure is constant on this group.
Write \(P=\operatorname{rad}R,\ t=L/R\). The sum of the
mask transforms on this order equals
\[
      K_R=\sum_{d\mid P} f(td)\pmod2 .                        \tag{3}
\]
Indeed the Ramanujan sum at grid point \(a\) is odd
exactly for \(\gcd(a,R)=R/P\). Set \(a=(R/P)u\) and
apply inclusion-exclusion for \(\gcd(u,P)=1\) to the
mask at denominator \(tP\). The order-one term is free
to omit since the measure has zero total mass.

For the additive bit in (1), \(K_R\) vanishes whenever
\(P\) has at least two primes. A nonlinear mask satisfying
(2) can have a nonzero \(K_R\) there. Even then its
**product** with the measure transform vanishes, provided
all active labels are in its prescribed class. In fact a
contributing slot has
\(\nu_p(L/R)=\nu_p(N_i)-1\) at every \(p\mid N_i\).
Thus every prime of \(N_i\) divides \(P\). Pair the
subsets in (3) using the nonempty odd-exponent subset
of \(N_i\). The square-class shift is \(C\), so every
pair contributes one, and the number of pairs is even.
This also proves the assertion when (2) holds at several
classes including that of the contributing slot.

For \(R=p^a\), a contribution requires \(N_i=p^e\)
and \(a=\nu_p(L)-e+1\). The mask then contributes one
by (2). Hence the surviving orders correspond precisely
to the prime slots on the physical panel. Finding the
surviving orders is still the original selection problem.
On 135 masks and the four mixed test labels 127, 367,
847, 2047 the replay found 172 nonzero **raw** mixed
kernel terms, 6,210 nonzero mixed input terms, and no
nonzero mixed product in 12,960 order cases.

## One common permutation for two responses

Take \(A,B\le2^{22}\). Positions \(0,\ldots,A-1\)
and \(A,\ldots,A+B-1\) are the first and second groups.
Draw independently of \(c\)
\[
 x_i=a+bi+2\sum_{j=2}^5 d_j i^j\bmod J
\]
with \(a\) uniform modulo \(J\), \(b\) uniform odd,
and independent uniform \(d_j\bmod J/2\).
The difference quotient is always odd. This permutes
the full address word. Each position is uniform and no
two labels coincide.

### Joint high lifts

On a tuple of two through six distinct positions the
distribution of addresses is uniform on the affine
image of the coefficient words. At a pivot \(i\) let
\(P_i=\prod_{l\ne i}(i-l)\), over the tuple. Then
\[
    \nu_2(P_i)\le\sum_{j=1}^{22}\min(5,2^{23-j}-1)
                  =104 .
\]
Multiply the Lagrange cardinal polynomial at \(i\) by
\(2^{105}\). Its coefficients are dyadic integers in
the 2-adic sense, all even, by removing the odd part
of the denominator modulo \(J\). It is thus an allowed
coefficient difference. It moves the chosen coordinate
alone by \(2^{105}\). Consequently, conditional on just
the tuple's attainable low words modulo \(t=2^{105}\),
the high lifts are independent and uniform. A single
coordinate is already uniform by translation.

The [smoothed prime-count argument](prime_norm_window_permutations.md)
continues to this \(t\). There are \(C_t=tC_1\) classes,
\(J_t=J/t\) lifts, with \(C_1J^2>2^{E+395}\) and
\(m_0t<2^E\). The one-sided mean squares for the prime
fraction per lift are each below
\(2^{28+E}/(C_tJ_t^2)<2^{-367}t=2^{-262}\).
Use the same \(2^{-64}\) smoothing and Dirichlet GRH.
A union over both signs and the \(t\) low words at
deviation \(2^{-58}\) loses less than \(2^{-40}\) over
\(c\). Thus at every good \(c\) all conditional rates
are simultaneously in \([p_-,p_+]\) with
\[
 \begin{split}
 p_-&=1/(.03240017180909(E-30)\log2)-2^{-58},\\
 p_+&=1/(.03240017066179(E-34)\log2)+2^{-58}.
 \end{split}
\]
The replay rounds the logarithm outwards. No union over
all tuples is needed. The earlier prime supply bound of
over \(2^{166096821}\) eligible anchors per initial
wheel class and slot still holds for every fixed choice
of the nonconstant coefficients. Translation by \(a\)
gives exactly the earlier single-position progression.

### The count polynomial

If the two groups contain \(z,w\) primes, the guaranteed
credit is
\[
      g(z,w)=[z=1]+[z\ \mathrm{even},w=1].
\]
Only credit an actual singleton in the chosen group.
A multiple hit can give a misleading tag. Reject a tag
beyond the group length, and otherwise submit the one
corresponding label to the distance test and proof.

Keep terms through total degree six in
\[
   F(z,w)=\sum_{1\le i+j\le6}(-1)^{i+j-1}
             c_{ij}\binom zi\binom wj,\qquad
 c_{i0}=i,\quad c_{0j}=j,\quad c_{ij}=j2^{i-1}\ (ij>0).
\]
This is a pointwise minorant of \(g\). Evaluate at one
the order-five Taylor polynomial at zero of
\[
 z(1-t)^{z-1}+
 \frac{w}{2}(1-t)^{w-1}(1+(1-2t)^z),
\]
taking a zero-prefactor term to be zero. Each sixth
derivative term in the integral remainder has a
nonnegative multiplier and an integral of the form
\(\int_0^1(1-t)^a(1-2t)^b\,dt\) with \(a,b\ge0\)
after including the remainder kernel. Even for odd
\(b\) it is nonnegative by reflecting the upper half.
At \(z+w\le6\) the formula is exact.

Expectations through degree six coincide with those of
an artificial mixture. Draw the low words of the entire
panel, then take independent prime indicators at their
respective conditional rates. This equality holds
monomial by monomial by conditioning on the participating
low words alone. It makes no independence assertion
for larger actual tuples.

At homogeneous probability \(p_-\), define
\[
   G(A,B)=\sum_{1\le i+j\le6}(-1)^{i+j-1}c_{ij}
              \binom Ai\binom Bj p_-^{i+j}.
\]
The two forward differences are above \(1.2816\cdot
10^{-8}\) and \(1.7098\cdot10^{-8}\) on the size square
even after subtracting the ordinary extra-mark price.
The replay proves this using exact degree-five tensor
Bernstein coefficients on \([0,4194305]^2\). The expected
minorant is multiaffine in the individual probabilities.
At the homogeneous lower endpoint its derivative in any
one probability is the corresponding forward difference
from the group with that slot removed, divided by \(p_-\).
This exceeds .09. Any mixed second derivative is at most
\(32\exp((A+B)p_+)\) in magnitude by the coefficient
bound and the binomial expansion over other slots.
The change in the first derivative throughout the whole
box is below \(32\cdot2^{23}(p_+-p_-)\cdot4<.000007\).
Thus every rate can be replaced by \(p_-\) for the lower
bound, including in the negative terms collectively.

### Why use degree six

For \(A=B=2^{22},\ n=A+B\), put mass
\(m_{12}=\binom n5 p_-^5/\binom{12}5\) at total 12
and successively put
\[
 m_i=\binom ni p_-^i-\sum_{t>i}\binom ti m_t
        \qquad(i=4,3,2,1,0)
\]
at the indicated totals. Place the hits uniformly without
replacement. All masses are positive. The 21 joint
binomial moments through degree five match independent
Bernoulli labels exactly, yet the expected credit is only
**.4869128612**. Thus no total-degree-five pointwise
minorant using those moments can certify .50 here.

For \(n p_-\le1\) the sixth-degree bound at homogeneous
probability is optimal among such minorants. Assign mass
\[
 \binom Ai\binom Bj p_-^{i+j}
 \sum_{u=0}^{6-i-j}(-p_-)^u\binom{n-i-j}u
\]
to \((i,j)\) through total six. These are nonnegative
by decreasing alternation. Binomial inversion gives
exactly the 28 moments through six, including total
mass one. All support points achieve equality in \(F\).
The threshold totals below satisfy \(np_-<1\).

## Threshold and full charge

Deduct \(.002002+2^{-40}+2^{-60}+2\cdot2^{-100}\)
for execution, exceptional low class, distance and sampler
with rounding slack. For the ordinary norm bit additionally
deduct \(n e_f\) from the [square-cofactor estimate](prime_norm_window_permutations.md).
Every position has the original single-slot sampling law.

| Total | First | Second | Exact flag net | Ordinary norm net |
|---:|---:|---:|---:|---:|
| 7,234,701 | 3,483,207 | 3,751,494 | .49999998946 | .49999996056 |
| 7,234,702 | 3,483,207 | 3,751,495 | .50000001547 | .49999998657 |
| 7,234,703 | 3,483,208 | 3,751,495 | .50000004148 | .50000001258 |
| 7,241,648 | 3,620,824 | 3,620,824 | .50000003620 | .50000000727 |
| 8,388,608 | 4,194,304 | 4,194,304 | .52344785143 | .52344781792 |

For each of the first three totals the second forward
difference in the first size at fixed total is below
\(-1.9\cdot10^{-14}\) over its feasible interval. Exact
degree-four Bernstein coefficients prove this after
extending the lower endpoint down to a multiple of four.
Each indicated integer is strictly better than both
neighbors. The forward differences proved above exclude
all smaller totals. The balanced predecessor with
3,620,823 in each group gives .49999998464 for the exact
flag. The minima apply to the stated evidence and debits.
The projections require the lower probability model and
successful computation of the observations. The last
digits show a numerical threshold, not measured accuracy
of a running system.

The [wheel sampler and calendar](prime_norm_window_permutations.md)
have zero prior exclusions and a cap of 1,024 wheel
attempts. Add four words of \(\kappa-1\) random bits.
The resulting packed stream takes below 179,991,907
expected bytes, capped at 6,311,815,746 bytes. There is
no need to store all the labels. Initializing the first
six addresses and differencing them supplies the value
and five successive differences. Advance them in order
from value to fourth difference, each by adding the
next one modulo \(J\). To generate the labels directly
scale the initial differences by \(m_0\), advance modulo
\(Y\), then add \(Y+c\). Keep six full words, about
249.2 MB at the maximum label precision, before workspace,
the wheel and proofs. The two returned words can be
decoded by bit operations, a range check and evaluation
of the position polynomial at one index. Charge the
setup and full-width arithmetic even if neither group
has any primes.

At .0066899224 T4 seconds per square and zero to .001
seconds per linear step, the [deterministic primary and
independent signed replay](prime_cube_compact.md) each
cost at most 546,863,815 squares and 761,534,824 linear
steps in the model. Use 365 days, reserve 75 days,
three setup hours and 60 input seconds. In addition to
the previous four .001-second actions per position price
the five modular additions at .001 seconds each. At
7,234,702 slots this leaves **16,140,005–17,663,074
seconds** for wheel, CRT, extra setup, rejected draws,
acquisition, communication, recovery, retries and all
other work. The full groups leave 16,129,619–17,652,689
seconds. Even with zero character computation cost,
each explicitly scanned interval in (1) on a single
physical label exceeds \(2^{332192802}\) terms. At one
bit each this exceeds a year at 320 GB/s. Computing the
unit indicator by a gcd instead of a signed Jacobi
evaluation still requires the scan in this implementation.
The formal common transform does not supply an affordable
algorithm for the two unshifted answers.

## Replay

[Exact replay](prime_norm_window_jacobi.py) on one
low-priority Apple M4 thread offline.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_jacobi.py
~~~

* On 203 labels there were 95 marks including two nonprime
  powers. The 1/30 signed value differed from the half sum
  199 times. Moving its interval one step changed seven
  parities. All 102 signed 1/12 tests passed. On 334 labels
  with the dyadic and five residues, independent positive
  norm counts agreed with divisor parity and found 12
  composite extras beyond the power test.
* In 33,048 shifted comparisons and 12 spectra the common
  calculation agreed with the separate slot intervals.
  Two cases returned zero at high translation rank.
  Two tiny periods had a common factor with the interval
  length, requiring the explicit spectral correction in
  the replay. At the physical wheel this is impossible.
* The lift replay checked 3,810 pivots on 837 tuples
  and 2,030 cases where losing a bit made the cardinal
  leading coefficient odd. In this latter test we used
  tuples of size at least two and considered the reduced
  interpolant at degree below tuple size. It also checked
  1,664 whole permutations and 87 conditioned fibers,
  including too-shallow conditioning. A first miniature
  word left no high digit on the most clustered input,
  so the pivot test uses nine bits.
* There were 961 pointwise minorant checks and 1,024
  decodes, with 150 credited zero tags and 418 misleading
  multiple-hit tags. End to end, 240 miniature panels
  returned 148 verified prime positions, including all
  95 guaranteed cases. Eight codes were out of range.
  These are exhaustive or deterministic identity controls.
  No predictive rate is inferred from them.
* The prime-researcher checks independently reproduced
  the 1/30 identity on 84 and 102 labels, the 135-mask
  count, the Fourier and lift arguments, and the six-term
  optimum. One independent negative control included
  \(N=3\bmod8\) in the signed 1/12 test and failed.
  Restoring the \(7\bmod8\) hypothesis resolved it. The
  degree-five witness was first found by a tiny linear
  program and verified here using exact finite moments.
* Seven timed parent runs including two diagnostic failures
  used **3.35 CPU seconds**, 3.88 summed wall seconds
  and 41,254,912 bytes peak RSS. Separate agent checks
  reported about 1.93 CPU seconds plus brief untimed
  exploration. No GPU, cloud, prize-size labels or
  predictive holdout use.

The open computation is the value at the unshifted
mask without identifying the surviving conductor orders
first. Next try eliminating the unit indicator before
taking the parity. Compare Möbius sums on the full
panel against common small-denominator truncations,
and charge the remaining large denominators and all
endpoint corrections.





