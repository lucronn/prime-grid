# Quadratic weights on a dyadic tree

## Protocol · 2026-12-19

Use the [unstruck lag-24 root](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md),
new prime-moment hypotheses and existing charges. At each address test the
binary moments of order zero through two, both as a full symmetric matrix
and as three odd field powers with random quadratic check bits.
Use only dyadic child addresses. State the effective degree if the child
restriction is expanded in the original 28 variables. Test a single
unchanged root as a separate control, including two complementary
four-element sets with identical quadratic weights. Check a random
binary linear projection followed by count parity and tag XOR.

Predict that an augmented binary moment matrix of rank at most three
identifies a support of at most three positions under a twelve-mark cap
and no four-way XOR collision. Prove or refute the prediction including
the case of eleven positions. Bound both the four-way collision and
terminal-bin overload by a fourth-order version of the two-position upper
sieve, using full frozen-prime allowances for squares. Test dyadic depths
six through nine and sixteen independent check bits. Include the actual
finite-window and large-square costs. Reject any purported success floor
at or below one half, or any exact recovery claim on its first discrepancy.

Check small signed theta sections, planted supports including repeated
cancellations and close dyadic prefixes, and all translations of the
three-bit cube counterexample. Test small frozen wheels on complete
shifts before changing the primes and ranges. Verify the large-prime
local formula on separate small complete boxes. Use one low-priority
core, fixed seed 240212, no full-size lists or production powers.

### Refinement after the first tree replay

The full tree cleared half at depth nine under the ten-mark
cap. Try following only one overfull child after late-screening
all small children. If both are overfull choose uniformly,
charge an additional possible failure of one half for four to
seven false marks and one from eight onward, and check whether
the existing eleven-mark slope already covers this loss.
For terminal overload retain the fourth slot's forbidden
classes through 257, in place of dropping every frozen
condition on that slot. Test the same depth range and
16-bit checks. Require at most ten vectors of 100 bits and
a net floor over half. Enumerate all ordered small/large
splits with total marks through eleven to check the joint
penalty, including the overflow cases above this range.

## A single quadratic root is ambiguous

Use \(w_i=i+2^{27}\) as a 28-bit vector for \(|i|\le94906265\).
With \(v_i=(1,w_i)\), the entire binary moment matrix is
\[
               M(S)=\sum_{i\in S}v_i v_i^\top ,
\]
where \(S\) is the set of offsets with odd representation count.
The 407 distinct monomials are one, 28 bits and 378 pair products.
Every Boolean polynomial weight through degree two factors through
this matrix. For example a random affine bit followed by count
parity and tag XOR in each of its two bins gives only linear
combinations of its entries. Repeating these projections cannot
separate equal matrices.

Take the selected cube \(i=3(a+4b+16c)\) with binary \(a,b,c\).
All tags depend affinely on these three bits. Every quadratic
monomial sums to zero on the cube. Thus any four points and the
other four give the same matrix, with no common position. Among
the 35 complementary pairs, 28 have rank four and no internal
four-tag XOR collision. This is a worst-case obstruction for
arbitrary sparse inputs. The test makes no claim that both sets
are the prime support at some actual center.

## Recovering a short list and testing its size

The workable design uses a sequence of **dyadic addresses**.
At each address the weights are quadratic in that address's
remaining high bits. At depth \(b\), the child \(i=r+2^b j\),
\(0\le r<2^b\), has tag
\[
            w_i=r+2^b(j+2^{27-b}).
\]
The low bits are constants. The high bits are the signed
word of \(j\) with its sign bit flipped. Use the
[shifted section](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
at physical precision \(K-25+b\), with low residue
\(x_0+2^{K-25}r\). This remains below the new modulus.
All 29 by 29 matrices therefore use the same global coordinates,
and the parent is the XOR of its children. If expanded back
at the original root, a depth-\(b\) address indicator can cost
\(b\) further degrees. The degree-two result is per physical
address. It requires neither a preliminary strike nor a
progression of odd stride.

Suppose \(m=|S|\le12\) and no four distinct tags in \(S\) have
zero XOR. Then
\[
                \operatorname{rank} M(S)\le3
                         \quad\Longleftrightarrow\quad m\le3 .
\]
Indeed if the matrix of columns \(v_i\) has rank \(r\),
its product with its transpose has rank at least \(2r-m\)
by the dimension of the kernel. All pair sums are distinct
nonzero elements of its subspace of first coordinate zero,
so \(\binom m2\le2^{r-1}-1\). For \(4\le m\le12\) with
\(m\ne11\), this contradicts \(r\le\lfloor(m+3)/2\rfloor\).

At eleven, \(r\le7\) would give ten nonzero columns of
rank at most six upon translating one point to zero.
No sum of one through four of these columns vanishes,
using the original translated point for sums of three.
Their kernel contains a four-dimensional binary subspace
of minimum weight at least five. At each of ten coordinates
at most eight of its sixteen words have a one. At least seven
of its fifteen nonzero words have even weight, giving total
weight at least \(7\cdot6+8\cdot5=82>80\), impossible.

Return the following **100 bits** per address.

* Use the [three field sums](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
  of \(w_i,w_i^3,w_i^5\) over \(\mathbb F_{2^{28}}\),
  costing 84 bits. Their degree is at most two since
  Frobenius is binary linear. Apply the existing locator
  for at most three tags and verify its output, range and
  address. These sums alone recover any support of at most
  three. A solver failure signals a larger node.
* Include 16 independent uniform binary linear combinations
  of the entries of \(M\). Use the **same** random weights
  throughout, independent of the draw and of any branch
  coins. If a short candidate list exists, compare all 16
  bits against its moments. When the true node has four
  through twelve marks and no four-way XOR, its matrix
  has rank above three and the candidate matrix has rank
  at most three. Acceptance then costs at most \(2^{-16}\)
  for that node. Returning all 407 monomials instead gives
  a deterministic test and includes the three field sums.

For the randomized case condition on the true tree and branch
coins, ignoring any check failures to fix the ideal path.
Charge the first erroneous short acceptance by a union bound
over just the large nodes inspected on that path. Any short
candidate used for comparison depends only on the three
field sums. Adaptivity therefore requires no independence
between the repeated uses of the 16 random checks.

## Bounding four marked positions

The 55M law, endpoints, distance, automatic selector
\(i=0,2\bmod3\) and \(n=126541687\) are as in the
[one-address calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md).
Every mark has \(N_i=P b^2\), including \(b=1\) for a
prime. First charge **any** mark with \(b>2^{192}\) or
with a prime divisor of \(b\) above \(B=2^{20}\).
The [large-factor argument and Euler mass](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
bound this by
\[
 n\left(\frac{1.154\cdot1.071}{15981772.7206008}
             \frac4{B-4} + 3\cdot2^{-64}+28\cdot2^{-96}
                 +2^{-120}\right)+2^{-220}
 < .000037331.
\]
Indeed the product over small-cofactor weights is below
1.071, and for primes above \(B\) the remaining sum is at
most \(4/B\). Expanding their nonempty product costs at
most \(4/(B-4)\). The tiny additional allowance covers
finite-box inflation. For all other marked positions
\(P>2^{H-27-384}\). At every active prime \(p=\pm1\bmod8\)
through \(B\) it is necessary that \(p\nmid N_i\) or
\(p^2\mid N_i\). Above \(B\) and through the sieve level
it is necessary that \(p\nmid N_i\). These are probability
bounds only. The decoder never applies this preliminary mask.

### Four-position upper sieve above the frozen primes

Use the [two-slot lattice proof](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
with **four** distinct offsets, conditioning the two free
coordinates modulo \(C^2\), where \(C\) is the odd primorial
through \(B\). Use level \(2^J,\ J=72000000\) to allow for
this increased modulus. At an active prime \(p>B\) each of
the two independent split coordinates must avoid \(s_p\)
values, the number of distinct offsets modulo \(p\). Hence
\(1-g_p=(1-s_p/p)^2\). Except at primes dividing one of the
six differences, \(s_p=4\), giving
\[
     \frac{g_p}{1-g_p}\ge(1-1/p)^{-8}-1 .
\]
Each difference has absolute value below \(B^2\), so omit
at most six active primes above \(B\), at cost at most
\((1-1/B)^{-48}\) on the fourfold ideal product.

In the lattice discrepancy, at most eight lines minus
sixteen intersections are used at each prime. Including
three allocations of a prime between the two Selberg
divisors gives \(72^{\omega(m)}\) terms. The area has
binary logarithm at least \(M_v+U-8B-2=155259411\) for
\(M_v=54999925,\ U=108648096\). The same homogeneous
norm divisibility holds after cancelling the unit \(C^2\)
modulo \(m\). With \(X=2^{2J}\), \(1+\log X<2^{27}\),
the constant, axis and mixed exponents are bounded by
\(-11257489,-46609365,-22449.5\). For example the last is
\[
 6+(2J+27(72^2-1)+26+11074533-155259411)/2.
\]
The first two replace the exponents on \(1+\log X\)
by 71 and 72. Even summing over \(n^4\) choices leaves
the total additive error below \(2^{-200}\).

Write \(P_B=\prod_{p\le B,\ {\rm active}}(1-2/p)\) and
\(\gamma=.6232\cdot.6931/2\). Iterating the integrated
odd ideal bound \(I(t)\ge\gamma(t-20)_+\) gives
\(\gamma^4(J-80)^4/4!\) for the fourfold convolution.
Indeed at each step sum the preceding positive-part
power against the odd ideal coefficients and integrate
its derivative against \(I(t)\). Remove the same frozen
and inert factors per copy as in the pair bound. Thus
the upper main term for a given ordered quadruple is
its complete frozen fraction times \(4! D_4/P_B^4\), with
\[
 D_4=(1+2^{-256})
   \left(\frac{1.154}{\gamma(J-80)}\right)^4 (1-1/B)^{-48}.
\]
The factorial cancels when charging unordered sets. All
estimates on ordered quadruples below count every permutation.

### Summing the frozen fractions

At a fixed frozen active prime condition on the center
coordinate. The \(v\)-slope is a unit, and \(y\) is a
unit. Exactly \(2(p-1)\) residues modulo \(p^2\) give
valuation one. Put \(\eta_p=1-2/p+2/p^2\). Conditional on
the first \(r\) offsets passing, the chance for a next
offset \(j\) in a complete period is bounded above by
\[
 \eta_p+\frac1p\sum_{i\ {\rm previous}}
   \big(2[j=i]+[j=i+\lambda_p]+[j=i-\lambda_p]\big)
                    \qquad(\text{classes modulo }p),
\]
where \(\lambda_p=2\rho y/2^{K-25}\) and \(\rho^2=2\bmod p\).
Indeed subtract from the unconditional forbidden mass
at \(j\) its intersections with previous forbidden sets,
using the two roots modulo \(p\). Dividing the remaining
forbidden mass by the probability of earlier survival
can only increase it. A previous zero survival contributes
nothing. The bounds are uniform in the center because
\(y\bmod p\) is fixed.

Expand the nonnegative correction terms over primes. For
any CRT modulus in this expansion the number of slots in
one residue class is at most \(N/q+2\) in a dyadic bin
of \(N\) selected positions, since each of the two
progressions modulo three has unit step modulo \(q\).
The complete mean factor per prime is
\(\eta_p+4r/p^2\), and the total coefficient mass is
\(\eta_p+4r/p\).

Let \(T\) upper-bound \(\sum_p1/(p(p-2))\) over frozen
active primes. Summing through 257 and bounding all
remaining integers by \((1/256+1/257)/2\) gives
\(T<.042015\). With the earlier active bound
\(\sum 2/p<2.77\), set
\[
 L=e^{2.77+2T},\quad A_r=e^{(2+4r)T},\qquad
 B_r=e^{(2r-1)2.77+2T}\quad(r=1,2).
\]
Here \(P_B^{-1}\le L\) by the logarithmic series,
the mean product is at most \(P_B A_r\), and the mass
product at most \(B_r\) for \(r=1,2\). No CRT rounding
is needed at the first slot. Thus the sum of the first
three frozen fractions divided by \(P_B^3\) is at most
\[
       C_3(N)=N A_0(NA_1+2B_1L)(NA_2+2B_2L).
\]

For the four-tag XOR event, an ordered triple fixes the
last tag uniquely. Drop its frozen conditions, retaining
its full upper sieve above \(B\). This gives loss at most
\(D_4 L C_3(n)<.002274690\). For overload at depth \(d'\),
there are \(2^{d'}\) bins of sizes at most
\(N=\lfloor n/2^{d'}\rfloor+2\). The first pilot dropped
the fourth frozen condition entirely. For the final bound
retain its factors through 257. The fourth sum is at most
\[
 \begin{split}
     N a+2b,\qquad
     a&=\prod_{p\le257,\ {\rm active}}(1-2/p+14/p^2)
             <.584520,\\
     b&=\prod_{p\le257,\ {\rm active}}(1+10/p+2/p^2)
             <45.477 .
 \end{split}
\]
Consequently the chance of any bin with four or more
marks, apart from the exceptional cofactor debit, costs
at most \(2^{d'}D_4 L C_3(N)(Na+2b)\) plus the stated
finite error. The two depth debits are below .012079607
and .001767990 at eight and nine respectively. These
bounds need no joint prime-distribution hypothesis.

## One overfull child per level

Use the [same unverified moment assumptions](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
\(\mathbb E Z>1.927089620,\ \mathbb E Z(Z-1)<4.342115430\),
where \(Z\) counts genuine primes in the selected population.
Let \(F\) count other marks, \(\mathbb EF\le .64030093622\).
First consider an ideal decoder recognizing all nodes of
size at most three, with a depth sufficient to reach them.
At a split read one dyadic child and infer the other by XOR.
Try the screen through 65,536 on **all** recovered short
lists, before following any larger child. Return the least
survivor when present. If both children are large follow
one uniformly, otherwise follow the unique large child or
stop. At the depth limit stop on any unresolved large node.
Only one label ultimately needs proof and replay.

Charge a complete failure for \(Z+F>11\). For the ideal
decoder with every remaining false mark struck after recovery,
the conditional success probability given the positions
is at least
\[
                 h_3(Z)-F/8,\qquad h_3(z)=z(7-z)/12 .
\]
For overflow use \(h_3(z)\le(12-z)/8\) for \(1\le z\le6\).
Outside overflow, abandoning all genuine primes at a split
requires choosing an entirely false child with at least
four marks. For \(F<4\) this cannot happen. For \(4\le F<8\)
there is at most one such sibling along a path that still
contains a prime, since these siblings are disjoint. The
wrong branch then costs at most half. For \(F\ge8\) the
bound is nonpositive. The charge is sharp for four true
and four false marks in distinct large children. A slope
of \(1/9\) failed three of the count controls.

At depth \(d'\) there are at most \(1+d'\) vector reads.
On the ideal path at most \(2d'-1\) large nodes need
validation, since both final children are short outside
the separately charged overload event. Subtract
\((2d'-1)2^{-16}\) for random checks. At most
\(\sum_{j=0}^{d'}[1+(28-j)+\binom{28-j}{2}]\) distinct
scalar monomials are needed across the reads, 2,739 or
2,930 respectively. This counts the zero child and parent
subtraction through the one read per level. The generated
moments, retrieval and any retries all consume the total
budget.

## Conditional costs and control plans

The [existing prices](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
charge .000104579 for any false mark surviving the late
screen. They charge .003953127 for .002 acquisition loss
across the whole plan, distance and an allowance for a
\(2^{36}\) cap on root representations counted once.
The lower input after these charges and \(F/8\) is
.51760653 rounded down. The following floors also
subtract the exceptional cofactor, four-XOR, terminal
overload, finite errors and any random-check loss.

| Depth | Maximum vectors | All 407 bits | Checked 100 bits | T4-days per vector |
|---:|---:|---:|---:|---:|
| 7 | 8 | .42689968 | .42670131 | 22.58796–25.48096 |
| 8 | 9 | .50321490 | .50298602 | 20.07819–22.64974 |
| 9 | 10 | .51352652 | .51326712 | 18.07037–20.38477 |

Use one hour for setup, one for decoding and trial division,
75 reserve days and 86.06894–109.21294 T4-days for proof
and independent replay. The entire evaluator allowance is
180.70372–203.84772 T4-days. These are hypothetical rates.
The probability and cost of obtaining even one matrix at
production precision have yet to be demonstrated.

For direct weighted evaluations the list allowance is a
reserve. A method listing each root representation once
could also accumulate all leaf parities directly. If each
child read instead emits its hits anew and all emissions
share a single cap of \(2^{36}\), choose the physically
read child by an independent fair coin. Conditional on
the parent, its expected list size is half the parent
size, at most half the root size. Thus the total expected
emissions are bounded by \(1+d'/2\) times the prior mean
upper of 134,217,856. At depth nine, charging the extra
\(4.5\cdot134217856/2^{36}\) leaves **over .50447** for
the checked variant. The depth-eight estimate falls below
half under this stricter shared cap.

For the control that recovers **both** large branches,
the first price calculation discarded the fourth frozen
condition. With ten marks, depth nine and up to 18 reads,
the checked floor was .50057838. With twelve marks,
depth eight and up to 23 reads, it was .50319250. The
one-path plan exploits the cost already assigned to
large numbers of false marks.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeislow.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeislow.py)
checked 1,328 frozen conditional cases, 30 complete
large-prime patterns and 256 branch count pairs. All
70 four-point subsets matched their complements under
all quadratic moments and 140 projected bucket tests.
A five-point subset of the cube also had the same
moments as the other three. The adaptive full-tree test
recovered 15 planted supports with 80 reads, including
two families sharing long low prefixes and cancelling
pairs. On the two disjoint small center ranges 2–64
and 66–128, 602 direct signed sections gave 13,244
agreeing lifted coefficients and 506 rank tests within
the stated hypotheses. These are exact decoder and
identity tests. No empirical prime enrichment or
independent production validation follows.

The first arithmetic pilot used .10 M4 CPU seconds,
.11 wall. The first complete replay used .33 CPU,
.45 wall and the refined one .27 CPU, .28 wall. Total
**.70 M4 CPU seconds**, .84 summed wall and 25,706,496
bytes peak RSS. No fitted model, target powers, production
sieve, GPU or cloud.
