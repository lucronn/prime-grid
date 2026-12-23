# Two global quadratic sums in the center test

## Protocol before the construction tests · December 23, 2026

The [fold calculation](gfn_hasse_folds.md) permits arbitrary central
coefficients after all short quotient observations and low derivative
equations. Investigate a global way around it. Write \(N=M^2+1\),
\(4\mid M\), \(D=(N-1)/2=2h\), \(F=(1+X)^D\). At prime N,
the central coefficient of F equals two modulo N. For any reciprocal
row G of degree D, its ordinary and alternating sums of squared
coefficients are the middle coefficients of \(G(X)^2\) and
\(G(X)G(-X)\). On F they are \(\binom{N-1}D\) and
\((-1)^h\binom D h\). Their required prime values are 1 and 2.

* On the already used M = 4, 8, …, 1024 panel compute both exact
  target residues and compare them to independent small prime
  decisions. Compare direct convolution and binomial calculations
  on the small end. Count the additional eliminations over the
  center test. This is an algebraic check on familiar labels.
* Try to force the prime values **using the equations as constraints**,
  separately from directly evaluating those huge sums. Seek reciprocal
  changes preserving all observations, fixing the middle coefficient
  and both quadratic totals arbitrarily and simultaneously. Include
  the full bands around the middle in both products implied by the
  first derivative recurrences. Require the construction to work also
  over non-squarefree examples and after nontrivial probes. Check
  the repeated prime power 125 explicitly. Test rejection outside
  the proposed size bound with a small counterexample.
* On squarefree inputs test whether even all global twists at roots of
  unity can leave the center arbitrary. Hold the true sums of squares
  in each index class modulo L fixed, using L = 4 or larger where
  possible. Independently compare direct weighted sums. Try an
  arbitrary replacement for the center and check the equations,
  edges, input probes and Hasse derivatives against the true row.
* Retire this constraint strategy if the two global equations leave
  the prime values simultaneously attainable for all public 42-bit
  survivors at total probe degree through \(2^{36}\). Give no
  speed credit for computing the sums on tiny inputs. Use a single
  low-priority host thread and preserve all reserved observations.

## Additional squarefree test before opening the band controls

The two sums alone retained all 60 primes and rejected all 196
composites when evaluated exactly. All 16 formal rows instead
attained prescribed triples. Extend the construction to many global
requirements at once. On each prime component let \(k=(N/p-1)/4\).
The prediction is that even enforcing **both** the prime square
pattern and the global alternating duplication identity at every
coefficient in the middle fifteenth of their full lengths leaves
the center arbitrary on squarefree public survivors through
\(t=2^{34}\). Try to disprove the rank bound for every nonzero
combination through lag two at p = 5, including both parities and
linear restrictions. Check larger lags at other primes. Independently
construct a full example on 266,257 using separated coefficient
pairs for lags 1 through 4, plus rank-free direct computations of
both products and a nontrivial quotient. Distinguish the smaller
explicit construction from the general existence result.

## What the global constraints can certify

**Result.** Direct evaluation of either sum retained 60 of 60 primes
and rejected 196 of 196 composites on the small panel. The alternating
sum repeats the original test on every input since h is even and
\(F(X)F(-X)=(1-X^2)^D\). The ordinary sum had no additional hits.
The mathematical issue is whether we can *deduce a failure* from
cheap information about the row. In the observation model below
both required values and the predicted center remain simultaneously
possible. For squarefree composites this survives imposing the two
global identities at every coefficient in the middle fifteenth of
the products.

This result concerns formal rows consistent with the listed
observations. The rows need not equal the binomial expansion.
If a separate algorithm supplies the actual center or the actual
ordinary sum, a mismatch already rules out a prime. There is no
lower bound here on finding such an algorithm, or on rejecting by
an independent obstruction in the original quotient data.

### Setup

Write \(p_0\) for the smallest prime divisor of N. Use the
[previous probe model](gfn_hasse_folds.md#what-the-short-observations-determine):
reciprocity, the known ends and
\((1+X)^j D^{[j]}G=\binom Dj G\) for every \(0\le j<p_0\).
Supply all these derivatives at polynomial arguments modulo monic
quotients, with total degree t counting once per argument. Fix
the complete transcript on F, including any adaptive choices.
On each \(P=p^a\parallel N\) put

\[
 k=(N/P-1)/4,\quad r=(P-1)/2,\quad A=(1+X)^r,\qquad
 G=F+A(X)U(X^P).
\]

All p are one modulo four. Take U reciprocal about k with zero
endpoints, allowing coefficients at distances 0 through \(k-1\).
This fixes at least P entries at each edge of G. By the previous
Cayley–Hamilton construction it suffices to impose \(R\mid U\)
for a monic polynomial of degree t, that is, at most t linear
conditions over the local ring. The derivatives of \(X^{iP}\) of
orders 1 through \(p_0-1\) vanish. The first row of the previous
construction gives a unit coefficient at the center when \(2t<k\):
with \(W=R(Y)Y^tR(1/Y)\), multiply \(Y^{k-t}W\) by
\(Y^\ell+Y^{-\ell}\) for \(\ell=t-\min\{i:R_i\not\equiv0\bmod p\}\).
The resulting center is a unit by reduction mod p. So is the
center of A by Lucas's theorem. Scale U once to set the center
of G to the desired residue modulo P.

### Both quadratic totals, including prime powers

Suppose \(k\ge4t+7\) on each component. Prescribe an arbitrary
triple \((G_h,[X^D]G^2,[X^D]G(X)G(-X))\) modulo N. After setting
the first coordinate as above, split the remaining distances
\(1,\ldots,k-1\) into even and odd. On each parity separately
take variations divisible by R. In n available coordinates
the kernel contains a free direct summand of rank at least
\(n-t\), by diagonal reduction over the principal ideal ring
\(\mathbb Z/P\). Use the columns corresponding to the free
variables, so their reductions are still independent modulo p.

Modulo p alone, Frobenius gives \(G=A(X)V(X^P)\) with
\(V=(1+Y)^{2k}+U\). Its blocks have disjoint support. Consequently
the ordinary and alternating totals reduce to

\[
 \binom{2r}{r}\sum_i V_i^2,\qquad
 (-1)^{r/2}\binom r{r/2}\sum_i(-1)^i V_i^2 .
\]

Both multipliers are units by the base-p digits of r and r/2.
The two equations split after rescaling into sums on the two
parities. A variable at distance i contributes twice its square,
since the reciprocal position has the same parity. The restricted
quadratic part in each parity has rank at least \(n-2t\ge3\)
because restricting rows and columns can each cost at most t.
After fixing a nonsingular ternary subspace and completing squares,
every target has a solution with a nonzero derivative. Indeed a
nonsingular ternary form over an odd finite field contains a
hyperbolic plane. Diagonalize and use the two sets of
\((p+1)/2\) scaled squares to represent the negative of the
third coefficient, obtaining an isotropic vector. Pair it with
a vector with nonzero pairing and adjust the latter along the
first to make it isotropic. In the resulting product coordinates
fix one input to one and vary the other.

The two gradients now have independent pivots modulo p. At every
lift from \(p^j\) to \(p^{j+1}\) correct the two errors by solving
the two-by-two linear system for increments divisible by \(p^j\).
This step uses the *actual* totals in the local ring, since the
block formula was only used after reduction to the field.
Combining the solutions by CRT proves the assertion. For e known
entries at each edge the argument works if each component still
has \(k-\lceil e/P\rceil\ge4t+6\) off-center distances.

For \(C=G^2\) and \(B=G(X)G(-X)\), differentiation gives

\[
 jC_j=-jC_{j-1},\qquad jB_j=(j-1)B_{j-2}\pmod N .
\]

The second rule also holds for \(G(-X^2)\). On the right from
\(j=D+1\) to \(D+(p_0-1)/2\), every j is a unit. B is even,
and all three polynomials are reciprocal about D. Thus setting
the triple to (2,1,2) enforces the prime square pattern and
the duplication equation on a band of \(p_0\) coefficients.
These nearby entries are dependent, not arbitrarily assignable.

For a composite public survivor every \(k\ge 2^{40}\) by the
same [prime-power argument](gfn_hasse_folds.md#checks-and-decision).
The first integer t beyond this sufficient ambiguity range is
274,877,906,943. At the planned deep cutoff it would be
486,740,836,133,562,325,401,599. Neither threshold asserts
that a successful reconstruction exists at that degree.

### Squarefree case with all rotation sums supplied

A separate stronger observation gives every
\(\sum_{i\equiv j\bmod L}G_i^2\) at the true value for F. This
also gives all \(\sum_i G_i^2 z^i\) for \(z^L=1\). Keep N
squarefree, so the block formula for G now holds exactly on
every component. Permit only changes at distances divisible by L
in the outer row V. For the initial central correction apply the
earlier reciprocal construction to the characteristic polynomial
of multiplication by \(Y^L\bmod R\), of degree t, then substitute
\(Y^L\) into its centered Laurent form and multiply by \(Y^k\).
It is divisible by R and its center remains a unit. With
\(n=\lfloor(k-1)/L\rfloor\ge 2t+3\) the support fits. Use the n
remaining paired variables, imposing the original t conditions.
As above the quadratic form of their sum of squares has rank at
least three. Hold the total outer sum of squares fixed while
setting the center arbitrarily. Only one residue class of V
can change. Each inner coefficient therefore contributes the
same total to its own index class as before. CRT gives the result.

For the production degree \(2^{21}\), the base is a root of unity
of order \(L=2^{22}\) at every prime component, since its
half-power is −1. Even giving all 4,194,304 rotation sums leaves
the center arbitrary through t = 131,070 at the public depth.
This statement fixes the *actual* sums and concerns recovery of
the center alone. It is separate from imposing the predicted
prime values on the two sums above.

## Squarefree case with two long product identities imposed

Here impose the two prime conditions as equations. On the p
component use \(P=p\) and the same V as above. Write
\(v_i=V_{k+i}=V_{k-i}\), with \(v_0\) already fixed and
\(v_k=1\). For \(0\le l\le b\) require

\[
 [Y^{2k+l}]V^2=(-1)^l,\qquad
 [Y^{2k+l}]V(Y)V(-Y)=(-1)^{k+l/2}v_{l/2}
 \quad(l\text{ even in the second equation}).
\]

The negative lags follow by reciprocity. Odd lags of the second
product vanish identically. There are \(m=b+\lfloor b/2\rfloor+2\)
quadratic equations. The low blocks \(A^2\) and \(A(X)A(-X)\)
have degree \(p-1\), so the p-wide blocks of each product
do not overlap. The first low block is the alternating pattern
since \(A^2=(1+X)^{p-1}\). The second is \(A(-X^2)\).
Hence the lifted equations are precisely

\[
 G(X)^2=\sum_{i=0}^{N-1}(-X)^i,\qquad
 G(X)G(-X)=G(-X^2)
\]

within radius \(bp+(p-1)/2\) about D. The first is required
at a prime by the binomial theorem, the second holds on the
genuine row over any modulus.

**Rank.** Take any nonzero linear combination and let l be its
largest active lag. In its symmetric quadratic matrix on distances
1 through \(k-1\), the entries at \((i,i+l)\) are proportional
to \(\alpha+\beta(-1)^{k+i}\) for even l, and to the nonzero
ordinary coefficient \(\alpha\) for odd l. On the diagonal
the same assertion holds with the two reciprocal copies.
At least one parity is nonzero. Larger columns in that row
vanish because both distance and sum would exceed l. Reflected
terms with distances adding to l cannot reach column \(i+l\)
for positive i. Taking rows of this parity through \(k-1-l\)
and their columns shifted by l therefore gives a triangular
minor. Its rank is at least \(\lfloor(k-1-b)/2\rfloor\).
The fixed quotient observations reduce this lower bound by
at most \(2t\).

**Existence.** On the remaining affine space the joint solution
density is \(p^{-m}(1+\epsilon)\), where
\(|\epsilon|\le(p^m-1)p^{-R/2}\) for the minimum restricted rank
R. Expand each equation indicator using additive characters.
For each nonconstant frequency diagonalize the quadratic part.
Every nonzero diagonal term contributes a normalized Gauss sum
of magnitude \(p^{-1/2}\), and the other variables contribute
at most one. The zero frequency contributes one. Thus
\(R\ge2m+2\) suffices. This follows from \(k\ge7b+4t+13\).

For \(k\ge2^{40}\) and \(t\le2^{34}\), choose
\(b=\lceil2k/15\rceil\) separately in each field. Indeed
\(k/15-4t-20>0\). The radius in every field is at least
\((N-p)/30+(p-1)/2\ge N/30\). Combine by CRT and keep the
common band. The first and last \(p_0\) entries were fixed
throughout. This proves the stated middle-fifteenth result
for squarefree survivors. It does not require solving for
the formal rows at the target size.

## Experimental checks and decision

The [moment checks](gfn_hasse_moments.py) constructed 16 full
rows including CRT components 25 and 125, testing 544 derivative
orders and 1,088 product coefficients. A separate implementation
checked nine other rows at three composite inputs with the same
equations and direct sums. Outside the hypotheses, N = 65 with
center two forces ordinary and alternating totals (5,7) modulo
13. On 266,257 = 449 × 593 the three changed centers kept all
16 index sums each, verified independently at powers of 145,960.

The [band checks](gfn_hasse_bands.py) tested 3,472 nonzero
quadratic combinations and a two-equation linear restriction.
An explicit construction on 266,257 placed separated pairs at
lags one through four and used four isolated positions of each
parity to adjust the residual sum and sum of squares. It preserved
the observation modulo \(X^2-1\). On the genuine row the prime
square pattern failed at **all 4,041** tested positions. Yet
three formal rows with centers 0, 2 and −1 fulfilled all 24,246
specified coefficients across both products. For these larger
controls the implementation checked the first derivative and
the value directly, with higher orders covered by the proof.
The explicit band is smaller than the existence bound.

Run `python -B gfn_hasse_moments.py` and `python -B gfn_hasse_bands.py`
in the [pinned environment](gfn_discovery_prefix42.md#reproduction).
The runs used 1.19 and .43 user seconds on one low-priority M4
thread, 2.00 elapsed seconds in total, peak 89,964,544 bytes.
No new labels, GPU time or Colab allocation. Retire consistency
with these global equations as a shortcut. A different evaluator
would have to supply actual row information capable of separating
the formal rows, or bypass this representation altogether.
