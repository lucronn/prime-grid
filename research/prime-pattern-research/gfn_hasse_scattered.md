# Can widely separated coefficient constraints reveal the prime test?

## Plan before the scattered controls · December 23, 2026

The [middle band](gfn_hasse_moments.md) uses adjacent coefficients
of both product equations. Try arbitrary isolated positions,
including positions near the ends. Retain the same derivative
and quotient data, the known endpoints and the desired center.
Predict that every squarefree composite surviving the public
42-bit screen permits the prescribed prime values despite any
20 selected coefficients and quotient degree through 2,048.
For positions at least one thousandth of the length from each
edge try 20,000 positions. Apply the original calibration only to
a genuine early exit. Do not open any new labels.

Check the anti-diagonal rank estimate on all sparse combinations
in a small dimension and randomized larger matrices, including
cancellations from reflected entries. Check the near-edge construction
past the residue characteristic with repeated and zero roots in the
quotient observations. Include a counterexample when the monic
annihilator is incorrectly kept at full multiplicity instead of
reducing the observation on the field. Verify the exact worst
sequence of expanding edge distances at both cutoffs. Use a
low-priority host thread and no device time.

## Result for the two nonlinear identities

Take squarefree composite N from the public 42-bit survivors.
Under the same constraints on a formal binomial row G as in the
[previous result](gfn_hasse_moments.md#squarefree-case-with-two-long-product-identities-imposed),
fix the first and last \(p_0\) entries and supply all quotient
observations of total degree \(t\le2048\). Even after imposing
**any 20 individual coefficient equations** in total from

\[
 G(X)^2=\sum_{j=0}^{N-1}(-X)^j,\qquad G(X)G(-X)=G(-X^2),
\]

the center of G remains arbitrary modulo N. For positions j with
\(\min(j,N-1-j)\ge N/1000\), the bound increases to **20,000**.
If the same inputs survive through the planned deep cutoff, the
bounds become 60 anywhere and one billion away from the edges.
These are sufficient sizes, with no assertion of sharpness.
They concern inferring the center from consistency, not directly
evaluating the genuine row or its products.

### Reduction and edge constraints

On a prime component p put \(k=(N/p-1)/4\), \(Y=X^p\) and
\(G=(1+X)^{(p-1)/2}V(Y)\), with V reciprocal about k.
As in the [band proof](gfn_hasse_moments.md#squarefree-case-with-two-long-product-identities-imposed),
a selected coefficient can be enforced by a single outer equation.
Reflect to the nearer edge. The distance of this outer coefficient
from that edge is \(d=\lfloor\min(j,N-1-j)/p\rfloor\), and its
lag from the center of the product is \(l=2k-d\). The two types
of equation are the ordinary square pattern and alternating
duplication on V. Remove duplicates and automatic odd alternating
lags. Let m be an upper bound on the number of equations, \(m\ge1\).

Set \(B=8m(m+t+1)+4m+4\). Starting with s = 0, whenever a
remaining distance d lies in \(s<d\le2s+B\), increase s to the
largest such distance. Each increase includes at least one new
position, so \(s\le(2^m-1)B\). Suppose \(n=k-1-s\ge2B\).
Every requested distance is now at most s or greater than \(2s+B\).
Choose the first s+1 coefficients of V from the formal series
\((1+Y)^{-1/2}\), and reflect them. Its coefficients
\(\binom{2j}j/(-4)^j\) are defined even when \(j\ge p\).
Its square is the alternating series and its values at Y and
−Y multiply to its value at \(-Y^2\). All edge equations hold.

### Why the known probe values still fit

Write \(U=V-(1+Y)^{2k}\). For each observed argument g modulo Q,
use the characteristic polynomial of multiplication by g in
\(\mathbb F_p[X]/Q\). Take the squarefree part of the product of
these polynomials over all observations. If U is divisible by
that squarefree part, \(U(g(X))\) vanishes at every root of Q.
Thus \(U(g(X)^p)=U(g(X))^p\) is divisible by Q, since every
multiplicity is at most \(t<p\). This also preserves every
observed derivative of order below \(p_0\), since it only
differentiates the inner factor. This reduction matters when
a probe vanishes at some of its roots. Keeping a high power of
Y in the annihilator can incorrectly freeze low outer entries.

Remove a possible factor Y, already taken care of by U's zero
constant term. The remaining polynomial S has degree at most
t and invertible constant. Its product with its reversal has
invertible constant as well. Divide the desired low correction
by that product modulo \(Y^{s+1}\), and multiply back as
polynomials. The result has degree at most \(s+2t\). Add its
reflection about k. This preserves the low correction and gives
a multiple of S. The earlier reciprocal unit-center correction
supported from \(k-2t\) through \(k+2t\) fits without touching
the edges since \(n\ge2B\). Use it to prescribe the middle
coefficient. Vary the n remaining paired coordinates at distances
1 through n from the center, imposing divisibility by S at cost
at most t linear conditions.

### Rank away from the edges

Take a nonzero combination of the remaining equations and let
l be its largest active lag. For \(l\le n/2\) the earlier
triangular minor gives rank at least \(\lfloor(n-l)/2\rfloor\).
Otherwise there are

\[
 L=\min(l-1,2n-l+1)\ge B
\]

ordered pairs with \(i+j=l,\ 1\le i,j\le n\). The second term
uses \(2k-l>2s+B\). On this anti-diagonal at least one parity
has nonzero leading coefficient. A smaller lag can cancel
entries only where it equals \(|i-j|\), affecting at most
two entries for each lag. At least \(\lfloor B/2\rfloor-2m\)
columns are therefore occupied. Each matrix row has at most
\(2m\) entries because lag a can contribute only at columns
\(i+a\) and \(|i-a|\). The support of a row basis covers all
occupied columns, giving rank at least

\[
 (\lfloor B/2\rfloor-2m)/(2m)\ \ge\ 2m+2+2t .
\]

The small-lag bound is at least as strong for \(n\ge2B\).
Restricting to the probe kernel loses at most \(2t\) in rank.
The previous character-sum estimate now supplies a solution.
If no equations remain, the linear construction already suffices.
Apply CRT, allowing the set of absorbed positions to differ by
component. In the guarded case \(4k/1000\ge B+1\) ensures s = 0.

### Controls and decision

At the public lower bound \(k=2^{40}\), m = 20 and t = 2,048,
the worst s is 347,208,348,300, leaving n above twice B by
752,302,617,227. The [replay](gfn_hasse_scattered.py) checked
all four rate-independent size bounds, 3,312 sparse combinations
and nine formal edge constructions in characteristics 13, 17
and 29. Eight leading anti-diagonals really did lose entries
below the naive half-count. Each edge example preserved the
degree-seven observation despite failing divisibility by the
unreduced annihilator. All derivatives below the characteristic
passed on those local controls. Run `python -B gfn_hasse_scattered.py`
in the [single-thread environment](gfn_discovery_prefix42.md#reproduction).
The final check took .15 user seconds and .21 elapsed on the M4,
with 45,694,976 peak bytes. Retire simply moving the positions
of these equations. No saving on the discovery path.
