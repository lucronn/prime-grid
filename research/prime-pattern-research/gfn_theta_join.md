# Contracting a whole internal boundary of the binary walk

## Protocol before the joined check · December 21, 2026

Use the [fixed cost walk](gfn_theta_walk.md#one-coefficient-as-a-path-count)
and [Catalan calculation](gfn_theta_local.md#a-catalan-derivation-of-the-walk).
Cut after level r. On the upper side let \(C=c_{r+1}\)
and let S be its entire tail cost in the units starting
at that level. On the lower side sum every allowed prefix
at once, retaining the **exact total** \(N-d\).
Write \(A=2^r,\ \Theta_A=\sum_{k\in\mathbb Z}z^{Ak^2+k}\),
\(W=L_{r-1}/(1+L_{r-1})\),
\(V=\Delta^{A/2}\). Let \(Q_C\) be the tail cost
polynomial from the walk with the same N.

* Predict \(\sum_C W^C Q_C(V)=\Theta_A^N\) over the binary
  field, and that each subclass of C of exact valuation t
  collapses to \(\Theta_A^{N-1}\) times the unary series
  with k of that same valuation, for \(t<\nu_2(N-1)\).
  Test \(r=2,\ldots,6\), all coefficients through 2,048
  at each \(N=1,9,17,25,33,65,81,129,257\). Include the
  constant C equal to zero. For N equal to one take every
  possible t, and otherwise check every t below the cutoff.
  Test extending the simplification past the cutoff and
  restricting to odd C of class one modulo four as controls.
  Require a counterexample when simply identifying the
  class of C modulo four with the class of k.
* For \(N=X^2+1\), \(X=2^h w\), \(h=3,\ldots,8\),
  odd w through seven and \(X\le256\), use every
  \(2\le r\le2h-2\) and every \(2\le j\le h\) with
  \(r\le2j-2\). Directly compare contribution **per C**
  from independent path tables and the joined series at
  \(d=1+4^j\). Require a nonzero answer in at least
  one boundary, a zero combined answer after several
  nonzero terms, and a counterexample to removing a
  necessary denominator on an enlarged panel if needed.
  The combined answer must equal the direct odd square
  count. At the first odd boundary, test explicitly when
  \(M=X^2/(4A)<2^{2h}(A-1)\) removes all dependence on
  N in the auxiliary series through M.
* Compare the active depth \(j=33554432\) of the
  [boundary bound](gfn_theta_walk.md#a-fixed-target-boundary-after-pruning)
  with the exact cancellation. Price the scalar work at
  the first depth that removes all candidate dependence
  in the auxiliary series across the physical strip.
  Compare with literal square counting on identical inputs.
  Reject the route to immediate time savings unless the
  final coefficient is genuinely cheaper. All tests are
  formal or use direct small labels, with no fitted model.

## Exact contraction at the required cost

For the [walk](gfn_theta_walk.md#one-coefficient-as-a-path-count)
write \(Q_C(y)=\sum_S q_{C,S}y^S\) for the parity of
tails starting at \(c_{r+1}=C\) and costing
\(S=c_{r+1}+4c_{r+2}+\cdots\). It depends on N, with
\(Q_0=1\). Put \(A=2^r,\ r\ge2\), and
\[
 F=F_{r+1,1}=z\Theta_A^{4A},\qquad
 W=W_{r-1}=\frac{L_{r-1}}{1+L_{r-1}},\qquad
 V=\Delta^{A/2},\qquad H_C=W^C Q_C(V).
\]
The full sum over all boundary values, and even each
valuation class separately, have closed forms:
\[
 \boxed{\quad
 \sum_{C\ge0} H_C=\Theta_A^N,\qquad
 \sum_{\nu_2(C)=t}H_C=\Theta_A^{N-1}
    \sum_{\substack{k\in\mathbb Z\\\nu_2(k)=t}}z^{Ak^2+k}
         \quad (0\le t<\nu_2(N-1)).
 \quad}
\]
Here zero belongs to no finite valuation class and the
cutoff is infinite when N is one. The first identity
applies at any odd positive N. The second sum over k
uses its signed value in the exponent.

To prove the first formula, give the original walk the
weight \(\Delta^{2^{2\ell-1}c_\ell}\) at each level.
Use the [Catalan product](gfn_theta_local.md#a-catalan-derivation-of-the-walk).
With \(c_{r+1}=C\) fixed, summing the first \(r-1\) levels
contributes the telescoping product \((\Delta/F)^N\)
and one factor \((C(t_r)+1)^{2C}=W^{4AC}\), where
\(C(t)\) here denotes the Catalan series. A suffix of cost S
has weight \(\Delta^{2^{2r+1}S}=V^{4AS}\). Thus the contribution
at that boundary is \((\Delta/F)^N H_C^{4A}\). The total
is \((\Delta/z)^N\), giving the identity by injectivity
of the Frobenius power. Each coefficient has a finite
sum since W has order \(A/2-1\) and \(S\ge C\).

For the second formula, W has only odd exponents, since
\(D W=W\) from \(D L_{r-1}=L_{r-1}+L_{r-1}^2\).
Here \(D=z\,d/dz\). When \(\nu_2(C)=t<\nu_2(N-1)\),
the [valuation rule](gfn_theta_walk.md#one-shared-evaluation-for-the-circle-bins)
forces every S in the tail to have valuation t. Thus the
exponents of \(Q_C(V)\) are divisible by \(2^{t+1}\),
and those of \(W^C\) have exact valuation t. If C is
divisible by the full dyadic part of \(N-1\), so is
every exponent in its term. On the other side
\(\Theta_A^{N-1}\) has only exponents divisible by that
same power of two and \(Ak^2+k\) has the valuation of k.
Selecting the valuation class proves the result.

### Joining at one prescribed N, d and C

Let \(N=4AM+1,\ d=1+4^j,\ r\le2j-2\) and
\(D_j=4^j/(4A)\). Including the **exact** cost constraint,
the parity of complete paths passing through C is
\[
              [z^M]\Delta^{D_j}\Theta_A^{1-N} H_C .
\]
Indeed the formal constant term after changing variable
from the odd squares to z is
\(\operatorname{CT}_z\Delta^d F^{-N}H_C^{4A}\).
Among the first odd squares in
\(\Delta^d=\Delta(\Delta^{D_j})^{4A}\), the only residue
permitted modulo \(4A\) is one. That component is exactly F.
Removing it, substituting \(F=z\Theta_A^{4A}\) and taking
the \(4A\)-th root gives the formula.

Consequently a whole table of prefix and suffix costs
contracts to
\[
          [z^M]\Delta^{D_j}\Theta_A .
\]
This is an explicit example where an exponentially large
[fixed-input boundary](gfn_theta_walk.md#a-fixed-target-boundary-after-pruning)
can be avoided by combining both sides before extracting
any coefficient. The cancellation applies also to each
valuation class. At the first odd boundary \(r=2j-2\),
\(D_j=1\), and the whole odd C sum is just the odd
k part of \(\Theta_A\) times the common factor. At even M
those are all the contributing k. The remaining single
coefficient is the original binary quadratic form in a
shorter coordinate.

### When the same auxiliary series serve every candidate

For \(N=X^2+1,\ h=\nu_2(X)\), suppose
\[
                         M<2^{2h}(A-1).
\]
Through M the factor \(\Theta_A^{1-N}\) then equals one.
Also \(\operatorname{ord}H_C\ge(A-1)C\), so only
\(C<2^{2h}\) can occur. Every child choice s in the
walk is less than \(2^{2h-1}\) on these tails. The
low bits of \(c+(N-1)/2\) tested by s are just those of c.
**One can set N to one in all relevant tail polynomials.**
The candidate enters only via the location M of the
requested coefficient. This applies to each C separately,
before cancellation. The complete sum in any case already
loses all explicit dependence on N apart from M.

At \(r=2j-2\), \(4A\cdot2^{2h}(A-1)\) lies between
\(2^{2h+4j-3}\) and \(2^{2h+4j-2}\). Using only the
[shift-48 bit bound](gfn_circle_large_shift.md#candidate-supply-and-proof)
\(X^2<2^{333192839},\ h=100663296\), the first j guaranteed
by that bound is **32,966,563**. At the preceding j even
the upper threshold is \(2^{333192838}\). The separate
series are therefore universal at the earlier boundary
test \(j=33554432\). On these two levels the literal
odd-k scans still visit \(X/(2A)\) positions, at least
\(2^{100163278}\) and \(2^{98987540}\), respectively.
This follows by writing the odd leg as \(\lvert1+2Ak\rvert\)
and keeping odd k in \([-X/(2A),X/(2A))\). The cost
agrees exactly with a direct square test using this same
residue restriction. No further scalar saving follows
from merely contracting the boundary.

## Controls and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_join.py
~~~

The [checker](gfn_theta_join.py) generated the two factors
independently from signed classes and odd-square powers.
It verified 92,205 full coefficients and 532,740 valuation
comparisons with overlaps. Substituting the same residue
modulo four for odd C and k caused 18,179 disagreements.
Extending past the valuation guarantee caused 664.

The second check used forward subset transitions with
explicit cost polynomials for prefixes, then matched
each boundary against the formula at the target. All
46,823 compared cells across 251 rows agreed. Among
644 marked cells there were 44 rows where the complete
answer cancelled despite nonempty support. Omitting
the denominator changed eight cells. On 99 cuts the
candidate-independent version agreed as predicted.
Every total matched the independent odd-square count.
The prime-researcher checked the derivation separately
and identified the explicit case \(X=56,\ r=j=2,\ C=1\).
Here \(M=196\), the uncorrected term starts at four,
and the omitted unit starts \(1+z^{192}\), changing
the answer. A focused replay on this X verified the
new assertion, with two changes among 230 cells.

The Apple M4 run with Python 3.14.6 used 1.84 CPU and
1.87 elapsed seconds, peak RSS 38,453,248 bytes. The
focused replay used .03 CPU and .05 elapsed seconds. No
accelerator, cloud or physical labels. The
[revised projection](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
gets zero time credit. The next question is whether a
different weight on the joined C can keep this cancellation
while recovering several coefficient levels in one operation.
