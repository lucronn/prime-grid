# Reuse on a physical anchor window

## Two smaller lookups with movable addresses · 2026-12-19

Take the [first arm](prime_project_arms.md) of \(n=2^{22}\)
labels on the full [rounded grid](prime_cube_compact.md).
Write \(K=2^{166096854}\), \(Y\) for the shift length,
\(\xi=2^{-25}\), and \(p=m/(\varphi(m)\log X)\).
Use \(.44978575<np<.44978576\) and Dirichlet GRH.
Let the anchor be uniform on **any fixed interval**
\(I\subset[0,K)\) of length \(L\ge K/2^{60}\).

The target is the ordinary parity on the first arm.
Give the predictor the whole draw of displacements and
its own coins. A lookup returns the ordinary parity on
a fixed subcube, at an address of the predictor's choice.
The second lookup may depend on the first reply.
Consider the two lookup maps \(\tau_j\) on the path where
both replies are zero, extending skipped lookups by a
zero response. For each map charge
\[
 d_j=E_{\rm grid,coins}\,
   \operatorname{TV}\bigl({\cal L}(\tau_j(a)\mid
                  {\rm grid,coins}),\operatorname{Unif}(I)\bigr).
\]
It suffices to bound this quantity on the path computed
with **forced** zero replies, including at inputs that
in fact give a one. Arbitrary circular translations or
reflections on \(I\), even chosen after seeing every
displacement, cost zero. A nonwrapping translation by
\(\ell\) costs at most \(E\min(1,|\ell|/L)\). An arbitrary
permutation of the interval is allowed too.

For \(I=[0,K)\) any fixed lookup subsets of the specified
sizes work. On a shorter interval require each lookup
subset to share at least one shift among all its members,
as every subset of the first arm does. The subsets on
the forced-zero path must be fixed before the draw.
The rule on the other branches is unrestricted.

If both lookups are proper dyadic subcubes of the first
arm and their summed lengths are below \(n\), **every**
Boolean decoder has ordinary error greater than
\[
 \begin{cases}
 .01389-d_1-d_2,& L=K,\\
 .01316-d_1-d_2,& L\ge K/2^{60}.
 \end{cases}                                               \tag{1}
\]
If the summed lengths are below \(3n/4\), both bounds
can be replaced by \(.060-d_1-d_2\). The first statement
is sharp in the visit threshold for exact synthesis.
Two children of size \(n/2\) at the original anchor give
the parent by XOR, and on an odd answer also identify
the child to retain. Equivalently read a single fixed
free suffix twice at addresses separated by the dropped
displacement, including its proper initial offset.

### Why the predictor may have side information

Let the baseline be the prediction on the forced-zero
path. It can depend on the grid and on the top \(t\)
bits of the position relative to \(I\), namely
\(\lfloor 2^t(a-\min I)/L\rfloor\), as well as adaptive
modular residues of the anchor with path lcm \(R\).
Require \(2^tR\le (L/K)2^{396}\). This includes
simultaneous low and high bits on an aligned dyadic
window. The periods themselves can depend on the grid.
Any other use of the anchor is confined to computing
the lookup addresses. For example, a separate permutation
within each resulting cell preserves the uniform law.

At every transcript on that path the anchor is uniform
on a progression of length at least \(K/2^{396}-2\).
The [cell estimate](prime_project_flips.md) bounds the
conditional probability of **any** first-arm prime by
.482. The two units of endpoint slack have negligible
cost since \(K/2^{396}=2^{166096458}\). Thus the best
baseline for true parity is zero, even with these extra
observations. A different final decision requires a
first positive reply, and that reply must occur at one
of the forced-zero lookups. In particular
\[
 \Pr(\text{ordinary error})\ \ge\
 \Pr(\text{true target odd})-\Pr(\text{target differs})
 -\sum_{j=1}^2\{\Pr(\text{ordinary lookup }j
                           \text{ odd at uniform }I)+d_j\}.
                                                               \tag{2}
\]
No joint distribution of the lookup replies is assumed.
This also explains the restriction on accessing the
anchor directly for the final decision.

### Interval transfer and numerical bounds

For one fixed parity event use the shift common to
its subset first. After freezing every other shift
the event is \(f(a+\Delta)\) with \(0\le f\le1\).
By [Parseval and the real-frequency discrepancy](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
replacing \(\Delta\) by a uniform shift costs at most
\[
                  \alpha_L=2^{-42}\sqrt{1+Y/L}.
\]
Use counting norms on the interval and its sum with
\([0,Y)\). Now hold the original \(a\in I\) fixed.
The common displacement supplies a fresh anchor on
\([a,a+Y)\). Each other shift separates the sign
into a product of two bounded functions. Replacing
all of them costs at most \(22\sqrt2\,2^{-42}\).
The [integer box estimates](prime_cube_seven.md) apply
unchanged to this translated anchor of length \(Y\),
since \(Y\ge2^{166096852}\). On the full interval with
no common shift simply use all 23 original replacements.

The [degree-six first-arm calculation](prime_project_flips.md)
therefore gives true odd probability at least
\(.29655153-\alpha_L\). For a lookup of size \(s\),
the pointwise upper
\([Z\ {\rm odd}]\le Z-2\binom Z2+4\binom Z3\)
only needs distinct triples, always affinely independent
on a binary cube. It gives true odd probability at most
\[
 U(s)+\alpha_L+2^{-35},\qquad
 U(s)=(1+\xi)\{sp_++4\tbinom s3p_+^3\}
                    -2(1-\xi)\tbinom s2p_-^2 ,
\]
using \(np_-=.44978575,\ np_+=.44978576\) here.
On \(s\le n/2\) the function \(U\) is increasing.
The upper values at \(n/2,n/4,n/8\) are respectively
.1818991, .1007502 and .053181. Two proper dyadic
lookups with sum below \(n\) have lengths bounded in
decreasing order by \(n/2,n/4\). Below \(3n/4\) either
the larger has at most \(n/4\) or the smaller has at
most \(n/8\). Use the larger of the resulting sums.

Per event allow .000001 for ordinary extra marks.
The [cofactor estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
needs only an anchor interval of length at least
\(2^{k+300}\) for the error terms, and here
\(L\ge2^{k+390}\). The reciprocal-square tail through
the [larger wheel](prime_cube_compact.md) applies
on the same interval. Use a single \(2^{-35}\) allowance
for sampling and distinctness in addition to the
displayed transfer bounds. Substituting in (2) gives
(1), since \(3\alpha_L<.000733\) at the short endpoint.

If even the two subsets may be chosen from the grid
before viewing the anchor, a weaker version replaces
each \(U(s)\) by \((1+\xi)sp_+\) by the marginal
progression estimate conditional on the grid. This
still gives error above \(.071-d_1-d_2\) for summed
length at most \(n/2\), including on the short windows.
The argument does not bound two full-length cached
parities or maps which heavily concentrate the anchor.

## A constructive alternative with more binary calls

On the original full window, trade more calls for
fewer terms in the requested unweighted coefficients.
For \(B=2^r\) choose \(c-1\) aligned prefix blocks of
length \(B\), followed in order by blocks of sizes
\(B/2,B/4,\ldots,1\), starting the entire schedule at
slot zero. Each is one suffix mask. Read each parity
once, stop at the first odd block and bisect it using
one child parity per level. Only this single odd block
needs localization. The deterministic caps are
\[
 \boxed{\text{calls}\le c-1+r,\qquad
        \text{visits including repeats}\le M=cB-1.}
\]
Indeed a full block needs \(B-1\) descent visits and
there are at most \(c-1\) such root reads before that
descent. In the tail the unused lengths sum to exactly
the descent cost for the current block. This attains
one visit per distinct label in the worst case under
a price linear in requested terms, without requiring
the reader to output individual marks.

### A probability certificate on the same rounded draw

On uniform shifts let \(Z\) count primes in these
\(M\) slots. A positive count without any odd block
requires a same-block pair. Write
\(F_j(x)=\sum_{i=1}^j(-1)^{i+1}x^i/i!\).
For the rows below a lower bound after transfer, with
one primary, an independent replay and zero prior
exclusions, is
\[
 F_6(Mp_-)-.000069
   -c\tbinom B2 (1+\xi)p_+^2-.002003-2^{-35}.               \tag{3}
\]
For the nonempty event select each slot independently
with probability one half. The mean sign of the
selected prime count is \([Z=0]\). Average the
[sign polynomial](prime_project_arms.md) over this
auxiliary selection. Each \(\binom Mi\) receives a
factor \(2^{-i}\), cancelling the \(2^i\) in the
polynomial. Keep its entire constant penalty below
.000068074. For \(x=Mp_-\le.74,\ M>6.4\cdot10^6\),
the falling-factorial correction is at most
\(x^2 e^x/(2M)\). The factor \(\xi\) and replacing
\(p_+\) by \(p_-\) in the comparison cost at most
\(\xi(e^{Mp_+}-1)+M(p_+-p_-)e^{Mp_+}\). These three
rounding costs together are below .0000002.
The sum of same-block pair counts is at most
\(c\binom B2\). Transfer the all-even event by
averaging signs of unions of entire blocks as in the
arm proof. This costs at most \(23\sqrt2\,2^{-42}\)
regardless of the number of blocks, covered by the
sampler and transfer allowance. The .002003 covers
execution and all ordinary extra marks.

| \(r\) | \(c\) | Calls at most | Visits at most | Floor from (3) above |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 26 | 43 | 6,815,743 | .50615 |
| 17 | 51 | 67 | 6,684,671 | .50458 |
| 16 | 100 | 115 | 6,553,599 | .50024 |
| 12 | 1,589 | 1,600 | 6,508,543 | .50015 |

For comparison, any predetermined set of at most
6,460,000 slots has probability below .499944 of
containing a prime, even with all its marks free.
Enlarge it to \(M=6460000\). On uniform shifts use
degree-five upper Bonferroni for a nonempty set.
The [circuit counts](prime_project_arms_review.md)
give \(D_4<10^{17}, D_5<8.4\cdot10^{23}\) by
adjoining one slot to each possible four-circuit.
Discard dependent four-sets in the negative term
and charge [12500](prime_cube_joint.md) times the
independent main term for each dependent five-set.
The extra cost \(D_4p_+^4+12500D_5p_+^5\) is below
.0000002. With the same factorial and rate rounding
and the nonempty-event transfer the upper is below
\(F_5(Mp_+)+.000001<.499944\). This comparison covers
fixed unions, including the above schedules.

### Cost boundary

With common per-call cost \(f\) and incremental cost
\(v\) per requested term, the 115-call schedule needs
\(115f+6553599v\) seconds. It costs less than the
[31-call shortened arm cap](prime_project_arms.md)
when \(f<9431v\). With free call overhead its
17,026,668–18,361,533 remaining seconds allow about
2.598–2.802 seconds per term, including setup overruns,
validation and retries. At zero marginal cost the
slow-end allowance is 148,057 seconds per call.
The fixed \(F(v^P)^4F(v^{3P})\) input still has to
be contracted against each chosen suffix. A reader
dominated by a fixed transform or indexed lookup
can be slower on these schedules. The counts and
probabilities are analytic. No acquisition timing
or production candidate test was performed.
