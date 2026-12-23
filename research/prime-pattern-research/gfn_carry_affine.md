# Same-table carry reuse on transformed blocks

## Protocol · December 21, 2026

In the [scaled square](gfn_skip_scale_split.md#scaled-invariant)
a tempting shortcut is to keep the previous transformed square,
apply a scalar or twist and skip a new forward transform. A
fresh-table dictionary bound already covers [independent
donors](gfn_axis_convolution.md). Here the incoming and outgoing
digits use the **same** rounding table. A pilot checked 63
nonconstant threshold pairs at eight draws, 1,458 affine
systems in dimension two over the field of three elements and
the following proposed numerical margins. Use new checks for
the prospective test.

* Fix a width m of 8 or 16 and the five T fields. For the
  incoming true inverse fractions require [1/64,63/64] at
  five eighths of each width-eight fiber or [1/32,31/32]
  at three quarters of each width-sixteen fiber. Permit any
  outgoing true fractions. Use the same 14-bit draw twice
  at each index and arbitrary errors within the existing
  compact guarantee. Test whether the normalized probability
  of matching a scalar-twisted square plus any fixed affine
  correction is below \(2^{m+1}/q^m\) in the folded quotient.
  Charge legal ambiguity separately. Check exact constants for
  all fields, compare the full earlier dictionary allowance to
  a same-step menu and determine ambiguity budgets for both.
* Choose a line per fiber by the more common nominal outgoing
  value at each incoming bit. Test the method on all legal
  joint values at every coordinate for 12 predetermined
  residues \(1,2,5,7,19,44,77,99,161,202,255,256\) at
  modulus \(4^4+1\), scale seven and multipliers one and three.
  Use four midpoint draws with error at most 1/16. Fold to
  width two at twists two modulo five and four modulo seventeen.
  Compare exact adversarial draw counts to the sum over
  compatible pairs, then to the conditional largest-atom bound
  times four solutions. Require a control where normalizing
  without charging ambiguity understates the probability.
* Count solutions for every offset in dimension four over
  three and five with twists one and minus one. Use every
  nonzero scalar and monomial shift, all binary diagonals,
  and deterministic dense linear maps. Require at most 16
  roots. Try to break that limit with a singular coefficient
  and with a repeated polynomial factor.
* Reject on any violation of the stated hypotheses, arithmetic
  or counts. No primality labels, ranking, new screening or
  changed candidate list. Give all matching and extraction
  work for free for the ceiling. One low-priority local M4
  thread, no GPU or cloud runs. This analysis assigns no
  measured device speedup.

### Additional test after the first replay

The first pass passed all prospective checks but the
width-sixteen same-step estimate still needed an ambiguity
count. For this width try conditioning on which draws actually
land at ambiguous sites. Keep the same centrality requirement
and menu. Allow both threshold locations at every site to
fall within the legal error of a midpoint, including coincident
midpoints. Test a per-step hit bound below one in ten million
by charging a fractional moment of the number of ambiguous
bits. Verify the conditional margins with up to 399 flagged
sites in a fiber, the moment inequality for every combination
of one or two affected draws, and an error control counting
two jointly ambiguous bits as only one. Price the expectation
with every step containing a hit granted free.

## Result

For a qualifying incoming state, the width-sixteen calculation
limits the probability of **any matching root** in the
specified same-step menu to \(3.241\cdot10^{-8}\) per
position in a clean trajectory. This permits an ambiguous
midpoint at every incoming and outgoing site. With the
additional ambiguity counts below there are also bounds
for the entire campaign, including width eight. Physical
coverage of the incoming centrality requirement remains open.

### Joint rounding law

Take \(n=2^{21}, H=C-X,\ X^n=-1\). As in the
[canonical description](gfn_axis_convolution.md#from-digits-to-a-weighted-bernoulli-sum),
write two consecutive clean digit vectors as
\[
 x=b-Hu,\qquad e=d-Hw,\qquad
 (u_i,w_i)=(\lfloor r_i+U_i+\epsilon_i\rfloor,
            \lfloor s_i+U_i+\epsilon_i'\rfloor).
\]
The exact integer centers b,d and fractions r,s in [0,1)
are fixed by the clean mathematical trajectory independent
of the representation. Each \(U_i\) is an independent
uniform midpoint from \(l=16384\) bins. The
[errors](gfn_skip_scale_split.md#short-projections-and-unique-lift)
can depend on the entire shared table and previous uses.
Their absolute values are at most \(2.457\cdot10^{-8}\).
Both bits are binary. The method requires both states to
be outputs satisfying that rounding rule.

Give a joint value at site i weight equal to the fraction
of draws permitting it. Their total \(t_i\) is at most
\(1+c_i/l\), where \(c_i\) counts the two thresholds
within error of a midpoint, plus one if both are near
the same midpoint. Each threshold can affect at most one
draw. A common ambiguous draw can admit four joint values,
three extra. Union over compatible joint vectors gives
\[
  \Pr(E)\le\Big(\prod_i t_i\Big)\Pr_*(E)
     \le e^{I/l}\Pr_*(E), \qquad I=\sum_i c_i .
\]
Under \(\Pr_*\) sites are independent with normalized
joint weights. This avoids any assumption that incoming
and outgoing rounding decisions are independent.

### Conditioning on a line in each fiber

Let \(m=8\) or 16, \(N=n/m\) and \(\omega\) of order
\(2N\) in a T field of prime size q. A bar denotes reduction
modulo \(X^m-\omega\). Terms at positions \(j+hm\) contribute
to coordinate j with weight \(\omega^h\). Use the following
conditions in **each** such fiber.

| m | Central range for r | Required central fraction |
| ---: | --- | ---: |
| 8 | [1/64,63/64] | 5/8 |
| 16 | [1/32,31/32] | 3/4 |

At each central site consider the nominal zero-error draws.
For each input bit choose the more frequent outgoing bit,
breaking ties toward one. Both chosen pairs occur. Their
outgoing bits are nondecreasing in the incoming bit since
the zero-error thresholds use the same draw. Thus the two
pairs lie on \(w_i=\lambda u_i+c\), with \(\lambda=0\)
or 1. Keep sites with the more frequent slope in that fiber.
This leaves at least \(5N/16\) or \(3N/8\) sites respectively.

Reveal the joint value at every unkept site. At a kept site
reveal whether its value is among its two chosen pairs.
Reveal the full value on a miss. The resulting information
is called the tag. Conditional on any such tag, all unknown
coordinates are still independent. Moreover
\(\bar w=D\bar u+v\) for a diagonal matrix D of the selected
slopes and a tag-dependent vector v. The two outcomes of a
kept site have normalized masses A and B before revealing
the tag. With \(p\) the smaller nominal incoming probability,
\[
 \frac{2AB}{A+B}\ge\frac{p(1-p)}{1+3/l},
 \qquad
 p\ge p_0-1/(2l)
\]
where \(p_0=1/64\) or \(1/32\). Indeed each selected mass
is at least half the nominal probability of that incoming
bit divided by \(1+3/l\). The replay gives lower margins
.01534848 and .03023928, exceeding \(1/66\) and \(1/34\).

### Uniformity after revealing the tag

For a nonzero additive frequency z of a folded sum write
\(\theta_h=\pi z\omega^h/q\) using integer representatives.
The expected conditional Fourier magnitude at a kept site
is
\[
 1-A-B+\sqrt{(A+B)^2-4AB\sin^2\theta_h}
 \le \exp\left(-\frac{2AB}{A+B}\sin^2\theta_h\right).
\]
The first term accounts for misses. Independence multiplies
these bounds over sites even after averaging the conditional
magnitudes. To handle the loss of up to half the central sites
use the normalized Fejér kernel
\[
 F(\theta)=\left(\frac{\sin(6\theta)}{6\sin\theta}\right)^2
 =\frac{6+2\sum_{j=1}^5(6-j)\cos(2j\theta)}{36}
 \ \ge\ 1-\frac{35}{3}\sin^2\theta .
\]
The last step uses \(|\sin(j\theta)|\le j|\sin\theta|\).
Its average over all h is at most \(1/6+5\delta/6\)
by the [subgroup character bound](gfn_axis_convolution.md#a-prescribed-folded-image)
with \(\delta=\sqrt q/(2N)\). All five frequencies
are nonzero modulo q. Nonnegativity then gives, for any
kept fraction f,
\[
 \sum_{\rm kept}\sin^2\theta_h
 \ge \frac{3N}{35}(f-1/6-5\delta/6).
\]
All q are below 1,103,626,242 so \(\delta<.064\) or .127.
The lower bounds are 2078.4274 and 1151.5611 respectively.

Fourier inversion bounds the largest conditional atom of
each folded coordinate by the sum of the conditional Fourier
magnitudes divided by q. Take expectations and multiply
over the m independent fibers. With \((W,D_0)=(2078,66)\)
or \((1151,34)\) this gives
\[
 \mathbb E_*\max_y\Pr_*(\bar u=y\mid\text{tag})
 \le q^{-m}(1+(q-1)e^{-W/D_0})^m < 2q^{-m}.
\]
The [replay](gfn_carry_affine.py) uses rational arithmetic
and \(e>8/3\) for the last inequality.

### Why only a few conditional atoms can succeed

Consider
\[
 \bar e=K\bar x^2+\mathcal L(\bar x)+w_0
\]
with K a unit of the folded ring, a fixed field-linear map
\(\mathcal L\) and a fixed offset \(w_0\). This covers
\(K=a/S\), arbitrary nonzero scalar and monomial twists
and predetermined additive corrections. Both H and X are
units, since a root in the base field of \(X^m-\omega\)
would have order \(2n\), absent for these q. Conditional on
the tag, \(\bar x=\bar b-H\bar u\) is invertible affine
in \(\bar u\) and \(\bar e\) is affine in \(\bar x\).

Over the algebraic closure \(X^m-\omega\) has m distinct
roots. Evaluation at these roots is an invertible change
of coordinates. Dividing by the nonzero components of K
gives equations \(x_j^2=\text{affine}_j(x_1,\ldots,x_m)\).
Their quotient algebra is spanned by the \(2^m\) squarefree
monomials, since replacing a square strictly lowers total
degree. Evaluation at distinct simultaneous solutions
gives linearly independent functionals, by polynomial
interpolation on any finite set of distinct points.
Thus there are at most \(2^m\) solutions for each tag.
This proves \(\Pr_*(E)<2^{m+1}/q^m\).

## Campaign bounds

The five q are 1,085,276,161, 1,083,703,297, 1,074,266,113,
1,056,440,321 and 1,053,818,881. Their minimum gives at
least 230 or 462 bits of negative log probability before
ambiguity. Allow 256 predetermined affine choices per root,
every nonzero scalar and every monomial. Exponents above m
reduce to these choices by \(X^m=\omega\). Per step there
are \(\sum_q 256n(q-1)<2^{62}\) possibilities across all
T fields. Across [the protected lists](gfn_wave_bisect_price.md#matched-costs)
count up to \(2^{51}\) positions, including retries. Also
price the [larger dictionary allowance](gfn_axis_convolution.md#counting-all-attempts)
of \(2^{192}\) choices, provided each candidate map has
the stated form and is fixed before its table is drawn.
Earlier draws may determine the maps for later tables.
Allow subsequent selection from the menu.

Each table may be reused for an entire transition. Count
the allocated clean positions before conditioning on its
outcomes. An event reached before a first failure is a
subset of this clean-trajectory event. Samples within one
transition need no independence across steps. The error
inflation costs at most \(\lceil13I/(9l)\rceil\) bits,
using \(\log 2>9/13\).

| Menu | m | Bound on I | Ambiguity bits | Probability of any qualifying hit |
| --- | ---: | ---: | ---: | ---: |
| Same step | 8 | \(n/2\) | 93 | \(<2^{-24}\) |
| Same step | 16 | \(7n/4\) | 324 | \(<2^{-25}\) |
| Larger menu | 8 | \(n/16\) | 12 | \(<2^{-26}\) |
| Larger menu | 16 | \(21n/16\) | 243 | \(<2^{-27}\) |

### Width sixteen without an ambiguity count

Condition on the sites where the actual draw is ambiguous
for either threshold and the exact draws at these flagged
sites. Count Z ambiguous **bits**, two for a joint ambiguity.
When \(Z<400\), remove the at most 399 flagged sites and
union over at most \(2^Z\) assignments there. At every
remaining site the draws are independent and uniform on
their own retained sets, each missing at most two midpoints.
The exact pair is the nominal one. In the worst fiber
the number of selected sites is at least
\((3N/4-399)/2\), so the sine-squared sum stays above 1134.
The smaller incoming probability is at least
\(1/32-5/(2l)\). The margin stays above \(1/34\).
Consequently the same conditional root and atom bounds apply.

After the per-step menu the hit probability is bounded
conditionally by \(\min(1,2^{Z-400})\), using the trivial
bound for \(Z\ge400\). This is at most \((5/4)^{Z-400}\).
Independent draws and convexity at each site give
\[
 \mathbb E (5/4)^Z
 \le \left(1+\frac{(5/4)^2-1}{l}\right)^n\le e^{72}.
\]
The largest one-site moment occurs with both thresholds
ambiguous at the same midpoint. Charging two distinct
one-bit draws would underestimate it. Thus the per-position
hit bound is \((4/5)^{400}e^{72}<3.241\cdot10^{-8}\).
The replay rounds e up to 87/32. This is a bound on
expected coverage, allowing every near-midpoint count.

### Costs and limits

For 523,852,193,664,648 / 529,148,558,888,699 allocated
steps, grant the **entire step** free on any eligible
width-sixteen hit in the same-step menu. At the slower
.00651993273160819188 seconds per step the expected relief
is at most .003507 / .003543 T4-years. Even padding all
these prices by 5% gives .003683 / .003720 T4-years,
under .000003274% or 1.000000033× on the
[serial lists](gfn_skip_weave.md#campaign-sensitivity).
This concerns the value of step arithmetic under a fixed
delivery schedule. Matching, selection, storage, transfer
and extra verification can consume some of that value.
Exceptional states, fault paths, unconstrained nonlinear
maps and smaller partial images require separate work.

Keep 1,562,424 / 1,578,221 jobs, 112,524.879600 /
113,642.206628 T4-years and 50.008836246% / 50.008867697%
modeled discovery and proof odds. Preserve all candidate
generation, screening, controls, recovery, audit, proof
and independent replay charges. No target labels, device
timings or credited savings, 0% and 1×.

## Reproduction

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_affine.py`.
The dimension-four tests cover 425,920 systems including
every offset. The 16-root limit was attained 544 times.
In the split ring modulo \(X^4-1\) over the field of five
elements, \((X-1)x^2=X-1\) has 40 roots. Modulo
\((X-1)^4\) the equation \(x^2=0\) has 25. Both removed
hypotheses matter.

The 48 small state, multiplier and field cases covered
2,224 compatible joint vectors and 900 tags. The checker
forms each legal table set as a bit mask, takes its union
at each proposed image and separately computes the product
weights. All 1,487 image bounds passed, including 86 strict
union inequalities. For both fractions 3/8 at every
coordinate, the all-zero pair is attainable on a fraction
\((3/4)^4\) of tables versus normalized mass \((3/7)^4\).
This falsifies dropping the ambiguity adjustment.

The initial affine pilot used .03 CPU seconds, .04 elapsed
and peak 17,776,640 bytes. The first script, unconditional
ambiguity extension and padded-price rerun used .30, .31
and .29 CPU seconds and .31, .33 and .31 elapsed. Total
.93 CPU seconds and .99 elapsed on one low-priority M4
thread, peak 22,085,632 bytes. The separate rectangle
audit is accounted independently. No GPU or cloud runs.
