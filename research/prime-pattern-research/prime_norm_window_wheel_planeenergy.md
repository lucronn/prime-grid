# A square-root cost for high intervals

## Protocol · December 20, 2026

Strengthen the [binary-plane calculation](prime_norm_window_wheel_bitplanes.md).
For the character estimate, replace one endpoint
charge per selected high interval by a common
bound on their smoothed Mellin transform at the
zeros. Seek \(2^{80}\sqrt{RX}\) for any union
of \(R\ge1\) disjoint intervals with endpoints
halfway between integers in \([X,2X]\). Price the
tail as well as the first \(O(\log X)\) bands.
Use Dirichlet GRH and the original wheel law with
no later strikes.

* In \(v=\log(x/X)\) smooth at scale \(1/(32X)\).
  Control translated squared differences by the
  total variation of the indicator. Apply Plancherel
  on each frequency band also to the derivative of
  the transform. Convert to a unit-cell maximum
  before counting the zeros. Test whether using just
  the integral without the derivative can fail on
  arbitrary point samples.
* For adaptive questions charge the whole decision
  tree. For heights fixed before any answer, group
  high answers by their change points. Count refinements
  in \(9l\bmod2^t\), including a wrap and a repeated
  cyclic arc. Use the best weighted gap on each
  transcript. Target 1,024 adaptive and 1,280 fixed
  planes and find the last passing and first failing
  budgets for both with the stated constants. Check
  the integer CRT margin separately. The desired
  conclusion is still the same expected prime yield
  ceiling with the same polynomial and tie choices.
* Compare computed Fourier integrals to a second formula
  on separated intervals, close pairs, one interval
  and periodic combs. Check the dyadic energy estimate
  by the finite cyclic Plancherel identity with exact
  translated differences and verify a pointwise charge
  for repeated sample locations. Include a control
  for cancellation at a full period. Check the gap
  inequality over all small multisets of heights,
  including boundary and repeated heights. Check exact
  classification on all inputs of toy adaptive and
  fixed masks across every cyclic wrap. Grant free
  inference in the ceiling, give the data sizes and
  retain the earlier extraction price. One offline
  low-priority M4 thread, aim under one CPU second.
  No GPU, cloud, target labels or fitting.

### Extra checks after the first replay

The first pass found a 238.51-bit margin at 1,125
adaptive heights and 206.43 at 1,349 fixed, using
a 160-bit arithmetic test in the replay. Check
half-integer boundaries at a symbolic grid including
a singleton between empty cells. Compare the cyclic
convolution at integers to the unsmoothed mask using
both signs of the log displacement. Include a deliberate
endpoint mistake. Check the repeated-sample inequality
with a finite array and replace the loose intermediate
numerical checks with the actual constants in the proof.

## Result

The [twelve-plane bound](prime_norm_window_wheel_bitplanes.md)
extends to **1,125 adaptively chosen heights** or
**1,349 fixed heights**, each read across all 9,834,280
labels in the original draw. Give the decision arbitrary
processing of those answers and the earlier polynomial
ranking allowance. On Dirichlet GRH the upper ratio of
expected prime yield to uniform selection at equal size
is still 1.000000003011. The same necessary .50 list
size is 3,730,208, before further selection or verification.
Both thresholds use the explicit 160-bit arithmetic
margin tested below. They are sufficient ranges for
this argument.

### A union of high intervals in one explicit formula

Use the [previous labels](prime_norm_window_wheel_bitplanes.md)
with \(X=2^{332192808}\). For a union of \(R\ge1\)
disjoint physical intervals in \([X,2X]\) with
half-integer endpoints, write \(W(v)\) for its indicator
in \(v=\log(x/X)\). Smooth by the probability density
\(\eta^{-1}(1-|v|/\eta)_+\), \(\eta=1/(32X)\).
No integer changes membership, since changing log
coordinate by \(\eta\) moves any boundary by less
than a quarter. The integral in \(x\) changes by
less than one, since every interval's length receives
the same multiplier between \(e^{-\eta}\) and
\(e^\eta\). Use \(W_\eta\) for this convolution and put
\[
 f(v)=e^{v/2}W_\eta(v),\qquad
 F(\xi)=\int f(v)e^{i\xi v}\,dv .
\]
At a nontrivial zero \(1/2+i\gamma\) the Mellin
transform is \(X^{1/2+i\gamma}F(\gamma)\).

On support of length less than one with \(|v|<1\),
\(f,vf\) have suprema below two and total variations
at most \(5R,7R\). Indeed \(W_\eta\) has variation
at most \(2R\). Differentiating the triangular kernel
also bounds their derivative suprema by \(5/\eta\)
and \(7/\eta\). For either function \(u\), its
translated difference has squared integral at most
\(2\|u\|_\infty\operatorname{Var}(u)|s|\) for a
translation by \(s\), by integrating the derivative
and bounding the maximum difference. Add the two
estimates. On \(Y\le|\xi|\le2Y\) choose \(s=\pi/(2Y)\),
so \(|1-e^{i\xi s}|^2\ge2\). Plancherel for \(f,vf\)
and separately their derivatives gives
\[
 \int_{Y\le|\xi|\le2Y}(|F|^2+|F'|^2)\,d\xi
 \le\min\{64,\ 256R/Y,\ 512R/(\eta Y^2)\}.
\]
For the middle term use \(24\pi^2<256\); for the
tail use \(2\pi(5^2+7^2)<512\). The low cell needs
only the global bound.

On a unit frequency interval \(I\) one has
\(\sup_I |F|^2\le2\int_I(|F|^2+|F'|^2)\), by taking
a point at most the mean square and integrating the
derivative. Count zeros with multiplicity. If \(q\)
is the conductor, the completed logarithmic derivative
at two plus the midpoint ordinate times \(i\) bounds
the number per cell by \(8\log(q(2Y+8))\): each zero
in the cell contributes at least .6 to the real
resolvent sum. The Euler term is bounded by
\(-\zeta'(2)/\zeta(2)<1\), with the gamma and pole
terms as in the [explicit formula](prime_norm_window_gap.md).
For the two-sided band at dyadic \(Y\ge1\), use
Cauchy–Schwarz on its \(2Y\) unit cells. The sum of
\(|F(\gamma)|\) is at most
\[
 46\sqrt R\,8\log(q(2Y+8))
       \min\{1,(\eta Y)^{-1/2}\}.
\]
Bounding the integral of \(|F|^2\) alone would not
control values at individual zeros.

For all required characters \(q\le9\cdot2^{332192808+12800}\).
Through \(Y=\eta^{-1}\), the cell count is below
\(2^{32}\) and there are fewer than \(2^{29}\) bands.
Above this the count grows by at most eight per
doubling while the other factor decays geometrically.
Use the [previous contour shift](prime_norm_window_depths.md)
on the smoothed intervals, whose Mellin transforms
decay at least quadratically. Trivial zeros cost
less than four on the union by positivity and
support, and the induced-character and higher prime
power allowances in the previous study still apply.
The error per character on the sum of \(\log p\)
over this union of intervals is below
**\(2^{80}\sqrt{RX}\)** against the principal length
term. The prime-researcher independently checked
these constants and the zero-sampling step.

### Paying for answers at many heights

Keep the earlier additive-to-multiplicative lift,
\(b=221461835,\ h=110730966,\ A=b-h\).
On any one of the \(n<2^{24}\) wrap pieces use the
cyclic coordinate \(9l\bmod2^t\). A plane over all
labels has at most \(2n<2^{25}\) joint circular arcs,
since each label contributes two shifted boundaries.
The arc crossing the origin is a single periodic
interval. Multiplication by nine permutes the Fourier
coefficients and the low-arc absolute coefficient sum
is still at most \(2^{28}\). Refine equal answers into
separate arcs if needed.

Allow \(m\le2048\). As before use sorted, clipped
heights \(t_1,\ldots,t_m\) including repeats, with
extra endpoints \(t_0=h,\ t_{m+1}=b\). Put
\(d_j=t_{j+1}-t_j\). For a given low predicate and
the higher tests, the high runs are bounded by
\(2^{108+b-t_{j+1}}\). Indeed there are fewer than
\(2^{41+b-t_{j+1}}\) pieces from the high thresholds,
using \(36nm+1<2^{41}\) and ordinary periods of \(l\).
The additional \(2^{67}\) leaves room for the earlier
degree-one-million ranking with fixed ties after the
answers. No dependence of the choice of the next
adaptive height on unseen bits is included.

* **Adaptive heights.** Charge all \(2^{25m}\) paths.
  Choose the split separately on each path. Its
  saving relative to \(A/2\) after paying for paths
  and low products is at least
  \[
    \max_{0\le j\le m}(d_j/2-28j)-25m
    \ \ge\ A/(2(m+1))-39m .
  \]
  This follows by averaging over all gaps. A path
  with fewer queries can repeat the last height.
* **Fixed heights.** Choose a common split and charge
  only the \(2^{25j}\) low patterns. Between successive
  high changes every remaining answer is constant.
  The final decision may be an arbitrary function
  of the answers plus the charged polynomial ranking.
  The saving is at least
  \[
    \max_{0\le j\le m}(d_j/2-53j)
     \ \ge\ A/(2(m+1))-53m/2 .
  \]

In either case write \(S\) for this lower bound on
the saving. The square-root cost uses
\((t_j-h)/2+(b-t_{j+1})/2=(A-d_j)/2\).
When \(S>0\), the winning gap is positive so that
heights clipped to an endpoint are on the correct
side. The raw CRT charge still uses full intervals.
After paying its path count it saves at least \(2S\)
in exponent, since low additive Fourier costs are
absent and the path charge is paid once.

### Margins and conclusion

Retain all [earlier shifted-wheel brackets](prime_norm_window_wheel_bitplanes.md)
through orders 255 and 256. The fixed cost exponent
\(C=24+4800+70+24\) includes wraps, terms, wheel
normalization and positions. The arithmetic margins
in bits for the whole grid are
\[
 b-1-166096404-80-A/2+S-C-54,\qquad
 2S-1-C-108 .
\]
As before use the raw estimate with no wheel to
control total surrogate selected mass when splits
depend on the path. The Bonferroni main-term tails,
finite seeds, collisions and transfer to expected
counts are the same. The following entries test
strictly more than 160 bits on both arithmetic terms.

| Type | Heights | Prime bits | Raw bits | Answer bytes if packed |
|---|---:|---:|---:|---:|
| Adaptive | 1024 | 9022.56 | 23131.12 | 1,258,787,840 |
| Adaptive | 1125 | 238.51 | 5563.03 | 1,382,945,625 |
| Adaptive | 1126 | 155.88 | 5397.77 | 1,384,174,910 |
| Fixed | 1280 | 4243.98 | 13573.96 | 1,573,484,800 |
| Fixed | 1349 | 206.43 | 5498.87 | 1,658,305,465 |
| Fixed | 1350 | 149.58 | 5385.15 | 1,659,534,750 |

These are answer payloads. The earlier synthetic
gather check used 4,792,000 CPU ns for 147,456 supplied
bytes. In a working reader the generator, carry
resolution, memory accesses, ranking and storage
would all need pricing. Giving them zero cost already
establishes the yield bound. A denser pattern, a
different observation class or correlated prime
events may behave differently.

### Replays

The [script](prime_norm_window_wheel_planeenergy.py)
checked 40 discrete energy bands, 40 transform values
using endpoint and centered formulas and three
repeated-sample spike controls. In a periodic comb
the first frequency vanished while a higher one
survived. The triangular sample rule matched all
210 integer tests at half-integral boundaries and
missed 12 at deliberately unshifted endpoints.
All 6,672 plane comparisons agreed with direct bits
including 2,392 changes of adaptive height. There
were 63,632 weighted gap comparisons.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_planeenergy.py
~~~

Both passes together used .19 CPU and .23 wall
seconds on one M4 thread, peak 18,792,448 bytes.
No GPU, cloud, fitting or production labels.
Keep the wheel through \(2^{25}\), common GRH
supply above \(2^{221461835-27}\) per rank,
20 × 491,714 positions, all execution losses,
75 reserve days and 4,999,095.757407 projected
seconds for proof plus independent replay. This
leaves 19,682,996.541249 seconds for the full
reader. The [direct .50 estimate](prime_norm_window_queueprice.md)
stays near 138,000 years on one T4 plus an M4 thread.
Next test a reduction in the cost of the dense
Euler exponent, including word-size multipliers and
the price of modular reduction in both proof paths.
