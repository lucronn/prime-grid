# How far can six enclosing intervals move the low-word cut?

## Protocol · December 20, 2026

For the [harmonic calculation](prime_norm_window_wheel_harmonic.md)
replace the rectangular support estimate by the best possible
six linear strips enclosing **all** lifted monomials on
\(1/q\le |p|^2\le1,\ 0\le i\le H-1\). Allow arbitrary real
rows and offsets. First seek a coefficient of at least 3.65
multiplying \(\Delta(q/(18c_*))^4 R^{12}(H-1)\) in the
volume. Test the prime-researcher suggestion that the four
pure angular axes, trace and rank attain the sharp coefficient
four. This is a lower bound on the continuous enclosing
volume used by the earlier counting certificate. Exclude
discrete support improvements, coupled angles, nonuniform
domains and nonlinear enumerators from this claim.

* Prove the minimum angular range at fixed first and second
  amplitudes. Independently compare exact aligned extrema
  and chord maxima over orientations. Test the two angular
  planes by optimizing a determinant-preserving relative
  dilation. Check pure rows and repeated low parameters.
  Attempt to break the claim using independent orientations
  at fixed amplitudes, a repeated low and unequal high pair,
  and pure trace mixed with angular directions. Require an
  example where taking the four individually longest rows
  overstates the determinant. Use rational and interval
  inequalities for conclusions. Sampled checks are controls.
* In the previous Markov accounting give every advantage
  to the box. Remove all volume inflation and use continuous
  widths before counting shifts. At \(b=11073091,11073092,
  11073093\) compare the ideal bound to the previous
  sufficient one at 20 panels of 491,714 ranks and to the
  [registered grid](prime_norm_window_wheel_moments8.md).
  Keep the first crossing and its predecessor on every
  passing pair of panel count and work risk. Reject further
  full-annulus strip tuning for the next bit if even the
  ideal envelope cannot certify a tuple cap of \(U\) on the
  grid. Attempt an analytic argument for all risks up to
  \(1/8\), all \(H\le524287\), and every panel count
  affordable under the old setup prices.
* Challenge the scope by allowing a much larger work loss.
  Check 20, 32, 64, 128, 256 and 512 panels at fractions
  \(1/8,1/4,5/16,1/3\). Retain the proven convex range
  of the chord. A favorable ideal box only reopens the
  question of attaining it with actual congruence rows.
  Keep the one-slope bitset law and its proof, independent
  replay, setup, seed, deficit, collision and guard charges.
  Use one offline M4 thread below two CPU seconds without
  any full candidate, GPU, cloud or fitted model.

### Continuous work loss after the grid

The larger-risk control exposed an ideal cap below one
at 128 panels. At \(b=11073093\) each panel requires one
check per word, and there are half as many words. Thus
the old 20-panel budget pays for up to 40 panels. Allow
any work loss in \((0,1/2)\) under the same model and
ask whether 40 or fewer panels can pass the ideal
one-tuple-per-word threshold. Search for the first
usable panel count through 128, keeping the previous
convexity condition. For any proposed \(g,H\), the
smallest possible debit in this accounting is the ideal
mean divided by \(U\). Subtract this from the existing
chord with its other charges. Use favorable interval
endpoints to reject rank ranges and check the first
crossing and predecessor. For sensitivity allow the
earlier total cap, \(2\cdot.884U\) in the new units.
A passing setting indicates only room in a necessary
condition. Aim under two additional CPU seconds.

## Result

The exact minimum enclosing volume of the continuous
six-coordinate lift is
\[
 4\Delta\left(\frac q{18c_*}\right)^4 R^{12}(H-1).
\]
The coefficient is \(1.6222320322359\cdot10^{-7}\).
Even this ideal continuous box fails the earlier
one-tuple-per-word certificate at \(b=11073093\) for
all work risks through \(1/8\) under the previous
rank limit and prices. Allowing arbitrary work risk
in the same one-slope model first passes the ideal
test at **73 panels**. Halving the word count would
then entail 82.5% more checks of panel offsets.
This result applies to a particular sufficient cost
calculation. It does not give a lower bound on the
actual number of integer points or discovery time.

### Angular width

Use the [previous notation](prime_norm_window_wheel_harmonic.md).
Write the outer coordinates as
\((\cos\theta,\sin\theta,\cos2\theta,\sin2\theta)\).
For a row with planar coefficient lengths \(a,\beta\),
rotate the origin, reflect angles and change the sign
of the whole row if necessary to give
\(f=a\cos(\theta-\phi)+\beta\cos2\theta\),
\(0\le\phi\le\pi/4\). Let \(W\) be its width on
the unit circle.

At any fixed half-separation \(t\in[0,\pi/2]\), the
maximum absolute chord difference over midpoints is
the maximum of
\[
 2a\sin t\,|\sin(\theta-\phi)|
 +2\beta\sin(2t)\,|\sin 2\theta|.
\]
Moving the midpoint by \(\pi\) flips exactly the
linear term, allowing either relative sign. At
\(\phi=0\) a maximizing midpoint may be written as
\(\pi/2+\psi_0,\ 0\le\psi_0\le\pi/4\) by folding and
choosing the larger of the first sine and cosine.
For arbitrary \(\phi\) choose
\(\psi=\max(\psi_0,\phi)\). Both
\(\cos(\psi-\phi)\ge\cos\psi_0\) and
\(\sin2\psi\ge\sin2\psi_0\). Thus alignment minimizes
the whole range. On alignment the function is
\(2\beta x^2+ax-\beta,\ |x|\le1\), giving
\[
 W\ge
 \begin{cases}
  2\beta(1+a/(4\beta))^2&0\le a\le4\beta,\ \beta>0,\\
  2a&a\ge4\beta .
 \end{cases}
\]
For example in the first branch with \(u=a/(4\beta)>0\)
the ratio \((W^2-4\beta^2)/a^2\) is at least
\(3.5+(1-u)^2/u+u^2/4\ge3.7\). The second branch
gives at least 3.75. The determinant can do better
than this common quadratic estimate.

### Exact four-dimensional determinant

Normalize each of four angular rows to \(W\le1\),
then double its coefficients. With
\(u=\min(a/(4\beta),1)\) and \(u=1\) at \(\beta=0\),
the doubled lengths are at most
\(4u/(1+u)^2\) and \(1/(1+u)^2\). A zero row
makes the claim immediate. Rescale the first plane by
\(\sqrt{k/4}\) and the second by \(\sqrt{4/k}\), a
determinant-preserving operation. Hadamard gives the
absolute doubled determinant at most
\[
 F(u_1,\ldots,u_4)=\inf_{k>0}
 \frac{16}{k^2}\prod_{j=1}^4
       \frac{\sqrt{1+k^2u_j^2}}{(1+u_j)^2}.
\]
The next argument, including the choice of common
rescaling, is due to the prime-researcher reviewer.

This infimum of continuous functions is upper
semicontinuous on the closed cube and attains a maximum.
If at most two \(u_j\) are positive, send \(k\) to infinity
and use \(4u/(1+u)^2\le1\). Otherwise the minimizing
\(k\) is unique and smooth on that face, since
\(\sum z_j=2,\ z_j=k^2u_j^2/(1+k^2u_j^2)\) has a
strictly increasing left side from zero to the number
of positive parameters. Differentiating \(\log F\)
in \(\log u_j\) gives \(z_j-2u_j/(1+u_j)\). This is
negative at one, excluding a maximum with a positive
coordinate at that endpoint. Every positive coordinate
at an interior stationary point of the face must obey
\(k^2u_j(1-u_j)=2\). Write the roots as \(s,1-s\),
\(0<s\le1/2\).

If \(s<1/2\) and two entries equal \(s\), vary their
logarithms in opposite directions at unit speed. Symmetry
gives zero first derivative of \(k\). The second derivative
of \(\log F\) is then \(2z(1-3z/2)>0\) at
\(z=2s/(1+s)<2/3\), excluding a maximum. With at most
one low entry, three high entries already give
\(\sum z_j>2\). Two high and one low give
\(4(1-s)/(2-s)+2s/(1+s)>2\). Only \(s=1/2\)
remains, with three positive coordinates and \(k^2=8\).
There \(F=128\sqrt3/243<1\). Thus the doubled
determinant is at most one. Undo doubling to obtain
\(1/16\), attained by half the four coordinate axes.

### Adding trace and rank

Use unscaled coordinates
\[
 (p_1,p_2,p_1^2-p_2^2,2p_1p_2,|p|^2,i).
\]
Write the last two row coefficients as \(\tau,r_0\),
and put \(t=\Delta\tau,\ r=(H-1)r_0\). Suppose \(H>1\).
Changing radius from one to \(1/\sqrt q\) at a fixed
angle changes the angular part by at most
\((1-1/\sqrt q)a+\Delta\beta<W/16\) for \(W>0\).
Indeed \(a,\beta\le W/2\), and
\(1-1/\sqrt q+\Delta<1/8\). Pure trace has zero
angular error. In the direction favored by the sign
of \(\tau\), move just one angular extremum to the
other radius. An enclosing unit-width row satisfies
\[
 |r|+\max\{W,(1-1/16)W+|t|\}\le1.
\]
The region on the left is the convex hull of pure
unit rank rows, pure unit trace rows of both signs,
and \(W\le1,\ |t|\le1/16,\ r=0\). To see this,
allocate weight \(|r|\) to rank and \(W\) to a
normalized angular row, absorbing up to \(W/16\)
of the trace there. The remaining weight covers any
excess trace and zero.

By multilinearity a maximum absolute determinant in
this hull uses one pure rank. With a pure trace too it
is at most \(1/16\). With five mixed rows, expansion
in the trace column bounds it by \((5/16)/16\).
Pure axes attain \(1/16\) in the scaled dual coordinates.
Restoring the two scale factors, the minimum product
of widths divided by row determinant is therefore
\(16\Delta(H-1)\) in unscaled coordinates. Divide by
the spatial lift Jacobian \(4(18c_*/q)^4 R^{-12}\)
to recover the stated sharp volume. Equality here is
for real strips. The required congruence lattice may
prevent using these axes.

### Consequences for the certificate

Denote the sharp coefficient by \(C\). The old counting
argument extends each continuous strip by the counting
shifts and unit cubes. Give it the most favorable
possible volume before those additions, retain index
32, and even omit the wheel adjustment. The resulting
ideal cap ratio to \(U\) at work loss \(\epsilon\) is
\[
 \frac{C g(H-1)2^{10b-110730928}}{32\epsilon}.
\]
The following uses the full-\(U\) envelope of the earlier
certificate, not a count of individual populated words.

| \(b\) | Ideal, 20 × 491,714 at 1/16 | Previous sufficient bound | Best ideal on grid |
|---:|---:|---:|---:|
| 11073091 | .000003043 | .00086284 | .000001513 |
| 11073092 | .003115909 | .88354859 | .001548780 |
| 11073093 | 3.190690317 | 904.75376 | 1.585951137 |

Of 112 panel/risk pairs in the original grid, 101 have
a crossing. At every cut the winning ideal plan uses
32 panels, 305,512 ranks and risk \(1/8\), with net
.499999941674 on the predecessor and .500000733733 at
the crossing. All row orientations and all choices of
the six enclosing widths in this model fail the last
threshold.

In fact take \(H\le524287,\ p_*\le p'=1.34041\cdot10^{-7}\)
and \(0<\epsilon\le1/8\). The gross
[one-slope chord](prime_norm_window_wheel_slopebatch.md)
used for certification is at most \(1-(1-Hp_*)^g\).
That bounds the formula for the guarantee, leaving open
the actual success rate. For a net .50 floor it follows
that
\[
 gH\ge\frac{-\log(1/2-\epsilon)}
                  {p'(1+71/(2\cdot929))},
\]
since \(Hp'<.071\) and the log series from its second
term is bounded by a geometric series with coefficient
\(1/2\). Even 3,400 wheel units alone at 9,400 seconds
exceed 366 days. Subtract 3,400 to bound \(g(H-1)\).
Dividing this lower bound by \(\epsilon\) is decreasing
up to \(1/8\), since \(\epsilon/(1/2-\epsilon)\le1/3\)
and the log is at least \(\log2\) before the small
panel correction. At \(1/8\) use
\(\log(8/3)>2\sum_{j=1,3,5,7}(5/11)^j/j\).
At \(b=11073093\) the ideal cap ratio exceeds
**1.14254** even after these relaxations.

### Challenge using a higher work loss

| Panels | Best sampled loss | First ranks | Ideal ratio | Previous sufficient ratio |
|---:|---:|---:|---:|---:|
| 20 | No crossing | | | |
| 32 | 1/8 | 305512 | 1.58595 | 449.714 |
| 64 | 1/4 | 198411 | 1.02997 | 292.061 |
| 128 | 5/16 | 110571 | .91838 | 260.417 |
| 256 | 5/16 | 51885 | .86188 | 244.399 |
| 512 | 5/16 | 25213 | .83763 | 237.527 |

For an arbitrary risk use the ideal mean ratio divided
by the allowable cap ratio as the smallest possible
debit. In any rank interval use the largest mean and
the smallest pair, work and false-mark penalties for a
safe upper bound. Discard only intervals failing the
.50 test and check the neighboring integers at the
first crossing. Retain \(H\le524287,\ (g+1)Hp_*\le2\).

* At allowance one, the first possible setting has
  \(g=73,\ H=166747,\ \epsilon=.246831890983\) to the
  precision shown. The optimized net bound changes
  from .499999979068 to .500000127119. This requires
  1.825× the offset checks of the previous 20-panel
  plan even at half the word count.
* Permitting the previous **total** inverse allowance
  of \(1.768U\) instead gives 25 panels of 508,012 and
  ideal debit .145664542726. The scores are
  .499999998597 and .500000054591. This second test
  leaves room for improvement with near-optimal rows.
  Neither favorable sensitivity establishes a feasible
  congruence basis or measured saving.

The 128-panel case requires 1,793,442,030 bytes of
tape, 1,769,216 bytes of bitsets and leaves
17,647,065.343821 seconds for the full reader. Use the
same wheel through \(2^{25}\), common GRH supply above
\(2^{221461835-27}\) per rank, finite seeds, collisions,
prefix, guard and false-mark charges, execution loss,
transfers, one T4 with a concurrent M4 thread, 75 reserve
days and 4,999,095.757407 projected seconds for rigorous
proof and replay. The previous sufficient bound still
fails by over two orders of magnitude. The established
[direct estimate](prime_norm_window_queueprice.md) is
about 138,000 years for .50.

### Checks and cost

The [replay](prime_norm_window_wheel_harmoniclimit.py)
checked 1,617 chord orientations and 1,820 unordered
four-parameter choices, including repeated low roots.
A floating rescaling proposal was checked by integer
products. Only two pure low and two endpoint parameters
attained one. The next squared bound was .99622286.
Separate row lengths alone permit \((17/16)^2>1\)
on four doubled rows. All 96 mixed trace tests passed
the \(5/16\) bound on doubled angular coordinates,
maximum .104395. Their pure trace replacements passed
the unit bound. The proofs above cover all orientations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_harmoniclimit.py
~~~

Both passes together took .36 CPU and .39 wall seconds
on one M4 thread, peak 22,577,152 bytes. No cloud, GPU,
training or target labels. Next ask whether many small
arcs can share a reduction while retaining the much
smaller determinant of a local enclosure.
