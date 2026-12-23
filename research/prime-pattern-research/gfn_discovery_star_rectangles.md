# How many axis keys must an adaptive screen pay for?

## Protocol before computing the matrix bound · December 21, 2026

The [joint screen](gfn_discovery_star.md#arbitrary-sublists-and-individual-depths)
charged every layer with m final rows at least \(2\sqrt m\)
of the 4,800 native keys. That permits a completely occupied
rectangle. Use the actual 40-bit grid structure and the
archived 46-bit census to test if the 356.719 / 364.933
T4-year allowances can be halved. Aim for less than .1% of
the proportional full prices at both quotas. Test the effect
of allowing the optimizer to pick the most favorable columns,
rows and presentations after all earlier screening. Compare
against the same bound from the 1,741 maximum degree alone.

* On the 2,400 by 2,400 binary matrix of presentations after
  the 40-bit screen and product cutoff, bound every rectangle
  by centering both incidence vectors. Bound the residual
  operator norm by integer row codegrees, using absolute
  row sums of the Gram matrix of \(3A-2\). Include both
  axes' degree spreads. Count all duplicate presentations
  toward capacity. Check small matrices, exact selected
  rectangles and a counterexample to a simple density cap.
  Independently verify the star coverage and key commitments.
* Use the simultaneous early and late deficit certificates
  and a one-sided Freedman bound on every fixed rectangle
  of **distinct** 46-bit survivors. Take a union over the
  \(2^{4800}\) rectangles at exponent 3,350. Use concavity
  of the square root at 2.5 million for a linear allowance.
  Check the reduction to a per-row minimum key price for all
  layer sizes through Q, including very small subsets and
  the cost of adapting to an atypical inventory. Retain
  the [same tariff and iid future survival law](gfn_discovery_star.md#restricted-price-of-an-exact-extension)
  conditional on each realized wider list. Use a total cap
  and unconditional gross half odds given the archived model.
* Verify prices with interval arithmetic and an independent
  calculation. No new target labels or sample draws. Reuse
  the authenticated 40-bit collection once. Use the standard
  single-thread priority-19 prefix offline. No credit toward
  actual hardware cost before a measured campaign comparison.

## Result

At the proportional tariff, deeper screening with any adaptive
choice of native keys can save at most **74.053 / 76.536 T4-years**,
or .065804% / .067342% of the nominal and stress budgets. This
is a restriction on the modeled opportunity. No elapsed gain
was measured. Both preregistered gates pass. Using the maximum
observed degree without the rectangle bound misses both gates.

## Rectangle occupancy

Let \(n=2400\). Use the [original axes](gfn_shift_four.md#inventory-and-the-shared-calculation)
and \(A_{ij}=1\) when \(D=x_i y_j\) is one of the first
3.6 million distinct primitive products through the 40-bit
screen. All presentations count. If \(X,Y\) are two binary
incidence vectors and \(x,y\) their cardinalities, the number
of **distinct** eligible 46-bit products with some presentation
among them is at most \(X^T A Y\). Write \(z=(x+y)/2\),
\(d=\sum A/n^2\), and R for the larger root mean square
deviation of the two degree vectors from dn.

The [census](gfn_discovery_star_rectangles.py) counts 3,875,219
presentations. Squared degree sums are 6,284,398,573 for the
rows and 6,284,265,433 for the columns. Thus
\(d=0.67278107638\ldots\) and \(R<106.421\). For
\(M=3A-2\mathbf1\mathbf1^T\), entry ij of \(MM^T\) is
\(9c_{ij}-6(d_i+d_j)+4n\), with row degrees \(d_i,d_j\)
and common-neighbor count \(c_{ij}\). The maximum absolute
row sum is 937,710. Hence \(\|M\|_2/3\le\Lambda=\sqrt{937710}/3\).
A leading k by k rectangle formed by the k highest-degree rows
and then their k most populated columns shows why using
density alone fails.

| k | Presentations | At full-grid density |
|---:|---:|---:|
| 600 | 263,886 | 242,201.1875 |
| 1,200 | 1,022,986 | 968,804.75 |
| 1,800 | 2,263,484 | 2,179,810.6875 |
| 2,100 | 3,059,390 | 2,966,964.546875 |

Center X and Y by subtracting their respective means. Their
norms after centering are \(\sqrt{x(1-x/n)}\) and
\(\sqrt{y(1-y/n)}\). Expanding the product gives a constant
term dxy, two degree terms bounded together by
\[
 \frac Rn\left[y\sqrt{x(n-x)}+x\sqrt{y(n-y)}\right],
\]
and a bilinear term bounded by \(\Lambda z(1-z/n)\)
by applying M between centered vectors and using AM-GM.
The degree terms are at most Rz. A second calculation
bounds the squared bracket by
\((x+y)xy(2n-x-y)\le4z^3(n-z)\) using Cauchy.
Thus they are at most \(Rz\phi(z/n)\) with
\(\phi(t)=2\sqrt{t(1-t)}\). Use the tangent to this
concave function at \(t=3/4\). The resulting cap is
\[
 S(z)=d z^2+Rz(\sqrt3-2z/(n\sqrt3))
       +\Lambda z(1-z/n).
\]
The simpler Rz bound and \(1741z\) from either axis alone
give two controls. Every case additionally allows at most
\(z^2\) presentations.

To check the [shared seed counts](gfn_discovery_star.md#actual-group-sizes),
the second implementation deletes hub primes directly from
each key and joins empty or identical singleton residuals.
Weight each presentation by the reciprocal of its multiplicity
using a common integer denominator. Count compulsory keys
only for multiplicity one. This reproduced the listed counts,
including the crossings at 9, 53, 94 and 254 hubs and the
47-hub price optimum's input counts. A separate scan of
candidate pairs at one hub found zero primitive products
through the last endpoint even before the 40-bit filter.

## All rectangles after the wider cut

For a fixed rectangle, take the set of s **distinct** products
in it among the 3,129,803 measured 46-bit survivors. Even
an unknown subset of the supplied size suffices. Under the
[archived early sign bounds](gfn_wave_valuation.md) an upper
mean at 79 bits is
\[
 M_0=.60061819s+2(.412062186205)(.015386471596)430000.
\]
This relaxes \(\max(s,430000)\) to \(s+430000\) in the
early deficit term. Using the [three later deficit bounds](gfn_discovery_history_spacing.md#inventory-bounds-for-the-physical-grid),
put \(p=\exp[-(.09674630136322+.00760143881745+.00878699945115)/2]\).
An upper mean at the final cut is \(pM_0+24045(1-p)\).
Every bound holds for the appropriate subset, including the
random intermediate survivors in the later calculation.

Condition on the archived mass and sign bounds and assume
the same fresh higher lifts at all columns beyond 46 bits.
The [positive increment and predictable variance argument](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
uses \(k\ge2^{22}\) and neighbor sum at most 34,912.
The diagonal telescope extends through the last cut, since
it uses each row's product of **all** future passes.
The full-list positive increment for this fixed set is
at most \(s/2^{22}\) and predictable variance at most
\(.505s\). For \(\lambda=3350\), the upper deviation
\[
 2s\lambda/(3\cdot2^{22})+\sqrt{2(.505)s\lambda}
\]
covers the Freedman deviation using \(\sqrt{a+b}\le\sqrt a+\sqrt b\).
Take the upper tangent to its square root at s=2,500,000.
Combining with the upper mean gives an affine cap \(Fs+C\)
with \(F= .58651264265576\ldots\), \(C=52460.820919806\ldots\).
Use the unrounded expression for prices. The probability
that **any** rectangle exceeds its cap is bounded by
\(\epsilon=2^{4800}e^{-3350}<1.142\cdot10^{-10}\). This
is a union over sets of native keys, so it allows choices
after observing the wider results. It does not condition
on the inventory being large enough to fill the quota.

## Pricing all depths and paths

Write \(FS(z)+C=az^2+bz+C\) and let \(Z\) solve
\(a Z^2+bZ+C=Q\) on the positive axis. On the good event
a layer through which m finally nominated distinct rows pass
obeys \(m\le\min(z^2,az^2+bz+C,Q)\). In both cases
\(\sqrt Q<Z<n,\ 0<C<aQ\). For \(z\le Q/Z\), the square
bound gives \(m/z\le Q/Z\) when z is positive. For
\(Q/Z\le z\le Z\), convexity of \(az+b+C/z\) bounds it
by its larger endpoint, the right endpoint because \(C<aQ\).
For larger z use Q. Thus every layer requires at least
\(2Zm/Q\) keys. With degree alone, \(a=0\), so instead
use the crossing r of \(r^2=1741Fr+C\) and \(Z=Q/r\).
Then \(m/z\le r\) on either side of the crossing. On the
bad event use \(Z=\sqrt Q\).

Keep the [proportional model](gfn_discovery_star.md#restricted-price-of-an-exact-extension)
with full price B, independent future row outcomes given the
wider list, nested passes to each depth, calibrated constant
prime probability \(1-2^{-1/Q}\), test cost B/Q, and linear
key charges. These new iid assumptions begin **after** the
random wider screen. A depth d requires every layer from zero
to d for some native presentation of that row, possibly
different at different layers. Free pruning, recovery of
failed screens, representation changes, zero inference costs
and perfect delivery favor the challenger.

Require a total cap \(T<B\) on every path up to null sets.
On the synthetic all-miss execution, every finite conditional
failure product is positive, so the same cap applies almost
surely. Let H be the sum of the original hazard ratios
\(g(d_i)\) over the final slate of j rows. For a gross chance
at least half, \(E2^{-H/Q}\le1/2\), giving \(EH\ge Q\) by
Jensen. With \(L=1/(83+\log_2(13/8)-.000102)\),
\(H\le j+L\sum d_i\). Since \(T\ge Bj/Q+\text{invoice}\),
\[
 B-T\le E\left[(BL/Q)\sum d_i-\text{invoice}\right].
\]
Here \(j\le Q\), and each layer with m rows pays for
at least \(2Zm/Q\) keys. Dropping even the screen work
on rejected rows, integration of the positive part at
\(m=Q\) gives
\[
 V(Z)=\max_{d\ge0}\{ BLd-C_{\rm octave}(Z/2400)(2^d-1)\},
 \qquad C_{\rm octave}=(428.915212+8.912963)13/3.
\]
Thus use \(V(Z)+\epsilon[V(\sqrt Q)-V(Z)]\).
The price is a cap for modeled gross probability, with
earlier full proof and retry charges prorated. Independent
verification and delivery in an actual campaign have their
own fixed or stochastic expenses.

| Bound | Z nominal / stress | Extra depth maximizing the allowance | Saving ceiling in T4-years |
|---|---:|---:|---:|
| Unrestricted occupancy | 1,249.97 / 1,256.27 | .973073 / .980069 | 356.719 / 364.933 |
| Degree only | 1,460.02 / 1,474.78 | .748980 / .748720 | 221.473 / 223.529 |
| Degree spread | 1,824.31 / 1,835.53 | .427617 / .433019 | 77.376 / 80.037 |
| Degree tangent | 1,836.66 / 1,848.36 | .417884 / .422976 | 74.053 / 76.536 |

The corresponding speedup limits in the final row are
1.000659× / 1.000674×. A different way to share residue
work within a layer changes the tariff. The raw hub model
also permits richer information than exact pass bits.

## Reproduction

Use [the driver](gfn_discovery_star_rectangles.py) with
the [offline single-thread prefix](gfn_direct_sass.md#reproduction).
Add --matrix to rebuild the mask, degrees, Gram statistic,
common-seed controls and four rectangles from the 40-bit
census. Without it the price check uses the stored integer
statistics. The five-by-five test verifies integer bitset
codegrees against direct multiplication and checks all 1,024
rectangles. Of these, 470 exceed the flat density estimate.
Independent 64-digit Decimal calculations matched the
ceilings for both quotas and supplied the degree tangent.

The M4 census, one-hub control and price checks used 5.04
CPU seconds, 5.10 summed elapsed seconds, peak 412,680,192
bytes. The independent pricing checks took .06 CPU / .08
elapsed seconds, peak 17,842,176 bytes. No cloud, GPU,
new training, target-size label or discovery. Keep the
[full bounded comparison](gfn_wave_grant_limit.md#result)
at 112,535.807783 / 113,653.136004 T4-years with screening,
retry and recovery, deterministic proof, independent replay
and audit. Zero new saving, 1×. Retire selection of deeper
native-key rectangles at this tariff as a substantial shortcut.

## Extension before inverting the per-key price

Hold the existing 46-bit to wider screen and all its costs
fixed. In the proportional model reduce the charge for **new**
native-key layers only, by a common factor. Require the depth
cap of 18 bits even at a reduced price. Invert the occupancy
upper bound for .1%, 1% and 10% cuts at gross half odds.
For a separate sensitivity apply the integrated 418 / 506
warp-issue fraction to every new layer including setup.
Test whether this proxy can clear .1% or 1%. No measured
transfer is assumed. For a lower bound on the required
improvement include the small tail and allow different
depths on every path. Check a direct stationary-point solve
against bracketed inversion.

## Required price change for deeper layers

Only change the charge per key beyond the current b-bit screen.
Write \(A=BL,\ c=C_{\rm octave}Z/2400,\ r=\sqrt Q/Z\),
and s for the speedup of that charge. At an interior optimum
put \(x=\log(As/(c\log2))\). The upper saving including
the rare-event allowance is
\[
 \frac A{\log2}
 [x-1-\epsilon\log r+(1+\epsilon(r-1))e^{-x}].
\]
This follows by substituting the two stationary depths
\(x/\log2\) and \((x-\log r)/\log2\). Each lies between
zero and 18 throughout the 1× to 4,096× bracket. The
maximum gross savings bound increases as price falls.

| Desired budget cut | Necessary speedup, nominal / stress | Regular optimum depth at crossing |
|---:|---:|---:|
| .1% | 1.074084 / 1.070300 | .520992 |
| 1% | 2.775467 / 2.765688 | 1.890615 |
| 10% | 672.429172 / 670.059950 | 9.811123 |

Speedups round down. The [418-issue schedule](gfn_discovery_sieve_joint.md)
versus [506](gfn_balanced_warps.md) gives a sensitivity of
192.138 / 196.692 T4-years at most if its issue ratio carries
over to **all** extra layer costs. This leaves a .1% cut open
but limits the benefit to .170735% / .173064%. There is no
device measurement for this extrapolation. Changing the
invoiced cost of the existing layers is a separate question.

The [interval inversion](gfn_discovery_star_rectangles.py)
uses 58 bisections on the remaining price fraction with
positive and negative margins. A second calculation solved
the displayed expression for x with ten Newton steps from
one plus the scaled target. It agreed to 11 significant
digits or better at all six crossings. The bracket replay,
four selected rectangle checks and direct inversion used
1.28 CPU / 1.57 elapsed seconds, peak 72,613,888 bytes.
