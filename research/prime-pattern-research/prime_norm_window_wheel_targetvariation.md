# Using the full candidate to choose where to look

## Protocol · December 20, 2026

Give each rank its own complete high target in the
[sector law](prime_norm_window_wheel_sectorcost.md).
Test whether a predictor can rotate a small angular
window as the target changes and still reach a prime
with probability .50. Keep \(K=2^k,\ 0\le k\le6900000\),
\(D_0=8\cdot2^a,\ 0\le a\le259000\) and 20 × 491,714
positions. Charge the same broad wheel and all seed
errors. This is a necessary test allowing free recovery.
No positive rate transfer to the shortened family.

1. Substitute the target fixed by each genuine signed
   site into the selector. Bound variation of the
   resulting indicator along both horizontal and vertical
   lines and along rays of fixed angle. Seek the previous
   \(1/292\) obstruction for **mean angular fraction at
   the actual allowed discrete labels**. Include unions
   of \(K\) six-strip queries with all endpoints and
   coefficients polynomial in the high index of degree
   \(d,\ 2^a(d+1)\le2^{259000}\). Check isolated
   equalities, zero polynomials, nonlinear region counts
   and the difference between a scalar input and its
   bits. Test a selector using leading bits of the
   intercept, including the wrap at a fixed slope.
2. For a whole-candidate decision without directional
   restriction, compare the two-coordinate bound with
   interval Brun–Titchmarsh on all selected runs. Keep
   the same variation ceiling \(28K2^{259000-a}\),
   a long-run threshold \(2^{125717800}\) and the
   exact finite wheel. Test whether even selecting one
   fourteenth of the positions on average must fail .50.
   Count the expected selections needed for a .50
   ceiling. Report the limits of interpreting this as
   a statement about time or an arbitrary classifier.
3. On toy labels take a rotating test with polynomial
   threshold, a piecewise-linear threshold, leading
   intercept bins and one deliberately oscillatory
   control. Enumerate all allowed targets and all
   sites for two geometries and compare decisions via
   the substituted quadratic and via the original
   target. Check finite Selberg majorization, the
   complete-block discrepancy at signed and repeated
   roots, and interval-run accounting, including
   endpoints and constant classifiers. Require failure
   of at least one variation bound when polynomial
   degree alone is used on binary features. No models
   fitted and no production labels. One low-priority
   M4 thread with a target of one CPU second.

### More inputs before replay

At fixed slope allow polynomial comparisons against all
other labels in the same panel, using every cyclic wrap
as a breakpoint. Also price a scalar control conditioning
on all other panels plus the current panel digit, and
one fixing its wheel unit as well. For these two tests
use long-run cutoffs \(2^{89770000}\) and \(2^{41368600}\).
Check selected fractions \(1/20\) and \(1/43\). Use
\(U=16,32,\ R=8,\ D_0=8,\ P=5,\ J'=7\), five ranks
and all slopes on the miniature.

## Result

A selector may use the **entire current label** to
position its search. The \(1/292\) ceiling still holds
if the resulting decisions have bounded variation as
specified below. This fraction now measures the area
in angle at the actual discrete labels, averaged over
the draw. A separate bound for deciding which whole
candidates to keep requires over **705,729 expected
selections** for .50 in this class, even with all
later work free. That number measures positions
retained, including repeated decisions, before any
further screening.

### Substituting a true target

Use the [conditional sector law](prime_norm_window_wheel_sectorcost.md)
and its notation throughout. Write \(S=m/D_0\) and
\[
 t=\frac{F-F_{\min}}{D_0 U^2},\quad 0\le t<S,\qquad
 N(t)=17+72(F_{\min}+D_0U^2 t).
\]
At fixed visible low data, slope, word, rank and
independent coins, specify a decision on \(X,Y,t\).
At an actual signed site, the low-word expression
for \(F\) makes \(t\) quadratic in \(X,Y\). Replace
\(t\) by this expression before doing any sieve count.
A polynomial selector on the whole label may use
arbitrarily large coefficients. Its cost of evaluation
is granted for free in this necessary test.

Assume the resulting support indicator, including
the annulus, has variation at most
\[
 V_* =28K\,2^{259000-a}
\]
on every line parallel to either lattice axis and on
every radial ray in physical coordinates. Count point
values as well as one-sided limits. In particular
an isolated contact costs two. This permits a union
of \(K\) six-strip bodies whose coefficients and
endpoints are polynomials of degree at most \(d\) in
\(t\), with \(2^a(d+1)\le2^{259000}\).
Each of the 12 inequalities on a coordinate line has
degree at most \(2d+2\) after substitution. Each
annulus boundary has degree at most two. On a ray
\(X,Y\) are affine in \(\sqrt N\) and \(t\) is
quadratic in it, giving the same bound. A polynomial
inequality changes at most its degree times, counting
multiplicity. An identically zero polynomial is constant
as a decision. Boolean combinations cost no more than
the sum of variations of the input tests. Thus
\(K(24(d+1)+4)\le V_*\) suffices.

Piecewise tests pay every branch and endpoint. This
applies to decision trees and piecewise-linear networks
when their composed decisions satisfy the bound on each
line and ray. Even a linear test on one binary input
can change at every successive target. A bound on
polynomial degree in the extracted bits alone does
not give the needed variation.

The [sector sieve](prime_norm_window_wheel_sectorcost.md)
used the strip count only through line variation.
Replacing \(28K\) by \(V_*\) costs \(2^{259000-a}\)
in its rounding term. That leaves at least 546 bits
of aggregate margin, including the \(2^a\) cost of
the visible low bits. The main term uses the
continuous area fraction \(\alpha_w\) after substitution.

### Discrete angular cost

Let \(f_w(t)\) be the fraction of angles accepted
on the true ellipse at real index \(t\). Average over
angles before comparing values of \(t\). By the ray
bound, \(\operatorname{Var}(f_w)\le V_*\), since
integration preserves the variation inequality.
Area measure on the annulus is uniform in \(t\) and
angle. Its mean is \(\alpha_w\). In each block of
\(P\) consecutive integers there are \(\varphi(P)\)
allowed labels because \(72D_0U^2\) is a unit modulo
\(P\). The blocks partition \(S\) exactly. In a block
the discrete mean on allowed labels and the integral
mean differ by at most that block's oscillation.
Summing the oscillations gives
\[
 \left|\alpha_w-E_{\rm allowed} f_w(t)\right|
 \le V_*P/S<2^{-77315180}.
\]
Indeed \(S>2^{132877108-a}\),
\(V_*<2^{7159005-a}\) and \(P<2^{48402919}\).
Use the ideal law here and add the finite-seed debit
after averaging. With \(\bar f\) the average discrete
fraction across words, positions and all visible data,
the probability of even one prime reached is at most
\(145.989182\,\bar f+2^{-545}+2^{-110}\). This is
below .499963 at \(\bar f=1/292\). A single unusually
favorable realized batch is not the population mean.

### Reading the panel

Let \(C=R^2/D_0,\ Q=CP\). The high quotient is
\(q_i=\lfloor t/Q\rfloor=[A+iD]_{J'}\).
For any other rank \(j\) in that panel put
\(\delta_j=[(j-i)D]_{J'}\). Then
\[
 t_j=t+Q(\delta_j-J'1_{q_i\ge J'-\delta_j}).
\]
Thus all sibling labels are simultaneously affine
between at most \(H\) pieces. Viewing the leading
\(r\) bits of the padded intercept \(A=[q_i-iD]_{J'}\)
adds at most \(2^r+1\) pieces, including its cyclic
wrap. A joint polynomial of total degree \(d\) in
the sibling labels, used in each strip coefficient,
is covered if
\((H+2^r+1)(d+1)2^a\le2^{259000}\). Each piece
replaces the two annulus boundaries. The operation
may be performed using the disclosed data at run time.
Conditioning the probability law on an exact intercept
would require a different marginal.

### Whole-candidate selection

Consider the separate task of accepting or rejecting
a whole rank position with at most \(V_*\) changes as
the integer \(t\) ranges over **all** indices, holding
the low conditioning and slope fixed. A rule on wheel
survivors may use any extension meeting that bound.
Let \(f\) be its average selected fraction on actual
wheel survivors. The raw fraction differs by at most
\(V_*P/S\) by the block argument with discrete means.

There are at most \(V_*+1\) selected runs. Runs shorter
than \(W=2^{125717800}\) have total ideal mass at most
\(G(V_*+1)W/S<2^{-299}\). A run of length \(l\ge W\)
has progression step \(q=72D_0U^2\) and reduced
residue, with \(q/\varphi(q)=3\). The
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on length \(lq\) gives at most \(6l/\log W\)
primes. Normalize by \(G/S\) and sum over the runs.
For the expected number \(E C_{\rm keep}\) of selected
positions over the whole draw this gives
\[
 \Pr(\text{prime kept})\le
 \frac{6G}{\log W}E C_{\rm keep}+2^{-274}+2^{-110}.
\]
Here the expectation is over the ideal draw. The
arithmetic uses \(G<10.289,\ \log2>.6931\). No
pairwise independence is needed. For comparison, two
further conditional bounds allow arbitrary dependence
on all other panels.

| Visible information | Long run exponent | Upper coefficient per selection | Tested fraction | Grid ceiling |
|---|---:|---:|---:|---:|
| Low data and slope | 125717800 | 7.084868e−7 | 1/14 | .497676 |
| Other panels, own prefix and digit, slope | 89770000 | 9.921956e−7 | 1/20 | .487877 |
| Also own wheel unit | 41368600 | 2.153068e−6 | 1/43 | .492416 |

In the second control the variable is the whole
remaining high integer through \(PJ'>2^{96930927}\)
at step \(72V^2\), with wheel selection. In the
third it is \(q_i<J'\) with \(J'>2^{48528008}\)
at step \(72V^2P\), totient ratio \(3G\), no further
wheel conditioning. Both use the generous variation
bound \(2^{7159005}\) in their respective variables.
The remaining short-run errors per rank are below
\(2^{-1918}\) and \(2^{-399}\). All three bounds are
for lists on the specified law. They do not require
one full primality test per retained position.

### Controls and costs

The [replay](prime_norm_window_wheel_targetvariation.py)
checked 10,240 exact wheel and run examples including
28 isolated nonempty contacts with zero integral.
The largest observed difference between continuous
and discrete means was \(1/224\). Parity of the
index changed 279 times in 280 inputs, defeating
the degree-only bound of 56 on a linear bit input.
The direct and reduced spatial loops agreed on 219
and 208 sites including all 57 and 46 prime labels.
On 14,420 allowed comparisons every target-derived
decision matched the separate generation by carries,
wheel units, intercepts and slopes. This included a
rotating half-plane, a piecewise-linear test, the
leading intercept bit and a sibling comparison.
Every prime count was majorized by its finite square
at level 41. Repetitions of a label across these
controls supply no additional independent observations.
The prime-researcher independently checked the
substitution, wheel averaging, panel wraps and
scalar run bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_targetvariation.py
~~~

The replay took .26 CPU and .28 wall seconds on one
M4 thread, peak 25,198,592 bytes. No GPU, cloud or
training. The original wheel through \(2^{25}\) and
conditional common prime supply above \(2^{221461835-27}\)
apply to the old unsqueezed draw. Its setup and guard
charges, 75 reserve days and 4,999,095.757407 projected
seconds for deterministic proof and independent replay
leave 19,682,996.541249 seconds on one T4 with one M4
thread. This negative bound gives no saving on the
[direct .50 estimate](prime_norm_window_queueprice.md)
of about 138,000 years. Next test all panels jointly,
including a global top-ranked list, without losing
a full wheel factor for every extra panel.
