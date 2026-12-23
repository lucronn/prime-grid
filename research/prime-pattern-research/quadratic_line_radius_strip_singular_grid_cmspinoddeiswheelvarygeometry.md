# A different slope mask at every position after reading both ends of the row

## Test and scope · 2026-12-19

The [joint supply calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md)
allows the current sign, low dyadic residues, and the entire
odd wheel, with a single mask per row. Try a different choice
of children at **each actual slot**, using the geometric
slice, exact clipping status, ordinal, normalized height,
all current signed addresses and all their norm prefixes.
Allow the current mask to see a high prefix and low residues
simultaneously. Charge every retained prime as a success,
granting free inference, testing, decoding and proof.
Ask whether selecting one child per parent could then reach
one half on the [172-draw plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).

Use a two-dimensional partition by the normalized norm and
the quotient of signed address by height. Sum a uniform
prime-count upper over the cells with the actual mask on
each. Bound exceptional cells by intersections of the
curved geometric cuts with this mesh. Use the same conditional
analytic assumptions as the joint calculation. Retain the
full coefficient cost as an independent issue.

For an exact finite control reconstruct every nonempty
slot of the [clipped signed grids](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment.md)
by starting from its norm and signed slope \(t/h\) only.
Independently enumerate the admissible \((h,t)\) in the box.
Compare real branch, geometric slice, first address, slot
number, clipping and all prefixes. Include small coordinates
on mesh boundaries. Compare a uniform angular coordinate to
the rational quotient partition using the exact derivative.
Check the norm-one residue orbits and sign choice up to
modulus 256. Deliberately use the wrong conjugate or discard
the slot offset. Recompute the finite mass constants, including
the semiprime margin in the [angular argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md).
Reject an exact identity on any discrepancy. These are
finite controls on the geometry and arithmetic. The analytic
hypotheses require separate review.

## Result under the specified GRH hypotheses

At each width, count all retained positions over all possible
starts, with multiplicity. Give each position weight
\(1/\log N\) and attach an independent uniform paired slope
at period \(P\). Compare this distribution with the actual
uniform distribution on the **prime** positions, using each
prime's true slope. For the observations below their total
variation distance is less than **\(2^{-47}\)**. In particular
a different choice of one child per parent on every slot
still has success probability below **.408** across all 172
draws. A second consequence for arbitrary rankings in this
observation class is that half odds require selecting over
**four million positions in expectation**, even with free
inference. Both results assume the [joint supply hypotheses](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md),
including GRH for the specified unitary Hecke characters
and finite ray fields. These assumptions go beyond the
Dirichlet GRH used to price the ordinary unweighted plan.

### Observations and definitions

Use \(K=166490646,\ d=111490646,\ D=2^d,\ T=2^K\),
odd wheel \(M\) at \(w=23\), density \(\delta>.127\),
row width \(n\), \(T/4<T'<T,\ X=T'^2/2,\ Y=2^{-128}X\).
The centered representative is \(N=h^2-2t^2\),
\(h>0,\ |2t|<h,\ t=1\bmod4,\ h=\pm1\bmod8\).
The congruences are \(N=D-1\bmod2D,\ N=1\bmod3\)
and \((N,M)=1\). The position with address \(t\) is
retained when \(Y\le N<X\). Use the [actual strips](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
with 4,096 slices, steps \(S_i\), two signs and all
registered widths. Let \(Q\ge8\) and \(P\ge4\) be dyadic.
The paired imaginary slope is \(r/z\bmod P\) up to sign
in the unique positive representation \(N=r^2+6z^2\) at
a prime.

The selector can observe the following data jointly.

* The row width, slice, real sign, position number, the
  exact retained interval and which side of each clip
  inequality every slot occupies.
* The current \((h,t)\bmod Q\) and, optionally, all odd
  residues modulo \(3M\). These residues are shared by
  the row since \(3MQ\mid S_i\). Write \(R=4\delta M^2\)
  for the number of odd residue pairs when revealed, or
  \(R=1\) when omitted.
* The first \(B\ge0\) binary fractional bits, with integer
  part by floor, of \(h/T'\), of **every** signed slot
  address divided by \(T'\), and of **every** slot norm
  divided by \(X\), even outside the clip. Include any
  deterministic function of these data, with any training
  or external randomization independent of the present draw.

Use fixed resolutions per width with
\[
                 2B+\log_2(PQR)\le54999200 .                 \tag{1}
\]
One can choose a smaller resolution as a function of the
observations. The comparison permits checking membership in
any chosen paired-slope subset. The actual slope is a latent
label until supplied or computed. The observables themselves
are available before testing. For example with the full odd
wheel and \(P=4,\ Q=2^{20000000}\), \(B=11000000\) fits
(1), since \(\log_2 R<12339518\). A longer or exact
unrestricted input can carry information outside this theorem.

### Uniform prime count on a small rectangle

Let \(g=3+2\sqrt2>1,\ \lambda=\log g\), and put
\[
 u=N/X,\qquad v=t/h,\qquad
 x=\frac{1}{2\lambda}\log\frac{1+\sqrt2 v}{1-\sqrt2 v}.
\]
The physical rectangle is
\(2^{-128}\le u<1,\ -1/2<v<1/2\). In the angular
coordinate \(x\), its second interval also has length one.
We have \(1/2<dx/dv=\sqrt2/(\lambda(1-2v^2))<2\) and
\[
 h=\sqrt{Xu}\cosh(\lambda x),\qquad
 t=\sqrt{Xu/2}\sinh(\lambda x),\qquad
 dh\,dt=\frac{X\lambda}{2\sqrt2}\,du\,dx.                   \tag{2}
\]

Partition each of the \(u,v\) intervals into \(A=2^{B+180}\)
equal pieces. For a rectangle \(I\times J\), put
\(b=|x(J)|\in[1/(2A),2/A]\). Prescribe the oriented
dyadic class \(\xi\), the observed odd class if present,
and one paired slope. The prime count has relative error
below \(2^{-52}\) against
\[
                 \frac{4Xb}{DPQR}\int_I\frac{du}{\log(Xu)} .
                                                                  \tag{3}
\]
Here arbitrary endpoint conventions can use the same
upper and lower estimates. The widths of the angular
windows in this statement can be much smaller than in the
[original joint calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md). We detail
the changes to its explicit formula.

Use the angular upper and lower convolutions of relative
width \(2^{-60}\) on the extended residue circle of length
\(L'\le QR/2\). Translation to either endpoint changes only
the Fourier phases. At frequency \(k\ne0\) the absolute
coefficients are at most
\(\min(1/|k|,L'2^{60}/(bk^2))\). The logarithm of
\(L'2^{60}/b\) is below \(2^{27}\) by (1), so the earlier
bound \(2^{65}\) on their sum weighted by
\(W_k=2^{34}+\log(3+|k|)\) still holds.

Take radial ramps of relative width \(\epsilon=2^{-B-260}\)
at the endpoints \(Z\) of \(XI\). To avoid a large power
loss, use both integral formulas for the ramp transform
on \(\sigma=1/4,1/2\). With \(s=\sigma+i y,\ m=1+|y|\),
\[
 R_Z(s)=\frac1{c-a}\int_a^c\frac{z^s}{s}\,dz,\qquad
 |R_Z(s)|\le128 Z^\sigma
         \min(1/m,1/(\epsilon m^2)).
\]
The second estimate follows by integrating the power once,
as in the earlier proof. Group zeros into unit bins using
the \(2^{10}W_k(y)\) Poisson-kernel bound there, and use
\(2^{15}W_k(y)\) for the vertical logarithmic derivative.
Both sums after taking out \(Z^\sigma\) use
\[
 \sum_{m\ge1}(W_k+\log(m+3))
       \min(1/m,1/(\epsilon m^2))
 \le16(W_k+\log(4/\epsilon))\log(4/\epsilon),
\]
by splitting at \(1/\epsilon\) and integral comparison.
Since \(\log(4/\epsilon)<2^{25}\), the earlier bound
\(2^{27}W_k\sqrt Z/\epsilon\) may be replaced by
\(2^{60}W_k\sqrt Z\). For example, in each signed unit
bin the zero count is bounded by \(2^{12}\) times the
upper value of \(W_k(y)\). Allow the factor 128, both
signs, the factor 16 in the sum and the vertical term
with \(2^{15}\). The deletions of higher powers and
ramified primes fit the remaining slack. The same argument
at zero frequency covers the nontrivial odd characters.
The trivial term uses the same partial summation of the
finite-field Chebotarev estimate with shorter endpoints.

Thus \(2^{160}\sqrt X\) still bounds the total absolute
arithmetic error in log-weighted mass per cell and class.
The main term before dividing by the logarithm is at least
\(X/(A^2DPQR)\). The relative cost is below \(2^{-277}\)
by (1) and \(\sqrt X>2^{K-5/2}\).
The two radial endpoint changes cost at most \(4A\epsilon\),
and the angular smoothing costs at most \(2^{-60}\) in
relative width. Across one radial piece the variation of
\(\log(Xu)\) divided by \(\log Y\) is below \(2^{-78}\)
since \(\Delta u/u\le2^{128}/A\) and \(\log Y>2^{27}\).
Dividing by the extreme logarithms proves (3).

### Reading the high bits and the entire clip

For any fixed width each continuous point first determines
its slice and real sign. Within them the strip index is
fixed by cutting \(t/T'\) at the strip endpoints. If the
current index is \(j\), every other slot uses
\(t/T'+a\), with \(a=(k-j)S_i/T'\). Per slice there are
fewer than \(2^{19}\) possible differences \(k-j\).

Use \(H=h/T'\) and \(V=t/T'\) only in this paragraph.
All required cuts have the forms \(H=c,\ V=c,\)
\(H=\pm2(V+a)\), or
\(2H^2-4(V+a)^2=c\). The last includes both norm
endpoints and every normalized dyadic cut, including
negative norms. The entire original strip lies in
\(|V|\le1/2,\ 0<H\le1\), so \(-1\le2H^2-4(V+a)^2\le2\)
at the queried slots. Fewer than \(2^{B+40}\) curves
suffice, allowing \(2^{12}\) slices, \(2^{19}\) shifts,
both signs, the dyadic bins, slice and strip boundaries
and all clip decisions.

Each curve splits into at most a constant number of
monotone pieces in \(u,v\). In particular on the last
curve, \(u=c+8aV+4a^2\) and
\(v=V/\sqrt{c/2+2(V+a)^2}\). Its derivative has the sign
of \(c/2+2a(V+a)\) wherever the denominator is positive.
Each branch has at most one such change. On the center
lines \(u\) is quadratic in \(V\) and \(v\) is fractional
linear. Constant coordinate cuts are simpler. A monotone
piece crosses at most \(8A\) closed grid rectangles, even
allowing ties along a mesh line. Charging \(64A\) cells
per curve is enough. Consequently cells touching any cut
have total normalized \(du\,dx\) area below \(2^{-130}\).
This charges the whole cell even for a single ambiguous
boundary point. Off these cells, the full real observation
is constant. Using (3) on all cells, including the bad
ones with all slopes, the prime observable law agrees to
within \(2^{-49}\) in total variation with the continuous
law proportional to \(du\,dx/\log(Xu)\) and independent
uniform low classes and slope. There is no multiplication
of the relative error by the number of classes under
this positive sum.

### Sampling the actual retained candidates

Merely comparing primes between equal-area cells would
leave the distribution of the candidate sampler open.
Fix an admissible \(\xi=(h,t)\bmod Q\) and all odd
residues, also when those residues will be hidden. Exactly
one lift of the height to \(2Q\) gives this \(t\bmod Q\).
Indeed \(h\mapsto h+Q\) changes the square by \(2Q\bmod4Q\),
as does the change in \(2t^2\) for \(t\mapsto t+Q/2\).
There is one oriented root for \(t\bmod D/2\) at the full
height from \(N=D-1\bmod2D\). Therefore the possible
heights form a progression of step \(6MQ\), and at each
such height the signed addresses form a progression of
step \(3MD/2\). These give equal area
\(9M^2 QD\) per point for every fixed class.

In the continuous plane round the height down to its
progression and then the address down to the progression
at that height. This tiles the plane by equal-area rectangles.
Both normalized coordinate changes are smaller than
\(2^{-48000000}\) since \(T'>T/4\) and
\(M<2^{6169758}\). The outer domain and every observation
cut also have bounded-length monotone pieces in \(H,V\).
A width-\(\eta\) neighborhood of a monotone piece in this
bounded box has area at most \(64\eta\), by covering with
squares of side \(\eta\) and counting crossed grid lines.
Even after charging all the cuts above, rounding changes
only a fraction below \(2^{-20000000}\) of the area.
An equal bound with ample slack covers the relative change
of \(1/\log N\) inside a tile, since \(u\ge2^{-128}\).
Every retained integer point is at a unique start and
index by strip division. This proves the same continuous
comparison for the weighted actual sampler by (2), and
hence the advertised \(2^{-47}\) bound by the triangle
inequality.

### Consequence for predictions and total work

For any predictor using the listed observations, put \(r\)
equal to the fraction of unweighted retained positions it
selects. If the predictor returns a subset of possible
slopes, take the average selected fraction over those
positions. Then its recall on true prime positions is
at most
\[
     \frac{\log X}{\log Y} r+2^{-47}
           <(1+3.85\cdot10^{-7})r+2^{-47}.                  \tag{4}
\]
This is an additive bound, including for extremely rare
events. For a per-slot slope cap \(f\), the stronger direct
bound \(f+2^{-47}\) follows before removing the logarithmic
weights. Thus the hit probability on a fresh draw is at
most \((f+2^{-47})U_n\) using the [per-width price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
For masks chosen using earlier draws, apply this upper
conditionally at each fresh draw. With the same \(f\) at
every slot, the discovery upper is
\(1-\exp(-(f+2^{-35})\,1.04\cdot140/139)\), using slack
for errors. This is below .408 for \(f=.5\), below .50
for \(f=.66\). There is no charge for testing or proof
in these upper bounds.

For candidate ranking the number of retained positions
across all starts of one width is, up to relative error
below \(2^{-100}\),
\[
 \frac{(Q/2)\,4\delta M^2}{9M^2 QD}
             \frac{\lambda(X-Y)}{2\sqrt2}
        =\frac{\delta\lambda(X-Y)}{9\sqrt2D}.
\]
The numerator of the prime fraction is at most
\((1+2^{-51})(X-Y)/(2D\log Y)\) by summing (3).
Their ratio, even multiplied by \(\log X/\log Y\), is
below \(1.24\cdot10^{-7}\), using
\(\delta>.127,\ \lambda>1.76\) and
\(\log Y>(2K-133)\cdot .6931\).

Allow ranking across **all** preassigned rows using the
observed features. Condition on all draws except the
current one, so each decision on the current row is a
function of its permitted data. The sum of selected
prime counts controls the probability of a hit. With
\(Z\) the number of selected positions, counted with
multiplicity across draws, (4) gives
\[
 \Pr(\text{at least one prime selected})
  \ \le\ 1.24\cdot10^{-7}\,\mathbb E Z+2^{-46},             \tag{5}
\]
where the additive error uses \(\sum U_n<1.04\).
Even a shortlist of ten positions has upper probability
below \(1.25\cdot10^{-6}\). Reaching half requires
more than 4,032,258 selected positions in expectation.
This applies to a shortlist determined by the specified
features. New information from a full test, additional
sieves, or a shared evaluation of parity on millions of
positions requires separate costing. The search plan can
still benefit from such computations.

## Finite checks and audit

A second researcher checked the Mellin, geometry and tiling
arguments. A separate review checked the underlying joint
character projection, the sign convention, the zero mode
and the extension to the wheel. The
[integer and rational replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.py)
reconstructed all 312 retained positions, including 153
negative addresses. Ignoring the index changed 156 first
addresses. The 936 prefix checks included 312 sets with
a tie. All 22,260 corner comparisons across 60 translated
norm graphs at the small nonnegative cuts satisfied the
two monotonicity checks. The sign orbits had 252 distinct
residues and the wrong conjugation lost all 252. All 104
dyadic classes and 50,752 CRT progression tests agreed.
The exact widths have \(\sum n_i^2=412827083188\).
The conservative constants gave 1.033550 and 1.022514
as upper and lower first-moment coefficients, .982757
for the reduced pair debit and .0002329330 for the
six-bit-index lower on any false position. These checks
leave the prime-count estimates conditional.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.py
~~~

Apple M4, Python 3.14.6. The initial and extended runs used
.26 and .31 CPU seconds, .28 and .33 wall seconds and
37,060,608 bytes peak RSS. No large search or training.
