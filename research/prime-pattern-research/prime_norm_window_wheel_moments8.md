# Extra congruences from the vertical coordinate modulo eight

## Protocol · December 20, 2026

On the [inverse reader](prime_norm_window_wheel_rowinverse.md)
keep the five original spatial coordinates and the rank.
Compare ordinary binomial square parity to imposing every
affine congruence on the unrestricted local conic through
the dyadic precision \(R^2\). The horizontal displacement
is an even multiple of the vertical displacement modulo
\(U\). In the two transformed coordinates the high powers
through four of the vertical displacement should be
linear functions of the five lifted entries at fixed
energy. Test the falling factorials of orders two,
three and four at two. Predict a factor 32 beyond the
original row and attempt a proof of maximality.

* Verify the projected residue index at all eight target
  carries, including nonunit components and both choices
  of odd square. Require no missing true monomials. Test
  a wrong sign in the fourth moment, omitting one
  condition, and a carry change without rebuilding the
  rows. Compare to both parity conditions on the squares.
  Check the determinant and the per-row shift as well
  as integrality of the inverse tuples. Derive the
  conditional expected count, paying for conditioning
  on the carry and for wheel discrepancies. Include a
  control using the worst ordinary dimensions.
* On all \(U=16,32,\ z_0=0,3,7,11,\ J=7,11,\ R=4\)
  take the earlier radii and five ranks. Compare the
  result to all direct signed positions and the full
  original relaxation, including aliases, negative
  coordinates and planted rank-zero sites. Exhaust the
  power-coordinate residue law separately and check that
  the linear hull is strictly larger than the true set.
  Enforce one cumulative cap on the streamed translates
  across panels and words, with the product precharged
  before inversion. Test exact budget, one short and zero.
  Abort invalidates all earlier partial output.
* Retain the [paired eight geometries](prime_norm_window_wheel_slopepilot.md)
  at 17 panels and 471,080 ranks. For sharing the carry,
  use the planted panel's digit modulo eight on the
  whole batch, drawing distinct remaining digits in
  that class using Random(318). Regenerate their wheel
  offsets. Replace the planted panel by a random one
  for the ordinary companion. Rotate the three methods,
  reverse the batch order, time all setup and check
  all true sites and parity against the unfiltered
  inverse. Seek a CPU saving and report regressions.
  Keep the application in the scaled regime with the
  same signed-coordinate bounds.
* At \(b=11073090,11073091,11073092\) use the exact
  bitset chord with one shared slope and the prior proof
  and reserve charges. Test 17 through 32 panels up to
  524,287 ranks and work risks \(2^{-9}\) to \(2^{-3}\).
  Seek the smallest panel count with a sufficient cap of
  one tuple per word on average across the whole batch
  at \(b=11073091\) and a .50 net floor. Check adjacent
  settings, service room and setup tradeoffs. Use a
  single low-priority M4 thread, aim under two CPU seconds.
  No large labels, accelerator, fitting or cloud.

### Extension after the first comparison

The 32-fold local index held, but preparing ten rows
cost 3.99 times the plain reader on ordinary inputs
and 3.43 times on planted ones. Compress the local
mod-eight generators and the six diagonal rows by
Hermite normal form at the small modulus before any
large coefficient scaling. Pass six local rows and
one original energy row to the same reduction. Check
the transformed offsets and determinant. Share the
original coefficient calculation with the local rules.
Repeat the same scaled and dense cases. Require the
same relaxed answers, all negative controls, and test
if the new setup cost stays below 2× plain. Keep the
first timings even if this follow-up succeeds.

### Matched batch sensitivity after compression

At fixed geometry the compressed version cost 17.67%
more on ordinary and 15.54% more on planted batches
than plain. Test the modeled exchange of two old
preparations for one new one. Fix \(V\) independently
at \(2^{105},2^{145},2^{185},2^{225}\), use rank counts
476,494 and 491,714, and choose old \(b=7,11,15,19\),
new \(b+1\). For each of two unseen word fractions
\(2/13,5/17\) compare one new coarse word to the
two old words that reduce to it, with the new panel
count 20 and the old 17. Choose a common physical
origin and one shared slope per geometry, use digit
offsets divisible by eight in both grids and compare
the same first 17 panels. Use Python Random(1318)
and repeat in reverse order. Count every setup and
offset. Check complete sites by signed coordinates
across the two decompositions in the common rank
prefix outside timed code. Exercise an extra planted
target in each geometry. Use the actual physical
change in exponent difference \(n-10b\), namely
28 and 18. No throughput extrapolation.

## Result

Three extra congruences cut the unrestricted local affine
space by **exactly 32** after the original energy row.
This exhausts the affine congruence information in the
dyadic conic at a fixed energy residue. The new bound
permits \(b=11073091\), halving the number of preparations
again to \(U=2^{99657844}\). With 20 panels of 491,714
ranks the conditional discovery floor is .500000198216
after charging a \(1/16\) work loss. The new reader cost
more per preparation. Replacing two old words by one new
word saved **37.36% on ordinary miniature batches** and
**32.06% on planted ones** in the pooled comparison.

### A degree-four curve in the five spatial entries

Use the [same-band coordinates](prime_norm_window_wheel_sameband.md)
and write the spatial basis as \((p,q),(s,t)\). Put
\[
 u=((4o_x+1)p+(18o_z-2)q)/U,\qquad
 v=((4o_x+1)s+(18o_z-2)t)/U.
\]
The linear and vertical coordinates \(W=uX+vY,\ L=qX+tY\)
have determinant \(ut-vq=4o_x+1\), an odd number.
The homogeneous lattice has horizontal coordinate equal
to an even multiple \(\lambda\) of the vertical coordinate
modulo \(U\). Since \(R^2\mid U\), the quadratic part is
\(\kappa L^2\bmod R^2\) with
\(\kappa=2\lambda^2+9\equiv1\bmod8\).
The rank coefficient vanishes here.

Let \(S,T,Z\) be the linear images of the three
independent square and product entries corresponding
to \(L^2,LW,W^2\), respectively. The induced change on
these three entries has determinant a signed cube of the
two-coordinate determinant and is invertible at two.
Write \(h\) for the target modulo eight after subtracting
the energy constant. It is common to all panels because
\(8\mid R^2\) and \(8U^2\mid M\). Then \(W=h-S\bmod8\).
For an actual site define
\[
 P_3=hL-T,\qquad P_4=Z-h^2+2hS.
\]
These linear expressions with a constant are \(L^3,L^4\)
modulo eight. The following equations therefore hold by
divisibility of falling factorials. The middle one uses
the product of two consecutive integers times \(L\).
\[
 S-L=0\bmod2,\qquad P_3-S=0\bmod2,\qquad
 P_4-6P_3+11S-6L=0\bmod8 .
\]
In the code the odd vertical component is normalized
to one modulo eight. An odd square is one there, so
the mixed coefficient divided by two recovers the
other component modulo eight. Only the three low bits
of the linear coefficients are used for these products.

### Exact index and a limit on this approach

After the original equation, for fixed \(h\) the
variables \(L,S,P_3,P_4\) are free modulo eight before
adding these tests. Successively solving for \(S,P_3,P_4\)
gives index \(2\cdot2\cdot8=32\). This is larger than
the index four from \(X^2=X,Y^2=Y\bmod2\) alone.

For any fixed target modulo \(2^j\), \(3\le j\le2b\),
use the original vertical coordinate and odd \(\kappa\).
Replace \(P_3,P_4\) by
\((hL-T)/\kappa,(Z-h^2+2h\kappa S)/\kappa^2\).
These are invertible affine changes after eliminating
\(W\). The actual curve then has entries \(L,L^2,L^3,L^4\).
Passing to the falling factorial coordinates is a
unit triangular transformation. The curve contains
zero in these coordinates. Taking \(L=1,2,3,4\) gives
a unit triangular binomial matrix times the diagonal
\(1!,2!,3!,4!\). Every other integer \(L\) gives an
integer linear combination of those generators. Thus
the affine span has index \(2^{0+1+1+3}=32\) at every
such precision. This argument concerns a single affine
hull of the unrestricted local curve. A union of pieces,
real bounds or nonlinear tests can use more information.

There is likewise no new affine condition at an individual
wheel prime. The target is a unit and the transformed
conic is \(x^2+2z^2=N\). It has
\(p-\left(\frac{-2}{p}\right)\ge6\) affine points for
\(p\ge5\), including six when \(p=5\). This count
follows from the split product or the nonsplit field
norm. A second quadratic vanishing at every point must
be a multiple of the smooth conic by the degree-four
intersection bound. Rank is free. The wheel is squarefree.

### Exact inversion with offsets

Write \(a\) for the original coefficient row including
rank, \(m=R^2PJ\), and \(C_jv=e_j\bmod d_j\) for the
three extra rows. Here \(v\) denotes the six-entry tuple.
Form the lattice with generators \(a,(m/d_j)C_j\) and
the rows of \(mI\), retaining the transformed target
offsets \((m/d_j)e_j\). With fixed coefficients each
choice of residues modulo \(m,2,2,8\) has a preimage.
The triangular argument handles the part modulo eight.
An odd coefficient of the original row lifts the first
value through \(R^2\), and primitivity handles the
odd part by CRT. Thus the simultaneous homogeneous
kernel \(K\) has index \(32m\).

After removing the weights, check the full basis
\(|\det B|=m^5/32\). Indeed the map from the original
row and the three extra generators modulo \(mI\) has
order \(32m\) by surjectivity. Now \(BK\subset m\mathbb Z^6\)
and the two covolumes both equal \(m^6\). They coincide.
Every tuple of translated row targets has one integral
preimage in the required affine coset and \(mB^{-1}\)
remains integral. In particular the fourth offset
includes \(h^2\). Test exact signed bounds, energy,
all three monomial identities and rank parity as before.

The [implementation](prime_norm_window_wheel_emptybox.py)
first takes a Hermite normal form of the rows
\((8/d_j)C_j\) and \(8I\), checking the change of basis.
Scale its six nonzero rows by \(m/8\), append the energy
row and use the same cardinality weights and verified
reduction. Compose both transformations on the offsets.
This avoids reducing all ten long rows together.

### Paying for the common carry

The [inverse volume proof](prime_norm_window_wheel_rowinverse.md)
still bounds the number of integer points in the inverse
parallelepiped by \(2048\prod w_j\) before imposing the
cosets. Both the absolute row product and the determinant
change by the same factor. The gain comes from the
density of the required integer preimages.

Fix the geometry, slope and \(h\), leaving the remaining
target uniform on allowed wheel translates in this
residue class before the usual finite-seed charges.
The maximum probability for a given allowed target
is now \(8P/(m\varphi(P))\). Translate each of the
five spatial entries independently by 0 through 7 in
the counting proof. Of the \(8^5\) combinations, exactly
\(8^5/(8\cdot32)=128\) put a fixed integer point in
the required low class, including the energy condition.
The rank coefficient vanishes modulo eight. Add eight
times the two long shifts of the
[wheel discrepancy argument](prime_norm_window_wheel_rowinverse.md).
The added shifts preserve the low class and eight is
a unit on the wheel. Thus, before dividing by the
target supply, the averaged admissibility is at most
\[
 \frac1{256}\left(\frac{\varphi(P)}P+
                    2^{1+\omega(P)-25000000}\right).
\]
The eightfold probability cost cancels the single
fixed energy residue. The remaining saving is 32.

With all spans at least 166 the enlargement cost is
below \((1+7/167+2^{-60})^6<1.28\). For \(H_2\ge2^{100}\)
it is at most \((1+7/2^{100}+256\cdot2^{25000000}/R^3)^6\).
By the [slope census](prime_norm_window_wheel_emptybox.md)
the exceptional fraction is at most
\(450\cdot2^{200}/R^3\). Use the 1.28 bound there.
The previous combined \(1+2^{-40}\) correction suffices
after averaging. All these shifts are proof devices.
The separate thin branch still solves the original
univariate quadratics.

### Calendar and cap

The number of combinations \(C\), including those later
failing the energy, box or product checks, now obeys
\[
 E C <
 U\frac{1+2^{-40}}{1-2^{-40}}
 \frac{2048}{32}(.000017188316)\,gH\,2^{10b-n}.
\]
Use the [bitset chord](prime_norm_window_wheel_slopebatch.md)
and the actual \(gH\), superseding the old \(2^{23}\)
position restriction. The search uses \(17\le g\le32\),
\(H\le524287,\ (g+1)Hp_*\le2\), and work losses
\(2^{-d}\) for \(3\le d\le9\). For each \(g,d\) the
first passing rank minimizes the work bound. The
convexity condition includes the entire stated rank
range through the chosen 20 panels. The table uses
the first panel count with cap below \(U\), then the
fewest ranks there. The last row is the smallest
cap available on the grid at that exponent.

| \(b\) | Panels | Ranks | \(d\) | Mean bound / \(U\) | Cap / \(U\) |
|---:|---:|---:|---:|---:|---:|
| 11073090 | 17 | 476494 | 9 | .00003320 | .016997 |
| 11073091 | 20 | 491714 | 4 | .041269 | .660292 |
| 11073092 | 32 | 305512 | 3 | 42.009895 | 336.079156 |

At \(b=11073091\) the best smaller panel count gives
a cap ratio above 1.161. The chosen plan passes even
using the 1.28 enlargement, at .845174. The first crossing
goes from .499999847310 to .500000198216. Here
\(\mu_*=.0659097322782,\ \rho=.702563791934\), and
gross success is .564502237822. Charge \(1/16\) for
the work cap, .002002 execution loss, the \(2^{-32}\)
reserve, seed, collision, prefix, Hamming, guard and
false-mark losses as in the single-slope model. All
nonzero rank gaps are still units modulo \(J\). The
100-million-digit supply per rank, conditional on
Dirichlet GRH, exceeds \(2^{221461835-27}\) across
the unconditioned starts. The shared wheel through
\(2^{25}\) has no further strikes. The threshold
depends on timely complete execution.

At 9,834,280 positions the tape takes 298,477,964 bytes
and the arrays 1,229,300 bytes. The original one-T4
and one-concurrent-M4 model with setup, scan, transfer,
75 reserve days and 4,999,095.757407 seconds for guarded
proof plus independent replay leaves 19,682,996.541249
seconds or 2.001468 per position. With the notation of
the [inverse service bound](prime_norm_window_wheel_rowinverse.md)
the required budget is
\[
 U\left(C_s+C_r+20C_p+.661(C_i+C_t)+
 3\cdot1024^2\cdot195\cdot9834280 R^{-3}C_e\right).
\]
Include local normal form, product verification and
any repair in \(C_r\). The [cumulative cap](prime_norm_window_wheel_rowinverse.py)
checks the first surviving basis and reserves the
whole product of interval counts before inversion.
An overrun discards the incomplete batch. On production
inputs stream parity with no witness collection.

Compared with the preceding 17-panel inverse plan, the
preparation count halves, panel checks fall 41.18%,
and the unrounded maximum number of combinations drops
39.30%. The positions rise 21.40%, and fixed costs rise
58,176.11 seconds. The reduced preparations have different
prices. With \(U=2^{99657844}\), even one nanosecond per
preparation would exceed \(2^{99657789}\) years.

### Controls and CPU results

For each of eight carries the unrestricted mod-eight
control had 1,024 possibilities without the last condition,
128 with it and eight actual power vectors. A wrong sign
failed 16 true power vectors over all carries. In 32
tiny boxes, 26 used the first square as odd pivot.
Changing the carry by one lost all 35 actual sites.
The original, parity-only and full readers considered
13,070, 2,082 and 224 translated combinations respectively,
returning 238, 71 and 44 clipped linear solutions.
Every reader retained all 35 true sites. A cumulative
budget of 224 completed. Budgets 223 and zero discarded
the batch. The earlier reader regression reproduced
114 linear answers, four sites and 16,889 translates.

At the same geometry and 17 panels the initial ten-row
method cost 18.583 ms on ordinary and 20.067 ms on
planted cases versus 4.652 and 5.848 ms for plain
inversion. Hermite compression and sharing the original
coefficients cut those totals to 5.415 and 7.154 ms,
still 17.67% and 15.54% above the paired plain control.
A repeat gave 5.281 and 6.806 ms against 4.655 and
5.859 ms. The added conditions cost time per setup.

For the exchange test, ease of a single setup is only
one part of the cost. Each new low word replaces both
old words that reduce to it. The corresponding 20
panels cover the first 17 at the same physical labels
and add three panels and extra ranks. The controls use
the same wheel at five and the actual change in the
exponent gap, while the widths remain small. All eight
planted sites in the common prefix had identical signed
coordinates. The ordinary inputs yielded no sites.
Each entry below sums both visit orders.

| Cases | Two old words ms | One new word ms | CPU saved |
|---|---:|---:|---:|
| Ordinary | 8.629 | 5.405 | 37.36% |
| Planted | 10.164 | 6.881 | 32.30% |
| Ordinary regression | 8.714 | 5.458 | 37.37% |
| Planted regression | 10.118 | 6.899 | 31.81% |

Pooled ratios are 1.597× and 1.472×. The regression
checks the certificate before the cap and reduces the
two linear coefficients modulo eight before multiplying.
The [replay](prime_norm_window_wheel_moments8.py)
holds supplied panel inputs fixed. Costs include every
geometry, local condition, offset, row test, inverse,
translated tuple and sparse parity update. Independent
site reconstruction is outside the timing interval.
These repeated inputs do not supply a production timing
distribution or any prime-yield measurements.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_moments8.py
~~~

Three development runs used 1.85 CPU seconds. The
targeted final regression added .64, giving 2.49 CPU
and 2.86 wall seconds total, peak RSS 64,077,824 bytes
on M4. Independent prime-researcher review checked
the affine index, maximality, wheel cancellation,
and the 75-digit crossing and prices. Its price check
used .03 CPU and .04 wall seconds, peak 16,728,064
bytes. No GPU, cloud or training.

The local affine proof suggests testing a union of
pieces of the vertical curve next. Price the number
of pieces and separate reductions against the extra
precision before running a numerical search.
