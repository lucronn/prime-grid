# Recovering one ordinary mark across the entire base interval

## Protocol · December 21, 2026

Use \(L=2^{22}\), \(U=2911999968\), \(A=2468413344\),
\(D_{2t}=A+6t+1,\ D_{2t+1}=A+6t+5\). Include all
\(R=147862208\) positions. The ordinary bit on
\(N_i=(2^{48}D_i)^L+1\) is the positive even-odd circle count
modulo two. Use the [complete mean](gfn_theta_full_mean.md)
only for the old M = 6,151,504 surviving products. Assign
no further prime intensity to the remaining positions.
Apply the exact [small-square census](gfn_theta_raw_square.md)
and the extended marginal risk for large prime squares.
Charge the entire event of one false ordinary mark. Separately
price the frozen M-row list using its own square assumption.
These are alternative ways to define the requested aggregate,
with different input geometry.

* For any nonempty support choose a uniform field point in
  32 bits and three independent binary linear forms on the
  geometric sum of the marks. Bound the probability of all
  zero responses. Permit arbitrary numbers and positions
  of extra marks. Check the result both for uniform points
  and after restricting their orders to exceed R. Check
  whether two probes with this bound suffice at .99.
* For a different class of weights use the two low bits as
  a basis index in a binary extension of degree b at least
  four. For each remaining bit choose an independent pair
  of weights from the projective line. Multiply these factors
  and apply one uniform nonzero binary linear form. Predict
  the probability of an odd answer is at least
  \((q/(q+1))^{26}q/(2q-2)\) for \(q=2^b\), with equality on
  some supports. Test b from 4 to 10, independent probes up
  to 32, including finite sampling error. Require at least
  .500087571661 net probability at .99 density with **three**
  b = 7 probes, and compare b = 6. Bound the rank across
  every partition of binary digits of a padded array and
  the cost of describing the weight on subintervals.
* After the first odd answer ask for the same weighting on
  at most one half per split, preserving oddness until a
  single candidate remains. Price unbalanced trees that
  place the extra root probes along the all-zero branch.
  Treat every missed support, false mark and execution
  failure as a loss. Include proof, retries and independent
  replay. Charge 60 seconds for startup, randomness, receipt
  checks and final decoding, and put all remaining work,
  including evaluating weights and generating the data, in
  the per-query allowance. Compare the number of position
  visits to the [individual-bit rule](gfn_theta_sparse_gate.md).
  Report the full evaluator time still needed, with zero
  speed credit in its absence.
* Exhaust all nonempty supports of up to eight positions,
  all field points and all binary projections in the geometric
  test over eight elements. For four basis elements in a field
  of size 16, exhaust all 255 nonempty eight-position supports,
  projective choices and nonzero projections. Include an
  extension to 12 positions and two weighted axes. Check
  every odd bisection path and failures of dropping the mask
  after the first response. Require sharp examples, including
  a support on which a fixed unweighted sum is zero. Verify
  the physical geometric order count by explicit factorization
  of the group order. Check finite-field arithmetic and
  splitting against independent library calculations on small
  actual generalized Fermat inputs with exponents four and
  eight and direct circle enumeration where affordable.
  Time only low-priority local checks, with no new physical
  prime labels, GPU work or cloud use.

### Schedule specification before the numerical runs

For a total of K binary calls the jth root on the all-zero
branch can cover a cyclic interval of length at most
\(\min(R,2^{K-j})\) to leave enough calls for a balanced
descent. Choose its start uniformly, then reindex from zero.
Repeat with independent points and binary projections.
Compare to a dyadic-prefix version which keeps a uniformly
chosen one of the \(2^r\) top prefixes when r bits must be
saved. This latter rule never needs a wrap or an interval
selector inside a padded tensor. Also compare always asking
three full roots with one common point for the geometric
case. Check K from 20 through 36 with at most 32 roots.
Charge at most \(10^{-12}\) for random sampling by bounded
rejection and round the annual fees up. Use \(1.919270195
\cdot10^{-11}\) per unit of exponent weight. Sum the maximum
visits, counting overlap, first on an all-zero path and then
on each possible first success with the largest child path.
For the small cases check every crop start and every singleton
support. The interval version may use a sum of two masks at
a wrap and all visits must be charged.

## Which probability the aggregate needs

Both endpoint logarithms in [the replay](gfn_theta_raw_mask.py)
give 100,000,000 to 100,301,039 digits and 332,192,807 to
333,192,839 bits. The leading plus one cannot alter either
width since the result is odd and greater than one. Every
row satisfies \(N\equiv5\bmod12\). The [base-three order
proof](gfn_rectangle.md#census-and-proof) works at every row
since \(D<2^{48}\), so \(2^{48L}>\sqrt N\). The [ordinary
coefficient](gfn_theta_sparse_gate.md#a-screen-charged-only-on-parity-positives)
is one for every prime. Any false one requires a square
of a prime. For a successful campaign require finding an
ordinary mark, the stated deterministic congruence on its
row and a separate verification.

Let G be the complete-list gross floor, .650847264181342 or
.647153921898836, under the signed independent-column law
with terminal thinning and one conditional mean at 32 bits.
This is the **only** inventory contributing to the lower bound
for existence of a prime. Taking the whole interval imposes
no new lower rate for the other 141,710,704 positions.
For any false ordinary mark charge the union of *all*
squared-prime events. This is conservative even when a marked
prime is present as well.

The [raw census](gfn_theta_raw_square.md#exact-coverage)
finds no square through 32 bits. Above that cutoff assume
\(\Pr(p^2\mid N_D)\le g(D)/(kp)\), where \(p=1+2^{23}k\)
and g is the gcd of the exponents in D. This extra hypothesis
covers excluded products and perfect powers as well as the
previous survivors. Hence the raw risk B is at most
\(147863696\cdot1.919270195\cdot10^{-11}\). For the frozen
list alone use \(6151504\) in place of \(147863696\).
The models need to hold at the same information set. They
do not model a fresh randomization of known outcomes.

For a detector working with probability at least P on
**every** nonempty support, choose its coins after fixing
that entire support. The net discovery and verification floor is
\[
        (G-B)P-.0040042001-10^{-12}.
\]
In particular no independence of genuine and false marks
is assumed. The final term covers generating discrete draws
by at most 64 attempts each, accepting a fraction at least
one half per attempt. Even 32 roots with 30 draws apiece
cost at most \(960/2^{64}\) by coupling to unlimited draws.

## Two families of binary weights

The required response for a binary mask w is
\[
       \bigoplus_i w_i O_i,\qquad
 O_i=[z^{N_i}]\left(\sum_{a>0,\ a\ {\rm odd}}z^{a^2}\right)
                     \left(\sum_{b>0}z^{b^2}\right)^4 .
\]
This uses the sparse ordinary bit. The [earlier pooled-tape
bound](gfn_pooled_bits.md#adaptive-xor-lower-bound) uses fair
random composite bits. Its distributional assumption does
not apply here. The [earlier block decoder](theta_block.md)
relied on an upper count of marks. Bisection here permits
arbitrary extra genuine marks, including adversarial clusters.

**Geometric.** Over \(\mathbb F_{2^{32}}\), evaluate
\(P_S(\beta)=\sum_{i\in S}\beta^i\) for the unknown set S
of marked positions. One binary question uses the weights
\(w_i=\ell(\beta^i)\) for a uniform binary linear map, including
the zero map. For \(S\ne\varnothing\) in a block of n slots,
the polynomial is nonzero of degree at most \(n-1\).
For m independent projections of the same point from a
domain of size Q, detection is at least
\[
             (1-(n-1)/Q)(1-2^{-m}).
\]
For the full raw interval, m = 3 gives .543483682672 /
.540363264557 net floors for uniform field points. Restricting
to multiplicative order above R leaves 4,160,749,568 points
by summing Euler totients over divisors of
\(2^{32}-1=3\cdot5\cdot17\cdot257\cdot65537\) above R.
This gives .542853995332 / .539737166133. Two projections
miss target in both comparisons. The geometric sequence
has binary recurrence order at most 32. A contiguous
subinterval changes only its start and length. On the two
raw progressions the ratio is \(\beta^2\).

**Projective.** For \(q=2^b,\ b\ge4\) pad the mask's domain
with dummy zero entries to a power of two. Use the four
linearly independent values \(1,t,t^2,t^3\) for the low two
bits, where t has degree b. For each of the other bits choose
independently one pair \((1,y),\ y\in\mathbb F_q\), or
\((0,1)\), uniformly among these \(q+1\) possibilities.
Select the indicated entry at each bit, multiply all entries
into the low value, then apply a uniform **nonzero** binary
linear functional. This weight factors over every binary
digit before projection, since the two low factors are
\(t^{i_0}\) and \(t^{2i_1}\). Across any partition of the
digits the weight matrix therefore has binary rank at most b
by bilinearity of \(\ell(xy)\). This bound is on the weights
on the padded cube. The zero extension of the data and any
nonaligned interval restriction have their own cost.

A nonempty four-position block has nonzero basis sum.
At each higher bit any fixed nonzero pair of partial sums
\((u,v)\) has exactly one projective choice yielding zero.
If the full array is nonzero before that contraction, choose
one nonzero pair as witness. That witness suffices to keep
the array nonzero. The final functional preserves a nonzero
vector with probability \(q/(2q-2)\). For n positions the
one-root lower bound is therefore
\[
 s_b(n)=\left(\frac q{q+1}\right)^{\max(0,\lceil\log_2n\rceil-2)}
                              \frac{q}{2q-2}.
\]
A singleton attains equality. Independent entire masks give
\(1-(1-s_b(n))^m\) detection. Sharing the field contractions
between probes would invalidate this amplification.

| b | One full probe | Probes | Total binary calls | Net at .99 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | .110267194 | 14 | 42 | .514785905 |
| 5 | .231897084 | 6 | 34 | .507994889 |
| 6 | .339423166 | 4 | 32 | .517626586 |
| 7 | .411626187 | 3 | 31 | .509074020 |
| 8 | .453573508 | 3 | 31 | .535189683 |

The [independent binary-matrix audit](gfn_theta_mask_audit.md#a-binary-linear-map-for-every-split)
checks both physical dimensions six and seven. Once a reply
is odd, one can restrict a high bit by replacing its pair
with an indicator and absorbing its former selected scalar
into the functional. Skip a known zero child. Eventually the
functional itself can zero unwanted low coordinates on the
four independent basis vectors. This localizes the winner
with at most 28 more queries of the same form. Dropping
the old scalar failed 6,720 times in the independent audit.

## Shortening the all-zero branch

Let K be the maximum number of calls. At the jth root
take \(n_j=\min(R,2^{K-j})\) consecutive positions with
a fresh uniform cyclic start, reindexed from zero. A fixed
marked position belongs with probability \(n_j/R\), giving
a conditional detection floor \((n_j/R)s(n_j)\) for that root.
For geometric weights use \(s(n)=(1-(n-1)/2^{32})/2\)
and a fresh point at each root. Multiplying the conditional
miss bounds is valid even after any number of zero replies,
since the proof works on the same fixed nonempty support
and uses fresh randomness. A wrap may require evaluating
two ordinary intervals. The quoted time is for their sum.

For a version without wrapping use \(d=\lceil\log_2 R\rceil\).
Fix \(r=\max(0,d-K+j)\) top bits uniformly and take the
remaining block. Replace \(n_j/R\) by \(2^{-r}\). Empty
prefixes are allowed. A nonempty block is reindexed with
at most \(K-j\) free bits. Either version can ask for a
smaller child of the current interval and retain the odd
child. The weight on each queried position is always the
original root weight. Reading the smaller child of size c
leaves at most the previous length minus c, so all subsequent
reads together cost at most \(n_j-1\) more visits. Padded
dyadic splits can use the smaller child by actual position
count as well. Prior zero probes are charged in full.

| Population and weights | K | Root probes at most | Visits at most | Net nominal | Net .99 | Slower days/call |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Raw cyclic geometric | 29 | 4 | 416,297,663 | .514578186 | .511622515 | 10.406949 |
| Raw cyclic b = 8 | 29 | 5 | 416,297,663 | .504224377 | .501327718 | 10.406949 |
| Raw cyclic b = 7 | 30 | 3 | 564,159,871 | .504148916 | .501252687 | 10.060051 |
| Raw prefix b = 8 | 30 | 4 | 564,159,871 | .511649610 | .508710630 | 10.060051 |
| Raw prefix b = 7 | 31 | 3 | 591,448,831 | .512015082 | .509074020 | 9.735533 |
| Frozen prefix b = 7 | 25 | 5 | 20,691,615 | .506007848 | .503113174 | 12.072061 |

The numbers are the first passing K in the specified grid,
then the first passing root count. They do not bound more
general policies. Charge 60 seconds for draws and startup
beyond the fixed 5,190,747.013 / 5,481,887.418 seconds for one
proof with eight retries and independent replay. These fees
use the prior two transfer scenarios and \(31557600\) seconds
per year. A 29-answer run has 10.523145 / 10.406949 days
per answer on average for acquisition, all data preparation,
exact evaluation, selection and checking beyond these reserves.
If instead evaluated by visiting every slot of the 29-call
schedule, the slower price is only .06264 seconds per visit.
At the 4,141,643-row individual quota the allowance was
6.295975 seconds per row. The aggregate needs genuine shared
arithmetic. Literal repeated evaluation would increase work.

## Reproduction and remaining obstacle

The field table agrees with FLINT. On all 255 nonempty
eight-position supports the geometric test used 64 masks
and the projective test 255. All 6,400 and 32,640 odd paths
found an actual mark. Discarding the original weights failed
368 and 1,920 times. Over 4,095 nonempty twelve-position
supports the worst projective nonzero loss before projection
was 33 of 289 choices, attained 495 times. All 18,495 small
cyclic coverage checks passed. Direct circle counts matched
the divisor formula on eight fourth powers and three eighth
powers, with three and one actual primes respectively.
Each panel yielded 32 successful geometric paths.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_raw_mask.py
~~~

The first M4 run used .73 CPU / .92 elapsed seconds, peak
72,761,344 bytes. No GPU, cloud or large integer primality
search. The [shared cyclic calculation](gfn_theta_interval_sum.md#a-discrepancy-at-the-requested-coordinate)
shows why short fixed folds cannot supply all these answers.
An exact evaluator remains necessary. No percentage of
campaign time is credited.
