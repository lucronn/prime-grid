# Cyclic blocks of consecutive survivors

## Protocol · December 20, 2026

On the [two-offset rectangles](prime_norm_window_wheel_twooffsets.md)
keep \(g=16,\ \ell=2^{19},\ Y=2^{25},\ z=2^{36}\) and
the [174-reply partition](prime_norm_window_wheel_parityblocks.md).
Keep the raw survivors in order, append dummies to reach at
least \(M\), choose one uniform cyclic start and take \(K\)
consecutive slots. Test whether every parity can be obtained
by at most two ordinary raw intervals, without introducing
interior masks. Attempt to retain 5.320855180 s per addressed
slot including seam handling, at a conditional net floor of .5
with the existing proof, independent replay and all setup.
Reject price parity on any shortfall. Separately compare
with shuffling at identical constants and padding.

* Use one anchored prime for the first moment and **two** for
  the live count on a directed arc. Refine the second prime's
  progression over at most 128 sieve primes. Bound the sum
  of pair inclusion probabilities by integrating a decreasing
  square-root majorant. Include both directions, the dummy
  seam, \(K-1\), and each individual block's cancellation.
* Compare the old survival endpoints and a narrower interval
  from the wheel product at \(Y\) and the GRH prime-count
  error at \(z\). Freeze \(M=364989\), then also test
  \(M=\lceil\ell s_+ + j\sqrt v\rceil,\ -4\le j\le4\),
  using the upper one-anchor variance \(v\). Search
  \(220000\le K\le235000\) by monotone bisection.
  Recalculate shuffled controls at both endpoints on
  the same grid. Credit only the change in randomness,
  charge one extra reply per panel and keep the full
  rank-index price. Also price a raw-width service.
* Check exact CRT periods for two conditioned ranks on
  small fields, deliberately use the single-anchor law,
  compare the integral with explicit finite sums and
  test the moment inequality on small distributions.
  Enumerate small masks, orientations, padding, wraps,
  blank and odd descents. Require counterexamples to a
  one-orientation charge and to freely ignoring raw repeated
  factors. Count actual positive representations on two
  disjoint toy label ranges. Reject a bound on any violation.
  Keep the replay below about two CPU seconds on one
  low-priority local thread. Use symbolic production sizes
  and deterministic controls with no fitting or cloud work.

### Refinement after the first replay

The first replay with the sharper product interval yielded
\(K=225888\) for rotations and 225899 for shuffling at their
respective best pads. Their denominators were bounded by
\(M^{-1}\) and \(1/(M(M-1))\). Those bounds have different
sensitivity to the choice of pad. Apply Taylor's theorem
about the conditional mean of the full live count to **both**
denominators, retaining the arc covariance. Repeat on all
the same cells and also \(M=235000\), the lowest pad allowing
the entire cap search. Compare at common \(M=363099\) and
at the best cells. Require an improvement after all costs
to claim a scheduling gain. Check the reciprocal estimates
on small dependent distributions, including counts below
the pad. Keep the initial results for comparison.

## Result

With the refined bounds and \(M=235000\), **225,859 slots
per panel** suffice for the cyclic reader. At 225,858 the
net floor is .499999698302604. It rises to .500001234251771
at the cap. The allowance is **5.336287600 s per charged
slot** or **2.163604227 s per raw visit** using the worst-case
width cap. All queries are ordinary unweighted intervals.

The matched shuffled control uses 225,855 slots per panel.
Its four-slot advantage costs the cyclic plan 334.29 s of
margin at the old quote, after credit for the shorter random
tape and the extra replies. The prediction of retaining the
old quote passes on the new grid. The stronger claim of an
improvement over matched shuffling fails. The interval
interface would have to make up that cost in production.
All rates are ceilings from a conditional calendar. Actual
acquisition of the required parities remains open.

### A sharper sieve survival interval

Write \(\mathcal P(x)=\prod_{p\le x}(1-1/p)^{-1}\) and
\(s=\mathcal P(Y)/\mathcal P(z)\). For \(t\ge z\) the
[GRH error for modulus one](quadratic_line_radius_strip_grh.md)
gives
\[
 |E(t)|=|\pi(t)-\operatorname{Li}(t)|
 \le\sqrt{t}(a\log t+b),\qquad
 a=\frac1{8\cdot3.14159265358979},\quad b=2a+\frac6{\log z}.
\]
This is the cyclotomic degree-one case of
[Lee, Appendix A, (39)](https://arxiv.org/pdf/2301.13457v2#page=24).
Partial summation for \(\sum_{p\le z}1/p-\log\log z\)
gives its difference from the limiting constant as
\(E(z)/z-\int_z^\infty E(t)t^{-2}\,dt\).
The higher log-product terms above \(z\) have sum at most
\(\sum_{n>z}1/(n(n-1))=1/z\). Mertens' product theorem
identifies the limiting log-product constant with Euler's
\(\gamma\). Thus
\[
 |\log\mathcal P(z)-\gamma-\log\log z|
 \le e_z=\frac{3a\log z+3b+4a}{\sqrt z}+\frac1z.
\]

Use \(r=166096404\), \(P_0=13404079617/10^{17}\),
\(P_1=13404080092/10^{17}\). The
[wheel product enclosure](prime_norm_window_wheel_conditional.md)
is \(P_0\le\mathcal P(Y)/((2r+1)\log2)\le P_1\), since
the omitted primes two and three contribute a factor of
three to the product on wheel primes starting at five.
The lower and upper returns of the replay's survival routine are
\[
 s_-=\frac{P_0(2r+1)}{36}e^{-.5772156649015329-e_z}-10^{-40},
 \quad
 s_+=\frac{P_1(2r+1)}{36}e^{-.5772156649015328+e_z}+10^{-40}.
\]
Outward at 19 places this is
\([.6944426057663919004,.6944643416858690331]\).
The replay checks the lower bound for \(\pi\) using the
alternating Machin series with 12 and 3 terms. It checks
both bounds on \(\gamma\) by Euler–Maclaurin at 128 through
the \(n^{-6}\) term with next error in \([-1/(240n^8),0]\).
The product is evaluated at 72 decimal digits. This
refinement uses the same Dirichlet GRH as the prime rates.

### Two prime positions on one rectangle

Use the stock [draw](prime_norm_window_wheel_twooffsets.md)
with \(P=\prod_{5\le p\le Y}p\) over primes, \(X=2^{2r}\),
\(D_0=2^{110730965}\), and \(c_0\) such that all labels
are 1 modulo \(P\). The labels and lifts are
\[
 N_i=X+1+D_0(3+18(c_0+P y_i)),\qquad
 y_i=v+a_R+i(1+2(t+a_T)).
\]
The base uniforms have lengths \(V=2^{80}R\) and
\(R=2^{173058804}\), with \(T=R/2^{88}\).
Each panel gets independent rounded offsets conditional on
the two wide uniforms. For the ideal reference law, hold
one triangular summand of each offset fixed. The remaining
rectangle has intercept length \(R/2\) and slope-parameter
length \(T/2\). Write \(p_-=(1-10^{-6})P_0\),
\(p_+=(1+10^{-6})P_1\), \(\epsilon=2^{-120}\),
\(\lambda=1+2^{-59}\).

For a single rank \(i\) restrict its lift to the common
interior across slopes. Its fractional loss is at most
\(2iT/R\le2^{-68}\). Fix a prime label there. The slope
then runs freely. A different rank removes one residue per
sieve prime, and two different other ranks remove distinct
residues since \(p>Y>\ell\) and the anchor is a unit.
The [one-anchor estimate](prime_norm_window_wheel_repack.md)
therefore gives, for the live length \(S\),
\[
 m=1+(\ell-1)(s_++\epsilon)\ge E S,\qquad
 v_1=(\ell-1)s_-(1-s_-)+3\ell^2\epsilon\ge\operatorname{Var} S .
\]
With \(D=\max(S,M)\), Cauchy on the absolute deviation
from \(M\) gives
\[
 E D\le D_*=\frac{m+M+\sqrt{(m-M)^2+v_1}}2 .
\]
Each prime is live. A uniform start visits any fixed live
slot with probability \(K/D\). Jensen's inequality and
the common-interior rate give a selected prime mean at
least \(A K=\ell(p_--2^{-60})K/D_*\).

For a pair use the smaller raw index \(i<j\) as the first
anchor, irrespective of arc orientation. Enlarge the
first-lift range to its union over slopes, at relative
cost at most \(1+2^{-68}\). Discarding the original
intercept constraint upper bounds every nonnegative pair
charge. The extreme added slopes can extrapolate some
other ranks outside the original intercept box. Use their
same affine residues to define the mask there. The two
anchors stay in the prime-count range because \(j>i\),
the slope is positive and the full upper bound on a lift
is \(V+2^{21}R\).

Fix the first prime label in the union. The second label
runs over \(T/2\) terms in a reduced progression of step
\(Q=2(j-i)18D_0P\), with the same totient ratio as
\(18D_0P\). The [prime bounds](prime_norm_window_wheel_twobands.md)
apply since \(T/2>2^{166096531}\). Thus the total pair
mass on the enlarged rectangle is at most \(\lambda p_+^2\).
The remaining estimates are conditional on the second
label also being prime in this progression.

For \(Y<p\le z\) this second prime condition leaves \(p-1\)
possible slope residues. Each other rank rules out one of
these, distinct from the second anchor's excluded residue
and from the exclusion of any other rank. To justify the
unit-class model for one or two observations, refine the
progression by any squarefree product \(H\) of up to 128
sieve primes. A permitted slope class gives one reduced
class modulo \(QH\), with fewer than 160 million modulus
bits even after the extra \(128\cdot36\) bits. Use the
**same real endpoints** for both prime counts. The two
endpoint errors per count total at most \(2^{r+32}\) by
the [GRH estimate](quadratic_line_radius_strip_grh.md).
The main terms are in ratio \(1/\varphi(H)\). Dividing
by the unrefined count gives absolute probability error
at most \(2^{r+33}/((T/2)p_-)\) per class.

Bracket avoidance by Bonferroni through orders 127 and
128. The total number of classes across these terms is
below \(2^{8+128(36+1)}\), allowing two exclusions at
every prime. The sum of the errors is below \(2^{-121}\).
The gap on the ideal side is bounded by
\[
 \frac{(2\sum_{Y<p\le z}1/(p-1))^{128}}{128!}
 \le\frac{(2(1+1/Y)(-\log s_-))^{128}}{128!}
 <2^{-121}.
\]
Consequently each one- or two-rank survival differs by
at most \(\epsilon\) from its unit-class product. The
single-rank product is
\[
 s_2=\prod_{Y<p\le z}(1-1/(p-1))
     =s\prod_{Y<p\le z}(1-1/(p-1)^2)
     \ge s_-(1-1/(Y-1)).
\]
The second product is at least one minus the sum of the
omitted fractions, bounded using \(1/(n(n-1))\) for
\(n\ge Y\). The two-rank survival product is at most
\(s_2^2\). Define
\[
 d=s_-(1-1/(Y-1))-\epsilon>1/2,\qquad
 c=d(1-d)+3\ell\epsilon .
\]
Every set of \(n\) other ranks has a live count \(X_n\)
of mean at least \(dn\) and variance at most \(cn\),
since each covariance is at most \(3\epsilon\). This
holds also for disconnected sets. In particular
\(E S\ge u=2+(\ell-2)d\) and
\(\operatorname{Var}S\le v_2=(\ell-2)c\) given both primes.

### Pair cost of a cyclic block

Index the live ranks in increasing order, then append
dummies to length \(D\). Use a uniform cyclic start for
the \(K\) slots. A block of \(b\) slots at a fixed relative
offset also has a uniform start. For one **directed** raw
pair let \(n\) be the number of interior raw positions along
its forward circular arc. At least \(X_n\) slots lie between
the endpoints, since dummies can add distance. The number
of starts that place this pair in the specified order in
the block is at most \(g_b=(b-1-X_n)_+\). There are
\(\ell\) directed pairs for every \(n=0,\ldots,\ell-2\).
Both orientations together count each unordered pair once
on every start that includes it.

For \(b\ge2\) put \(r_b=b-1,\ N=\ell-2\). Cauchy gives
\[
 E g_b\le f_b(n)=
 \tfrac12\left(r_b-dn+\sqrt{(r_b-dn)^2+cn}\right).
\]
This decreases in \(n\) since \(4r_bd>c\). Thus
\(\sum_{n=0}^{N}E g_b\le Q_b=r_b+\int_0^N f_b(x)\,dx\).
For \(h=r_b-c/(2d)\), \(k=r_b^2-h^2>0\), write
\[
 F(w)=\tfrac12(w\sqrt{w^2+k}+k\log(w+\sqrt{w^2+k})),\qquad
 Q_b=r_b+\tfrac12\left(r_bN-dN^2/2+
 \frac{F(dN-h)-F(-h)}{d}\right).
\]
Use \(Q_1=0\). The replay rounds the integral evaluation
up by \(10^{-30}\) at 65-digit precision.

Initially bound \(\sum_n E(g_b/D)\) by \(Q_b/M\).
For \(M\le u\), write \(\nu=E S\) under each pair law.
Taylor expansion gives
\[
 \frac1D\le\frac1\nu-\frac{S-\nu}{\nu^2}
      +\frac{(S-\nu)^2}{M\nu^2}.
\]
The identity for \(1/S\) has \(S\) in the last
denominator in place of \(M\). For \(S<M\) the
right side increases as \(S\) falls below \(M\).
The function \(g_b\) is 1-Lipschitz in the count, hence
\(\operatorname{Var}g_b\le cn\) by comparing two independent
copies. Cauchy bounds the covariance by \(\sqrt{cnv_2}\).
Using \(g_b\le r_b\) and
\(\sum_{n=0}^{N}\sqrt n\le 2(N+1)^{3/2}/3\) gives the
refined charge for \(b\ge2\)
\[
 B_b=\min\left\{\frac{Q_b}M,\ \frac{Q_b}u+
 \frac{2\sqrt{cv_2}(N+1)^{3/2}}{3u^2}+
 \frac{(N+1)r_bv_2}{Mu^2}\right\}.
\]
Use \(B_1=0\) and the initial bound for \(M>u\).
For the shuffled control replace \(B_b\) by
\[
 \frac{(\ell-1)b(b-1)}2
 \min\left\{\frac1{M(M-1)},\quad
 \frac1{u(u-1)}+v_2((M-1)^{-3}-M^{-3})\right\}
\]
when \(M\le u\), retaining only the first term otherwise.
Indeed the second derivative of \(1/(x(x-1))\) divided
by two is \((x-1)^{-3}-x^{-3}\), decreasing on \(x>1\).
Expand at \(\nu\) and use the same clipping argument
below \(M\). This comparison uses identical conditional
moment information for both schedules.

### From block parities to a prime

For selected prime count \(J\) and block counts \(J_a\),
the indicator of any odd block is at least
\(J-\binom J2-\sum_a\binom{J_a}2\). Thus with the
[capped lengths](prime_norm_window_wheel_parityblocks.md)
\(b_a\) the reference hit probability on each rectangle
is at least
\[
 a_*=AK-\ell\lambda p_+^2\left(B_K+\sum_a B_{b_a}\right).
\]
The integrated bound increases by at most \(\ell\) per
added slot since the integrand is 1-Lipschitz in \(b\).
The refined \(B_b\) increases by at most \(2\ell/M\),
including the jump from one to two using the crude cap.
The balanced capped partition increments one length at a
time. The replay checks \(A>4\ell^2\lambda p_+^2/M\)
and the shuffled derivative bound on the grid. Bisection
therefore gives the minimum sufficient cap in the interval.

Use the [centered Boolean transfer](prime_norm_window_wheel_parityblocks.md)
on the indicator averaged over the private cyclic start.
Its range is still \([0,1]\), the same signed and squared
kernel errors apply, and panels are conditionally independent
given the two original uniforms. The conditional net floor is
\[
 1-(1-a_*)^{16}-.002002192036-1.60\cdot10^{-19}.
\]
This includes the [raw odd-composite debit](prime_norm_window_wheel_conditional.md)
of \(2^{23}P_1/2^{23}\), guard skips, execution, sampling
and all earlier extra repeat charges. The raw debit applies
at each fixed slope and offsets by varying the uniform
intercept over \(V\) consecutive lifts. The same shortened
progression and square-tail bounds apply, with label length
larger than the required lower bound for the progression.

Specifically, ask for the parity of the positive
\(x^2+2y^2=N_i\) representation counts summed from the
first through the last live raw rank in a run. A prime has
one representation. For these labels, 17 modulo 72, the
count equals \((1*\chi_{-8})(N_i)/2\). Odd composite
counts require \(N_i=p'f^2\) with \(f>Y\). The raw event
already covers such labels even inside struck holes. A
prime cannot be struck. Thus on the good event every
interior hole contributes zero parity. Dummies contribute
zero, and a run of dummies needs no query.

Split a block at the raw seam into at most two intervals.
At most one block per panel needs the split. Combine both
parities and, on odd, keep only the odd piece. For a run
of \(b>1\) live ranks with raw width \(w\), consider the
prefix and suffix of \(\lfloor b/2\rfloor\) live ranks.
Query the shorter in raw width \(h\le w/2\). On odd keep
the queried part, on even take the complement. Either child
has width at most \(w-h\). Induction bounds the extra
descent by \(w-1\) raw visits, \(b-1\) live visits and
\(\lceil\log_2 b\rceil\) replies. Stop at the first odd
block and submit the final raw nominee for the
[guarded Euler proof and independent replay](prime_norm_window_translates.md).
The first passes use disjoint raw intervals per panel.
Across the draw, at most \((g+1)\ell-1=8,912,895\) raw
visits suffice, including all rereads.

### Matched calendars

The initial grid gave the following caps at the original
fixed pad and at the best tested pad. The last two rows
include the denominator refinement and \(M=235000\).

| Endpoints and charge | Fixed shuffle | Fixed cyclic | Best shuffle \(M,K\) | Best cyclic \(M,K\) |
|---|---:|---:|---:|---:|
| Original, pad | 226514 | 226541 | 364321, 226451 | 363987, 226465 |
| GRH, pad | 226426 | 226440 | 363433, 225899 | 363099, 225888 |
| Original, Taylor | 226514 | 226541 | 364321, 226451 | 235000, 226461 |
| GRH, Taylor | 226426 | 226440 | 235000, 225855 | 235000, 225859 |

At the original fixed pad and constants the cyclic quote
misses by 2,292.37 s. At \(M=363099\) with GRH endpoints
the initial shuffle and cyclic caps are 225901 and 225888.
Refining both changes them to 225872 and 225874. At
\(M=235000\) the final shuffled comparison rises from
.499999051289143 to .500000587241492 at 225855, allowing
5.336380381 s per slot.

Retain the [calendar](prime_norm_window_wheel_offsetmask.md)
of 31,557,600 s with 75 days reserve, 9,400 s per panel,
.0010003 s per raw rank, base-3 proof at 2,444,166.914668 s,
base-6 independent replay and handoff at 2,555,077.821668 s,
and one further CPU second. Keep all 52,709 padded batches,
the second offset's microsecond per sieve prime per panel,
the full two microseconds per raw rank for index handling,
and the other controls. One 128-bit multiply-high start per
panel has total variation at most \(g\ell/2^{128}\), within
the previous allowance. Removing the shuffle words takes
the tape from 177,992,335 to 43,774,863 bytes. The credit
is 22.242351688 s at \(10^9\) bytes/s for generation and
\(320\cdot10^9\) bytes/s for the initial transfer and every
batch. Deduct \(16(174+1)=2800\) seconds for the interval
replies, one microsecond per slot plus the largest block
of 1374 slots, and one byte per charged slot and reply.
The remaining **19,283,977.296844 s** cover all parities
over at most 3,613,744 charged slots. At the initial quote
the conditional calendar has 55,768.82 s to spare.
Computation of the interval sums, supplied residue streams,
access overhead, retries and failures must all fit the
stated charges. No learning or model inference is used.

### Reproduction

Run the [replay](prime_norm_window_wheel_cyclicpairs.py)
with one thread using

    /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_cyclicpairs.py

All 210 CRT moments matched the conditioned law on periods
\(7\cdot11\) and \(11\cdot13\). The single-anchor law
missed all 210. Of 17,934 directed checks, 3,584 unordered
cases needed the reverse orientation and 3,973 bounds had
slack from dummies. The 10,025 miniature descents nominated
8,162 positions and used the extra seam allowance 536
times. In the two ranges \(N=17+72j\) for \(60\le j<124\)
and \(300\le j<364\), striking multiples of 19 and 37
left 58 and 59 live ranks. Four odd composites occurred
per range. Including holes changed 805 and 814 interval
parities, all with an odd composite in the holes.

The replay passed 672 positive-part inequalities, 354
direct-sum comparisons and 1,888 dependent reciprocal
checks. Omitting the covariance failed 298 checks. On one
local M4 thread the constants-only check and three replays
used .06, .22, .25 and .25 CPU seconds, respectively.
Elapsed times were .07, .23, .28 and .26 seconds, with
peak RSS at most 22,970,368 bytes. These finite checks
test the identities and implementation. The price and
probability projections still require an independent
end-to-end evaluation of the interval reader. The next
test is to produce the specified parity on consecutive
raw ranges with chargeable setup and replay at both
width and slot prices.
