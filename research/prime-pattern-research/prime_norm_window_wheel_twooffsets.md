# Smoothing the stopping decision in two coordinates

## Protocol · December 20, 2026

The [20-bit two-hit calculation](prime_norm_window_wheel_pairwords.md)
gives .500000227272 at 16 panels of 228,724 slots. It charges
the first panel with three hits as a complete loss. Can a
change of weights and a short second offset reduce the cap
on the same 16 panels of 524,288 raw positions, wheel through
\(2^{25}\), sieve through \(2^{36}\) and padding 364,989?
Keep one proof with independent replay. Charge the existing
cost of taking extra positions as zero only when the chosen
path does not use them. Retain the maximum work on all paths.

* In every panel before the last use tags \(4(i-1)+1\) in
  20 bits. Skip residues 0 and 3 modulo four. On the other
  two residues use the singleton and matching decoders.
  Require a guarantee with one or two hits and a harmless
  continuation with three. Keep the last panel algorithm
  unchanged. Try the lower score
  \(f=1_{1\le J\le2}-2\,1_{J\ge4}\ge J-\binom J2\).
  Show that its expected lower bound gives a valid recursive
  improvement when the target remaining success is at most
  two thirds. Test heavy tails and repeated hits.
* Start from the same shared uniform \(v<V,\ t<R\), with
  \(V=2^{80}R,\ R=2^{173058804}\). Independently for each
  panel add rounded offsets in both coordinates, with lengths
  \(R,T=R/2^{88}\), using the [same prime denominator](prime_norm_window_wheel_offsetmask.md)
  for the two coordinates of a panel but separate random
  numerators and rounding coins. Compare the ideal product
  of two translated triangular kernels with the real
  two-variable law. Try uniform inclusion and pair bounds
  on the ideal kernel by holding one summand fixed on each
  axis, then transfer the **bounded score** by a Fourier
  multiplier before any stopping products. Check all endpoints,
  the conditional independence and losses. Challenge the
  replacement of the shared random denominator by independent
  ones, a deterministic slope, or raw marginal independence.
* Predict an improvement of at least .3% of one year at
  5.2853007185062 s per slot. Require it after charging
  another microsecond per panel per sieve prime, another
  498 bits per panel, full transfers, all previous work,
  22 replies and a new sampling debit. Compare zero, one and
  two extra microseconds per prime-panel and compute the cost
  limit. Compare the previous cap and the predecessor of the
  new minimum. Reject if the measured budget arithmetic or
  analytic lower bound misses. Report any model saving as
  conditional on producing the weighted replies.
* Check complete smaller fields of slot choices, including
  wrapped pairs with the same low sum, false triple reports,
  overfill and terminal failure. Check two-dimensional rounded
  kernels on all Fourier modes of small grids and direct
  convolutions on two disjoint ranges of actual miniature
  marked labels, including translated rectangles, incomplete
  windows and a shared denominator. Check the stopping
  recurrence by independent products with adverse mixtures
  and the precision of the calendar by direct recomputation.
  Keep only tiny symbolic or reduced inputs, one low-priority
  M4 thread, no accelerator, cloud, production draw or fitting.

## Result

At **226,483 positions per panel**, the new conditional net
floor is **.500000402266**, versus .499998870381 at 226,482.
The change removes 35,856 positions at 16 panels. At another
microsecond per sieve prime per panel the saving at the old
service rate is **134,240 s** or .42538% of a year (1.00427×).
The resulting allowance for the 20-bit queries is 5.322345549 s
per requested position. The calendar still requires an
algorithm for producing those queries at the specified price.

### Decoder and score

Keep the [two-hit query](prime_norm_window_wheel_pairwords.md),
including the degree-six normalized polynomial on the positive
norm count. Index slots from zero. Let \(J\) count the selected
primes in a panel on the ideal draw. Work off the same error
event covering repetitions at any raw live rank. For each
of the first 15 panels use weights \(4i+1\bmod 2^{20}\).
The sum modulo four gives \(J\bmod4\). Continue on zero or
three modulo four. For residue one, the quotient by four
gives the proposed slot. For residue two, it gives the
index sum modulo \(2^{18}\). Both indices are below that
modulus. Each index has at most one possible partner, even
when two different integer sums give the same word. The
pairs again form a matching. Query one member of each pair
except one, using the same sequence of distinct weights.
On zero take a member of the omitted pair. On another
valid response choose the indicated member. Reject invalid
addresses. The guarantee covers one or two hits. A triple
can always continue, and a panel with five hits can lie.

Keep the earlier decoder on the last panel where there
is no continuation to lose. Its block sizes are 150,989,
50,330, 16,776, 5,592, 1,864, 622 and 310. The final Sidon
word and all second reads fit the same caps of 22 words
and \(16K\) requested positions. An earlier second read
still ends the draw. Charge all blanks and every retry.

Define the bounded lower score
\[
 F(J)=1_{1\le J\le2}-2\,1_{J\ge4}\ \ge\ J-\binom J2 .
\]
Given the wide inputs, let \(S=\Pr(1\le J\le2)\) and
\(B=\Pr(J\ge4)\). At a target continuation \(0\le d\le2/3\)
the next panel with a later opportunity has conditional value
at least
\[
 S+(1-S-B)d\ \ge\ d+(1-d)(S-2B).
\]
This even charges four hits as a lost proof. At the last
panel \(d=0\) suffices and the bound still holds.

### Why randomize the slope again?

A moment counterexample on the former draw shows why the
simple power formula needs justification. Write \(l=524288\),
\(M=364989,\ x=lp_+,\ \gamma=K/M,\quad
\beta=K(K-1)/(M(M-1))\). In one hidden state of probability
\((l-1)p_+\) each panel has two raw primes with probability
\(x/2\), else zero. In the other each has one with probability
\(x\), else zero. Take uniform prime positions. Fill \(M-1\)
live ranks including those positions, pad to \(M\) and draw
the subset. Use conditionally independent panels. The raw
mean is constant, each distinct pair has probability \(p_+^2\)
and the anchored live length meets the earlier upper mean
and variance bounds. The two conditional hit rates are
\(x(\gamma-\beta/2)\) and \(x\gamma\). At \(K=228724\)
the true gross chance in this example is .504736008293,
below .505423706465 obtained by powering the earlier lower
mean. This is a control on the moment argument. It makes
no claim that the hidden law occurs on the arithmetic line.

### Drawing both short offsets

Retain the [same wheel and affine line](prime_norm_window_wheel_offsetmask.md),
with \(v<V=2^{80}R,\ t<R=2^{173058804}\) uniform. For each
panel separately take a prime \(2^{63}<q<2^{64}\) as before.
For \(A=R\) and \(A=T=2^{173058716}\), use independent
uniforms \(x<(q-1)/2,\ y<(q+1)/2,\ u<q\) starting from
zero, conditional on that same \(q\). Put
\[
 h=1+x+y,\qquad a_A=1+\lfloor(hA+u)/q\rfloor,\qquad
 y_i=v+a_R+i(1+2(t+a_T)).
\]
The true and ideal offsets stay within the enlarged box
\([0,V+R)\times[0,R+T)\) for the shifted intercept and
slope parameter. In particular \(y_i<V+2^{21}R\), since
\(1+2l(1+2^{-88})<2^{21}\). All candidates retain 100
million digits and all guard and digit bounds still hold.
For fixed offsets, rank and slope the uniform \(v\) supplies
over \(2^{173058861}\) prime lifts under Dirichlet GRH.

At a public sieve prime \(p\) precompute
\(e_A=(h(A\bmod q)+u)\bmod q\), then reduce by
\[
 a_A\bmod p=1+(h(A\bmod p)+u-e_A)q^{-1}\pmod p .
\]
Use the same inverse in both coordinates. Given \(T\bmod p\),
a shift by 88 bits fits 124 bits for the relevant primes
and gives \(R\bmod p\) after reduction. The supplied
wide residues and fixed line constants are still required.
The second offset changes the step. An all-hit or no-hit
zero step must be handled explicitly.

### Uniform score on reference rectangles

Replace \(a_A\) by \(2+U_1+U_2\) for independent uniforms
below \(A/2\) on each axis. Condition on the two original
wide inputs and one summand of each offset. The remaining
intercept and slope parameter then range independently over
translated intervals of lengths \(R/2,T/2\). The fixed
part of the slope translates an entire prime window together.
It does not count against the common interior.

For any rank \(i\) and every slope in this rectangle, the
first-lift windows have a common interior of relative length
at least \(1-2iT/R\). Their union has relative length at most
\(1+2iT/R\), with \(2iT/R\le2^{-68}\). All prime fractions
needed for these intervals and for steps twice the rank
gaps satisfy the [original endpoint bounds](prime_norm_window_wheel_twobands.md).
There are at least \(2^{166096531}\) samples, the prime
factors of every step are on the wheel, and the enlarged
second lift is still below \(V+2^{21}R\). The same arguments
apply to the reference endpoints, including the last point.

In the common interior condition on a prime at rank \(i\).
Every value of the remaining slope parameter is possible.
The [anchored moment proof](prime_norm_window_wheel_repack.md)
uses at most two excluded classes per sieve prime. Moving
the interval changes none of the reference densities.
The endpoint bound now uses \(2^{8+128(36+1)}/(T/2)\),
still below \(2^{-121}\). The factorial error is likewise
below \(2^{-121}\). Keep the earlier variance bound and
inclusion denominator \(D_*=365155.790682557\) from padding.
For a pair enlarge the first window to its union and sum the
second prime indicator in the free slope direction. This
costs at most \((1+2^{-68})p_+^2\). The old conservative
bounds therefore apply on every rectangle. With
\(\lambda=1+2^{-59}\), take
\[
 a=l(p_--2^{-60})K/D_*-\binom l2\lambda p_+^2\beta .
\]
The reference expected score is at least \(a\) for **each**
starting pair of wide inputs. The printed denominator is
rounded for display. The script uses its full value.

### Passing to the actual joint kernel

On the enlarged box take the function of intercept and
slope parameter equal to the expected \(F(J)\) over one
ideal private subset. Extend it by zero on \(\mathbb Z^2\).
Its absolute value is at most two. Denote the two real
frequency multipliers for a fixed denominator by \(A_q,B_q\)
and the reference ones by \(A_*,B_*\). By the
[rounded tent calculation](prime_norm_window_wheel_twobands.md),
both one-axis mean absolute errors are at most
\(\delta=3.644638\cdot10^{-11}\). Using the longer length
to bound both divisor counts is conservative. Since every
multiplier has modulus at most one,
\[
 |E_q(A_q B_q)-A_*B_*|
 \le E_q|A_q-A_*|+E_q|B_q-B_*|\le2\delta .
\]
The independent numerator triples permit multiplying at
fixed \(q\). They do not permit replacing the average of
the product by a product of averages. Average over the
denominator before squaring. Plancherel on the two axes,
restriction to the original box and Cauchy give a mean
absolute conditional score error at most
\[
 \epsilon=4\delta\sqrt{(1+2^{-80})(1+2^{-88})}.
\]
This bound uses the score itself, avoiding a sum over all
candidate pairs.

Conditional on the original wide coordinates the panels
are independent. Put \(d_j=1-(1-a)^j\). For the caps used,
each target is below two thirds. The conditional one-step
map in the incoming continuation value is increasing and
1-Lipschitz. At the deterministic target it falls short
of the next target by at most the absolute score error.
Thus the expected positive shortfall propagates by at
most \(\epsilon\) per panel. This induction does not
require the actual conditional chance to be below two
thirds. Deduct \(16\epsilon=2.332568\cdot10^{-9}\)
and the separate .002002192036 debit for sampling, repeats,
execution, digit, guard and other losses. The 4,096-trial
prime cap and six 166-bit choices per panel, along with
the guard, still fit the \(2^{-59}\) allowance. For the
subset coupling \(16l^2=2^{42}\).

| \(K\) | Total slots | Reference score floor | Net floor |
|---:|---:|---:|---:|
| 226,482 | 3,623,712 | .042636698092 | .499998870381 |
| 226,483 | 3,623,728 | .042636882150 | .500000402266 |
| 228,724 | 3,659,584 | .043049263606 | .503421512096 |

The reference lower score increases throughout this search
because its linear coefficient exceeds twice the quadratic
coefficient times 228,724. The cap is sufficient under the
stated assumptions. A failure of the bound at the predecessor
cannot exclude success there.

### Pricing the change

Keep the [previous T4 and M4 schedule](prime_norm_window_wheel_pairwords.md)
at 31,557,600 s, 75 reserve days, all setup and raw positions,
one guarded base-3 proof and independent base-6 replay, including
handoffs and 332,192,807 squares and up to 110,910,907 small
products each. Charge all selection and 52,709 rounded batches
through the 36-bit mask, 22 reply seconds, the address table,
decoding and transfer. Reuse the public ordinary tag by a
shift and addition. The extra 996 tape bytes bring the total
to 177,992,335 bytes, costing another .000165056 s at 1 GB/s
generation and 320 GB/s in every batch and initial transfer.
For each additional microsecond per panel per sieve prime
charge \(52709\cdot65536\cdot16/10^6=55269.392384\) s.

| Added µs | Remaining seconds | s/position | Saved seconds | % saved | Speed ratio |
|---:|---:|---:|---:|---:|---:|
| 0 | 19,342,001.985 | 5.337598 | 189,509.78 | .60052 | 1.006041 |
| 1 | 19,286,732.592 | 5.322346 | 134,240.39 | .42538 | 1.004272 |
| 2 | 19,231,463.200 | 5.307093 | 78,971.00 | .25024 | 1.002509 |

Compare at the previous conditional 5.2853007185062 s per
position. The .3% target holds through 1.715904 additional
µs, and the saving vanishes at 3.428838 µs. The direct
reciprocal search still projects to roughly 138,000 years.
No measurement here prices the actual 20-bit norm service.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_twooffsets.py
~~~

The [replay](prime_norm_window_wheel_twooffsets.py) recovered
710 singles or pairs, 310 with wrapped index sums, skipped
43,435 other cases through four hits, and found 173,064 false
nominations at five. It verified all 512 modes of a small
joint kernel. The product of the marginal multipliers differed
on 465 modes. An initial width-eight test with denominator 11
reached offset nine and failed the support check. The replay
keeps this adverse case and uses 3, 5 and 7 for the supported
comparison. At starts 44 and 1432, count primes by trial
division in six-slot progressions \(17+72(v+i(1+2t))\),
exclude multiples of 7, 11 and 13 and draw four out of a list
padded to five. Squared convolution errors were .816 and
1.051 against ceilings 24.884 and 26.287. Restricting to the
inner rectangle gave .169 and .384. There were 160 translated
anchor checks, 1,638 one-step comparisons with 280 failures
beyond two thirds, and 336 conditional product checks.

Three runs including the initial failed control took .96
M4 CPU and 1.02 summed wall seconds, peak RSS 28,688,384
bytes. Independent arithmetic checked the 20-bit wrap,
rectangle bounds, transfer and net floor, obtaining
.500000402199 with a rounded-up per-panel loss of
\(1.5\cdot10^{-10}\). It reproduced the price and the
break-even in .03 CPU and .08 wall seconds, peak RSS
17,039,360 bytes. No production draw, fitting, GPU or
cloud. Next measure the scalar update and both offset
residues on matched prime lists and test the actual cost
of the aggregate downstream.
