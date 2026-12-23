# Removing parity from the signed generalized Fermat square

## Protocol · December 21, 2026

Combine the [signed transform](gfn_oriented.md) with the
[rounded carry](gfn_dither.md). Store eleven field words per
position and use a nearest-integer lift without the extra
parity channel. A first calculation counting up to 115 altered
floors gave a whole-strip bound near \(4.17\cdot10^{-10}\)
per attempt. Maximizing the signed product separately for
each disjoint pair suggests less than \(1.6\cdot10^{-11}\).
Test this using the exact physical parameters.

* Require a uniform bound below \(2\cdot10^{-11}\) per
  attempted span, including initial encodings. Check both
  signs and the exceptional negative unit. Enumerate small
  examples including ties and compare the worst perturbations
  with the independent envelope. Show how dropping the guard
  or allowing table-dependent inputs can break the lift.
* Charge **any** such event as an entire overloaded attempt.
  Make no independence assumption between device incidents
  and arithmetic alarms. Require the original one-fault
  factorial overload bound by the exact Poisson tail for
  either hardware law. Recompute the prefix delivery scores
  on the two grids at both densities, keeping all retries,
  original quotas and final verification. Inflate both
  conditional incident rates by 0.02 ppm for the numerical
  comparison, only after checking domination.
* Accept signed inverse outputs with magnitude at most q,
  leave the recoveries uncentered and return signed field
  words. Require proven word ranges and correct integer
  lifting across the strip at multipliers one and three.
  Test the old strip endpoints and both screened maxima.
  Test guard edges, negative wraps, repeated squares and
  a corrupted input against direct integer arithmetic.
  Count the parity traffic removed and estimate the time
  sensitivity. Give no discovery speed credit from these
  local controls. Keep the independent wide proof path.
  No GPU, campaign, or cloud work.

### Additional implementation test before compilation

On the two packed benchmark inputs generate the signed
paired carry with and without parity. Reuse the existing
[GMP checks](gfn_dither_device_test.cpp) with the physical
signed primes. For both multipliers test 4,096 positions per
case, both signs of the guard, a partial last block, the
negative wrap, dense versus paired dots and scale damage.
Change the parity input and verify exactly which branch
depends on it. Require no undefined-behavior alarm, no
virtual local loads, stores or calls, and fewer instructions
in all four comparisons to progress to transform integration.
Compare against the current split-field paired kernel too.
Virtual instructions and nominal memory bandwidth are
diagnostics only.

## Range and probability result

The signed carry can drop both the parity array and
recentering on input and output. This uses **different
transform primes** from the deployed paired timing probe.
The higher product of the [eleven signed fields](gfn_oriented.cuh)
is material. The conclusion is conditional on fresh independent
tables at frozen transition inputs, trusted decoding and the
[existing incident hypotheses](gfn_prefix_recovery.md). No new
device rate has been established.

### Bound each pair before adding

Write \(C=B^4,\ n=2^{21},\ L=65536,\ Q=\prod q_j\).
Throughout \(256\cdot3256033567\le B\le256\cdot3536515888\),
\(10953.8884<Q/C^2<21216\). Require \(|c|<.495Q\)
for the signed coefficient **before** the multiplier 1 or 3.
Use the [canonical trajectory argument](gfn_dither.md#correctness-under-a-fixed-incoming-state)
up to the first failed lift. Its carry bound can use
\(64000C\) since \(3Q+C<64000C(C-1)\). For a canonical
digit x, including −1 for the exceptional unit, define

\[
 A_i=\{x_i/C-\lfloor x_i/C+U_i+e\rfloor:\ |e|\le\Delta\},
 \qquad \Delta=2^{-19}+64002/C,\qquad m=1+\Delta .
\]

The actual normalized digit lies in this set up to an
incoming term of magnitude at most \(1/C\). Indeed the
rounded quotient after removing the integral carry has
magnitude at most one. The sets depend only on their own
draws when the mathematical state is fixed. The perturbations
can depend on every draw. The grid spacing exceeds
\(2\Delta\), so each set has diameter zero or one, with
probability of one at most \(1/L\). Every value has
magnitude at most m. For the choice \(e=0\), denote the
digit by Y. Its mean is in \([0,1/L)\) and its second moment
is at most \(1/4+L^{-2}\), by the fractional-part calculation
in the earlier rounding proof.

Fix an output coefficient and either direction of deviation.
The input positions pair off under \(i\mapsto k-i\bmod n\),
with at most two fixed points. For each off-diagonal pair use
\[
 X_{ij}=\max_{a\in A_i,b\in A_j}\sigma_{ij}ab ,
 \qquad \sigma_{ij}\in\{-1,1\}
\]
including the wrap sign and the chosen direction. Moving
from the ideal product to this upper bound costs at most
\(m(I_i+I_j)\) where I indicates an ambiguous coordinate.
Also \(\max_{a\in A_i}a^2\le Y_i^2+m^2 I_i\).
Thus the independent pair variables satisfy
\[
 |\mathbb E X_{ij}|\le\gamma=2m/L+L^{-2},\qquad
 \mathbb E X_{ij}^2\le b^2,\quad b=1/4+L^{-2}+m^2/L.
\]
The sum counts each pair twice. For Bernstein take
\[
 V=2nb^2,\quad A=2(m^2+\gamma),\quad
 T=.495Q/C^2-2m^2-n\gamma-n(2m/C+C^{-2}).
\]
Use the smallest C in error terms and the largest C in
the first term. The [exact bounds](gfn_pair_envelope.py)
give \(T>5356.1741\) and \(T^2/(2V+2AT/3)>53.97730\).
Union over both directions, n coefficients and at most
\(2^{20}+683\) states in a single attempt. The numerical
bound is \(1.59038\cdot10^{-11}\) rounded up. A finite
positive Taylor sum through term 100 at 53.97 certifies
\(\epsilon=2\cdot10^{-11}\) as an upper bound.

The union inside a transition uses the sequence of true
residues fixed before the draw. A fresh draw after each
accepted or provisionally decoded transition input allows
the next conditional bound, even after earlier damage. An
incident during a transition can force later steps within
it to depend on the draw. Charge that transition as faulty.
Count the **counterfactual clean trajectory** exceeding its
guard as an overloaded attempt. The bound on clean trajectories
does not cover all intermediate values after an incident.

The direct enumeration used 139,392 signed pair and draw
combinations, with the full ambiguity allowed at ties. A
separate enumeration with \(C=64,L=8,\Delta=1/32\) covered
540,800, including the negative unit. Independent arithmetic
reproduced the concentration exponent and probability.
As a failure control, choose half-radix inputs on both
members of a pair at index \(n-1\) exactly when both draws
lie below one half. Set other digits to zero. All exact
floors vanish and the test coefficient was **11.95064 Q**.
The input must be frozen before drawing. Even with exact
field words a coefficient Q is indistinguishable from zero
once parity is removed.

### Recovery at the existing quotas

The two hardware alternatives allow one fault per incident
at \(\lambda_1=.00622298\), or two at \(\lambda_2=.000169825\).
Keep their conditional Poisson domination given the pre-attempt
history, list and true prime flags. Include any clean guard
failure in both the incident-bearing and overloaded events,
using a union bound. With \(r=3,2\) respectively, integration
of \(t^{r-1}e^{-t}/(r-1)!\) up to the corresponding mean,
using \(1-t+t^2/2\) in place of the exponential, gives

| Alternative | Upper overload probability including \(\epsilon\) |
| --- | ---: |
| One fault | \(3.999766\cdot10^{-8}\) |
| Two faults | \(1.443864\cdot10^{-8}\) |

Both fit the common first-law budget
\(\lambda_1^3/6=4.0164648\ldots\cdot10^{-8}\).
The second exceeds its own tighter factorial bound after
adding the guard. The first law dominates both for every
contribution to the recovery calculation. For the probability
of an incident-bearing attempt use
\(1-\exp(-\lambda_1)+\epsilon\), dominated by increasing
the first mean by 0.02 ppm since
\((\lambda'-\lambda_1)(1-\lambda')>\epsilon\).
The [delivery replay](gfn_prefix_recovery.py) evaluates
both scaled laws and takes their maximum at every checkpoint.
This increases the first-law overload charge slightly too.
No multiplication of hardware and rounding risks is used.

| Grid | Density | Jobs | Lower delivery score after all debits |
| --- | ---: | ---: | ---: |
| Shift one | 1 | 1,653,816 | .500087774872 |
| Shift one | .99 | 1,670,546 | .500087675911 |
| Shift four | 1 | 1,653,856 | .500087633086 |
| Shift four | .99 | 1,670,641 | .500087668319 |

The smallest margin over .500087571661 is greater than
\(6.14\cdot10^{-8}\). Independently adding \(10^{-10}\)
to the retry probability at the original common overload
bound also passed all four quotas. Retain the prior recovery
caps, three terminal copies, disputes, independent proof
and audit. A protected decoder must check the signed range
and all eleven words before publication to both direct rows,
reject invalid encodings and return to the protected seed
on rejection. Every retry uses fresh draws. The six smallest
fields suffice to distinguish every allowed digit since
their product exceeds twice the digit bound. A final
candidate still requires deterministic independent proof.
The updated odds require those protections and the previous
supply and prime-density assumptions.

## Signed implementation

Let \(R=2^{32}\), \(M_j=Q/q_j\), \(a\in\{1,3\}\).
Use the [oriented inverse](gfn_oriented.md) with signed
output of magnitude at most \(q_j\). Multiplying its
\(c(n/2)/R^5\) by the centered representative of
\(R^6/(M_j(n/2))\) with a signed Montgomery reduction
gives \(t_j\equiv c/M_j\bmod q_j\). Even without centering,
\[
 |t_j|\le T_j=\lfloor(q_j R+q_j^2)/(2R)\rfloor,\quad
 \sum T_j/q_j<6.983155,\quad W=7+\sum T_j=8093105671.
\]

For the high slope constants use the previous two-word
projection at 54 fractional places. Write J for the high
word of \(aQ/C^2\), scaled by \(2^{30}\), and H for the
dot with the eleven high words of \(aM_j/C^2\).
Use a signed high product
\[
 h=\left\lfloor
 \frac{\lfloor(H+\lfloor J/2\rfloor)/2^{24}\rfloor
                 [2^{56}/J]}{2^{32}}\right\rfloor .
\]
Each high word differs by at most one from the exact
scaled slope. With \(J_* =64000\cdot2^{30}\), the
argument differs from \(\sum t_j/q_j+1/2\) by at most
\[
 (W+2^{24}+2)/(10953\cdot2^{30})+
 (7.5J_*+W+2^{24})/2^{57}<.004266 .
\]
This includes the extra half-word bias in the reciprocal
rounding charge. Thus \(|h|\le7\) even for off-guard
words in range. Inside the guard the true integer is
within .495 of the computed sum **before** approximation,
so \(c=\sum t_j M_j-hQ\).

Append the column \((-h,Q)\). The fractional and slope
dots give a combined error at most \(W/2^{54}<2^{-19}\).
Every factor in the [paired multiplication](gfn_dither.md#recovering-the-signed-lift-and-carry)
fits signed 32 bits. Accumulate the paired expression with
unsigned wrap. The common sum, row offsets, dense partial
sums and final dots fit signed 64 bits. The absolute bound
on the integer correction is 4,047,448,860, so keep it
in 64 bits. For each q the quotient numerator has magnitude
at most \(W\lfloor q/2\rfloor+4047448860\), yielding
a raw signed quotient word of magnitude at most 1,766,268,217.
The last numerator has magnitude at most
\(T_j\lfloor q/2\rfloor+1766268217(1+\lfloor q/2\rfloor)\).
The per-field replay checks with the individual quotient
bounds give magnitude below \(Rq/2\). Thus the emitted
signed word is strictly between −q and q. Neither correction
is needed. The output bit pattern requires a signed consumer.

The [integer driver](gfn_pair_envelope.py) checked 24,744
lifts at the two strip endpoints and the two screened maxima,
using positive, negative and mixed field representations.
The 768 short-ring steps include exact comparisons of
rounding tolerance, signed residue words, digit ranges and
the integer result under repeated squaring and tripling.
The [kernel experiment](gfn_pair_kernel.py) uses the existing
shared-memory blocking and independent GMP oracle. A review
caught that the odd slots forced an odd negative guard edge
one unit inward. Both guard edges now occupy even slots.
The parity damage control checks the field output directly.

## Compiler and time sensitivity

The final GMP replay passed 32,768 coefficient cases across
the signed variants, including the dense and paired checks,
scale mutation, parity dependence and wrap. Clang 22
device-only compilation at sm_75 gave these virtual instruction
counts per carry thread. All twelve kernels had two barriers,
no local loads or stores and no calls in PTX.

| Packed D | Multiplier | Original | Signed with parity | Signed without parity |
| ---: | ---: | ---: | ---: | ---: |
| 3,256,033,660 | 1 | 908 | 811 | 770 |
| 3,256,033,660 | 3 | 899 | 798 | 770 |
| 3,536,515,844 | 1 | 906 | 805 | 770 |
| 3,536,515,844 | 3 | 902 | 801 | 770 |

At fixed signed fields the reduction attributable to removing
parity is 3.51–5.06%. The larger 14.35–15.20% reduction
also includes the different primes, signed interface and
eliminated centering. With the [original 254-position
layout](gfn_rotated_carry.md) the two parity reads and one
write cost 321,500 warp sector requests, or 10,288,000
requested bytes per square including repeated sectors.
Distinct parity images total 4 MiB. The requested bytes
would take 32.15 microseconds at 320 GB/s if transferred
exactly once per request. Cache reuse, masked words and
overlap can change that cost. The parity-free variant also
removes 1 KiB shared memory per block.

At a filled nominal shift-four quota of 1,653,856 jobs and
332,192,433 steps per job, a sustained microsecond saved
per step is worth 17.41 T4-years on those primary steps.
A 1% reduction of the complete nominal charge would require
about 65.71 microseconds per step on this volume if other
costs were equal. This sensitivity excludes extra implementation
costs and any change to retries. Neither bandwidth nor instruction
counts measure a sustained saving. The [existing 50% budgets](gfn_order_remainders.md)
still apply, including 114,396.698 T4-years at nominal recent
peaks. Credited reduction 0%, speedup 1.0000×.

The next gate is a connected signed transform, carry, fresh
input and independent export check on full arrays. The signed
inverse and signed carry have only been exercised separately
at physical transform width and on synthetic coefficient
blocks respectively. Check native registers, spills, occupancy
and end-to-end timings on both inputs and in both orders
before changing the cost. The parity-free experimental
generator preserves the two pointer arguments solely for the
matched control. Its callers must use the new signed format.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_pair_envelope.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_pair_kernel.py
~~~

Final low-priority M4 runs used 1.80 and 11.67 CPU seconds,
2.09 and 20.63 wall seconds, with maximum RSS 157,745,152 bytes.
Including earlier controls and compiler passes, primary runs
totaled 21.12 CPU seconds. Separate reviewers checked the
proof, word bounds, envelopes and delivery margins. No cloud
or GPU use, target-sized prime verdict or new density evidence.
