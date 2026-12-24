# Which dense repeated strips must the folded check detect?

## Protocol · December 23, 2026

Use the opposite sibling of the [folded check](gfn_discovery_lift_folded.md)
at $n=2^{21}$ for A = 1,102,053,377 and B = 1,092,616,193.
Write $w$ for the group width, $L=n/w$ and e for the signed
integer discrepancy of the half lift. Test $w=64,128$ and
the previous widths 1,024 on A and 2,048 on B.

* For a length-L strip repeated every $n/d$ positions, find
  the largest uniform integer bound on $|e_i|$ guaranteeing
  detection on the specified support. Entries can vary freely
  across positions and strips. Compare d = 4 with the existing
  quartic bound. Test d = 8 and 16 by meeting two exact
  lists of signed sums. Test all nonempty ternary supports
  and all dense sign patterns separately. Explain the effect
  of a nonaligned start, a signed crossing and the root choice.
* At d = 32, try a binary subset collision for each field with
  seed 20261223641 and at most 250,000 samples. Separately
  check all 32-position full sign patterns by two 16-position
  lists. Require a direct modular check of every witness,
  including an explicit embedding into physical folded indices.
* For the actual sibling generator, try a strip of length
  $kL$ repeated in each quarter, for k = 2, 3, 4. Try k = 5
  and 6 with unit errors only, stopping at the first alias.
  Cap unsigned half-list size at 600,000 combinations per
  radius. Stop any schedule whose minimum exceeds the cap
  and record its established lower bound. Use the prior
  quartic threshold to avoid a long sweep at d = 4.
* Compare costs with the 105.765625 direct correction schedule
  and 115.435318 threshold before folding. Keep the allowance
  for syndrome lookup. Distinguish support-dependent guarantees
  from actual error rates or a certificate of the support.
  Use one low-priority host thread and integer inputs only.
  No new labels, candidate data or accelerator work.

### Follow-up after the first replay

The B roots at widths 64 and 2,048 had a unit alias at
five neighboring strips. Try $t^{1+8j}$ for $1\le j\le8$
in order, stopping at the first root without such an alias.
Check that root at six strips and preserve its sibling,
its signed detection thresholds at d = 8, 16 and the
existing two-unit or three-unit property by permutation.
Also compare the half-list search to direct enumeration
on small signed alphabets including zero-only-half cases.

## Result

The existing folded arithmetic detects any nonzero set
of unit errors in **16 equally spaced strips**, each of
length L. Errors may fill every position, have either sign,
or leave arbitrary gaps. With eight strips the sharp
amplitude limit is nine on both fields.

The coverage of four neighboring runs depends on the
chosen sibling root. At B and $w=2048$, changing t to
$t^9=739683781\bmod q$ extends the guaranteed run in
each quarter from 4,096 to **5,120 consecutive positions**
at the same modeled price. Six blocks per run admit
an undetectable error. A zero folded result alone gives
no evidence that the actual errors obey a strip condition.

## Reduction to one group

The [folded identity](gfn_discovery_lift_folded.md#removing-the-projection-of-the-other-fields)
gives the discrepancy of the rounded half lift $e=b-b^*$
as a polynomial reduced modulo $X^L-t$ over q. Here
$t^w=-1$ and $t^{w/4}=-\rho$ for the retained quarter
root $\rho$. The check rejects if any of the L sums

$$
S_r=\sum_{j=0}^{w-1} e_{r+jL}t^j\bmod q,\qquad 0\le r<L
$$

is nonzero. Give the support one interval of length $kL$
starting at any integer position and repeat it d times
with spacing $n/d$, where $d\mid w$ and $k\le w/d$.
Each interval contains k positions for each offset r.
The starting group index can vary by one as r varies.
Factoring out its power of t leaves the column list

$$
J=\{i(w/d)+j:0\le i<d,\ 0\le j<k\}.
$$

Crossing index n only flips a sign since $t^w=-1$.
All the tested alphabets are symmetric. Thus the result
also holds for nonaligned starts and strips straddling
index zero. The same argument allows separate translations
of J in each group.

For a finite integer bound B, the test catches every
nonzero error of this form if and only if there is no
nonzero integer vector z with

$$
\sum_{j\in J}z_j t^j=0\bmod q,\qquad |z_j|\le B.
$$

Necessity follows by placing a witness in a single group.
Sufficiency follows by taking any nonempty group. The
entries in the strips need no symmetry or independence.

## Sharp amplitudes for equally spaced strips

For $k=1$ the weights are powers of $u=t^{w/d}$ of order
$2d$. Every other such root is $u^a$ with a odd. Since
$u^d=-1$, this substitution signed-permutes the d columns.
The minimum therefore depends only on d and q.

| Repeats d | Largest guaranteed amplitude A | Largest guaranteed amplitude B | Alias with all entries ±1 on A or B |
| ---: | ---: | ---: | --- |
| 4 | 180 | 167 | No |
| 8 | 9 | 9 | No |
| 16 | 1 | 1 | No |
| 32 | 0 | 0 | No |

The [integer replay](gfn_discovery_lift_strips.py) splits
J into two equal halves and enumerates each half in
mixed-radix order. Keep a representative of each modular
sum from the first half up to simultaneous sign reversal,
including its zero vector when permitted. Check nonzero
first halves of sum zero separately if the other half may
vanish. Search every nonzero second half for the opposite
sum. This handles all signed relations because one can
negate the whole vector. A first-half collision at the
same sum only needs one representative.

At d = 4 the check redid the two boundary tests from the
[quartic proof](gfn_discovery_lift_geometry.md#why-the-threshold-is-sharp).
At d = 8 the last safe alphabet gives $19^4$ vectors per
half. The first failures, in ascending powers of u, are

$$
\begin{aligned}
A &: (0,-5,10,2,7,-5,-2,-7),\\
B &: (9,-4,5,10,8,2,-4,-10).
\end{aligned}
$$

At d = 16 the two half sizes are $3^8=6561$ and
$5^8=390625$. The second alphabet gives, for example,
the following A witness.

$$
(0,0,-2,-2,0,2,-1,2,-2,0,1,0,1,-1,-2,-2).
$$

At d = 32 there are $2^{32}>q$ binary subsets, so two
have equal sum. Their difference is a nonzero vector in
$\{-1,0,1\}^{32}$. Seeded sampling gave explicit collisions
in 62,057 and 57,532 proposals respectively. If every
coordinate must be nonzero then the alphabet is only
$\{-1,1\}$. Two lists of $2^{16}$ vectors exclude every
alias in that alphabet at each field. This distinction
matters for a cluster with gaps.

## Neighboring runs in each quarter

Use $d=4$ with the original sibling root selected by
the [folded replay](gfn_discovery_lift_folded.py). The
entries give the largest guaranteed uniform amplitude
for a run of length $kL$ repeated in each quarter.

| Field | w | k = 2 | k = 3 | k = 4 | k = 5 | k = 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 64 | 8 | 2 | 1 | 1 | 0 |
| A | 128 | 8 | 2 | 1 | 1 | 0 |
| A | 1,024 | 7 | 2 | 1 | 1 | 0 |
| B | 64 | 6 | 2 | 1 | 0 | 0 |
| B | 128 | 7 | 2 | 1 | 1 | 0 |
| B | 2,048 | 5 | 3 | 1 | 0 | 0 |

Every radius through the first alias was tested for
$k\le4$. At $k=5,6$ the smaller four-block witness
already excludes amplitude two by zero padding, so the
ternary test settles the last choice. A five-block alias
persists in six blocks. The largest list used $3^{12}$
combinations, within the protocol cap.

At B the replacement $t\mapsto t^9$ succeeds on the
first trial for both failing five-block cases. The new
roots are 103,532,626 at 64 and 739,683,781 at 2,048.
Both admit unit aliases at six blocks. For the latter
choice a witness in the order of J is

$$
(0,0,0,-1,-1,0,\ -1,-1,1,-1,1,1,\
 -1,0,-1,0,-1,-1,\ 0,0,-1,-1,-1,-1).
$$

The power nine preserves $t^{w/4}$ and permutes all
signed positions, preserving the [sparse distance](gfn_discovery_lift_syndrome.md#result)
and the equally spaced strip guarantees. The contiguous
subsets of positions can change. Regenerate the powers,
small transform twist and any lookup tables for the new
root. The full field and retained quarter stay on their
existing arithmetic plans. An implementation using the
sibling must feed the [corrected q image](gfn_discovery_lift_probe.md#replay-and-operation-cost).

## Cost and coverage

Using $51/32+(157.375+128)/w$ for the check and
$115.435318-105.765625$ for the [available operations](gfn_discovery_lift_radix.md#cost-and-decision)
gives the following arithmetic sensitivities. The last
column uses the improved B roots where appropriate.

| w | L | Check per word | Remaining per word | Unit positions covered across four runs |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 32,768 | 6.052734 | 3.616959 | 655,360 |
| 128 | 16,384 | 3.823242 | 5.846451 | 327,680 |
| 1,024 A | 2,048 | 1.872437 | 7.797256 | 40,960 |
| 2,048 B | 1,024 | 1.733093 | 7.936600 | 20,480 |

No search over support is needed in the detector. Any
nonzero syndrome can request exact restoration before
the next update. The bounds concern detection with
known support restrictions. Sparse decoding can return
an incorrect repair on a dense cluster. Keep the
[independent endpoint check](gfn_discovery_lift_blocks.md)
for errors outside these conditions. Which width wins
depends on measured traffic, cluster incidence and
restoration cost. No campaign speed credit follows.

## Reproduction

The replay checked 108 small cases against direct
enumeration. Each reported modular witness also passed
a Horner check and the original folded sum at both edges
of a strip crossing index zero at physical length.
Adding a single unit changed the expected group.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_strips.py
~~~

The expanded replay used 2.61 CPU / 2.65 wall seconds
and 115,490,816 peak resident bytes on one low-priority
M4 thread. The first pass used 2.12 CPU / 2.16 wall
seconds. No GPU work or new labels.
