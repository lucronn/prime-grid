# A joint parity signal with hidden singleton identities

## Protocol before price and success calculations · December 24, 2026

Test a possible escape from the [local disclosure bound](gfn_family_four_isolate24.md).
Permit a single response combining many different late
divisor positions. Give it only the hit vectors, with at
least two compatible isolated-hit inputs for every response
at each position after every other input is fixed. Start
with the [uniform exponent model before fixing signs](prime_thirteen_four_cross.md#one-prime-with-shared-coordinates).
At each position $q=1+2^{24}t$, use probability $1/(2t)$
per product, joint hit probability at most $256/(2t)^2$,
and independence between positions. Require full support
for singleton strikes. A separate counterexample will test
fixing signs so some products are ineligible.

Take 1,769,472 targets from the 84.5625-bit plan in four
blocks of sizes $2^{20},2^{19},2^{17},2^{16}$. Give away
the paid screen as in the [one-year upper bound](gfn_family_four_prefixfloor24.md).
Use 256 chunks of positions, each at nominal expected hit
count $h=-\log(2p)/256$ per row with $p=4.45\cdot10^{-7}$.
Allow one position of overshoot per chunk. Give each final
survivor a private independent terminal coin of probability
one half. This is a fully specified **model** for comparing
signals. The total hazard and terminal coin need empirical
support before any inference about real primes.

For each chunk and block, compute the parity of the hit
count at each label. Toggle one more bit at the bitwise
XOR of all hit labels, counting repeats. Return only that
corrected vector. Rank products with all corrected bits zero
first. Count success only on runs where at most eight such
rows remain and at least one really wins. Verify local
ambiguity by enumeration including empty and multiple hits.
For an exact independent Poisson surrogate first bound
missed winners, extra list members and list overflow.
Bound the difference from the shared-coordinate model via
single-hit coupling, and charge available stock using the
[40-bit mean and variance](gfn_family_four_even_census.md#conditional-supply-and-price-ordering).
Require a lower bound above .50 to establish a separation
from the local response model. Compare with a random list,
pair ambiguity, true uncorrected parity and exact hits.

For a second feasibility test charge eight full tests,
terminal copies and an independent replay. Calculate how
much time remains for the entire signal, including obtaining
the inventory. Compare with the actual deferred price,
including setup, incidents, recovery and verification, and
with a lower bound on the number of positions even under
an oracle supplying all progression primes already sorted.
A separation is an observation about information. Credit
a search saving only with a working way to generate the
signal that beats the complete search comparator. Use one
local CPU thread and short exact checks, no new labels,
actual deep gates, GPU or cloud allocation.

### Follow-up protocol after the corrected parity calculation

The independent check and the original calculation both
gave a success floor above .543. Summing over all integers
already requires more than $2.149\cdot10^{30}$ positions.
Brun–Titchmarsh puts the count for this particular signal
above $10^{19000}$. Now drop the form of the signal and
allow exact observations of any adaptive set of R distinct
prime positions, simultaneous reporting across positions,
any number of revisits, and unconstrained choice of output.
Hold all terminal coins private and keep the original
$4.54\cdot10^{-7}$ prior ceiling. Test how large R must
be at 8 and 17 complete jobs, and at 1,287 and 1,504
optimistic early exposures. Compare uniform exponents and
fixed signs. Use a uniform count cutoff $Y=10^4 R$ and
check adjacent powers of ten for the first failure of
this upper bound. Confirm adaptive selection by exhaustive
small hidden-gate controls. Distinguish the number of
positions on which a signal depends from the expense of
evaluating a hypothetical formula for the entire signal.

## Result of the information test

Eight full tests give at least **54.3053%** success in
this oracle model, including the modeled risk of insufficient
inventory. An independent computation using the joint count
improves the bound to **54.3067%**. At the same prior a
random eight have probability at most .000356%. A local
signal that never singles out a strike has a ceiling of
4.596% for eight under the looser prior and stock ceilings
of the [interleaved calculation](gfn_family_four_isolate24.md).
The unsigned model uses $2t$ in place of t there, so its
error terms are smaller. The latter bound gives the local
selector unlimited time to collect its answers.

Computing the joint signal by visiting its divisor
positions requires **more than $10^{19000}$ prime
positions**. Even granting the entire screen to 84.5625
bits, the one-year budget after eight ideal proofs and
one independent replay has only 15,352,959 seconds left.
The construction shows a difference between local and
joint information. It earns zero search savings.

## A joint response can hide every singleton identity

Number the rows in each block from zero. For each chunk
write v for the vector of hit counts modulo two and
$H(v)$ for the bitwise XOR of indices with a set bit.
Report $v\mathbin{\mathrm{xor}}e_{H(v)}$. This rule includes
the zero label, even on an empty chunk. A singleton on
label zero therefore gives the all-zero vector.

Hold every other gate fixed and put $h_0=H(v)$ for their
contribution. Adding a singleton at x changes the result to

$$
 v\mathbin{\mathrm{xor}}e_x
 \mathbin{\mathrm{xor}}e_{x\mathbin{\mathrm{xor}}h_0}.
$$

For $h_0\ne0$, interchanging the two indices gives exactly
the same output. At zero every x yields v. Each block is
closed under XOR. This argument includes any number of
hits in the other gates. Every singleton has positive mass
by the pair bound. Any outside rows not used by the oracle
may be omitted from the input universe, or grouped together
if at least two are active. The [primary checker](gfn_family_four_parityhint24.py)
exhausts 276 slice backgrounds and 65,808 explicit sequences.

This fails if different gates allow different sets of
singleton indices. With four labels, background bit 1
set and only 0, 2 and 3 active, the three output masks
are 1, 14 and 14. Label zero lost its partner. Omitting
the correction altogether reveals the identity of every
singleton on each slice. Returning the chunk vectors is
a joint computation. Reading all the individual strikes
first would reveal their identities to the implementation.

## Probability calculation

Set $M=1769472$, $p=4.45\cdot10^{-7}$, $B=256$ chunks
and $h=-\log(2p)/B$. Conditional on the initial list, use
the disclosed model for primes $q=1+2^{24}t$ from
$T=405946879917\cdot2^{22}$ onward. In the unconditioned
exponent model all primitive rows are active. Affine
congruences modulo $2t$ give hit probability $d=1/(2t)$,
and the two-row minor bound gives joint hit probability
at most $256d^2$. The full input is the vector of product
strikes for each such q. Independence is assumed between
different q. Use successive positions until each chunk
has sum of d at least h. The possible overshoot is
$1/(2T)$ each. The harmonic series over that progression
diverges, but the construction is only a proposed observation
law. It does not establish an actual sequence of independent
arithmetic outcomes up to the end of the last chunk.

### Coupling to independent counts

Use one categorical variable per position with each
singleton having mass d and the blank having mass $1-Md$.
The distance in total variation to the real gate model
is at most the expected number of hits on multiple-hit
outcomes. This equals the total singleton mass deficit
and is at most $256M(M-1)d^2$. For independent Poisson
counts with mean d it is at most $M^2d^2$, by the same
argument counting repeats. Summing $d^2$ over all integers
from T gives at most $1/[4(T-1)]$. Thus a coupling to
independent Poisson counts fails with probability at most
.000118150. Removing excess count intensity to reach
exactly h costs at most $MB/(2T)<1.34\cdot10^{-10}$.
The direct check uses the common blank and singleton
masses instead, reducing the first bound to .000117690.

The [existing conditional stock proof](gfn_family_four_even_census.md#conditional-supply-and-price-ordering)
gives mean at least 1,844,326 at 85 bits and variance
at most $.874093\cdot4093353$. By nesting and Cantelli
the risk of fewer than M at 84.5625 is below .000638161
including the sign-sample debit. We first condition on
adequate stock and a fixed choice of products independent
of future gates. No new screen outcomes were opened.

### Missed primes and spurious candidates

In the surrogate each count is independently Poisson with
mean $h=.0544220483368$ per row and chunk. Write
$q_0=(1+\exp(-2h))/2=.948435115826$ for the probability
of even count. The number with no hits has mean
$M e^{-Bh}=1.57483008$, and each such row has an
independent one-half chance of winning. Thus at least
one winner occurs with probability
$1-(1-p)^M=.544980596188$. The number of rows with
every count even is binomial with parameters $M,q_0^B$,
with mean 2.300359899 rounded up. Its probability of
exceeding eight is below .000642272.

To bound the change from the extra toggle, fix a label i
of an m-row block. Conditional on its own counts, the
XOR of the remaining labels in one chunk has each point
probability at most
$D_m=1/m+\exp(-(m-2)h)$. Indeed any nontrivial binary
character is negative on half the labels. Removing i
leaves at least $m/2-1$ negatives. Each contributes
$\exp(-2h)$ to the expected character. Fourier inversion
on the binary cube gives the bound, including at zero.

A true winner can be hidden only if a toggle selects it.
Summing $mpBD_m$ over the four blocks bounds the expected
number hidden by .000455681. To add a row that was not
already all even, at least one odd chunk must toggle it.
Every other chunk may be even or corrected from odd.
Independence across chunks bounds the expected additions by

$$
 \sum_m m B(1-q_0)D_m
 \left(q_0+(1-q_0)D_m\right)^{B-1}<.000072384.
$$

Charge every realization with any hidden winner, an extra
candidate, overflow, insufficient inventory or a coupling
error as a failure. No independence between these events
is needed. The resulting lower bounds, rounded down, are
.54418405 for exact no-hit flags, .54358201 for the raw
parities and **.54305395** for the corrected parities.

The [second implementation](gfn_family_four_parityhint24_check.py)
uses fixed-point integer arithmetic and the exact root
$(2q_0-1)^{128}=2p$. It verifies the Walsh formula on
84 probabilities. With $r=q_0^B$ it combines winner
existence and the raw list cap in a single probability

$$
 \sum_{j=1}^8 {M\choose j}
 \left(r^j-(r-p)^j\right)(1-r)^{M-j}.
$$

This exceeds .54435180437. Expanding the powers before
charging additions and using the common-mass coupling
and integer inventory threshold gives .543067911726
rounded down. The measured controls are on tiny systems.
Neither estimate measures a prime fraction at the target.

## Required support and computation

Even granting every integer t as a progression position,
the first R consecutive integers maximize the available
harmonic mass. Integration requires
$R\ge(T-1)((2p)^{-2}-1)>2.1495\cdot10^{30}$.
A separate wheel allowing 5,760 residues in each 15,015
consecutive integers already forces more than $10^{48}$
positions. The stronger bound below uses only progression
prime counts and applies even to irregularly spaced choices.

Let $A(x)$ count t up to x with $1+2^{24}t$ prime.
[Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
gives $A(x)\le4(x+2^{-24})/\log x$ for $x\ge T$.
For any R chosen positions and $Y=10^4R\ge T$,
partial summation through Y and a separate bound $R/Y$
for the remaining positions give

$$
 \sum_t t^{-1}\le
 H(R)=4(1+2^{-24}/T)
 \left[\frac1{\log Y}+\log\frac{\log Y}{\log T}\right]+10^{-4}.
$$

For $R=10^{19000}$ this gives $H(R)/2<13.898645$,
below the required 13.932044. The calculation already
grants all sorted primes for free. It counts the number
of relevant positions. It does not impose a cost on a
formula that could sum their effects without visiting them.

### Any signal reading R distinct positions

Drop the XOR rule and reveal **all** strike vectors at
each visited position, even when only a function of many
vectors is requested. The set for a joint request must
be determined before seeing its new inputs. Permit any
adaptive order or revisits. Count every position whose
outcome helps choose the next input, including any
precomputed index answering the request. Later unseen
positions remain independent given the explored record.
Force binary tests to report misses and use their slate.
For d = 1 with fixed signs or 2 without, the prior
upper bound $u=4.54\cdot10^{-7}$ on a row can increase
by at most the reciprocal of its survival probability
on all revealed gates. This is true even if every
revealed gate on it passes. Hence at k choices

$$
 \Pr(\text{any winner})\le
 k u \exp\{H(R)/d+1/(T-1)\}.
$$

The remainder sums the log-series error over all t.
Hidden terminal coins and independence between unseen
positions are essential. Only the original prior is
capped. This argument allows the selected probabilities
to change after new information is revealed.

The [support calculation](gfn_family_four_positions24.py)
checks adjacent integer exponents with interval arithmetic.
Each entry is the largest a where this particular bound
rules out half odds at $R=10^a$. A larger value still
requires a construction. The finite audit covered 1,680
observed histories and 10,080 choices of one or two rows.

| One-year allowance | Fixed signs | Uniform before signs |
| --- | ---: | ---: |
| 8 full jobs | 346 | 6,759 |
| 17 full jobs | 286 | 4,635 |
| 1,287 early decisions | 94 | 528 |
| 1,504 decisions without proof | 90 | 488 |

Thus even disclosing every effect of $10^{94}$ distinct
positions to an ideal early predictor with verification
gives at most .496623 discovery probability with fixed
signs under this prior model. A formula for the joint
effect, or information beyond the independent gate law,
would be needed to proceed cheaply.

### Reproduction and billing

Use the [pinned single-thread environment](gfn_family_four_crowd24.md#replay-and-cost).

~~~sh
nice -n 19 python -B gfn_family_four_parityhint24.py
nice -n 19 python -B gfn_family_four_parityhint24_check.py
nice -n 19 python -B gfn_family_four_positions24.py
~~~

On the M4 the primary check took .30 CPU / .40 wall
seconds, peak 45,760,512 bytes. The independent check
took .08 / .11 seconds and 18,120,704 bytes plus .03 CPU
seconds for its pilot. The support test used .23 / .23
seconds and 44,318,720 bytes. No GPU, cloud allocation,
prime labels or reserved positions.

The 187.55372-day illustration charges each of eight
full tests 332,192,639 steps at 5 ms plus three 32.214769 s
terminal checks, then one 2,916,162.38575408310 s replay.
This favorable allowance waives the inventory, retries
and signal costs. The [actual deferred model](gfn_family_four_deferred.md#equal-odds-cost-analysis)
alone charges over 1,537 years for timed late screening
and batches before any selection. The complete projected
quote of 91,899.291 conditional T4-years includes setup,
recovery, 1,545,090 primaries, 3,078,064 grants, proof
and verification. No implementable shortcut has earned
a reduction against that quote or against the separate
93,490.705158-year working schedule.
