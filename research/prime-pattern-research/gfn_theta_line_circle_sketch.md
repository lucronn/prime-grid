# Two affine interval sums that isolate one of three ranks

## Protocol before the small replay · December 21, 2026

Work on the [5,420,000-rank panel](gfn_theta_line_circle_joint.md)
and the [25-bit extension](gfn_theta_line_circle_cofactor.md)
with \(2^{23}\) ranks. Test recovering one position from
any nonempty set of at most three marked positions. Use one
affine sum over the full interval and one adaptive affine sum
over a single subinterval. Require at most 24 then 23 bits
in the first population, 25 then 23 in the second. Compare
to the [matching for two positions](prime_norm_window_wheel_pairwords.md)
and the [separate odd power sums](prime_moment_row.md).
A blank or four or more marks can use the sole proof attempt
and lose. Charge the entire event of four or more.

Predict that translating each rank by the panel size makes
the possible pair positions and possible triple positions
disjoint at any fixed first reply. Use a mean cut on triples
and a matched endpoint on pairs. Require one contiguous
second interval even when both types coexist. Include first
reply zero, reflection, repeated values of a tag in different
possible supports and endpoints. Reject on any erroneous
nomination under the promise. Expect failures with lower
precision and on stopping at a zero first reply.

Check every support through size three on panels of sizes
2 through 20, then 28 and 37 for transfer. Add physical-size
controls using fixed boundary indices and a deterministic
sample. Check projection modulo powers of two on literal
eight-form counts, including a split semiprime, an inert
square factor, primes unseen by the earlier 100,000 test and
an out-of-scope proper power. Test raw low-height digit
sums separately and verify the four-term rational stencil
for each interval against its full weight list.

Charge exactly one proof, independent replay, 75 days,
all acquisition and address arithmetic. Require a net
conditional score above .500087571661 at nominal and .99
density on each panel using the prior gate and execution
charges. On the larger panel test the uncorrected affine
sums with a separate .1000 debit for composite contamination.
Use only a tiny low-priority M4 run, target under one CPU
second. No physical prime labels, model fitting, GPU or cloud.

### Refinement after the first controls

At n equal to seven a singleton at zero was clipped by
the possible triple endpoint. Include a possible singleton
explicitly when trimming the interval. For raw digit
weights a high-digit carry on three marks required capping
the decoded count at three. Both fixes passed the small
replay. Now check the sharp maximum second-interval width
at the two physical sizes by witnesses and a proof. Use
Bernoulli splitting to improve the fourth-moment loss
and compare a single affine interval, allowing arbitrary
output precision and two proof guesses. Test all short
Bernoulli probability rows on the quarter grid through
mean 1.2 and the one-reply bound on all supports through
size twelve. Use the newer separate composite ceilings
.088118 for twelve single forms and .044546 at fourteen
fields. Preserve the original .1 sensitivity.

## A single second interval for all possible cardinalities

Index the n positions by \(0\le i\le h=n-1\). A mark
has value one and a blank zero. Let M be the least
power of two at least \(3n\), and D the least at least n.
The first reply is
\[
         R=\sum_{\text{marked }i}(n+i)\pmod M .
\]
The decoding guarantee is for one to three distinct marks.
For \(j=1,2,3\) compute \(S_j=(R-jn)\bmod M\) with
least nonnegative representatives. A feasible cardinality
j must have \(S_j\le jh\), and then its true sum of
indices is \(S_j\). Keep every j meeting this loose test.
There is no need to determine the true cardinality.

The tag interval \([n,2n-1]\) is sum-free modulo M.
Two tags add into \([2n,4n-2]\), and the wrapped portion
lies below n. Consequently a possible singleton excludes
a pair. Also no position of **any** possible pair belongs
to **any** possible triple with that same R. Canceling
a shared tag would equate a single tag and a pair sum.
These statements include repeated indices in the
feasibility test.

### Orientation and cut

If a pair is possible, reflect all indices by \(x=h-i\)
when \(S_2>h\). Otherwise, if both singleton and triple
are possible, reflect when \(3S_1>S_3\). With no reflection
use \(x=i\). In the reflected coordinate replace every
feasible sum by \(jh-S_j\). Below s, b and c denote the
oriented feasible singleton, pair and triple sums when
present.

* A pair has \(0\le b\le h\). Its possible positions
  fill \([0,b]\) when repetitions are allowed. Every
  possible triple position exceeds b by disjointness.
* Without a pair, a possible singleton accompanying a
  triple satisfies \(s\le\lfloor c/3\rfloor\) by orientation.

If a triple is feasible, use \(a=\lfloor c/3\rfloor\)
and \(C=n+a-c\). Query the sum of \(x+C\bmod D\)
on **one contiguous interval** \([l,a]\). When a pair
is possible put \(l=\lfloor b/2\rfloor+1\). Otherwise
put \(l=\max(0,c-2h)\) and decrease l to s if a possible
singleton is below l. The latter qualification protects
against wrap on panels with large \(M/n\).
From the response W compute \(z=(W-C)\bmod D\).
Nominate x equal to z when \(z\le a\), and \(n+a-z\)
otherwise. Undo the reflection.

For a triple the mean cut has either one or two marks
on the left, because the three ranks are distinct. The
lower endpoint retains every left mark of a triple.
One left mark gives its index directly. When two are
on the left and r is on the right, the code is
\(c-r+C=n+a-r\), in \([a+1,h]\). For a possible pair
the larger of its two indices is selected and gives z
directly. In fact the pair band ends below the triple
mean. A possible singleton is included and gives itself.

If a pair alone is feasible, query the larger member
using \([\lfloor b/2\rfloor+1,b]\) and \(C=0\).
If only a singleton is possible its address is already
known. The checker uses a harmless one-rank read here.
A zero first word can hide a valid pair or triple and
must continue through the same cases. On a blank,
overfill or invalid reply allow at most one nomination,
reject any out-of-range index and verify even a seemingly
valid candidate independently.

### Width and arithmetic shape

With both pair and triple feasible and no reflection,
\(c=M-n+b\), possible only for \(M\le4n-3\).
After reflection in the pair case, \(c=2n-1+b\)
since the original \(S_3=S_2-n\). For \(c=v+b\)
the queried width is
\(\lfloor(v+b)/3\rfloor-\lfloor b/2\rfloor
\le\lceil v/3\rceil\), by separating odd and even b.
A pair alone needs at most \(\lceil n/2\rceil\) visits.

Without a pair on these two panels \(3n\le M\le4n\).
If a singleton and triple coexist, before reflection
\(S_3-S_1=M-2n\). Thus in either orientation
\(s\ge c-2n\). The lower endpoint is at least
\(\max(0,c-2n)\) and the width at most
\(\lfloor 2n/3\rfloor+1\). The resulting maxima below
are attained by ranks \(\{0,1\}\) and \(\{0\}\)
respectively.

| n | First bits | Second bits | Second width | Total visits |
| ---: | ---: | ---: | ---: | ---: |
| 5,420,000 | 24 | 23 | 3,785,739 | 9,205,739 |
| 8,388,608 | 25 | 23 | 5,592,406 | 13,981,014 |

Let \(F(q)=\sum_N f(N)q^N\) have the required scalar
coefficient at each physical \(N_i=1+H(1+3i)\).
For an original-order interval ending at j of length m
with weights \(A-Bv\) at \(j-v\), \(B=1\) or \(-1\),
read the coefficient of \(q^{N_j}\) in the product of F
with the following polynomial at \(z=q^{3H}\):
\[
 \sum_{v=0}^{m-1}(A-Bv)z^v
 =\frac{A-(A+B)z+(-A+mB)z^m+(A-(m-1)B)z^{m+1}}
        {(1-z)^2}.
\]
There are four numerator terms, including when powers
coincide. Reflection changes the sign of B. This
does not force an explicit tag table, a full list of
positions or an enumeration of eight-way tuples.

## Which coefficient can supply the marks?

**Exact primitive counts.** Let X be the product of k
normalized primitive counts at one slot. With the
[eight forms](gfn_theta_line_circle_joint.md#one-support-containing-every-prime)
it is zero or \(2^{k(\omega(N)-1)}\). A prime gives
one and a surviving proper prime power would also give
one. The [112-million shift](gfn_theta_line_circle_output.md#completing-an-entire-progression-of-actual-norms)
and residue at three exclude such proper powers.
For other fields the same formula requires summing
primitive ideals over the complete class set up to
units and conjugation, with every prime slot split.

The pointwise projection
\[
              \frac{X(X-2^k)}{1-2^k}\pmod{2^{3k}}
\]
takes value one on primes and zero on all physical
composites. Indeed the first two roots give exact
zeros, and at \(X=2^{kj}, j\ge2\) the numerator
has binary valuation \(k(j+1)\). The odd denominator
is invertible. At k equal to eight this covers both
queries on the first panel. It fails at 25 bits for
\(X=65536\), where the output is \(2^{24}\). Multiplying
by \((X-2^{2k})/(1-2^{2k})\) increases the precision
to \(6k\), enough on the larger panel. The same
quadratic alone suffices for k at least nine with
the multiplicity hypothesis.

The eight fields are optional for this exact formulation.
Taking k equal to one and factors for roots zero and
\(2^j,\ 1\le j\le6\), normalized to one at one,
already gives 28 bits. The [earlier octic](prime_norm_window_wheel_pairwords.md)
does this with three variable products through 36 bits.
These are **coefficientwise** products. Multiplying
ordinary generating series instead would combine
different ranks and change the answer. Constructing
the projected coefficient stream or directly reading
the two weighted coefficients remains open.

**Uncorrected counts.** In the larger panel take the
ordinary representations from the [cofactor screen](gfn_theta_line_circle_cofactor.md).
If every prime has a normalized count of one at each
chosen field and no composite is positive in every
field, the raw joint product is the prime bit. Charge
a whole-panel bound on even one such composite.
This argument needs no multiplicity identity on that
exceptional event. It avoids the extra polynomial in X
but still needs a common-rank product or an equivalent
computation.

**Raw low-height digits.** In the exact primitive case,
the raw X already gives the prime bit modulo \(2^k\).
For a direct k-bit reader let
\(B=\lfloor(2^k-1)/3\rfloor+1\). Write each index
in base B, with d digits chosen so the highest digit
is at most \(u=\lfloor(n-1)/B^{d-1}\rfloor\) and
\(9u+3<2^k\). Add \(K=2u+1\) to the top digit per
mark. Each digit sum fits without overflow through
three marks. From the high sum w recover the count
as \(\min(3,\lfloor w/K\rfloor)\) because two or
fewer top digits sum below K before the offset. Subtract
the offsets, recover the exact rank sum and cut at its
mean. Repeat on the left to recover its singleton or
the complement singleton. This costs at most 4+4 bytes
for k equal to eight, 3+3 ten-bit sums at ten and 2+2
fourteen-bit sums at fourteen on either panel. Lower
digits repeat in blocks, so the four-term affine
stencil is lost. For example a low base-86 digit wraps
more than 63,000 times on 5,420,000 positions.

## Conditional probability and the one-query obstruction

Use the [fresh-column and independent-terminal model](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies)
with total mean \(np_b\le T\le1.2\) and no per-slot
equality requirement for the lower bound. First consider
the comparison population of independent Bernoulli marks.
Writing Z for their total, the fourth factorial moment
immediately gives
\[
 \Pr(1\le Z\le3)\ge1-e^{-T}-T^4/24 .
\]
The right side increases up to 1.2.

For a sharper bound replace one Bernoulli p
by two independent Bernoulli \(p/2\) variables. This
increases the blank probability. The chance of at least
four increases by
\[
       (p^2/4)\big(\Pr(J=2)-\Pr(J=3)\big)
\]
where J counts the untouched variables. Its probability
sequence is log-concave without internal gaps. Indeed
convolving such a sequence \(a_i\) with a Bernoulli
preserves log-concavity by expanding the neighboring
minor. The mixed contribution is proportional to
\(a_i a_{i-1}-a_{i-2}a_{i+1}\ge0\) from decreasing
ratios, including support boundaries. Start with the
point mass at zero. Were \(\Pr(J=3)>\Pr(J=2)\),
the first four probabilities would be nondecreasing,
giving mean at least 1.5 even conditionally through
three. The full mean is at most 1.2. Thus the change
is nonnegative. Repeated splitting converges to the
Poisson law of mean T by the generating function.
Consequently
\[
 \Pr(1\le Z\le3)\ge e^{-T}(T+T^2/2+T^3/6).
\]
The derivative is \(e^{-T}(1-T^3/6)>0\) here. Use
\(np_b\) and subtract the gate discrepancy
\(1.2^2/(2^b-1)\), execution .0040042001 and sampler
\(2^{-128}\) once per draw. This needs no assumption
on the concentration among groups. The two queries
are a single event on the complete input. Any extra
corruption or extraction failures must be paid as well.

| Input and rule | Nominal net lower | .99 net lower |
| --- | ---: | ---: |
| 26-bit exact, fourth moment | .511285642497 | .508252379512 |
| 26-bit exact, splitting | .517255132378 | .513945107900 |
| 25-bit exact, fourth moment | .604070678167 | .602970764969 |
| 25-bit exact, splitting | .642250231161 | .639420735617 |
| 25-bit raw, twelve forms, .088118 loss | .554132231161 | .551302735617 |
| 25-bit raw, fourteen fields, .044546 loss | .597704231161 | .594874735617 |

The original .1 sensitivity on the larger panel gives
at least .502970764969 at .99 even by the fourth moment.
The last two rows depend on the cofactor screen's
ordinary composite bounds. Union bounding leaves their
dependence with the number of primes unrestricted.

### One affine interval, even with unlimited output precision

For this upper bound specialize to equal independent
mark probabilities \(p\le1.2/n\). Preselect any single
interval of m ranks without access to the marks. Give
the decoder the exact count t on the interval and the
sum of their indices. This dominates an arbitrary
affine scalar sum there, including any precision and
any reduction of the final value. Permit two guesses
with only yes-or-no confirmation. Both guesses along
the all-negative path are fixed given the reply and
reader randomness.

For \(t\ge2\), conditional on this count all t-subsets
are equally likely. For one sum and one nominated
rank there are at most \(\binom{m-1}{t-2}/(t-1)\)
compatible successful subsets. Choose the other
\(t-2\) members, after which the sum forces the last,
and each successful subset has \(t-1\) such descriptions.
There are at most \(tm\) sums. The two guesses thus
succeed at rate at most \(\min(1,2t^2/(m-t+1))\le
4t^2/m\). The singleton term is at most
\(mp(1-p)^{m-1}\le e^{p-1}\). Two guesses off
the interval cost at most another \(2p\), by
independence. Since \(\mathbb E t^2\le mp(1+mp)\),
the whole success probability is at most
\[
             e^{p-1}+10.8p .
\]
An empty query costs at most \(2p\). Even adding
the gate discrepancy and giving free execution,
both physical panels are below .367883. A raw
word agreeing off a .1 exceptional event still
cannot reach half in this model. This bound allows
randomization independent of labels. Nonlinear tags,
independent coordinate reductions and prior information
about the input can retain more than count and sum.

## Prices and checks

Use zero prior exclusions, the [26-bit supply](gfn_theta_line_circle_output.md#which-rows-pass)
or the [25-bit supply](gfn_theta_line_circle_cofactor.md),
respectively. Both charge 75 days for generation,
incidents, recovery, retries and handoff. At twice
6.6899224 ms per full operation each base-three
deterministic test and independent replay costs up
to 7,390,834.534344016 modeled seconds. For one
nominee allow
\[
        S+2F+(n+W)V\le10295930.931\ \text{seconds},
\]
where S covers extra setup, checks, all acquisition
not included elsewhere and final decoding, F is
fixed work per query and V marginal work per visited
rank. W is the maximum second width. Without fixed
or excess costs this gives 1.11842524 and .73642233
seconds per visit respectively. Without marginal
costs the two calls can take 5,147,965.465 seconds
each. Relative to the [25-query policy](gfn_theta_line_linear.md#price-and-reproducibility)
on the same 26-bit slots at the same 112M shift,
92% fewer sequential calls
come at up to 3,785,740 extra visits and wider
weights. At equal F and V, the new query cost is
lower when \(23F>3785740V\). Against the [170M shift](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
with equal setup include another 1,552,061.9968
seconds on the right for the longer proof and replay
at the 112M shift. Equality of unit costs
for these different query types is unmeasured.

A scalar evaluator at these prices is unresolved.
A direct coordinate sweep still visits more than
\(2^{166096400}\) positions at one physical norm.
Explicit tag generation is unnecessary for the two
affine sums. Obtaining the coefficients, applying
any common-rank multiplication or projection, and
performing the two interval contractions must all
fit the same budget. No campaign credit, 0% and
1.0000× against the [matched comparison](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
Next test a pair of affine contractions of the
[single-series Dirichlet logarithm](gfn_theta_line_circle_orbit.md), charging every
weighted rank, denominator and truncation error.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_sketch.py
~~~

The [checker](gfn_theta_line_circle_sketch.py) passed
the following exhaustive cases after the two fixes
above. Misses in the shorter encodings use the same
decoder with one fewer bit. They test this code only.

| Panel sizes | Supports | Zero first replies | Short first misses | Short second misses |
| --- | ---: | ---: | ---: | ---: |
| 2 through 20 | 7,524 | 137 | 2,056 | 1,484 |
| 28 and 37 | 12,155 | 122 | 3,705 | 2,149 |

There were 721 misses on four marks through size
twelve. The two layouts passed another 687 and 641
physical-width address sets, including the maximum
width witnesses. All raw digit checks and finite
stencils passed. Literal counts at all eight forms
selected all 55 split primes from 100,001 through
300,000. At \(2753\cdot6689,\ 2753\cdot3^2,\ 2753^2\)
the outputs were 0, 0 and 1 as expected, including
the proper-power failure outside the progression.
All 48 Bernoulli split identities on twelve probability
rows and 66 single-interval incidence bounds passed.
No fitted or physical prime rates enter these tests.

The final M4 thread used .24 CPU / .25 elapsed seconds.
Including failed controls and the previous replay,
.67 CPU / .77 elapsed seconds, peak 22,642,688 bytes.
An independent check grouped 13,331 nonempty supports
of size at most three at n from 2 through 14, using
first moduli \(3n,3n+1,4n-1,4n,4n+1,6n-1\) and the
first eligible binary width, and second modulus n.
Each of the 2,578 first-reply groups gave a common
address for each second reply, including 2,398 aliases
and 359 zero-first supports. This took .05 CPU / .06
elapsed M4 seconds with 16,908,288 bytes peak. The
separate price check caught the difference in proof
charges between shifts.
No GPU, cloud or physical tests.
