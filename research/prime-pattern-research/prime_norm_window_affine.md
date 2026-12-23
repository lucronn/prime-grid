# A direct search with arbitrary clustering and a GRH supply

## Protocol · 2026-12-20

Use the [positive reciprocal line](prime_norm_window_reciprocal.md)
and the [odd affine sampling lemma](quadratic_line_stride.md).
First reproduce the independent prime-researcher's proposed
six-block schedules on \(2^{2075}\) raw indices with a single
global density assumption \(3/(332192809\log2)\). The
agent found a length of 8,972,000 at TF57 then TF63 or
TF62, margin one and 3 or 6 µs per sieve prime. Verify
the adjacent scores, try a 10% density loss and a control
against the pair bound for unwrapped progressions.

Next remove that density assumption at the cost of dense
digits. Fix \(r=166096404,\ \lambda=175,\ X=2^{2r}\),
\(D=2^{r-\lambda},\ g=r+\lambda-3=166096576,\ R=2^g\).
Use all \(N=X+D(3+6x)+1\) with \(0\le x<R\).
Try a two-endpoint count under Dirichlet GRH, a single
small discriminant after an Euler power, and a separate
base-6 replay. Target a conditional density floor of
\((1-2^{-80})3/(332192809\log2)\). Require all labels
to have 100 million digits, no prior exclusions, and a
complete proof cost including small multiplications.
Compare a free linear price and .001 seconds per addition.
Test both Euler criteria on miniature power-of-two ranges,
a false split control and all dense top-word reductions
on small instances. Keep all production candidates and
predictive confirmation sets untouched.

For either family use independent uniform starts and odd
slopes, with fresh 128-bit ordering keys. Apply the
[wrapped dispatch and truncation bound](prime_near_affine_trials.md)
with one root per prime from five. For \(n\) slots and
\(t=j\log2\) use survivor upper mean
\(n[3/(1.781(t-.5/t))+10^{-16}]\), charge the expected
loss above a cap of the upper mean plus \(c\) times its
square root rounded up, and debit \(2^{-16}+2^{-70}\)
per block. Take .002002 globally. Charge all draws,
sieve primes, attempted tests and a separate verification,
even across overlapping blocks.

For the dense line take 4–12 independent equal-size blocks,
lengths in thousands through \(2^{24}\), \(c=1,2,4\)
and depths 40 through 54. Use any shallower or equal first
depth. Price 13 and 26 ms per prime for streaming both
2,595,259-word inputs. As an alternative, reduce both
coefficients by a product and remainder tree and reconstruct
the rotation using just the residues and two leading words.
Try depths 40 through 63 at 10, 30 and 100 µs per prime
for the entire setup. These are cost scenarios. A faster
scenario needs independent timings before any production
claim. Compare with the streaming price and the earlier
sparse projection, including the cost of each full proof.

Measure the tree alone on public consecutive primes below
\(2^{50},2^{63}\), with 512, 2,048 and 8,192 leaves,
a fresh random pair of words at a width rounded up to
64 bits above the root product and seed 248. Run three
passes each on one low-priority M4 thread, time construction
and both descents, and check every leaf by Horner or direct
remainder on short inputs and a reproducible subset of
the longer ones. Verify the full rotation and direct hits
on small fresh examples, including powers of two, low-word
borrow, zero and endpoint strikes. Compare exact formulas
to dropping the high start word.

For every block charge 4,660 CPU seconds for startup and
publication, 80 seconds per started 41,524,201 random bytes,
.0010003 seconds per raw slot and 12.5 ns per integer up to
the cutoff. With \(C=\lceil2^j(1+1.5/t)/t\rceil\), bill
the setup price on all \(C\) primes and .25 µs per proposal
through \(\lceil65536(3.5n+C n^2/2^{64})\rceil\).
Use 3.33 in the sparse agent's calculation with upward
\(10^{-14}\) padding on count and proposal ceiling.
Prepay one CPU second per primary. Use the previous
maximum-suffix T4 clock with 75 days reserve, one second
per T4 handoff and .0066899224 seconds per square.
Report the grid policy, adjacent lengths and price limits.

### Refinement after the full-digit calculation

The 10 µs tree projection costs 153,668.43–176,447.79
years when every digit can trigger a multiplication. The
streaming 13 ms case costs 185,157.06–212,202.90.
Preregister a tighter digit count on the same dense draw.
Since \((u-1)/2=1+3x\) is uniform modulo \(2^g\),
test a cap \(g/2+2^{17}+3\) for the number of nonzero
low digits of the exponent. Use a union bound over all
raw slots, without conditioning on survival or primality.
Allow block failure for any excess. Verify the exact lower
word histogram and upper carry on miniature populations,
including the bit forced by oddness. Recheck both grids at
.001 seconds, keep the same handoff charge for building a
label, popcount and discriminant, and challenge the timing
with a higher price for the whole setup. Also test a
weighted-proof schedule in which the replay uses the same
digit cap. Both certificates must remain deterministic.

## Results

With the wider family, **Dirichlet GRH supplies the prime
count**. The modeled 50% price is **153,668–165,077 years**
at 10 µs per sieve-prime setup, or **185,157–198,490 years**
with a 13 ms streaming setup. These prices include proof,
separate verification and the digit allowance below.
The hardware and execution model is conditional. Arbitrary
clustering is allowed. The earlier 138,222-year schedule
uses a different population and assumes independent flags.

### Prime count on the wide interval

With the parameters above \(6DR=3X/4\). The full set of
\(R\) labels is a single reduced class of modulus \(6D\)
in \((X+3D,X+3D+6DR]\). Indeed \(N=17\bmod24\)
and \(N=1\bmod D\). The largest label is \(7X/4-3D+1\).
Both \(X=2^{332192808}\) and \(2X\) are strictly between
\(10^{99999999}\) and \(10^{100000000}\).
There are no prior exclusions.

Under Dirichlet GRH apply the [explicit cyclotomic
two-endpoint estimate](quadratic_line_radius_strip_grh.md)
with \(\varphi(6D)=2D\). Both endpoints are below \(2X\)
and the modulus is smaller than either endpoint. The log
integral difference divided by \(2D\) is at least
\(3R/\log(2X)\). The combined error is bounded by
\(2\sqrt{2X}\log(2X)<2^{r+30}\). Dividing by \(R\)
gives absolute error below \(2^{-142}\), inside the
relative slack at
\[
  \rho=(1-2^{-80})\,3/\log(2X)
                 \simeq1.3028834476266\cdot10^{-8}.
\]
This gives over \(2^{166096549}\) prime labels under
GRH. On the short \(2^{2075}\) population the same
calculation cannot supply a positive count. For its separate
sensitivity calculation assume \(3/\log(2X)\) directly,
giving more than \(2^{2048}\) indicated primes.

### Deterministic test and a tiny residual calculation

The Euler powers at 3 and 6 both give minus one on every
prime label by the residue modulo 24. Conversely, passing
either forces each prime factor to be one modulo \(D\):
the two-part of \(N-1\) is exactly \(D\), so the order
of the base modulo each such factor contains that two-part.
A composite then splits as \(N=(1+aD)(1+bD)\) with
\(a,b\ge1\). Now
\[
 ab<2X/D^2=2^{351},\qquad a+b\le ab+1\le2^{351}<D .
\]
Compute \(t,s\) as the quotient and remainder on dividing
\((N-1)/D\) by \(D\). They must be \(ab,a+b\). A split
exists exactly when \(2\le s\le t+1\) and \(s^2-4t\)
is a nonnegative square. The square root has the same
parity as \(s\) and both recovered roots are positive.
Thus a pass with no split proves primality. Comparing
the high bits of \(s\) first reduces the square check
to at most 703 bits. Neither GRH nor a statistical
screen enters this certificate.

The exponent \(2^{2r-1}+uD/2\) uses exactly 332,192,807
squares after the leading bit. The low coefficient
\(u<2^{g+3}\) costs at most \(g+3\) multiplications by
3 for the primary or 6 for the independent replay. A
tighter calendar follows from the actual draw. Each raw
\(x\) is uniform, so the low \(g\) bits of \(1+3x\)
are uniform by odd multiplication. Its high quotient
is at most two. Since \(u=1+2(1+3x)\), its weight is
at most a binomial \((g,1/2)\) count plus three. Use
\(h=g/2+2^{17}+3=83179363\). Hoeffding and a union bound
over all raw slots give
\[
  \Pr(\exists\,\operatorname{wt}(u)>h)
   \le 12\cdot2^{24}\exp(-2\cdot2^{34}/g)<2^{-260}.
\]
The bound precedes selection and covers both paths on
every attempted label. Debit that risk once, allowing
failure if the budget is exceeded. A weight check is
needed only when building an attempted exponent.
At .001 s per modular addition, two for 3 and three for
6, the priced primary and replay including T4 handoffs
are 2,388,703.826669 and 2,471,883.189669 seconds rounded
up. The model charges reduction inside the square price.
The dense modulus may have a materially different cost
in actual hardware.

### Which random slopes suffice

For each block draw \(A\) uniformly modulo \(R\) and
\(B\) uniformly odd, independently. Use the first \(n\)
positions of \(x_i=[A+iB]_R\). Each position has inclusion
probability \(n/R\) and every distinct pair has inclusion
probability at most \((n/R)^2\) by the [two-adic pair
count](quadratic_line_stride.md). This applies to any
fixed set of flags.

Wrapping is essential to that result for this class of
panels. Suppose an unwrapped arithmetic progression of
length \(n\) inside \([0,R)\) had both inclusion properties.
Given that zero is present the positive step is some
\(1\le d\le m=\lfloor(R-1)/(n-1)\rfloor\).
Write \(q_d\) for its conditional probability. Then
\(q_d\le n/R\) from vertex \(d\), and
\(q_d+q_{2d}\le n/R\) from vertex \(2d\) when \(2d\le m\).
Pair the disjoint indices \(d,2d\) for \(m/4<d\le m/2\).
Summation gives
\[
 1\le(n/R)(m-\lfloor m/2\rfloor+\lfloor m/4\rfloor)
 \le 3n/(4(n-1))+n/R<1
\]
at these widths and \(n\ge5\). This obstruction holds
for every distribution over unwrapped progressions.
It concerns the stated pair lemma.

At \(p\ge5\) there is one forbidden global residue
\(r_0=-(X+3D+1)/(6D)\bmod p\). The prime divisors 2
and 3 never strike. An ordinary rank residue will not
handle wraps. For example, modulo 16 with start zero
and step 5, residue zero modulo 5 occurs at the first
four ranks and fails at rank four. Use the exact
[Farey intercept and three-gap dispatch](prime_near_affine_trials.md)
with the single root. In particular, if
\(\lfloor(A+iB)/R\rfloor=\lfloor(a+ib)/q\rfloor\)
on the prefix, verify each proposal by
\[
   c+id-\lfloor(a+ib)/q\rfloor=0\bmod p,\qquad
   c=(A-r_0)/R,\quad d=B/R\bmod p .
\]

### Reconstruct the top word from a remainder tree

For \(F=2^{64},\ M=R/F,\ H=\lfloor A/M\rfloor\), set
\(k=[(r_0-A)/R]_p\). The rotation intercept is
\(Y=[(A-r_0)/p]_R\), so \(pY=A-r_0+kR\).
The right side is nonnegative since it is a multiple
of \(p\) greater than \(-p\), and is below \(pR\).
For \(p<M\) one has the exact identity
\[
  \left\lfloor Y/M\right\rfloor
    =\left\lfloor(kF+H)/p\right\rfloor .
\]
Indeed the omitted remainder \(A\bmod M-r_0\) is strictly
between \(-M\) and \(M\). A negative borrow can change
the quotient only if \(p\mid kF+H\). In that case the
remainder is divisible by \(p\) and greater than \(-p\),
hence nonnegative. Use the same expression for \(B,0\).
Both setup residues \(c,d\) are simply minus the respective
carries modulo \(p\).

This permits one balanced tree of products of sieve primes,
a reduction at the root for each full coefficient, and two
descents by child remainders. Only the two public high words
and two leaf remainders are needed for the formula, plus
\(R\bmod p\) and \(r_0\) from short binary powering. Pad
the last batch by factors of one and skip those leaves.
Both first reductions, tree construction, descents, powers,
inverses and all three rotation minima must fit the whole
setup price in the calendar.

### Sampling loss and costs

For \(t=j\log2\), the complete-period survivor fraction
is \(3V_{2^j}\), with \(V_y=\prod_{p\le y}(1-1/p)\).
Apply the [finite counts](prime_norm_window_reciprocal.md)
on the **whole** population. Through TF63 the local mass
is below 3.33 and the prime count below \(2^{58}\).
The 31/32 Bonferroni and CRT error is at most
\((3.33^{32}+33\cdot2^{58\cdot32-2075})/32!<10^{-16}\).
At every tested depth there are more than \(R/32\)
survivors. The upper mean \(\mu\) in the protocol follows
from the Euler product bound. The pair lemma also bounds
the variance by the actual mean.

Fix any subset of \(\lceil\rho R\rceil\) true primes,
where \(\rho\) is the designated density. With \(z=n\rho\)
the chance to sample one is at least \(z-z^2/2\) by
Bonferroni and the pair lemma, since the rounded mean
is still below one. Randomly truncate the survivors to
\(\lceil\mu+c\sqrt\mu\rceil\). The [expected lost fraction
argument](prime_near_affine_trials.md) bounds the chance
of losing a specified present prime using just the
survivor mean and variance. The resulting block credit is
\[
 \max\left(0,z-z^2/2-
       \frac{\sqrt{1+c^2}-c}{2(\sqrt\mu+c)}
       -2^{-16}-2^{-70}\right).
\]
The last two terms cover exceeding the proposal budget
by Markov and a random-key tie by the union bound. For
one prime the expected proposals are at most
\(n/p+n^2/2^{64}\) from the uniform offset and padded
rotation. The summed charge follows from the local mass
bound. Multiply failure bounds across independent block
draws even if individual labels recur. Debit .002002
for execution, and \(2^{-260}\) when using the digit cap.

Use the CPU charges in the protocol. If \(C_i'\) is the
cost to prepare block \(i\) and \(m_i\) its padded test
count, the completion time before reserve and replay is
\[
   \max_i\left(\sum_{j\le i}C'_j+
           T_{\rm primary}\sum_{j\ge i}m_j\right).
\]
The first block includes all CPU launch seconds. This
assumes one second covers label construction, weight and
split checks at launch, and that the fixed startup covers
the two long-coefficient Farey computations and indexing.
The T4 uses its own one-second handoff. Pad every empty
test slot, add an independent replay and 75 days, and
divide by 365.25 days per year. The replay script also
checks this makespan by a forward recurrence.

A possible memory allocation uses the [odd stream](prime_near_enumerate.md)
through TF63 at under 1.4 GiB with 25 ns per odd input.
Allow 768 MiB for up to twelve blocks of 32-bit indices,
480 MiB for their retained starts and slopes, 768 MiB
for two key-ordering buffers, and 2 MiB for the active
bitmap. With \(2^{20}\) primes per tree, each product
level needs at most 8 MiB of limb data, one word per
descendant leaf, or 168 MiB for 21 levels. Two descents
with two live levels each take at most 32 MiB more.
This leaves over 400 MiB under 4 GiB for scratch,
metadata, input reconstruction and working buffers using
a packed implementation. The Python pilot uses small
batches. No claim about peak memory for a full-size
library implementation follows from that pilot.

### Prices, checks and limits

| Assumption and setup | Zero linear seconds | .001 s all bits | .001 s capped |
|---|---:|---:|---:|
| Sparse global density, 3 µs | 149,513.97 | 149,514.24 | same |
| Sparse global density, 6 µs | 151,842.53 | 151,842.81 | same |
| Sparse density down 10%, 3 µs | 165,949.63 | 165,949.94 | same |
| GRH, 13 ms streaming | 185,157.06 | 212,202.90 | 198,489.02 |
| GRH, 26 ms streaming | 188,938.15 | 216,507.02 | 202,515.16 |
| GRH, 10 µs tree | 153,668.43 | 176,447.78 | 165,076.08 |
| GRH, 30 µs tree | 157,619.98 | 180,467.47 | 168,813.67 |
| GRH, 100 µs tree | 162,442.69 | 186,025.39 | 174,192.74 |

The sparse 3 µs policy uses 383,255 first attempts
and five times 346,763 later ones. Its two adjacent
scores at lengths 8,971,000 and 8,972,000 are .499967712571
and .500006394042. The 6 µs policy uses 352,354 per
later block. These results reproduce the independent
prime-researcher calculations. The rate assumption on
the sparse line is unverified.

The best 10 µs dense policy uses four blocks of 13,484,000,
margin one, TF57 then TF62, paying 575,821 first attempts
and three times 529,388 thereafter. The scores at the
preceding thousand and selected length are .499987685833
and .500013177967. The 13 ms case uses six blocks of
8,969,000 at TF46 then TF51 with free linear work, and
seven of 7,676,000 with margin two at the higher price.
The 100 µs capped winner changes to seven blocks of
7,690,000 at TF53 then TF58, with net .500000428848.
A separate scalar implementation reproduced the streaming
and tree grids, including the 10 µs capped winner.

For a one-year comparison give a selector the whole TF63
list for free and hide a uniformly chosen subset of exactly
\(\lceil\rho R\rceil\) flags among it. On any all-miss path
with at most ten picks the next success probability is at
most
\[
 \frac{\rho+2^{-100}}{3/(1.782(t+.5/t))-10^{-16}-2^{-100}},
 \qquad t=63\log2 .
\]
This covers rounding and previous removals. Some fixed
placement does at least as poorly as the average. At most
ten or nine paid primaries fit after replay and reserve.
The corresponding gross chances are below .000003381
and .000003043. Achieving .502002 gross with a common
conditional rate needs .0673413 or .074538, a factor
above 199,209 or 220,498 over this model. These limits
use only the list and trial outcomes. A predictor with
additional arithmetic information could change the odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_affine.py
~~~

The [replay](prime_norm_window_affine.py) checked 10,528
labels with 1,798 primes, 35 actual small splits and 1,024
planted splits. Rejecting on small sum alone would discard
380 miniature primes. No miniature composite passed an
Euler power. The digit check covered 32,764 words.
There were 2,880 rotation comparisons with 23,165 true
hits, 4,052 extra proposals and 1,113 borrow cases.
Dropping the high word changed 1,379 offsets.

The first complete tree replay measured .701, 1.078,
1.753 µs per prime at 50 bits and .814, 1.422, 2.213
at 63 bits for the three successive sizes. Direct checks
covered 1,152 leaves. The largest product is below
516,096 bits, under 1/321 of a production coefficient.
The first two full input reductions, the upper levels
of a large tree and complete per-prime setup throughput
remain unmeasured. The streaming 13 ms scenario likewise
assumes about 2.5 ns per word over both full inputs.

Four timed parent invocations, including a failed initial
Decimal conversion subsequently corrected, used 3.40 CPU
seconds, 3.85 summed wall seconds and 157,532,160 bytes
peak RSS. Independent checks added .10 timed CPU seconds
plus untimed scalar work. No GPU, cloud, production labels
or predictive holdout access. The [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) checked
December 20 apply. There is no qualifying discovery.
The next high-upside test is an aggregate prime indicator
on these same dense affine panels, with the cost of
obtaining one position from the aggregate included.

