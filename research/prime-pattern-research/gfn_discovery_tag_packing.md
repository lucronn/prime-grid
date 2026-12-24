# Can one odd transform supply several nine-bit squares?

## Protocol · December 23, 2026

Use the [single-branch repair](gfn_discovery_interval_repair.md)
and [low-byte recoding](gfn_discovery_parity_lift.md) at
$n=2^{21}$. Allow a batch of independent jobs to share any
fixed linear mixtures of their signed recoded digits in ordinary
odd scalar fields. Check whether the recovered coefficient
modulo 512 in every lane can be read from the corresponding
packed output coefficient, the full input parity map, the public
recoding table and any cross terms at that coefficient. Give
all packing, nonlinear decoding and pointwise work zero cost.

* A full scalar radix-two pass costs 42 visits per coefficient.
  Require strictly less than 25.34375 visits per job and word
  after the two packed dots. Test batches 2 through 32 at
  29-, 31- and 32-bit odd channel ceilings. Separate field
  extensions, CRT words, shift packing and independent jobs
  from successive, data-dependent tags. Compare with earlier
  work on common job fractions and single-input side words.
* Use the last odd coefficient and disjoint matched positions
  to neutralize every mixed term. First test a deterministic
  collision for small signed digits. Then take the recoding
  table into account, fixing inputs before any draws. Try a
  translated binomial and a short kernel vector, with signed
  products and binary pads giving a uniform low part.
  Preliminary estimates put the worst of these overlap bounds
  near a batch of 30 at the widest ceiling. Require a rational
  lower bound exceeding the entire $2\cdot10^{-11}$ allowance
  even there, or retain the undecided cases.
* Exhaust small scalar mixtures and direct wrapped squares,
  test an invertible recovery control, and include a correlation
  control where the unmixing argument fails. Check translation,
  the overlap inequalities and the physical price independently.
  Use one low-priority host thread and no candidate data, GPU,
  repository publication or search spending.

### Refinement after a batch-level check

The first translation bound puts the worst 32-bit batch floor
at $3.6775\cdot10^{-11}$. The changed job may depend on the
table, so dividing that batch floor by 30 leaves a per-job gap.
Before comparing with the actual allowance, strengthen the overlap
by centering the two binomial laws and bounding their exact
probability ratio in the central band. Require the floor after
division by the job count to exceed $2\cdot10^{-11}$. Test the
ratio and its odd-shift control separately at toy sizes.

## Decision

**One 29-bit auxiliary square shared by two independent jobs
can lose a required nine-bit tag with probability above 12.45%
on a fixed job in a fixed input pair.** The guarantee fails
for every affordable number of scalar channels in batches of
2 through 32. This statement allows arbitrary nonlinear decoding
of the mixed *coefficient* under the interface below.

| Bits per odd channel | Lower bound for a fixed job, two jobs | Lowest bound across batch sizes 2–32 |
| ---: | ---: | ---: |
| 29 | 0.12455 | 0.0014914 |
| 31 | 0.12450 | $2.0052\cdot10^{-6}$ |
| 32 | 0.12445 | $4.9678\cdot10^{-11}$ |

All three minima occur at 30 jobs, 18 scalar channels. Each
minimum exceeds the $2\cdot10^{-11}$ segment allowance on a
single coefficient in one job. These are worst-case arithmetic
guarantees over arbitrary input bytes. A decoder reading nearby
output coefficients, the full previous input words, independent
extra checks or retained large-field data jointly with the tag
could have different information. A fallback or a guarantee
restricted to reachable witness states also changes the problem.

This concerns packing within the [auxiliary byte square](gfn_discovery_parity_lift.md#getting-nine-or-ten-output-bits).
The [common-fraction study](gfn_discovery_batch_packing.md)
instead used whole residues at different moduli. The
[single-input decoder](gfn_skip_ten_check.md) also used matched
pairs, with a different digit law, carry and observation.

## Price and interface

The [repair price](gfn_discovery_interval_repair.md#replay-and-price)
saves 2,578,432 warp visits for a deleted quarter. The two
packed dots and their lane exchanges cost 917,504, leaving
1,660,928 visits per job. Write k for jobs and m for full
scalar auxiliary channels. Grant each scalar forward and inverse
layer just one visit per 32 outputs, or $42n/32$ visits per
channel. The price condition is

$$
42m/k<25.34375,\qquad 1344m<811k.
$$

| Jobs | Maximum affordable channels | Excess visits per job at one more |
| ---: | ---: | ---: |
| 2 | 1 | 1,091,584 |
| 8 | 4 | 59,392 |
| 16 | 9 | 59,392 |
| 30 | 18 | 82,329.6 |
| 32 | 19 | 59,392 |

In the signed ring $X^n=-1$, let $y_j$ be job j's recoded
low-byte vector. A scalar pass might square
$\sum_j a_j y_j$ at an odd prime and inspect its coefficient
at $t=n-1$. This includes bit shifts $a_j=2^{b_j}$ before
reducing the packed word. Grant the decoder every cross product
$(y_j y_l)_t$ for $j\ne l$. The remaining observation is a
linear combination of the individual square coefficients.
Different passes may choose different scalar weights.

More generally allow a tuple of linear combinations in any
finite odd additive group of order below $2^{wm}$, where w
is the channel bit cap. This covers ordinary CRT packing in
the same word space, scalar projections of an extension-field
square, and products of two different mixtures. Any decoder of
the observed tuple may use arbitrary integer arithmetic including
bit shifts and nonlinear lookups. Allow the weights and decoder
to depend on the whole public recoding table, all input parity
bits and public configuration. The scalar weights are constant
across positions in a job. Interleaving or encoding that mixes
different output positions needs a different test.

### Extension and CRT capacity

For a full length-$2^{21}$ negacyclic NTT the scalar root has
order $2^{22}$. Two independent odd prime moduli supplying this
order already require product above $2^{44}$. Even stopping at
octets would require product above $2^{38}$. For a proper
extension $\mathbb F_{p^e}$ fitting in 32 bits, $2\le e\le20$.
If e is odd, $v_2(p^e-1)=v_2(p-1)$. If e is even, factoring
successive differences of squares gives

$$
v_2(p^e-1)=\max(v_2(p-1),v_2(p+1))+v_2(e).
$$

Hence order $2^{22}$ requires $p\ge2^{18}-1$ even granting
$v_2(e)=4$, contradicting $p^e<2^{32}$. A wider extension can
provide several scalar channels at the cost of their storage
and arithmetic. The price comparison counts one scalar output
per lane instruction and does not cover vector instructions
emitting several independent words at once.

## Vanishing cross terms and a short collision

At $t=n-1$ there are $n/2$ disjoint unordered pairs of
positions $(i,t-i)$, with no wrap or diagonal. Give each job
its own disjoint set of pairs. Use only even digits and put
zero outside that job's pairs. All cross terms at t vanish,
all input parity maps agree, and the square coefficient is

$$
(y_j^2)_t=8Z_j,\qquad Z_j=\sum_i(y_{j,i}/2)(y_{j,t-i}/2).
$$

The desired tag at t is $8Z_j\bmod512$. In particular even
one changed odd bit of $Z_j$ suffices to force a different tag.

Put $K=4096$ and choose the smallest positive d satisfying
$(Kd)^k\ge2^{wm}$. Two vectors in $\{0,\ldots,Kd-1\}^k$
have identical observations. Subtract them and remove all
common powers of two. Multiplication by two is invertible
in every odd additive group, so the resulting vector h is
still in the kernel, has an odd coordinate and satisfies
$|h_j|<Kd$. The observations include the factor eight.

For a deterministic version realize the positive and negative
parts of h separately. Write each desired $Z_j=4096a+64b+c$
with $0\le b,c<64$. Use a copies of $(-128,-128)$ followed by
$(-128,-2b)$ and $(-2,-2c)$. This takes at most $d+1$ pairs.
Even at w = 32 the price condition implies $d\le159$ by
$(4096\cdot159)^{1344}>2^{32\cdot811}$. Thus through 6,553
jobs the deterministic signed-digit interface has a collision.
The individual squares have magnitude at most
$320\cdot128^2=5,242,880$, inside the 469,762,049 field guard.
The stochastic version needs fixed inputs independent of the
table, addressed next.

## A distribution fixed before recoding

Each input byte r becomes $r-256$ with probability $r/256$,
otherwise r, using a public uniform draw. The following byte
choices are fixed independently of those draws. All variable
bits are independent fair bits. Jobs can share the table,
since their occupied positions are disjoint. Use independent
draws across positions within each job.

* Give each job $g=\lfloor2^{20}/k\rfloor-96$ pairs of the
  form $(128,128b)$, with a fresh bit b on every pair.
  After conditioning on the table, each contribution to Z
  is $+4096b$ or $-4096b$ with a known sign. Replacing b
  by $1-b$ when needed translates the sum into K times a
  fair binomial with g trials.
* For each $j=0,\ldots,11$ reserve eight further pairs.
  With $a=\min(6,j)$ use $(2^{a+1},2^{j-a+1}b)$. If an
  endpoint equals 128, either recoding sign works. Require
  every smaller nonzero endpoint to keep its positive sign,
  evaluated hypothetically at $b=1$. The probability is
  at least .74 for each pair. The event depends only on the
  table. A good pair contributes $\pm2^j b$ to Z.
* For each j select one good pair and reveal the unused
  pad bits. The probability of finding all required pairs
  is at least $P_0=1-12k(.26)^8$. Conditional on the public
  data and these revelations, each job has an independent
  translated copy of

$$
Z=K B+U,\qquad B\sim\operatorname{Bin}(g,1/2),\qquad
U\sim\operatorname{Unif}\{0,\ldots,K-1\}.
$$

The shift absorbs all negative signs and revealed bits. It
does not affect overlaps. The proof can choose a different
kernel vector after seeing the table. Its input distribution
is always the same pre-draw distribution.

## Overlap bound

For two probability weights p and q on the integers define
their affinity $\rho=\sum_i\sqrt{p_i q_i}$. By Cauchy–Schwarz
on the differences and sums of their square roots,
$\operatorname{TV}(p,q)\le\sqrt{1-\rho^2}$. Consequently
$\sum_i\min(p_i,q_i)\ge\rho^2/2$. Affinity multiplies on
independent products.

For a shift $|h_j|=Ka+b$, $0\le b<K$, the uniform pad
makes the affinity the convex combination of binomial
affinities at shifts a and $a+1$ with weights $1-b/K,b/K$.
Both shifts are at most d. Let $p_i=2^{-g}\binom gi$, zero
outside $[0,g]$. At even shift $2r$ the affinity is
$\sum_i\sqrt{p_{i-r}p_{i+r}}$. It decreases with r by
log-concavity. At odd shift $2r-1$, average the two ways of
centering that sum. The arithmetic-geometric mean inequality
and $p_{i-r+1}p_{i+r-1}\ge p_{i-r}p_{i+r}$ give at least
the affinity at $2r$.

Take $r=\lceil d/2\rceil$, $s=4\lceil\sqrt g\rceil$.
For $|i-g/2|\le s$ the binomial ratio obeys

$$
\frac{p_{i-r}p_{i+r}}{p_i^2}
=\prod_{j=0}^{r-1}
\frac{(g-2j)^2-(2i-g)^2}{(g+2j+2)^2-(2i-g)^2}
\ge R=\prod_{j=0}^{r-1}
\frac{(g-2j)^2-4s^2}{(g+2j+2)^2-4s^2}.
$$

The fourth central moment of a sum of g fair bits is
$(3g^2-2g)/16$, by expanding and keeping only even
multiplicities. The mass of this interval is at least
$M=1-3g^2/(16s^4)$. Hence each squared affinity is at
least $M^2R$.

For a conditional input probability law P over vectors Z,
the decoder must fail on at least one member of each pair
$z,z+h$. Sum these inequalities with weight
$\min(P(z),P(z+h))$. Each failure is counted at most twice.
This gives conditional probability of a batch failure at
least $(M^2R)^k/4$, including for a randomized decoder with
coupled coins. Undo conditioning and divide by k to get
the per-job bound

$$
\frac{P_0}{4k}(M^2R)^k .
$$

Averaging over the initial inputs gives a fixed input batch
and fixed job reaching that bound. For each k the
[replay](gfn_discovery_tag_packing.py) uses the largest
affordable m. A smaller m can always be padded to that
channel count. At k = 30 the respective d values are
43, 98 and 148, with $g=34,856$. Even removing the ordinary
byte-square range exceptions by a union bound over 32 jobs
costs less than $6\cdot10^{-28}$ at the published 29-bit prime.

## Consecutive steps

Another way to share a transform would need the next input
bytes before the current repair finishes. The present low
bytes and every current square tag do not determine them.
Use the [binary carry identity](gfn_discovery_field_reuse.md#carry-identities-and-error-budget)
$e=ad c-(C-J)k$ for $C=dS$ and $a=1,3$. Compare zero to
the constant polynomial
$u=256(\lfloor\sqrt S/256\rfloor+1)$. Both have zero input
bytes and all current square tags zero. For u, $c=u^2$ at
index zero, with $S<c<2S$. The carry quotient magnitude is
below 67 by the existing $65S$ remainder bound. The replay
checks

$$
3(c-S)/S+3\cdot67/C+0.000008017<1/16384 .
$$

Thus all legal midpoint draws give $k_0=a$ and every other
carry zero. The next digit vector starts $ad(c-S),a$ and
has no other terms. Its next raw square has coefficient
$a^2$ at index two, while zero stays zero. This argument
concerns lookahead using only the byte and tag streams.
Preparing future bytes from other carry data or exploiting a
special trajectory needs a separate dependence analysis.

## Checks and resources

The short ring used 16 digits and two disjoint groups of
four reflected pairs. At each prime from 11 through 31
the checker exhausted all pairs of mixing coefficients.
Every one of 3,271 mixtures merged two distinct tag pairs.
Two independent mixtures recovered all 567 controls. A
single mixture also recovered the deliberately linked inputs
in 567 checks covering 63 distinct prime and value pairs.
Coincident supports made the omitted cross term visible
in 504 checks.

All 32 signed pad and binomial laws agreed with direct
enumeration. Independently rounded square roots verified
560 overlap bounds and 126 central ratios. Both public
radices passed both next-step controls. Prices and large
probability comparisons used integer and rational arithmetic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_tag_packing.py
~~~

The final M4 replay used 0.21 CPU seconds, 0.23 elapsed
seconds and 18,644,992 peak resident bytes on one thread.
Preliminary arithmetic and the first overlap trial were
additional. These bounds give no measured device or
campaign saving. No GPU, paid compute or candidate outcomes.
