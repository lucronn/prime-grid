# One answer about the absolute shift

## Protocol · 2026-12-20

Use the [guarded ranking draw](prime_norm_window_bundles.md).
Begin with the wheel words. Permit adaptive common edge
columns, then reveal every relative middle difference.
Only after this disclosure let the predictor select one
binary question about the remaining absolute shift. At
each fixed \(k\), compare expected true primes with a
uniform list of \(k\) slots on exactly the same draw.
Use no labels from any training or confirmation pool.

* Bound arbitrary binary answers by the union of the two
  possible lists. At \(k=1\) compare this with actually
  testing a random slot from the first quartet and using
  a random slot from the second as fallback. Require
  over 1.9999998 times the baseline and charge both proof
  attempts when needed.
* At edge cost through 61,979,200, choose any positive
  modulus through \(2^{64}\) from the public information.
  In each residue allow a different binary mask of the
  absolute shift with at most \(2^{20}\) runs per answer.
  Try a uniform ceiling below 1.000000063 at all cutoffs
  using \(2^{60}\) equal bins, Parseval on refined classes
  and simultaneous control over all moduli. Include the
  wrap when converting a chosen mask to another slot.
  At the original edge cost 61,979,500 separately test
  any rule on the low 48 missing bits, targeting 1.009.
* For a priced example, test divisibility by either of the
  first two primes above \(2^{25}\) on the first random
  slot. On a hit switch to the second. Seek a gain above
  1.00000005 relative to uniform at \(k=1\). Compare with
  exactly the same two extra tests used as a conventional
  sieve, count all input and arithmetic, and price the
  proof and replay separately.

Before any physical test, exhaust short cycles, coprime
and noncoprime moduli, affine residue masks, translated
run endpoints and clipped intervals. Require exact
product-space mass invariance, the cellwise count bound
at every tested cutoff and failures from omitting the wrap
and from dropping boundary bins. Verify the two small
primes by trial division and check the two-slot selection
identities on independent toy progressions with trial
division labels. Use one low-priority thread offline,
under two CPU seconds. Reject any claimed numerical
threshold on a failed analytic comparison or exact check.

### Sharpening after the first replay

The first upper bound passed at 1.000000062623132. Inspect
the actual translated bands to replace \(\log(2X)\)
by \(\log X+2^{-10}\) on the baseline side. Use
\(2^{70}\) bins to reduce the endpoint loss. Require a
ceiling below 1.00000005961, retaining the first calculation
as a control.

## Result under Dirichlet GRH

For the 64-bit modulus class the first-position optimum
relative to a uniform slot is in
\[
          [1.000000059604576,\ 1.000000059609810].
\]
The lower endpoint uses just two extra trial divisors.
With those same tests given to a conventional sieve the
two selectors coincide, including which fallback is used.
The upper endpoint also holds for every fixed list length.
This class permits arbitrary preprocessing of the public
words and a large menu of possible answers. It leaves
open other cheap functions of the absolute word.

An unrestricted bit has a different price. It can achieve
at least 1.999999865959198 on the first slot by doing a
full deterministic test to generate that bit. Its upper
bound is 2.000000006548917 even at the higher edge budget.

## Observation and metric

Use the [linear labels](prime_norm_window_progressions.md)
and [adaptive stopping rule](prime_norm_window_bundles.md).
The \(m=56\cdot2^{17}=7340032\) slots have the same wheel
through \(2^{25}\), 7,284 guard primes and no exclusions.
Keep every slot in the control. Write
\[
 X=2^{332192808},\quad A=2^{110730963},\quad
 K=AWJ,\quad C=W/J,\quad L=221229713-\operatorname{bits}(C).
\]
Each quartet independently draws a passing wheel word
\(y<C\) and a uniform \(L\)-bit word. After \(j\) low
columns and \(\ell\) high columns, the remaining middle
word has length \(H=2^{L-j-\ell}\) as a cycle. Charge
\(j+2\ell\le B\). All decisions up to stopping use only
the exposed data and independent coins. Reveal the
differences of every middle word from the first modulo
\(H\) at that point. The common hidden shift \(z\) is
uniform. The middle word of slot \(i\) is
\(x_i=(z+d_i)\bmod H\) for a public offset \(d_i\).

Choose a question and two lists \(\mathcal L_0,\mathcal L_1\)
using this public information. The reply selects a list.
Each contains \(k\) distinct slots and they may overlap.
This describes every one-bit selector with independent
training and independent internal coins. Average the
**number of true primes** in the returned list and
divide by \(k p_0\), where \(p_0\) is the unconditional
prime rate in a uniform slot. This is a ratio of
expectations. It gives no automatic multiplicative gain
in the probability of at least one hit.

Let \(M=72K2^j,\ V=\varphi(M)/M\), common to all widths,
and define
\[
 p_*=\frac{1+2^{-40}}{V\log X},\quad
 p_-=\frac{1-2^{-100}}{V\log(2X)},\quad
 \sigma_B^2=(B+2)2^{B-61979658}.
\]
The [two-endpoint count](prime_norm_window_translates.md)
gives \(p_0\ge p_-\). The original no-answer result bounds
the expected rate of each public list by
\(p_*+\sqrt{m/k}\,\sigma_B\). Their sum bounds the
one-bit rate, regardless of how the bit was computed.
Thus at \(B=61979500\) the ratio is at most
\[
 \min\left(\frac{m}{k},
          \frac{2(p_*+\sqrt{m/k}\,\sigma_B)}{p_-}\right)
 \le 2.000000006548917 .
\]

## Choosing modular tests after the public disclosures

At \(B=61979200\) choose **any** \(1\le q\le2^{64}\).
An allowed reply has the form \(b(z,z\bmod q)\).
For each auxiliary residue \(c\bmod q\), both answers
of \(b(\,\cdot\,,c)\) occupy at most \(R=2^{20}\)
intervals of consecutive integers in \([0,H)\).
One can choose every interval, the modulus and both
lists after seeing the relative words. Examples include
an arbitrary lookup on an affine form modulo \(q\),
with completely different cuts in \(z\) for each residue.

### Refining the progression estimate

Take \(G=2^g\) equal bins of the slot's own word \(x_i\),
with \(g=60\) or 70. For a residue \(r\bmod q\) and bin
\(u\), let \(P_{i,q,r,u}\) count the primes with
\(x_i\equiv r\bmod q\) in that bin, divided by **\(H\)**.
Set
\[
 F(q)=\prod_{p\mid q,\ p\nmid M}\frac{p}{p-1}
      \le(1+2^{-25})^2,\qquad
 e_{i,q,r,u}=\left(P_{i,q,r,u}-\frac{p_*F(q)}{qG}\right)_+.
\]
At most two distinct primes past the wheel fit in \(q\).
All labels exceed \(q\), so a nonreduced class contributes
zero. For each fixed bin and modulus,
\[
               \mathbb E\sum_{r<q} e_{i,q,r,u}^2
                      \le \sigma_B^2.                    \tag{1}
\]

Indeed at fixed \(j,\ell\) and top word, the first label
of the progression for \(x_i=0\) varies by
\(72AJ^2(y+C\,\mathrm{low})\), an injective set of
offsets in \([0,M)\). Adding \(Mr\) therefore gives
distinct classes modulo \(Mq\) over all passing wheel
words, low words **and** residues \(r\). Use the common
label interval for this bin of length \(MH/G\), starting
at the zero-offset label plus \(uMH/G\). The offsets
below \(M\) ensure that the bin includes exactly its
intended integer positions, including when \(q\nmid H\).

In the [smoothed estimate](prime_norm_window_bundles.md)
take \(\delta=2^{-64-\ell-g}\). The extra \(g\) in the
exponent compensates for the shorter interval. The
relative smoothing cost remains below \(2^{-40}\).
Here \(Mq<X,\ 65+\ell+g<2^{25}\) and
\(\log(4X/\delta)<2^{28}\), so the same per-character
error \(2^{60}\sqrt{2X}\) applies. The principal term
after division by \(H\log X\) is at most
\(p_*F(q)/(qG)\). Parseval already sums over all
reduced classes. Restrict to the displayed classes,
divide by the number of wheel and low words, and
keep the sum over \(r\). This costs at most
\(2^{-61979658+j+2\ell}\) for that width, uniformly
in the top word. Drop the stopping indicator on the
nonnegative errors, then sum over terminal widths
as in the adaptive bound. This proves (1).

Define the total positive error available to a slot as
\(E_i=\max_{q\le Q}\sum_{r,u}e_{i,q,r,u}\) with
\(Q=2^{64}\). Cauchy and (1) give
\[
 \mathbb E E_i^2\le\sum_{q\le Q} qG
                \sum_{u<G}\mathbb E\sum_{r<q}e_{i,q,r,u}^2
      \le G^2\sigma_B^2\,Q(Q+1)/2 .                     \tag{2}
\]
This is the charge for choosing the modulus after
seeing the public words. It also covers a different
preferred mask at every observation.

### The carry at the end of the cycle

Extend the answer to the product of the \(H\) sites
and \(q\) residues, and let \(\beta_b\) be its uniform
mass for answer \(b\) on this product. Changing to the
coordinates of slot \(i\) maps a point \((x,r)\) to
\[
 \left((x-d_i)\bmod H,\,
       (r-d_i+H\,1_{x<d_i})\bmod q\right).
\]
This permutes the product, preserving both \(\beta_b\).
On the actual graph \(r=x\bmod q\) it reproduces exactly
the common answer. At fixed \(r\) there are now at most
\(2R\) runs for each answer, since the wrap splits the
domain into two pieces. Rounding each run outward to
whole bins adds at most \(4R/G\) to the product mass.
No assumption of a uniform residue conditional on a bin
is needed.

For slot \(i\) and answer \(b\), its joint probability
of a prime hit and this answer is therefore at most
\(p_*F(q)(\beta_b+4R/G)+E_i\). Sum over the two
selected lists. Use \(\beta_0+\beta_1=1\) and Cauchy
over observations and slots separately in each list.
The resulting yield ratio is bounded by
\[
 \frac{p_*}{p_-}(1+2^{-25})^2(1+8R/G)
   +\frac{2G\sigma_B}{p_-}\sqrt{\frac{mQ(Q+1)}{2k}} .
                                                               \tag{3}
\]
At 60 bin bits this is at most 1.000000062623132.
All thresholds use \(k=1\) for the largest error.

For the sharper baseline, \(K2^L<X2^{-22}\) since
\(J<2^{116055}\) and \(C2^{-\operatorname{bits}(C)}<1\).
The [linear draw](prime_norm_window_progressions.md) has
\(0\le c_*<J^2\). The term \(72K2^L\) bounds the full
start range. A second such term covers the rank offsets,
the small additive constant and one step beyond the
last word. The largest translate adds \(216X/2^{18}\).
Hence the endpoints are below
\[
 X(1+144/2^{22}+216/2^{18})<(1+2^{-10})X .
\]
Use \(\log X+2^{-10}\) in the lower endpoint rate for
the first ratio of (3), retaining the looser \(p_-\)
in the error. With 70 bin bits the result is at most
**1.000000059609810**.

At the original \(B=61979500\), if the answer is
any function of the low 48 bits of \(z\), take just
\(q=2^{48}\) and \(G=1\). There is no boundary cost
since \(q\mid H\) and the shift permutes residues,
and \(F(q)=1\). Replace \(Q(Q+1)/2\) by \(2^{48}\)
in (2). The rate ratio is at most **1.008833166185706**.

## Two priced answers

In each of the first two independent quartets use 17
independent fair bits to choose one of its slots.
Call these \(N_1,N_2\). Each has rate exactly \(p_0\)
by symmetry and they are independent before disclosures.
The policies can ignore the public relative words. They
require no training, precomputed table or learned score.

**Two trial divisors.** Use the first two primes above
the wheel, \(p_1=33554467,\ p_2=33554473\). Their product
is 1,125,902,456,980,891. Switch to \(N_2\) precisely
when either divides \(N_1\). This is a residue-only
answer for the first quartet's hidden word because
its label is affine in that word. Both divisors are
coprime to the progression step. Before any disclosure,
over the \(2^L\) starts for a fixed wheel word, the
switch probability differs from
\[
              \eta=\frac1{p_1}+\frac1{p_2}-\frac1{p_1p_2}
\]
by at most \(3/2^L<2^{-100}\) by inclusion-exclusion.
Every switch certifies a composite first slot,
so the selected prime rate is \(p_0(1+\Pr(\mathrm{switch}))\).
The ratio is at least **1.000000059604576**.

Given the first label, scan 10,381,026 big-endian
32-bit limbs, 41,524,104 bytes including padding.
For each prime update \(r\leftarrow(2^{32}r+w)\bmod p_i\)
once per limb. This takes 20,762,052 reductions on
integers below \(2^{58}\), two final zero tests and
one choice. This is an operation count. Its actual
time on the full input has not been measured. An
ordinary sieve with these divisors makes exactly
the same selection, so the measured advantage over
that matched policy is zero.

**A deterministic test as the bit.** Keep \(N_1\) when
it passes the [remainder guard and base-3 Euler test](prime_norm_window_quartets.md),
otherwise switch. Here \(D=4A=2^{110730965}\) is the
exact two-part of \(N-1\) and \(N=17\bmod24\). A prime
passes the Euler test. For a composite passing it,
every prime factor is \(1\bmod D\), so a split
\((1+Dx)(1+Dy)\) satisfies \(xy<2^{110730879}\)
and \(x+y\le xy+1\le2^{110730879}<D\).
Reject the slot for this policy if the remainder of
\((N-1)/D\) modulo \(D\) is at most \(2^{110730879}\).
An Euler pass above this threshold proves primality.
The remainder is uniform on odd residues for a fixed
wheel word, since the high-word step after division
by \(D\) is \(18WJ\) with exact two-part two.
The guard can lose at most \(2^{-86}\) per random slot.

If the first certificate succeeds with probability
\(c\ge p_0-2^{-86}\), the selected prime probability
is \(c+(1-c)p_0\). Its ratio to \(p_0\) is at least
\(2-p_0-2^{-86}/p_0\ge1.999999865959198\) by the
endpoint bounds. The first test itself can already
produce a certificate. Counting only the final
nomination as a test would omit nearly half the work.

### Discovery cost

The [original schedule](prime_norm_window_zero.md)
budgets 1,548,608,600 input bytes for the draw. Add
34 random bits for slot choice. Charge 224 translated
starts at 4,700 seconds each, .0010003 seconds per
position, one CPU second per primary, 75 reserve days,
2,444,125.94 projected T4 seconds per primary and
2,555,016.36 for an independent base-6 replay.
The two-divisor policy has one primary and the
test-as-bit policy up to two. The resulting single
draw leaves 19,018,314 or 16,574,187 whole seconds
respectively for the remaining acquisition, assembly,
transfers, query arithmetic, records and overruns.
The fixed policies can skip preparing unused slots
if only their result is needed.

Assuming independent fresh draws and successful execution,
the two-divisor policy needs between 5,171,165 and
5,171,166 draws for half odds of a certificate. The
test-as-bit policy needs 2,585,583 to 2,585,584 draws.
For the first policy subtract at most two guard losses
from the selected prime rate, for the second one more
guard loss on the fallback. The [replay](prime_norm_window_first_reply.py)
uses \((1-p)\log(2)/p\le \log(.5)/\log(1-p)\le\log(2)/p\).
At the upper draw counts, budgeting every primary
and one successful replay gives about **400,505 T4
years** for either policy. Serializing all the listed
full-draw CPU charges and GPU work gives about 574,225
and 487,365 years respectively before unmeasured costs.
The direct project benchmark remains faster. These
projections depend on sustained throughput and ignore
operational failures. No qualifying prime was tested.

## Replay and limits

Run `nice -n 19 python3 -B prime_norm_window_first_reply.py`.
Across 288 masks the [checks](prime_norm_window_first_reply.py)
verified 1,728 slot branches and 1,728 cutoff inequalities.
Omitting the wrap changed 1,444 answers. Dropping partial
bins lost real hits in 1,524 branches. The 128 trial-labelled
small progression entries included 41 primes, 39 successful
guarded certificates and 40 sieve rejections. Each policy
matched the independent selection formula on all 16,384
pairs. Trial division verified the two physical auxiliary
primes. Both offline M4 replays together used .16 CPU
seconds and .18 wall seconds, peak RSS 17,121,280 bytes.

These are analytic bounds conditional on Dirichlet GRH
and small exact controls. Independent validation of the
new bound remains pending. A next test is a bit derived
from many different small moduli whose joint period
exceeds the present bound. Compare its entire arithmetic
charge against the same divisors in a conventional sieve.
