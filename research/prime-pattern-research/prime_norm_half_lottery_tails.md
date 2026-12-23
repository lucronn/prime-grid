# Reading the prime bitmap with imperfect cyclic products

## Protocol · 2026-12-20

Use the two independent [packets](prime_norm_half_lottery_runs.md)
and the common [signed product](prime_norm_half_lottery_inert.md)
with its actual clips. Keep both proof options, the screen through
\(2^{22}+1\), the cap of 3.8 million retained addresses per packet
and the original choice of one mark from the first nonempty packet.
One output bit is the parity at an ordinary degree. A missed prime
or an extra mark can each spoil the answer. Retain a lower bound
above .50 after all debits. No classification as composite from a
probabilistic error estimate.

1. For the guarded projection, use the exact subset-size generating
   function of the reciprocal weights to bound loss from truncating
   the corner tree. Find the first depth allowing a .02 union debit
   and charge enumeration through that depth. Try also dropping
   every nonempty corner, randomizing both the third prime digits
   and the final lift. Bound existence of **any** site in the clips
   by a sieve for inert primes to exact valuation one. Include the
   possibility of a bad lift at either of the two guard primes of
   a query. Compare with the exact projected plan.
2. Try removing all guards and projections. Use independent uniform
   integer periods in \([cF,(c+1)F)\) for a fixed integer \(c\),
   shared across both packets. Take a threshold of the replies.
   Every noncentral upper turn must have a signed site to interfere.
   Negative turns have the complete representation parity, so they
   need at most one first-power prime divisor. Bound the two risks
   separately with a Selberg square on the random period. Include
   every turn and divisor of its index, and average the loss over
   the actual permitted range of indices. Compare with treating
   all turns as clipped. Check the denominator by a harmonic
   convolution and the endpoint costs by divisor counting.
3. Use at most 64 independent products, threshold from one through
   the number of trials, \(1\le c\le 10000\). Minimize the sum of
   charged cyclic widths at fixed .02 probability debit for both
   packets. Compare majority and an asymmetric threshold, using the
   first moment of the actual marked positions and a union bound
   for spurious marks. No independence between slots. Compare the
   projected scheme using its own error bound and threshold.
   Include every draw, table, bitmap pass, input, setup, proof and
   independent replay. Give any saving only for the measured or
   bounded quantity. Price acquisition of one sampled bit even if
   repeated recovery works.
4. Use deterministic small panels. Check reciprocal tails against
   exhaustive subsets on up to 12 primes. Verify the Selberg main
   term, pointwise majorization, residue counts, endpoint errors,
   harmonic identities and finite denominators for several cutoffs
   through 127. For the signed products take clips 600, 1200 and
   2400 and the last 15% of the addresses screened at 5, 7 and 11.
   Enumerate periods from one quarter through one half of each
   clip. Compare direct signed counts, explicit cyclic multiplication
   and both necessary conditions. Count errors from ignoring upper
   clipping. Test independent threshold bounds on every address
   against exhaustive small draws and a repeated-period control.
   Reject any deterministic identity on one discrepancy. These
   are arithmetic controls with no fit or extrapolation from toy
   prime frequencies. Use a low-priority CPU thread only.

### Further checks after the first signed replay

A prime-researcher proposed charging positive shifts that stay
below the clip for the entire period interval as complete turns.
For the remaining suffix bound its cost by subtracting at least
one unit of local inflation per deleted index. Repeat the threshold
search under the same .02 debit. Retain the original comparison
and check the suffix argument for every possible start at small
scale. Also try smoothing the harmonic sum with the nonnegative
weight \(1-n/z\), so that the character contribution is bounded
by \(L(1,\chi_{-3})\) directly.

Test whether much shorter periods could support the same voting
rule. Allow arbitrary binary responses based on the full screened
packet and a single additional residue of the anchor. Compare
prime and nonmark responses by an upper sieve on residue classes,
for both proof depths. For the final selection allow different
and adaptively chosen periods with a bound on the lcm along
each transcript. Include the entire small-prime screen for free
in this information bound. Test short partial progressions,
periods sharing factors with the screen and an adaptive stopping
rule. Require a result about the actual fixed signed arrays or
candidate distribution, with the precise observations specified.

## Result

Draw **21 independent uniform integer periods** in
\([581F,582F)\), with \(F=2^{332192781}\). Use one ordinary
binary cyclic product per draw, shared across both packets.
Accept an address on **15 or more** positive replies. The
probability of changing either screened bitmap is below .019812.
This includes losses on composite marks. At the two proof depths
the resulting discovery floors exceed **.50570 and .50373** under
the earlier GRH and cost assumptions, conditional on acquiring
all replies in the remaining time.

This replaces a total dimension of \(102602.518F\) in the
[exact eight-level plan](prime_norm_half_lottery_inert.md)
by less than \(12222F\), a reduction of **88.08%** even after
repetitions. Each table remains exponentially unaffordable.
There is also a limit to shrinking the periods. Even with
unlimited processing of the observations, a method seeing each
anchor only through its screening residue and further residues
of combined lcm at most \(2^{157700000}\) has less than .05434
chance of choosing a prime with one proposal.

## Signed support and random periods

Write \(I=(434174+1/8)F-1\). For \(u,t\in\mathbb Z\) retain
\(a=u(3u-1)/2\le I,\ g=8t^2+3t\le I\) separately. The requested
ordinary coefficient at \(401408F\le S\le I\) is the parity of
the pairs with \(a+g=S\). Write \(N_x=96x+31\). At any site
\[
             N_{a+g}=4(6u-1)^2+3(16t+3)^2 .
\]
An inert prime \(p\ge5,\ p=2\bmod3\) dividing this integer
must divide both coordinates. Thus a single such prime of
valuation exactly one rules out **every** site, even with
clipping. For \(0\le x\le I\) the entire signed count occurs.
The [divisor identity](prime_norm_half_lottery_trace.md)
gives \(\frac12\sum_{b\mid N_x}\chi_{-3}(b)\). Two distinct
primes of valuation one force even parity. This last implication
can fail after clipping.

For \(q\) uniform in \([cF,(c+1)F)\) the cyclic reply at \(S\)
is the XOR of coefficients at \(S+jq\) in \([0,2I]\). We bound
the probability that **any** nonzero turn has odd parity, with
\(S\) fixed before the period. For a fixed nonzero \(j\), the
label \(N_S+96jq\) is affine in the random word. Ignore primes
dividing \(6j\). At any other prime the density of exact
valuation one is \(f(p)=(p-1)/p^2\). All probability estimates
may include periods placing the turn outside the interval.
This only enlarges the upper bound.

### Finite upper sieve

Use squarefree indices up to \(z\), supported on the retained
primes. Extend \(f\) and \(w=f/(1-f)\) multiplicatively from
primes, so \(w(p)=(p-1)/(p^2-p+1)\). Put
\(G=\sum_{d\le z}w(d)\). The [Selberg square](quadratic_prefix.md)
has coefficients
\[
  \lambda_d=\frac{\mu(d)}{f(d)G}
      \sum_{\substack{v\le z\\d\mid v}} w(v),
  \qquad |\lambda_d|\le1,\quad\lambda_1=1 .
\]
Its value on a word is the square of the sum over indices all
of whose primes have valuation one. It majorizes avoidance
and has independent mean \(1/G\). Each forbidden event is the
difference of divisibility at \(p\) and at \(p^2\). For \(M\)
successive words the endpoint error after division by \(M\)
is at most
\[
  \frac1M\sum_{d,e\le z} 2^{\omega([d,e])}
     \le \frac{z^2(1+\log z)^2}{M}.
\]
Here \([d,e]\) is the lcm and the divisor sum through \(z\)
is at most \(z(1+\log z)\). This derivation also covers a
different affine step with all its prime factors omitted.

At most one forbidden event is handled by summing the zero
case and a case for each exceptional prime \(p\le z\). Impose
that event and sieve on the remaining primes. Omitting \(p\)
loses at most \(1+w(p)\) in the denominator, since splitting
off the factor \(p\) and extending the smaller cutoff only
increases the sum. Its density times this loss is \(w(p)\).
Thus the main bound becomes
\((1+\sum_{p\le z}w(p))/G\), and the endpoint allowance is
multiplied by at most \(1+2z\). For this bound one can use
\(2z\) since the primes start at five. Use \(M=F\) with
\(z=2^{166096300}\) for inert avoidance and
\(z=2^{110730800}\) for the all-prime exception bound.
Both endpoint allowances are below \(2^{-100}\).
In the latter case \(\sum w(p)<23\) follows from
\(w(p)<1/p\) and
\[
 \sum_{p\le z}1/p
 \le e^{1/20}\log\zeta(1+1/(20\log z))
 \le e^{1/20}\log(1+20\log z).
\]

### Harmonic lower bounds for the denominators

Let \(H(z)\) be the sum of \(1/n\) over squarefree products of
the allowed primes through \(z\), initially with no \(j\)-loss.
For the inert set write \(H_s=\prod_{p\ge5,\,p=2\bmod3}(1+p^{-s})\).
The ordinary Dirichlet coefficient identity is
\[
 \zeta(s)=L(s,\chi_{-3})H_s^2 R(s),\qquad
 R(s)=\frac{1+2^{-s}}{1-2^{-s}}\frac1{1-3^{-s}}
       \prod_{\substack{p\ge5\\p=2\bmod3}}(1-p^{-2s})^{-1}.
\]
All coefficients of \(H_s^2 R(s)\) are nonnegative. Sum the
identity through \(z\) with weight \(1/n-1/z\). The left
side exceeds \(\log z-1\). For an inner limit \(x\), the
smoothed character sum is
\[
  \sum_{k\le x}\chi_{-3}(k)(1/k-1/x)
  =\int_1^x\frac{\sum_{k\le t}\chi_{-3}(k)}{t^2}\,dt
  \le L(1,\chi_{-3})=\pi/(3\sqrt3),
\]
since the partial sums are zero or one. The last value also
follows by integrating \(1/(1+t+t^2)\) from zero to one.
Consequently
\[
       H(z)^2\ge\frac{\log z-1}{R(1)L(1,\chi_{-3})}.
\]
For all primes from five, use one copy of the squarefree product
and \(R(s)=\zeta(2s)(1+2^{-s})(1+3^{-s})\) without a character.
The ordinary harmonic sum gives \(H(z)\ge\log z/R(1)\) with
\(R(1)=\pi^2/3<3.30\).

Change each \(1/p\) to \(w(p)\) in the truncated sum. Just before
the change at \(p\), the terms divisible by \(p\) have at most
\(1/(p+1)\) of the mass, by deleting that factor. Their relative
loss is \(1/(p^2-p+1)\). This gives the lower multiplier
\(\prod_p(1-1/(p^3+1))\) for \(G/H\). The multiplier exceeds
.9909481 for the inert set and .97 for the all-prime set.

Omitting primes dividing \(j\) costs at most
\(b(j)=\prod_{p\mid j}(1+w(p))\) over the appropriate set.
For any positive integer \(J\), expanding divisors gives
\[
     \sum_{j=1}^J b(j)\le J A,\qquad
     A=\prod_p(1+w(p)/p).
\]
For inert primes \(R(1)<4.772921,\ A<1.056824\). For all primes
from five, \(A\le\prod_{p\ge5}(1-p^{-2})^{-1}=\pi^2/9<1.1\).
The [replay](prime_norm_half_lottery_tails.py) uses ball arithmetic
through 10,000. Above \(B=10000\), bound the log tails of the
inert \(R,A\) products by \(1/(B-1),1/B\) and the conversion
product from below by \(1-1/(2B^2)\), using ordinary integer
sums. The inert denominator before \(j\)-loss exceeds 6259.
The resulting per-turn **prefix averages** including endpoints
are at most .000169 for any site and .00000125 for complete
odd parity. The first bound alone does not apply to an arbitrary
single chosen turn with a highly divisible index.

### Including the early complete turns

For a fixed address put
\[
  J=\lfloor S/(cF)\rfloor,\quad
  U=\lfloor(2I-S)/(cF)\rfloor,\quad
  L=\lfloor(I-S)/((c+1)F)\rfloor .
\]
All \(J\) possible negative turns and the first \(L\) positive
turns are complete whenever they occur. For the remaining
suffix, \(\sum_{L<j\le U}b(j)\le AU-L\), since \(b(j)\ge1\).
The excess \((A-1)/G\) is below .0000093 for the inert sieve.
Hence the single-vote error is at most
\[
    .00000125(J+L)+.000169(U-L)+.0000093L.
\]
Use \(C=434174.125,\ L_*= \lfloor32766.125/(c+1)\rfloor\).
Then \(J+L\le\lfloor C/c\rfloor,\ L\le L_*\) and
\(U-L\le 1+\lfloor(C+L_*+1)/c\rfloor\). The latter follows
by replacing \((I-S)/F\) by the strict upper bound
\((L+1)(c+1)\). At \(c=581\) the three charged counts are
747 complete turns, 748 possible clipped turns and 56 units
of prefix inflation. The resulting bound is **.12786655**.

## Voting and errors across both packets

Conditional on both packets, each address has independent
replies across periods. This need not hold across addresses.
Let \(T(n,k,p)=\Pr[\mathrm{Bin}(n,p)\ge k]\). The chance of
any incorrect screened bit on a nonaborted draw, charged
unconditionally, is bounded by
\[
   7600000\,T(n,k,p)+.96\,T(n,n-k+1,p).
\]
Indeed the two caps limit the number of zeros to the first
coefficient, and the unconditional expected number of marks is
at most \(2\cdot1024\cdot32767(1.30289\cdot10^{-8}
+1.259\cdot10^{-9})<.96\) by the existing GRH calculation.
Removing draws and screened marks cannot increase that first
moment. Draw all periods independently of the packets. Charge
the abort separately. The same argument covers duplicated
addresses between packets and composite marks at either depth.

The integer search uses the monotone upper bounds and a binary
search in \(c\) for each \(n,k\). Minimize \(n(c+1)\) with the
protocol limits. A strict majority uses \(k=\lfloor n/2\rfloor+1\).

| Complete turns credited | Rule | \(n\) | \(k\) | \(c\) | Width in \(F\) | Error debit |
|---|---|---:|---:|---:|---:|---:|
| None | Majority | 34 | 18 | 1,316 | 44,778 | .019645 |
| None | Free threshold | 21 | 15 | 1,146 | 24,087 | .019902 |
| Negative | Majority | 34 | 18 | 712 | 24,242 | .019728 |
| Negative | Free threshold | 21 | 15 | 621 | 13,062 | .019625 |
| Negative and early positive | Majority | 34 | 18 | 666 | 22,678 | .019893 |
| Negative and early positive | Free threshold | 21 | 15 | 581 | **12,222** | **.019812** |

For the last rule the charges are .007663531 for additions
and .012147519 for losses rounded up. Subtract the unrounded
total from the earlier .5255148 and .5235489 floors, which
already charge the .00115922 survivor cap loss. Treat a vote
failure as a possible mistake. One deterministic proof and
independent replay are still required for the selected label.

## Comparison with the guarded projection

First retain the [exact guards and projected primes](prime_norm_half_lottery_inert.md).
For a subset with product \(d\), at most four ordinary lifts
\(S+hq/d\) can matter and each passes the necessary square test
with probability \(1/d\) over the random third digits.
For a cutoff \(k\), the expected number beyond it is at most
\[
     4\sum_{j>k}[X^j]\prod_{p\in\mathcal P}(1+X/p).
\]
Update coefficients downwards, keeping an overflow bucket at
degree 17 and rounding every increment up in units of \(2^{-100}\).
The bucket includes its old mass times \(1+1/p\). On 7.6 million
addresses the bound is .078566 at depth ten and .004966 at
eleven. Eleven is the first depth meeting .02 **by this test**.
Enumerating every retained nonempty set still costs over
\(1.8795\cdot10^{49}\) subset visits for one address.

Alternatively omit every corner and read just the projected
coefficient. Assign the same guards first. Draw the third
digits and take the first CRT solution \(q_0\) above the lower
endpoint with combined modulus \(L_0\). Use \(q=q_0+L_0 v\)
with \(0\le v<2^{2300000}\) uniform. The total lift still has
more than 100 spare bits because \(L_0<2^{329858571}\).
Skip guard rejection and debit the probability of a prohibited
lift for the at most two large guards relevant to this address.
It is at most \(2(2^{-25}+2^{-2300000})\). The two small
guards are fixed modulo their squares.

Conditional on the third digits, a possible lift index \(h\)
comes from the fixed interval used for the four-lift bound.
For each eligible nonempty corner it is nonzero, since the
screened label is a unit modulo \(d\). Apply the inert sieve
to \(N_S+96h(q_0+L_0v)/d\). Omit the screened primes, large
guards and primes dividing \(h\). With \(|h|<2^{3092243}\),
the inflation is at most
\[
    \frac{1}{.30733}
       \exp\left(\frac{11054546}{2^{25}}+
                        \frac{3092243}{22\cdot2^{22}}\right).
\]
Here the [screen product](prime_norm_half_lottery_inert.md)
over odd inert primes exceeds .30733, \(w(p)<1/p\), and each
further prime in \(h\) has more than 22 bits in its logarithm
to base two. For \(M=2^{2300000},z=2^{1149900}\), the inert
denominator exceeds 520 before omissions and the endpoint
error is below \(2^{-100}\). Multiply the resulting uniform
support bound by the earlier 5.375 expected possible terms,
then add the two-guard loss. The result is below **.04828**
per address. The use of a common \(v\) across all corners and
slots is allowed by the union bound.

Using .05, nine votes out of eleven cost less than .015371
in bitmap error. Each vote needs its own third digits and
final lift. It still needs a fresh projected main product
of dimension greater than \(98000F\) and retrieval from the
quotient. Reusing the same digits and period would not give
the binomial bound. This variant alone exceeds the original
exact plan by over a factor of ten in total dimension.

## How short could the periods be?

### A bound for arbitrary decisions based on residues

Use the actual anchor words \(a<K\) of the two independent
packets, \(K\ge2^{166096762}\). Give the observer both slopes,
all coins independent of the anchors, each anchor modulo the
entire screening product \(W\), and adaptive queries of either
anchor modulo further positive integers. Along a transcript let
the lcm of the additional moduli on each anchor be at most
\(2^b\). Allow arbitrary functions of these observations, even
a full table at every disclosed modulus. This includes ordinary
cyclic replies with the fixed lists, since \(S\bmod q\) is
determined by \(a\bmod q\) once the slope and slot are fixed.

After fixing slopes and coins, every terminal transcript is a
Cartesian product of two progressions. Each anchor is fixed
modulo \(T=\operatorname{lcm}(W,Q)\) for its own additional
lcm \(Q\). Induct on queries. Every point consistent with the
previous replies takes the same next step, including stopping.
Each progression has at least \(2^h\) members, with
\(h=166096762-8388634-b\) by the
[binomial bound on the screen](prime_norm_half_lottery_trace.md).
The final proposed slot is fixed throughout the cell even
when either packet could be chosen.

The label step in this progression is \(6\cdot2^d T\).
Sieve one forbidden residue at each prime outside \(6T\)
through \(z=2^{\lfloor h/2\rfloor-64}\). Every candidate
exceeds \(z\). The same square has at most \(z^2\) total
endpoint error before division, since each simultaneous
condition is one residue. Its denominator obeys
\[
  \sum_{\substack{r\le z\\(r,6T)=1}}\frac{\mu^2(r)}{\varphi(r)}
       \ge \frac{\varphi(6T)}{6T}\log z .
\]
Indeed group the harmonic sum by the radical outside \(6T\)
and allow all exponents. A prime in the radical contributes
\(1/(p-1)\), while the unrestricted primes of \(6T\) cost
\(6T/\varphi(6T)\).

Write \(\delta=\varphi(W)/W>.11\). The prime factors of
\(6T\) above the screen number at most \(b/22\), each with
\(-\log(1-1/p)\le 2^{-22}\). The fraction of prime labels
in any leaf is therefore at most \(P(b)/\delta\), where
\[
       P(b)=\frac{3\exp(b/(22\cdot2^{22}))}{\log z}
                      +2^{-128}.
\]
The bound applies to the single output, with no factor for
the number of positions, adaptive choices or two packets.
It does not require GRH. At \(b=157000000\) this is below
.000610, and at \(b=157700000\) below **.05434**. Thus even
21 periods each at most \(2^{7500000}\) cannot reach .50
by this observation model. A credible faster reader can
also use information from other parts of the anchor. For
example, choosing a guard or a clip based on the hidden
digits would require a new analysis.

### Implication for the error of a single vote

A stronger restriction applies to the uniform per-address
error used above. For one fixed position write \(V\) for its
chance of a positive vote, zero off the screened set. Denote
the prime and full mark indicators by \(\Pi\) and \(C\).
For the uncapped law, if mean error on primes and mean error
on screened nonmarks are both at most \(\alpha\), then
\[
  (1-\alpha)p_-\le\mathbb E[\Pi V]
   \le\frac{P(b)}{\delta}\mathbb E[V]
   \le\frac{P(b)}{\delta}
       (m_++\alpha\delta(1+2^{-100})).
\]
Use \(p_-=1.30288\cdot10^{-8},m_+=1.42879\cdot10^{-8}\)
from the GRH packet model. The screen density discrepancy is
at most \(W/K\). At \(b=26000000\) this forces at least one
of the two conditional errors above .13010. The conclusion
also holds for a random mixture of votes under this same
per-vote information limit.

For a **pointwise** guarantee only on packets passing both caps,
set \(V=0\) on a failed cap. Cap failure is determined by the
screen and slopes, so the loss in prime mass is at most
\(.00115922\,P(0)/.11\) and the retained prime mass exceeds
\(1.245\cdot10^{-8}\). Take two independent replicas of the
single vote, with combined residue budget \(2b\). If the
pointwise error is \(\alpha=.12786655\), then
\[
 \begin{aligned}
   \mathbb E[\Pi V^2]&\ge
      (p_--.00115922\,P(0)/.11)(1-\alpha)^2,\\
   \mathbb E[\Pi V^2]&\le
      P(2b)\big(m_+/.11+\alpha^2(1+2^{-100})\big).
 \end{aligned}
\]
At **\(b=52000000\)** the lower bound exceeds
\(9.4699\cdot10^{-9}\) while the upper is below
\(8.1337\cdot10^{-9}\). Thus the short-period vote cannot
give the guarantee used by the successful width calculation.
A general threshold on many votes can disclose a larger lcm
and need not satisfy that guarantee.

## Reproduction and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_tails.py
~~~

* The [replay](prime_norm_half_lottery_tails.py) checked the
  tail recursion against exact subsets at 6, 9 and 12 directions,
  24 rational Selberg main terms, 4,152 pointwise majorants,
  2,927 endpoint bounds, eight denominator conversions and 254
  harmonic coefficients. All agreed.
* On 396 screened addresses the folded products matched 178,896
  direct cyclic queries. A single period gave 35,264 losses
  and 49,044 additions at these small sizes. Treating every
  upper turn as complete changed 79,450 replies. Of 1,943
  degrees forced even by two primes, 51 were odd when clipped.
  The early-prefix inequalities passed 9,504 cases. All 49,500
  independent triples gave the binomial counts. Reusing one
  period changed their error rate at 371 addresses.
* The transcript check passed 578 adaptive leaves including
  106 singletons and partial progressions. Two prime-researchers
  independently developed or audited the sieve, smoothing,
  endpoint errors, vote bounds and transcript argument. A
  separate direct signed enumeration matched all 710,325
  cyclic positions on 1,053 periods. Independent binomial
  optimization reproduced the selected widths.
* Four timed low-priority runs, including the focused transcript
  check after the last change, used **10.03 M4 CPU seconds**,
  10.28 summed wall seconds and 81,772,544 bytes peak RSS.
  Independent small checks were untimed. No GPU or cloud use.

Keep the [actual supply and proof costs](prime_norm_half_lottery_strands.md)
for independent 1,024 by 32,767 packets, possible overlap, no
prior exclusions, the two and three conditions, and the charged
[screen](prime_norm_half_lottery_sharing.md) through \(2^{22}+1\).
Under Dirichlet GRH the proof-eligible starts per slope and
slot before the caps exceed \(2^{221461753}\) or \(2^{166096735}\).
Charge the original inputs, 10,800 seconds of setup, four
.001-second actions per slot, selection, output, 75 reserve
days, a deterministic proof and an independent replay. At the
two depths each path costs 553,654,609 or 498,289,591 squares
at .0066899224 seconds and 996,578,221 or 830,483,167 linear
steps at 0–.001 seconds. These are pilot prices.

Add 21 independent 332,192,781-bit words, 872,006,051 bytes
packed, at 16–80 seconds per draw. Allocate 159,600 seconds
for 159.6 million survivor votes at .001 seconds each. Five
bits per position for both full tallies require 41,941,760
bytes plus the input and output bitmaps. This leaves
**15,214,309–17,208,980** or **16,287,328–17,949,767**
seconds to generate the screen and lists, form every cyclic
product, compute the actual addresses, cover any scan or
memory overrun, retries and handoff. Writing a single bit per
cyclic component at 320 decimal GB/s over 21 products would
take over \(2^{332192728}\) years. Even one dense product
requires over \(2^{332192790}\) bits. No acquisition within
the budget or measured prime enrichment follows.

The [priced direct estimate](prime_near_precision.md) remains
**139,017–159,354 years for 50%** on one M4 thread and one T4,
with independent final survivors, proof and replay. The December
20 [EFF listing](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules) checks apply.
The $150,000 tier requires a distinct prime of at least 100
million digits, earliest verifiable UTC deterministic proof,
reproducible public methods, code, hardware and timing records,
unrestricted redistribution, independent checking and a published
citation after EFF-approved refereed review. No qualifying discovery.

## Follow-up protocol · arbitrarily many short periods

An exact average of many short votes may determine a decision
even though any small list of its constituent periods reveals
too little. Test stability under simultaneous perturbations of
all the retained scores. Allow the ideal rule to use the exact
average of **any number** of votes, thresholding, ranking,
nonlinear postprocessing, prior coins and all screening residues.
Require that one sampled vote vector for both packets can be
computed with at most \(b\) new bits of log lcm per anchor.
Test whether a small empirical sample would reproduce a stable
decision often enough to violate the residue bound. Include
every retained address, cap failures, adaptive queries within
a vote, and ties.

Before evaluation, sharpen the posterior with the central
binomial bound in successive dyadic intervals above the
screen. Test \(b=32,64,128,1024,4096\) per sampled vote,
combined 157 million bits and simultaneous tolerance
\(.00225\sqrt{b/64}\). Target a joint probability below .0005
of a stable decision and a prime output. Include a separate
test of 26 million bits on capped packets and the expected lcm
required with arbitrary stopping. On a fully enumerated small
panel compare exact vectors, empirical decisions, ties and
near-threshold cases. Check disjoint, overlapping and repeated
periods. Count how often a purported stable decision changes
inside the tolerance. Treat simulation as a proof device and
charge the full cost of any proposed actual search.

### Sharper bound and stability result

Let \(b_j\) be the sum of the base-two logarithms of the new
distinct prime factors in \(2^j<p\le2^{j+1}\), \(j\ge22\).
Their product divides \(\binom{2^{j+1}}{2^j}\), so
\(b_j\le2^{j+1}\). Replace \(b/(22\cdot2^{22})\) in \(P(b)\)
by the maximum of
\[
           \sum_{j\ge22} b_j/(j2^j),\qquad \sum b_j\le b.
\]
Fill the buckets in order, since the coefficients decrease.
Denote the improved price by \(P_*(b)\). At 157 million bits
the prime fraction is below .000159162, and at 157.7 million
below **.014092**. For arbitrary stopping, write \(D\) for the
larger log lcm disclosed on the two anchors. On terminating
leaves with \(D\le b\) the same bound applies, so
\[
     \Pr(\text{prime output})\le P_*(b)/.11+\Pr(D>b).
\]
Choosing a prime with probability .50 requires
\(\mathbb E D>78475011\) bits at \(b=157000000\).
At 26 million bits per vote, replace \(p_-\) in the first
moment inequality by \(p_--.00115922P_*(0)/.11\), setting the
vote to zero on cap failure. Even conditional on passing the
caps, at least one of the two mean errors must exceed .13662.

Now allow an ideal vector \(v\) of scores in \([0,1]\) on the
retained positions of both packets. Conditional on fixed prior
coins and permitted initial data, assume the scores are means
of a common distribution of vote vectors. Each independent
sample of the vector uses at most \(b\) new log-lcm bits per
packet. A single short cyclic product queried at every retained
position qualifies. A fixed ensemble can be sampled by drawing
a member with replacement. No independence between positions
is required. Give the decision rule all scores exactly and
allow arbitrary postprocessing using the disclosed initial data.
Call its chosen slot stable at tolerance \(\eta\) if all changes
of at most \(\eta\) in every score preserve that choice.

Simulate with \(t=\lfloor157000000/b\rfloor\) vector samples.
The lcm of all queried moduli per packet fits 157 million
bits. By Hoeffding and a union bound over all retained positions,
on **each** fixed input the empirical scores miss the tolerance
with probability at most
\[
               \beta=2\cdot7600000\,\exp(-2t\eta^2).
\]
A stable prime choice therefore forces the simulator to choose
a prime with probability at least \(1-\beta\) on that input.
The simulation is bounded by the posterior estimate, giving
\[
 \Pr(\text{stable and prime})\le
             \frac{P_*(157000000)}{.11(1-\beta)} .
\]
This multiplication is stronger than adding the approximation
failure to the prime fraction. It works regardless of the number
of votes defining the exact scores. The ideal decision must
use only the scores and the free observations, or charge any
other disclosed residues to the budget.

At \(b=32,64,128,1024,4096\) and
\(\eta=.00225\sqrt{b/64}\), the additive control is always
below .000408 and \(\beta<.000249\). The joint probability
above is below **.00015921**. At 64 bits the simulation uses
2,453,125 draws and the tolerance is .00225. Hence a successful
scheme with at least .50 probability would need more than
.49984 probability of a prime choice that can be changed by
a perturbation of that size. This conclusion covers fixed
signed products, unrestricted tables and nonlinear decisions.
It leaves open exact decisions with very small margins.

The [small panel](prime_norm_half_lottery_tails.py) used the
600 clip, consecutive groups of four screened positions, five
periods per group and all ordered triples with replacement.
The rule chose the first maximum at or above one half.
There were 159 groups, 73 tied maxima, 103 near the threshold,
33 certified stable by the gap test at tolerance .15 and
19,875 triples. All 942 stable, in-tolerance cases agreed.
There were 12 changes inside the tolerance without the gap
certificate and 751 changes on stable groups outside the
tolerance. The focused replay added .41 CPU and .54 wall
seconds. Including it, the five timed runs cost **10.44 M4
CPU seconds**, 10.82 summed wall seconds and 81,772,544 bytes
peak RSS. The simulation is an information bound. The earlier
discovery estimates and full acquisition charge still apply.

### Next decisive experiment

Test exact thresholds even with vanishing decision margins.
Start with periods whose factors beyond the free screen are
pairwise coprime. On the shallower packet compare joint moments
of the vote sum for a prime position with a reference product
law on allowed residue classes. Use the GRH progression errors
at every order, including the number of subsets, the local
unit restrictions and any omitted divisibility classes. Try
a uniform distribution-function bound from a low-degree
polynomial majorant or a characteristic function with a finite
smoothing window. Include rare unbalanced votes, atoms,
repeated periods, shared factors and conditioning on the screen.
Test small exact laws with matching low moments and different
threshold counts. Distinguish per-position recall and spurious
marks from success of a single choice using the whole vector.
