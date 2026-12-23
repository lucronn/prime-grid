# Two modular progressions of seeds and a pooled answer

## Protocol · 2026-12-18

Keep the [signed index](quadratic_line_radius_short_word.md)
\(t=|1+4i|\) and the uniform radius law at each
width separately. Sample two independent arrays.
Within an array take seed indices
\(j_v=a+bv\bmod P,\ 0\le v<m\), where \(P=2^I-c\)
and \(c\) is the smallest positive integer making
\(P\) coprime to every prime through the largest
index difference. Draw the two coefficients uniformly
with rejections. Test the effect of dropping the small
modulus change. Transfer the .87 normalized mean, pair
and triple ceilings and .0004 composite loss per
\(2^{23}\) slots from the original uniform interval.
Price both truncation and retries.

* For \(n=16384\), arrays of 256 and 255, use a
  degree-16 primitive signed twist inside each seed
  and a random geometric weight across seeds in each
  array. Test a 19-answer schedule, including all
  terminal calls. Ask for the first array then descend
  on a nonzero answer. Otherwise start descent with the
  second array's total unknown and pad its all-right
  leaf with zero. Use pairwise independence only
  inside each array, and charge every geometric
  cancellation. Require a conditional floor above .51.
* For \(n=65536\), arrays of 128 and 127, replace
  the degree-16 tags by the [norm-one tags](quadratic_line_radius_code.md)
  of order 65,537 raised to the **signed index**.
  Attempt to recover one or two positions from the
  final leaf with no further answer. Charge all
  triples using the full finite joint upper sieve.
  Require a conditional floor above .50 on eight
  answers. Check the first sufficient second length
  keeping the first full and the effect of balancing
  both lengths. Include the failure of the old
  square tag, endpoint pairs and zero answers.
* For each group query split the actual modular
  indices into genuine arithmetic progressions.
  Use short integer relations for the step. Bound
  all wraps and count the constituent terms through
  recovery. Check every starting point and step on
  small composite and prime moduli and planted
  wraps on groups of length 128 and 256. Require
  that every input occurs once. Compare geometric
  aggregation and explicit contributions. Exhaust
  the padded binary descent on small field words
  with initial total unknown, including zero sums
  and last leaves. Check the geometric root debit
  on small fields. Use one low-priority thread and
  no target-sized powers or new prediction data.
  Report both the cost per returned answer and
  the cost per individual constituent. A shorter
  transcript alone earns no compute gain.

### Refinement before replay

At the wider setting, also try a proposal from
the independent checker. Thin **good** leaves
with one or two primes. Charge an oversized leaf
against a good one at a distinct position inside
the same run, or against success in the second
run if the first run wins priority. Keep the
earlier full debit as a control. Test both
orientations of near-balanced lengths and seek
the least combined length in the two-array model.
Compare the deterministic limits of 15 and 22
ordinary runs proposed by a second prime-researcher.
Try step \(2/17\) at zero start and 128 positions
as a worst-case control.

## A query over a whole interval of seeds

Use the [radius distribution and signed tag](quadratic_line_radius_short_word.md)
with \(X=2^{166096417}, A=X-1,\ L\) the product
of split primes through \(2^{20}\). For a seed index
\(j\) let \(u_j=u_0+2j\). Write \(F=\Delta^9\)
or \(\Delta^{17}\) and \(t_i=|1+4i|\) for
\(-n/2\le i<n/2\). The outer query on an interval
\(D\) within one array is
\[
 W_D=[q^{A^2}]F(q)\sum_{v\in D}\beta^v
   \sum_i\alpha^i q^{XL^2u_{j_v}^2(1+4i)^2}
       =\bigoplus_{v\in D}\beta^v S_{j_v}.
\]
The inner series can extend over all signed
integers by the complete radius. Each \(S_j\)
is one signed weighted batch answer.

| Slopes \(n\) | Seed bits \(I\) | First array cap | Second cap | Degree | Order of \(\alpha\) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16,384 | 82,292,720 | 256 | 255 | 16 | 65,535 |
| 65,536 | 82,292,716 | 128 | 127 | 32 | 65,537 |

For 16 bits choose \(x\bmod(x^{16}+x^{12}+x^3+x+1)\).
The [replay](quadratic_line_radius_pool.py)
checks its order by all four prime divisors of
65,535. Having that many distinct powers proves
that every nonzero element is a unit. For 32 bits
use the [norm-one element](quadratic_line_radius_code.md).
In each case the \(n\) consecutive signed exponents
give distinct nonzero tags. With 65,536 slots the
old tags \(\alpha^{t^2}\) would collide, for example
at unsigned slope indices 32,767 and 32,769.
The signed tags use all but one norm-one element.
Conjugation still gives \(ab=(a+b)/(a+b)^{65536}\)
for distinct tags \(a,b\), so the pair decoder
works without changing its field operations.

### Exact pairwise independent seeds on almost the full interval

Put \(J=2^I,\ P=J-c\). For the two rows respectively
take \(c=3,5\). These are the least positive changes
making all nonzero position differences units modulo
\(P\), checked by reducing \(2^I\) at the primes
through 255 or 127. No primality of \(P\) is required.
Use two independent sets of coefficients
\[
             j_v=a+bv\bmod P,\quad 0\le v<m,
 \qquad a,b\ \text{independent uniform modulo }P .
\]
Allow \(b=0\) and all repetitions. For any two
different positions the determinant is a unit,
giving two independent uniform indices by inversion.
Using \(J\) instead would fail already at difference
two. Within each array draw \(\beta\) independently
and uniformly among the \(R\) powers of \(\alpha\).
The two arrays use independent weights.

For each of \(a,b\) allow two independent \(I\)-bit
attempts, rejecting values at least \(P\). For each
outer exponent use up to 128 samples of 16 or 17
bits, accepting just \(0,\ldots,R-1\). The combined
failure probability is at most
\(4(c/J)^2+2\cdot2^{-128}<\epsilon=2^{-100}\).
The accepted distributions are exact. The four
accepted affine parameters occupy 41,146,360 bytes
at either width, up to twice that much randomness
for the possible second attempts, plus at most
544 bytes of exponent randomness. Only small
residues and exponents were used in the replay.

### Descending without the second total

Query the entire first array. On a nonzero answer
keep it, then ask just the left child at each step.
Choose left if it is nonzero, otherwise right.
A known nonzero parent stays nonzero and its word
remains known. Pad the unused leaves with zeros.

On a zero first answer, enter the second tree
without asking its total. Follow the same rule.
As long as the answer is unknown the path follows
right children on zero. If the hidden total was
nonzero this cannot reach the final all-right
leaf, which is empty. The first nonzero left child
restores the known-word invariant. Thus the same
bound of one total followed by eight or seven
child calls works on both paths. If the second
total was zero the procedure may still recover
a mark. No credit is taken for that event.

At the leaf divide the received word by \(\beta^v\).
At 16 bits a further ten weighted slope queries
leave at most 16 independent tags, so the
[terminal basis](quadratic_line_radius_short_word.md)
recovers every mark there. Total **19 calls**.
At 32 bits decode a singleton or an unordered
pair immediately. Total **eight calls**. This
second method must pay for every large support
capable of spoiling its chosen answer.

## Conditional discovery bounds

Use \(W=2^{23}\). For **each width separately**
assume \(\mathbb E C\ge .87 n/W\) on the original
uniform seeds, for the true prime count \(C\).
Write
\[
 p=.87 n/W-1.5\cdot10^{-12}\binom n2-\epsilon,\quad
 \gamma=3.897\cdot10^{-18}\binom n3(1+\epsilon).
\]
On the prime-only input \(C=1,2\) implies a
nonzero word. The indicator of this event is
at least \(C-\binom C2\). The [joint sieve](quadratic_line_radius_moments.md)
has the same three-prime ceiling at the larger
widths since its endpoint at \(I=82292716\)
is below \(2^{-466}\) and \(4n<2^{20}\).
Discarding \(c\) seeds changes a probability
by at most \(c/J<\epsilon\), and
\(1/(1-c/J)<1+\epsilon\). Thus on the new
interval a good leaf with one or two primes
has probability at least \(p\) and a bad leaf
with three or more has probability at most
\(\gamma\). These two constants are approximately
.00357569868 and .000182809629 at width 65,536.
Across lengths \(l,r\) the additional debit is
\[
 D=(l+r)n\cdot .0004(1+\epsilon)/W+\epsilon
\]
for composite marks anywhere and sampling failure.
This uses the [expanded square-tail bound](quadratic_line_radius_short_word.md).
It also charges unused seeds. For 16 bits a
large support causes no decoding loss, so use
zero in place of \(\gamma\) in the debits.

### Full debit control

Independently thin the good indicators in the
proof to marginal \(p\), retaining pairwise
independence. The probability of at least one
is at least \(mp-\binom m2p^2\). Given any such
realization, the polynomial \(\sum_v S_{j_v}z^v\)
is nonzero, even on repeated seeds. At most
\(m-1\) choices of the outer weight can make it
vanish. Define
\[
 B_m=(1-(m-1)/R)(mp-\tbinom m2p^2).
\]
Independence between arrays and the worst-case
triple debit give the floor
\(B_l+(1-B_l)B_r-(l+r)\gamma-D\).
At the two full sizes it is .52151553 and
.53282742 respectively.

### Charge bad leaves only when they can interfere

For the 32-bit plan let \(h_m\) lower-bound
the chance of a nonzero aggregate with no bad
leaf. A bad leaf cannot coincide with a thinned
good leaf and at other positions the indicators
are independent. Therefore one may use
\[
 h_m=B_m-m(m-1)p\gamma,\qquad
 \mathcal P=h_l+(1-h_l-l\gamma)h_r-D .
\]
Indeed the first array only prevents taking a
safe second answer when it has a nonzero word.
Its probability of a nonzero unsafe word is at
most \(l\gamma\). The resulting bound increases
in both lower bounds in the ranges used here.
This first refinement gives .55769930 at
\(128+127\).

There is a smaller loss for a two-term polynomial.
For two nonzero coefficients at distinct positions
\(v,w\), cancellation requires a prescribed value
of \(\beta^{v-w}\). The order 65,537 is prime and
the difference is a unit. At most one weight
cancels the pair. Let \(G,B\) count actual good
and bad leaves before thinning. Conditional on
their words, the probability of a nonzero
aggregate with no bad leaf is at least
\[
       G-(1+1/R)\binom G2-GB.
\]
For \(B=0\) this is exact for zero or one good
leaf, valid at two by the preceding argument
and nonpositive above two. For \(B>0\) it is
nonpositive. For good marginal \(x\) the resulting
lower bound is
\[
       H_m(x)=mx-(1+1/R)\binom m2 x^2-m(m-1)x\gamma .
\]
It increases up to .004 for \(m\le128\).
When \(x\ge.004\) thin to .004 in the previous
bound instead. The replay verifies this is
above \(H_m(p)\) at every length. Thus one
can use \(h_m=H_m(p)\) in \(\mathcal P\).
This improves the full lower bound to **.55857773**.
Both refinements came from the independent
prime-researcher calculation.

| Slopes and rule | Array caps | Best previous lengths and floor | First passing lengths and floor |
| --- | ---: | --- | --- |
| 16,384 · basis | 256 + 255 | 239 + 239 · .49994328 | 240 + 239 · .50061663 |
| 65,536 · charge all triples | 128 + 127 | 113 + 113 · .49910029 | 114 + 113 · .50035202 |
| 65,536 · priority | 128 + 127 | 103 + 106 · .49942773 | 104 + 106 · .50085070 |
| 65,536 · two-term loss | 128 + 127 | 103 + 105 · .49865654 | 103 + 106 · .50009311 |

These are minima in total length for each
displayed bound with both lengths positive.
At each total optimize the orientation. Every
one-step increase in either length improves the
bound. For a step \(\delta\) of the relevant
curve \(B_m\) or \(h_m\), a lower increment is
\(\delta(1-\max_m h_m)-\gamma-.0004n(1+\epsilon)/W\),
using \(B\) in place of \(h\) for the full debit.
For a second-array increase use \(l\delta<1\)
to absorb the unsafe first probability. The
rational replay checks positivity. With the
first length fixed at 128 the passing second
lengths for the three wide bounds are 100, 84
and 83. The two-term result at 82 is .49857103
and at 83 is .50010091.

## Reducing an arbitrary interval to ordinary progressions

Within a contiguous interval of \(N\) positions,
translate the initial seed and write the reduced
indices divided by \(P\) as
\(y_v=\{\lambda+v\theta\}\), \(0\le v<N\).
We need both \(v\) and the actual representative
of the seed to be affine on each run. A
prime-researcher obtained the following bounds
for **any** start and step, including nonunits.

| Maximum \(N\) | Ordinary runs, at most |
| ---: | ---: |
| 128 | 15 |
| 256 | 22 |

Here is the construction. For \(N\le128\) take
threshold 9 and for \(N\le256\) take 12.
Bracket \(\theta\) by neighboring reduced fractions,
starting at \(0/1,1/1\). Insert the mediant,
keeping the two neighbors containing \(\theta\),
until a denominator reaches the threshold. If
\(\theta\) is itself a fraction of smaller
denominator use its constant-residue progressions.
Reflect by replacing \(j\) with \(P-1-j\) if
needed to put the smaller denominator on the
left. Write the resulting bracket as
\[
 p/q\le\theta\le p'/r,\quad p'q-pr=1,\qquad
 \delta=q\theta-p,\quad \eta=p'-r\theta .
\]
Then \(q\) is below threshold and \(r\) is at
least threshold but at most twice the threshold
minus two. Both residuals are nonnegative, with
\(r\delta+q\eta=1\). The two integer columns
\((q,p),(r,p')\) are unimodular. Using their
coordinates \(i,j\) for \((v,\lfloor\lambda+v\theta\rfloor)\)
gives exactly the integer points in the strip
\[
 0\le v=qi+rj\le N-1,\qquad
 0\le y=\lambda+\delta i-\eta j<1 .
\]
Each line of constant \(i\), \(j\) or \(i+j\)
gives one ordinary arithmetic progression since
its intersection is an interval.

Write \(I_*,J_*\) for the two coordinate spans.
Let
\[
 E=q i_{\min}+r j_{\min}+qr,\qquad
 E'=N-1-q i_{\max}-r j_{\max}+qr .
\]
Both are at least \(q\). For the first choose
points at the two minima and subtract the minima
from the coordinates, giving \((s,0),(0,t)\).
The difference in \(y\) gives \(\delta s+\eta t<1\).
Thus either \(s<r\) or \(t<q\). In the former
case \(E=v_{(s,0)}+q(r-s)\ge q\), in the latter
\(E=v_{(0,t)}+r(q-t)\ge q\). Reflecting both
coordinates proves the other bound. Hence
\[
       q I_*+r J_*\le N-1+2qr-2q .
\]
At 256 positions,
\(22(q+r)-2q(r-1)\ge264>255\) for \(q\le11,r\ge12\).
So at least one span is below 22. At 128, for
\(q\le7,r\ge9\), use
\(15(q+r)-2q(r-1)\ge128>127\).
In the remaining case \(q=8\) and \(r=9,11,13,15\).
If both spans are at least 15 then
\(16\le E+E'\le r+7\). Both endpoints are below
\(r\), and both spans must be exactly 15 since
an additional step would cost at least eight.
Relative to the minima, \(8i+rj\ge8r-E>7r\),
so \(i+j\ge8\). Relative to the maxima the same
argument gives \(i+j\le30-8=22\).
Thus at most 15 lines of constant sum suffice.
These lines have positive position step \(r-8\).

The replay independently tries every common
position step that could improve the current
count and both orientations of its seed
difference. At start zero, \(\theta=2/17\)
and \(N=128\) the best count is 15 under this
single-step rule. At production size the bracket
uses only comparisons and small multiples of
\(I\)-bit integers. One may also generate all
at most 256 seeds successively and split at
wraps for each of the three candidate steps.

On a run with \(v=v_0+ds,\ j_v=j_0+es\), the
summand outside \(F\) takes the form
\[
 \beta^{v_0}\sum_{0\le s<L_*}(\beta^d)^s
   \sum_i\alpha^i
   q^{XL^2 (u_0+2j_0+2es)^2(1+4i)^2}.
\]
This exact two-variable sum retains a mixed
term in \(s^2i^2\). The progression decomposition
does not separate its two variables.

## Controls, cost and scope

Use the [one-thread command](quadratic_line_supply.md)
with [the pooled replay](quadratic_line_radius_pool.py).
All 36 small affine joint laws checked. Four
dyadic cases lost independence. Of 16,384 padded
trees, all 12,288 with nonzero total recovered a
nonzero leaf and 3,840 zero totals also succeeded.
Over the field of eight elements, 4,676 nonzero
polynomials had 4,067 roots in the multiplicative
group, with the degree bound verified on each.
The wide table setup took .327 M4 CPU seconds
and 128 pair inversions plus endpoint controls
took .0124. Six aggregate tests with repeated
seeds, weights, ordinary runs, unscaling and
final decoding all passed. At each maximum
length the 1,107 complete miniature arrays
attained the predicted worst case. These test
the supplied-word operations. The full replay
used 2.46 CPU seconds, 13.94 wall seconds
and 59,752,448 bytes peak RSS. A separate
[legacy decoder replay](quadratic_line_radius_code.py)
used .69 CPU seconds, 1.67 wall seconds and
35,520,512 bytes peak RSS. Its original 8,192
tags, 1,024 mirrored pairs, subset and positive
theta controls still passed.

The eight calls cover at most \(128+64+32+16+
8+4+2+1=255\) constituent seed words with
repetitions. They use at most \(4\cdot15+8+4+2+1=75\)
ordinary runs. The 19 calls cover at most
511 seed words and ten restricted slope calls,
the latter touching \(8192+\cdots+16=16368\)
more slots if independently expanded. The nine
outer calls use at most \(4\cdot22+16+8+4+2+1=119\)
ordinary runs. The eight-call schedule with
103 and 106 draws uses 13,697,024 planned raw
slots. If individual seed words are acquired
directly, cache them. They fit in 836 bytes,
plus the seed descriptions. This needs 209
distinct position answers at most. Pooling is
valuable only if an aggregate is cheaper to
obtain than its individual constituents.

Reserve 75 days for setup, random generation,
retries, decoding, validation and failed work.
Charge 1 ms per planned raw slot plus 25.722
to 38.582 modeled T4 days each for one
deterministic proof and its independent replay.

| Plan | Planned slots | Conditional floor | Average total seconds per returned answer |
| --- | ---: | ---: | ---: |
| 19 calls, 256 + 255 | 8,372,224 | .52151553 | 967,399–1,084,365 |
| 19 calls, 240 + 239 | 7,847,936 | .50061663 | 967,427–1,084,392 |
| 8 calls, 128 + 127 | 16,711,680 | .55857773 | 2,296,531–2,574,324 |
| 8 calls, 103 + 106 | 13,697,024 | .50009311 | 2,296,908–2,574,701 |

On the full eight-call path the same allowance
is 72,048–80,763 seconds per constituent seed
word if separately expanded. On the full
19-call path it is 35,969–40,318 seconds per
seed word **including** a pro rata share of the
ten extra restricted calls. Individual expanded
answers are also unknown at this scale.
The acquisition times remain unmeasured. The margin in the shortest wide schedule
is only about .000093. There is no measured
search gain, production prime mean, or claim
of a qualifying prime.
