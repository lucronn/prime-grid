# One ordinary interval per answer on a single progression

## Protocol before the census · December 21, 2026

Flatten both axes of the [regular product study](gfn_theta_lattice.md)
into one list **in base order**. Use a fixed raw progression
\(D_i=631914000005+150i\), \(0\le i<5510000\),
\(B_i=2^{40}D_i,\ N_i=1+B_i^{2^{22}}\). The common
5-adic valuation one makes the bases primitive. Require
correct digit and bit bounds, proof by the one base-three
congruence and no duplicate. The local product at depth
37 predicts .762754684 live. Under the earlier rate,
equal means, perfect gates and execution debit, the
22-answer estimate at full capacity is .49683 at 36 bits
and .50498 at 37 bits at .99 density. Use the first
\(2^{22}\) survivors as the panel. Reject supply on
shortage and keep unused survivors unlabeled.

* Sieve the 1,264 progression primes below \(2^{37}\).
  For each q enumerate just half the unit roots by
  multiplication by a fixed residue, checking both signs
  in index coordinates. Use exact \(q^2\) lifts only on
  matches. Require zero squares, closure at the negative
  start, literal small and physical controls, and an
  independent digest of the full live mask. Measure
  first strikes, all hits, prefix lengths, total position
  work and visits through a full binary descent.
  Record 32, 36 and 37 bits. Aim below eight M4 CPU
  seconds for the main census with early exit if the
  predicted work is substantially exceeded.
* Use the signed gates and independent terminal decisions
  conditional at 37 bits. Derive the pair bound from
  width, the 5 column and congruences. Assume the usual
  total mean between \(t=2^{22}\cdot37\cdot
  1.781072417990197\rho/333192839\) and 1.2 on the
  selected survivors, with \(\rho=1,.99\). Test a scalar
  concentration condition on the 23 deterministic group
  masses, \( \sum z_i^2\le .34(\sum z_i)^2\).
  Include signed dependence, false marks, execution,
  census, deterministic proof, retries and independent
  replay. Require at least .500087571661 at both rates.
  Check the effect of large individual rates and a failed
  case under only the pooled total. Price against a
  matched 36-bit rate and the [product rule](gfn_theta_row.md).
* Every paid mask must be a single unweighted interval
  in this one progression, including all intervening
  first strikes. Require 22 binary answers, one nomination
  and fewer than 5.51 million raw visits on every path.
  Check all small supports with inserted zeros and
  adversarial gap sizes. A short query description alone
  earns no campaign savings. No GPU, cloud or target tests.

### Refinement after the census

Both censuses have 4,203,106 live, so the required panel
fits. Before pricing the mass bound, optimize the exponential
comparison itself. For fixed \(T\) and
\(\sum z_i^2\le cT^2\) test whether
\(\sum\log\cosh z_i\) is maximized at a single smaller
positive entry, equal larger entries and zeros.
Use strict concavity of the first derivative to constrain
stationary points on each positive support, and the second
variation to rule out two small entries. Check all integer
compositions at a small total, the equal case, unequal
two-point cases and a counterexample to always using
23 positive entries. Compare the .34 test with
\(\log\cosh(z)\le z^2/2\). Find the last passing
millionth for this certificate at both rates. Use a
coarse integral tail over every k and avoid giving any
credit for the independent tree result in this comparison.

### Endpoint-only variant before checking it

Use the full selected raw interval in increasing order.
Let P be the parity of the prefix ending at an arbitrary
index, with P zero before the first entry. Always ask
P at the last survivor of the left half. Retain the
left half on one and the right on zero, without querying
the final full prefix. Predict the exact same outcome
as ordinary left-half parity descent for every support,
despite nonmonotonicity of P. Also try measuring how
many normalized low bits of \(D_i^L\) suffice to distinguish
all raw bases including holes, and find an explicit pair
showing minimality. Analyze whether low-end collisions
can help an endpoint formula here. No primality labels
or new census.

## One list of qualifying sizes

The [directed widths](gfn_theta_line.py) range from
100,000,000 to 100,002,381 decimal digits and
332,192,809 to 332,200,718 bits. The two D endpoints
are 631914000005 and 632740499855. Each \(\nu_5(D)=1\),
each D is a unit modulo six, and all bases are distinct.
With \(L=2^{22}\), \(N=5\bmod12\) and
\(2^{40L}>\sqrt N\), the [same base-three order
criterion](gfn_rectangle.md#census-and-proof) proves
primality if and only if \(3^{(N-1)/2}=-1\bmod N\).

A prime divisor q sees the base with order \(2L\).
For \(q=1+2Lk\) and a quadratic nonresidue c put
\(g=c^k\bmod q\). It has order \(2L\). Take
\[
 A=D_0/150\bmod q,\qquad
 w_j=g^{2j+1}/(150\cdot2^{40})\bmod q,\quad 0\le j<L/2.
\]
A strike requires \(i=\pm w_j-A\bmod q\). All q exceed
the interval length. With \(f(a)=\min(a\bmod q,-a\bmod q)\)
test \(|f(w_j)-f(A+2755000)|\le2755000\) before the
exact sign checks. Folding is distance nonincreasing on
the circle so this loses no root. The [integer
implementation](gfn_theta_line.cpp) uses eight independent
chains stepping by \(g^{16}\) and verifies the negative
endpoint of each. For a fixed multiplier y, use
\(\lfloor x\lfloor 2^{64}y/q\rfloor/2^{64}\rfloor\).
It underestimates the exact quotient by at most one.
The provisional remainder fits in a word since it is
below \(2q\). This gives 2,650,800,128 paired positions.
Every hit was verified at \(q^2\) from the original B
using the [two-digit lift](gfn_theta_lift.h).

| Cut | Primes | Hits | Distinct exclusions | Live |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 44 | 755,872 | 708,940 | 4,801,060 |
| 36 | 630 | 1,341,896 | 1,193,367 | 4,316,633 |
| 37 | 1,264 | 1,488,947 | 1,306,894 | 4,203,106 |

All square checks were negative. The [Pell
bound](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
forces zero ordinary parity on each struck cell because
\(40\cdot2^{21}>2^{18}(37+2/\log 2)\).
The [independent audit](gfn_theta_line_audit.md) used
16 fused chains and separate integer lifts, checking
121,344 physical controls. The two 37-bit SHA-256 digests
over all bytes in raw order, one for live, agreed.

~~~text
77681e3c590392aedf1caaf66d59bac821eb74535c1b9a7b890b33563c087819
~~~

## Deterministic interval questions

Use the first \(N_*=2^{22}=4194304\) live entries,
including raw indices 0 and 5,498,434. There are 8,802
spares. At every step the current list has a power-of-two
number of survivors. Split in half by count. Ask the
parity of the ordinary bits \(O(N_i)=\tau(N_i)/2\bmod2\)
on the **shorter raw span**, including every intervening
strike. Keep it on an odd answer and the other on even.
Nominate the final survivor once. Since a prime has
ordinary bit one and a false one requires a square factor,
charge every possible square and require deterministic
proof and independent replay on the nomination.

On the all-zero path the asked groups and final singleton
partition the panel into 23 groups of sizes
\(2^{21},2^{20},\ldots,2,1,1\). If any group is odd,
the first odd group reached yields a mark by bisection.
If all are even the implicit singleton is empty. This
describes both hits and failures exactly in the mark model.
It does not presume monotonicity of interval parity.

The maximum number of visits at a split is the smaller
child span plus the larger of the two child path costs,
with singleton cost zero. It is at most the parent span
minus one by induction. Each child is attainable by a
singleton, so the recurrence is exact. The two top spans
are 2,748,125 and 2,750,309, with descendant costs
2,748,118 and 2,750,300 respectively. The worst path
takes **22 answers and 5,498,425 visits**. This saves
5.5448% against the two-axis [affine progression
rule](gfn_theta_lattice.md) and costs 2.2563% more
visits than [affine prime ranks](gfn_theta_row_windows.md).
Every question is one interval in one ordinary progression.
The [small checks](gfn_theta_line.py) covered 45,660
supports with gaps, including 2,685 missed nonempty
supports and 1,156 tight path costs.

## What the modeled probability needs

Use the [prescribed signs](gfn_sign_prefix.md#conditional-law-and-variance),
independent future prime columns and independent terminal
decisions at the new information set. The factor five has
valuation one, and \(D_i/5<2^{37}\) makes all fresh primes
units. For two cells the common index is the gcd of the
differences of their odd valuation vectors. Any divisor d
of this index forces their ratio to be \((a/b)^d>1\).
Here \(b^d\le D_{\max}/5\) and total relative width is
less than \(1/700\). For \(d\ge4\) the relative difference
is at least \(8/b\), too large. For \(d=3\), since both
normalized odd parts equal one modulo 30, \(a-b\ge30\),
again impossible. Thus the index is at most two and a
pair has joint strike chance at most \(2/k^2\).
At earlier cuts explicitly disable a gate on nonunits.

Put \(K=2^{14}\). For the panel only, use the [whole
event comparison](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law)
with \(\sum(k-1)^{-2}\le1/(K-2)\), plus the
[square model](gfn_theta_strip.md#conditional-risk-and-price)
and execution reserve. With total mean \(T\le1.2\),
the combined charge is
\[
 B=.0040042001+\frac{2\cdot1.2^2}{K-3}
                 +\frac{N_*}{2^{23}(K-1)}
 <.004210532984 .
\]
No random draw is needed. Marginal calibration, terminal
independence, the signed gate law and the square law are
assumptions about this actual population.

Let \(z_j\) be the sum of the cell prime marginals in
group j of the fixed all-zero path. Assume
\[
 t=N_*\cdot37\cdot1.781072417990197\rho/333192839
 \le T=\sum_j z_j\le1.2,\qquad \sum_j z_j^2\le cT^2 .
\]
We use \(c=.34\) initially. Equal rates give
\(c=.333333333333371\ldots\). In the independent comparison
a group's even probability is at most \(e^{-z_j}\cosh z_j\).
For rates at most half, multiply \(1-2p_i\le e^{-2p_i}\).
One larger rate makes the product nonpositive, and two
are impossible since \(z_j\le1.2\sqrt c<1\) for all
the tested caps. Each bound decreases with z, so scale
all masses to total t. Using \(\log\cosh z\le z^2/2\)
immediately gives
\(1-B-\exp(-t+ct^2/2)\) as a lower bound.
Concentrating the entire mean evenly on the first group
alone yields success below .405 even at nominal density
before debits. A pooled mean by itself is insufficient.

### Sharp envelope of the exponential comparison

Maximize \(\sum_j f(z_j)\), \(f(z)=\log\cosh z\), at
total t under the squared-mass cap. For \(c<1\) the
cap must bind, since transferring mass from the smaller
of two positive entries to the larger strictly increases
this strictly convex sum. On the positive support either
all entries coincide or the two constraint gradients are
independent. In the second case every positive entry
satisfies \(\tanh z=\lambda+\mu z\). Strict concavity
of tanh on the positive half-line allows only two values
\(a<b\). There cannot be two entries a. The tangent
which increases one and decreases the other has positive
second variation in the constrained objective since
\(f''(a)>(\tanh b-\tanh a)/(b-a)=\mu\). This contradicts
maximality on this smooth positive support, with all zeros
held fixed.

Thus with \(r=\lfloor1/c\rfloor\) the maximum occurs at
r large entries and one remaining entry
\[
 b=\frac{t}{r+1}\left(1+\sqrt{\frac{(r+1)c-1}{r}}\right),
 \qquad a=t-rb .
\]
Indeed the admissible range for r equal large entries and
one smaller is \(1/(r+1)\le c\le1/r\), including equality
or a vanishing entry at the endpoints. This optimizes the
comparison, which may exceed the actual miss probability
on finite groups. The [checker](gfn_theta_line_price.py)
matched 957 integer partitions including 56 equalities.
At \(c=1/2\), an extremum constrained to have all 23
entries strictly positive would miss the two equal entries.

| Density | t | Quadratic .34 | Sharp .34 | Last passing c in millionths |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .829559512776 | .505407557993 | .506186368132 | .378345 |
| .99 | .821263917648 | .502472445452 | .503225406306 | .360079 |

At .99 the last two adjacent scores are .500087590379
and .500087433250 against the .500087571661 threshold.
The [independent rational audit](gfn_theta_line_mass.md)
reproduces the .34 quadratic floors and passes even at
.354. The numerical sharp result uses 60-place decimals
and a guard of \(10^{-40}\).

### Which depth can work

For independent marks at common probability p,
\(N_*p\le1\), [the sharp adaptive-tree
bound](gfn_theta_line_mass.md#optimality-theorem) gives
the exact optimum over all 22 binary affine parity
questions and a single nomination,
\[
      1-\frac{(1-p)(1-(1-2p)^{N_*})}{2N_*p}.
\]
The interval rule attains it. An [independent
review](gfn_theta_line_tree.md) checked the proof and
optimized all three-question paths on nine inputs at
\(p=1/8\). Both gave \(635751/1048576\). At \(p=3/4\)
a different rule performed better.

At 35 bits the free nominal ceiling including favorable
gate and square uncertainty is .495782486463 under the
common cap. At 36 bits the independent nominal / .99
optima are .503824251453 / .500839136535. Both can clear
half with flawless execution. Subtracting the full
execution allowance from even the favorable corrected
ceilings gives .499984285857 / .496996641439. At 37 bits
the independent optima are .511973928124 / .508982694206.
The more conservative whole-event charges on the selected
panel leave equal-rate floors .507763395141 / .504772161223.
Each depth uses its own information set. The common-rate
ceiling does not assume a maximum on the possible enrichment
from future mathematical evidence.

## One fixed prefix instead of arbitrary intervals

There is also a pure endpoint formulation. Define
\[
 P(h)=\bigoplus_{0\le i<h}O(N_i).
\]
Always split with the left half first, at the last
survivor having left rank. Query P up to and including
that index. The prefix preceding the active list starts
even and remains even. A one keeps the left half with
the same preceding prefix, a zero retains the right
half with a new even preceding prefix. Screened gaps
contribute zero. Induction proves equality with the
left-half interval algorithm for every support. Never
query the full P merely to start. No monotonicity or
promise that a mark exists is needed. The squared-mass
condition is now on the corresponding left-first groups.
For literal prefix work sum \(5498435-2^{22-j}\) for
\(1\le j\le22\), at most 116,771,267 visits. The
[control](gfn_theta_line_prefix.py) matched 12,080
descents, 11,500 with nonmonotone prefix parities.

### Exact endpoint counts at low precision

Let \(J(i)=(D_i^L-1)/2^{24}\). Two indices have the
same address modulo \(2^r\) exactly when
\[
 i=j\bmod2^{r+1}\quad\hbox{or}\quad
 i+j=-D_0/75\bmod 2^{r+1}.
\]
Indeed the [dyadic isometry](gfn_theta_interval_sum.md#unweighted-endpoints-and-trace-weights)
lets us use \((D_i^2-1)/8\) instead. The two factors
in \(2(J_1(i)-J_1(j))=75(i-j)(D_0+75(i+j))\)
for this first-square coordinate \(J_1\) have opposite
parity, apart from the unit 75. At r = 23 the reflection
sum is 14,538,129 modulo 16,777,216. Thus the full range
from −1,119,543 through 7,269,064 is a bijection onto
the 23-bit addresses. It contains the raw board.

At r = 22 the reflection sum is 6,149,521. The selected
panel span contains only 3,074,761 distinct residues,
forcing at least 1,119,543 two-survivor collisions at
that precision. Thus exactly **23 informative bits**
of J, or 47 raw low bits of \(D_i^L\), distinguish this
panel. On the first paid interval 0 through 2,748,124
the minimum is 22 informative bits, with at least 326,636
survivor collisions one bit lower.

To count a residue in any prefix, lift the even index
one bit at a time. On even indices the map
\(t\mapsto J(2t)\) preserves the 2-adic distance.
Reflect the result to get the odd index. For each
representative j add
\(\lfloor(h+2^{r+1}-1-j)/2^{r+1}\rfloor\).
All 1,016 small prefix counts matched. Equivalently
at r at most 23, the even and odd arms are the images
under this same isometry of
\([0,\lceil h/2\rceil)\) and
\([7269065-\lfloor h/2\rfloor,7269065)\) respectively,
including multiplicities. The earlier quadratic interval
formula with odd step factor 75 gives order
\((\operatorname{low}(h)+\operatorname{low}(D_0+
75(h-1)))/2-1\) for the unweighted mask at one,
where low is the least set bit. The raw list has order
eight. The selected span and first left query both
have order zero already by odd length.

This identifies the requested addresses and computes
their residue counts. It leaves the ordinary coefficients
at those addresses unknown. A test for a physical reader
is to sum over the two endpoint intervals of t in the
inverse-divisor formulation and charge the upper
coefficient bits and both boundary terms.

## Reproduction and remaining cost

Charge the two [prior schedules](gfn_theta_rectangle_arms.py)
at the worst physical lengths, 164,428,557 mixed and
167,772,159 plain steps. Include all checkpoint and
setup provisions, eight retries, the deterministic
congruence, independent verification, 60 seconds
of control and 30 seconds for the census and replay.
The fixed charges are 5,189,034.085 / 5,476,612.163
seconds rounded up. Hardware costs for this new family
are extrapolations. In the slower case, with S covering
additional setup and Q and V fixed and per-position
reader costs respectively, the one-year condition is
\[
          S+22Q+5498425V\le26080987.837\ {\rm seconds}.
\]
At the extremes this permits 1,185,499.447 seconds
per answer or 4.743356 seconds per position. With only
the whole-prefix implementation the latter is .223351
seconds. No aggregate reader has met a measured budget.
This earns 0% campaign savings, 1.0000×. No target prime,
proved result on any survivor, GPU or cloud work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line.py 32
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_price.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_prefix.py
~~~

The 37-bit census including compilation and controls
used 5.28 CPU / 5.38 elapsed seconds on one low-priority
M4 core, peak RSS 118,472,704 bytes. The two pilots
used 2.28 CPU seconds, pricing .14 and the endpoint
check .08. All independent census stages used 5.59
CPU seconds, the mass audit .24 and the separate
tree optimization .26. See the linked audits for
reproduction.
