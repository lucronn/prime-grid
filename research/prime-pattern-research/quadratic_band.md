# A norm sieve and a word-sized coefficient on the quadratic pool

## Fixed protocol · 2026-12-18

Start from the [pinned 13,876,596 survivors](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_cm58lowpart.md>).
Use \(N_i=1+58(2^U s_i)^2,\ U=166096403,\ s_i=3073+6i\),
\(0\le i<2^{26}\). Compare two ways to sieve one band
\(2^{24}<d<2^{25}\). The first enumerates norms and uses
inversion at the small coordinate, without a prime table.
The reference sieves primes and solves the original quadratic
by modular square roots. Require byte-identical survivor masks,
and verify each new witness in the original congruence.
Record time for each method, peak memory, prior setup, masks
and median discovery cost. Reject a speed claim on a slower
run or a mismatch. Use one low-priority core and one band.
A conventional local-density estimate is a remaining fraction
\(24/25\), about 13.32 million candidates. Keep the earlier
mean 1.78825 for the equal independent direct-test model.

**Why this band.** Test the prime-researcher ordered-factor
criterion at \(q=13631489=13\cdot2^{20}+1\), chosen by
minimum binary weight among 24-bit primes above both
\(\lfloor332192870/25\rfloor\) and the estimated survivor
count plus 30,000. Require both the multiplicity ceiling
and the number of survivors to be strictly below \(q\).
Also test the raw pool with \(q=67108879\). Compare
direct Dirichlet convolution at reduced size against
independent prime and prime-power labels. Stress repeated
factors, a violation at exponent \(q\) in a small field,
and up to six recovered labels including endpoints.
Include coefficient generation, proof and replay in the price.
An evaluator using known factors earns no search credit.

**Adaptive comparison.** For the [absorption moments](absorption_moments.md),
use one random 61–64-bit field, shared between calls. Test
two periodic weight queries for capacity four, four queries
for capacity six, and unweighted bisection for arbitrary
counts. Compare all 255 reduced subsets with the original
positive labels. Test repeated intermediate digits, leading
and trailing endpoints, and overfull cases. Distinguish
term counts from the cost of actually producing each term.
Recalculate the risk on the measured mask. No fresh holdouts,
GPU, Colab or prize-size primality tests.

### Additional test after the sieve, before coding the projections

The observed pool fits the 24-bit field above. Try replacing
separate field moments by an adaptive query with a *single*
word per level. For branching \(b\) assign one default
child weight zero and use \(1,a,\ldots,a^{b-2}\bmod q\) on
the rest. In increasing order \(7\le a\le127\) require all
sums from multisets of at most \(h\) nonzero weights to be
distinct. Try \((b,h)=(11,6),(16,4)\) at \(q=13631489\)
and \((16,6)\) at \(q=67108879\) on survivor ranks.
Independently verify any code by enumerating sorted tuples
with zero padding. Reject collisions. Compare a second
construction with eight base-seven digits and a default
child. Test all reduced subsets and synthetic endpoints
through capacity, charge recovery and stop on ambiguity.
Use the largest child as default at every split to bound
the total input terms by the initial population minus one.
Keep discoveries conditional on an actual aggregate evaluator.

### Refinements after the first projection checks

The three codes above all passed at \(a=7\). Test whether
the 16-way six-hit code works in the smaller field, with
the same base range and rejection test. For a complete list
of up to six hits, test the prime-researcher proposal to
pack consecutive pairs of power sums modulo 67,108,879
into three 61–64-bit responses. Use all 255 subsets,
synthetic endpoints, a six-way group and a false positive
injected through the common field. Compare with the size
of the set of possible six-lists. Finally ask what the
measured sieve rate could buy under a log-density model
before scaling any further.

### Ambiguous responses

No base through 127 passed the 16-way six-hit test in the
smaller field. Try a different requirement. On the first
five calls, use **17** branches with \(a=7\). Enumerate
all 74,613 multisets up to six nonzero digits. Group by
response. For collisions seek a union of at most three
nondefault branches intersecting every compatible multiset
and containing at most three hits in every case. Reject a
collision with zero. Following a collision, keep that union
and use ordinary uniquely decodable three-hit queries.
After five splits the regular case has at most ten labels,
so finish with the eleven-way code. In the exceptional
case test a final unique code on up to 30 labels, trying
bases 7 through 127. Require a deterministic bound on
all terms including the extra branches, independently
check collisions and test endpoints and the reduced
controls. No assumptions about randomness of prime ranks.

## Certified exclusions and the direct model

Both implementations remove **544,537** additional labels.
There are now **53,776,805 excluded** out of 67,108,864.
The remaining **13,332,059** have unknown primality.
The byte mask, one for each unresolved label, has SHA-256

~~~text
b4bece803856920e4d6a8831f06a32f8405de1d2767fc3a29fba83c3ca6565fd
~~~

Write \(g=1\) or \(29\), \(h=58/g\), and enumerate
\(d=gx^2+hy^2\) in the band with \(x,y>0\), \(x\) odd.
Set \(b=gx\). If \(hy\) is invertible modulo \(b\),
choose \(c=-(hy)^{-1}\bmod b\), using zero for \(b=1\).
Then the formula
\[
 r=(y+cd)/b
\]
requires an inverse only at the small coordinate. Indeed
\(y+cd\equiv y(1+chy)=0\bmod b\), and \(b\) is coprime to
\(d\). Since \(b^2+58y^2=gd\), this gives
\(1+58r^2=0\bmod d\). The two slopes are
\(s=\pm r2^{-U}\bmod d\). An odd \(d\) with this root is
prime to three. Solve \(6i=s-3073\bmod d\) by adding one
of \(0,d,\ldots,5d\) to the reduced right side and dividing
by six. Compute \(2^{-U}\) by squaring and conditional
modular halving. The [kernel](quadratic_band.cpp) also
skips multiples of 29, 31, 37 and 47.

This covers every relevant band prime. Any prime in the
band dividing a label splits at discriminant \(-232\).
The two reduced forms are \([1,0,58]\) and \([2,0,29]\).
An odd represented prime in this band has both coordinates
nonzero, the required parity and an invertible \(hy\)
modulo \(gx\). Each composite norm in the band has a prime
factor below \(2^{24}\), already excluded from all surviving
labels. Keeping extra composite norms can only repeat old
exclusions. This observation avoids testing the norms for
primality. [Earlier form reduction](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_diffusion_fareywhole.md>)

The reference uses an Eratosthenes sieve, computes
\(a=29\cdot2^{332192807}\bmod p\) and takes the two roots
of \(-a^{-1}\) by Tonelli–Shanks. Both paths directly check
each new divisibility witness. They agree on every byte
in two complete rebuilds from the prior history.

| Measurement | Norms | Prime reference |
| --- | ---: | ---: |
| Entries in band | 1,729,750 | 985,818 |
| Root pairs processed | 1,153,993 | 492,755 |
| Incidences including repeats | 6,399,834 | 2,738,766 |
| Pairs contributing new exclusions | 341,470 | 340,995 |
| New exclusions | 544,537 | 544,537 |
| First run, CPU seconds | 0.439497 | 0.839856 |
| Pinned replay, CPU seconds | 0.376999 | 0.716816 |

The order of processing changes which factor gets credit
when several divide one label. As an independent witness,
\(i=47509476,\ s_i=285059929,\ d=17038321=3^2+58\cdot542^2\).
A prime-researcher check found \(2^{332192807}\equiv6285523\bmod d\)
and \(N_i\bmod d^2=10418319911944\), a nonzero multiple of \(d\).
The measured factor of about 1.9 in these two kernel timings
applies only to this band. Both methods select the same pool.

Under the fixed mean and equal independent probabilities,
the rate increases by \(13876596/13332059=1.04084418\).
The two adjacent discovery probabilities at 5,167,665 and
5,167,666 tests are 0.499999942 and 0.500000009. With one
additional independent replay the estimate is
\[
 \frac{(5167666+1)\,2300000+1000}{31536000}
   =\mathbf{376890.98}\ \text{T4-years}.
\]
Each prime has a base-three Proth proof on this family.
This is 3.924% below 392,284.78. Moving the mean from
1.5 to 2.2 gives 449,317 to 306,352 years in the same
independent model. There is no measured prime rate on
the unresolved labels. The projected T4 path times and
setup reserve carry additional uncertainty.

**Scaling decision.** Even granting a constant cost per
norm, doubling the first measured 0.439497 seconds with each
band would reach 50 bits in a full single-core year from
24 bits. The heuristic survivor law proportional to the
reciprocal bit cutoff then buys only another factor of two
over 25 bits, around 188,445 T4-years before charging that
year. This extrapolation omits wider arithmetic costs. Retire
further band expansion as the main route to the target.

## A 48-bit arithmetic expression

The prime-researcher construction adapts the earlier
[ordered factorization criterion](dirichlet_lift.md).
Use \(q=13631489\) on the survivors. Each exponent \(e\)
in a factorization is at most \(13287714=\lfloor332192870/25\rfloor\).
There are 299,429 unused nonzero ranks after tagging the
survivors by their one-based positions. The same construction
works on all raw labels with \(q=67108879\). In that case
no prime below 31 divides \(1+58y^2\) for any \(y\), and
\(31^{21}>2^{104}\) gives \(31^q>2^{332192870}\).

Each target is \(2\bmod3\) and hence nonsquare. If it were
\(x^e\) for an odd exponent \(e>1\), then
\(v_2(x-1)=v_2(N_i-1)=332192807\), impossible by size.
Thus a composite has at least two distinct prime divisors.
Let \(\tau_q(n)\) count ordered products of \(q\) positive
integers equal to \(n\), allowing ones. At \(1\le e<q\),
\[
 \tau_q(p^e)=\binom{q+e-1}e
 =\frac qe\prod_{j=1}^{e-1}(1+q/j)\equiv q/e\bmod q^2.
\]
Multiplicativity now gives the prime bit at every target
as \(\tau_q(N_i)/q\bmod q\). One projected response is
\[
 q^{-1}\left(\sum_i w_i\tau_q(N_i)\bmod q^2\right)
\]
where division is exact in the integers. The small modulus
\(q^2=185817492357121\) fits 48 bits. Intermediate products
may need wider arithmetic. Binary powering of the constant
one sequence takes 26 Dirichlet convolutions here, or 30
on the full pool. Each of those operations is on a sequence.

Direct convolution modulo both squares matched all 4,094
coefficient checks for \(2\le n\le2048\), including repeated
prime powers. For \(q=5\), the mixed input \(96=2^5\cdot3\)
gives a false hit once the multiplicity restriction is dropped.
Generating the dense table scales at least as its length,
over \(2^{332192807}\) cells at prize size. A literal divisor
scan can also cost more than \(2^{166096400}\) probes per
label. The small response size and the short powering chain
give no comparable bound on coefficient extraction.

## Locating one prime from adaptive responses

Number the surviving ranks from zero. At each query split
the current ranks into children by their residue modulo \(b\).
Omit child zero from the sum. On other children \(j\) use
weight \(7^{j-1}\bmod q\). With \(H\) prime labels, recovery
requires only one occupied child. If the nonzero child
multiset is empty and \(H\ge1\), child zero contains a prime.
For up to six hits the 11-way code in the small field has
8,008 distinct sums. A 16-way code there covers up to four,
with 3,876 sums. The larger field has a 16-way six-hit code
with 54,264 sums. These were verified by two enumeration
orders. Eight ordinary base-seven digits and a default
child give a nine-way six-hit variant. In a single-child
step, the terms charged are at most the number of discarded
ranks, since the default child is largest. Thus at most
13,332,058 terms suffice at depths eight, seven or six,
depending on the plan. The [tests](quadratic_queries.py)
use supplied prime bits for these projection checks.

### Keeping both possibilities

All 121 geometric bases from 7 through 127 failed unique
16-way six-hit decoding in the small field. At 17 children
and base seven, 74,613 allowed multisets give 74,557 distinct
responses. Exactly 56 responses have two interpretations.
For example, 2,802 can mean either \((1,1,2,3,4,5)\) or
\((7,7,8,11,12,15)\). Keeping children 1 and 7 retains two
hits in either case.

The [covering calculation](quadratic_branches.py) finds one
or two nondefault children for each ambiguous residue.
Every compatible multiset places at least one and at most
three hits in that union. Zero has no ambiguous representation.
On reaching such a residue, renumber the retained ranks by
row and then by retained child. Use the unique three-hit
17-way decoder for every remaining coarse step. There can
be at most one ambiguous step. Five coarse steps leave at
most \(\lceil13332059/17^5\rceil=10\) rows, at most twice
that many labels after a double branch. The sixth query
uses the unique 11-way six-hit code or a 30-way three-hit
code with 4,960 sums.

At each coarse step on \(n\) positions put \(c=\lceil n/17\rceil\).
Query \(n-c\) positions and allow padding after selection.
The next size is \(c\) or \(2c\). The one possible double
step adds at most \(\lceil13332059/17\rceil=784239\) terms
to the telescoping charge. Total cost is at most **14,116,297**
terms in six calls. The 812 cases include all 112 ambiguous
inputs at each of the five possible levels, four boundary
cases and all 248 reduced subsets with a prime. The worst
observed charge equals the bound. Cases with no primes can
lead to an unsuccessful proof attempt. More than six primes
are charged as failures in this model.

### Price and prior

For \(k=2,3\), the integer inequality
\[
 [1\le H\le6]\ge H(2k+1-H)/(k(k+1))
\]
follows by checking the neighboring integers \(k,k+1\)
at the maximum and the sign outside the support.
With \(1.5\le\lambda=E H\le2.2\) and
\(E[H(H-1)]\le1.1\lambda^2\), take the maximum of
\((2k\lambda-1.1\lambda^2)/(k(k+1))\).
The two bounds cross at \(20/11\). Checking the endpoints
on each concave piece gives **58.75%**. This is conditional
on the moment assumptions and an affordable implementation.
The four-hit counterpart is \(869/1500\) from \(k=2\).

The 365-day model reserves 1,000 setup seconds and two
2,300,000-second paths for proof and independent replay.
The remaining 26,935,000 T4 seconds allow **2.020318 seconds**
per term in the seven-call small-field plan or **1.908078**
in the six-call plan. These limits must cover coefficient
generation, discarded work, rank mapping, projection, transfers,
retries, decoding and all other overhead beyond the reserve.
No such implementation is known. The direct estimate above
receives only the measured exclusion credit.

## One random field for the absorption method

A separate implementation uses one uniform random prime
\(2^{61}<p<2^{64}\) as in the [earlier risk calculation](absorption_moments.md).
For each response read
\(\sum_i w_i(1-D_i^{p-1})\bmod p\).
All queries use only the same unresolved mask, even when
selecting a subprogression. A single union over this mask
covers all adaptive queries. The chance of sampling failure
or any accidental zero is bounded by
\[
 13332059\lfloor332192870/61\rfloor/2^{57}+2^{-128}
 <0.000503789.
\]

For a small prime \(r\) and capacity \(h\), tag the current
raw index \(t\) by \(x=1+(t\bmod(r-1))\). With
\(B=h(r-1)+1\) use
\[
 w(t)=\sum_{j=1}^h B^{j-1}(x^j\bmod r).
\]
When \(B^h<2^{61}\) and there are at most \(h\) hits,
there is no carry or reduction. Newton's identities after
padding to \(h\) roots with zeros recover the multiset,
including repetitions. Select one occupied digit and replace
\(t\) by \(\lfloor t/(r-1)\rfloor\) in its progression.

* \(r=8209,h=4\) uses two calls, then at most 8,177
  raw entries on the second call alone. Total terms at
  most 13,340,236. Conditional lower probability 57.88295%,
  with 2.01908 seconds per term.
* \(r=191,h=6\) uses four calls with at most 353,205,
  1,859 and 10 raw entries after the first. Total terms
  at most 13,687,133. Conditional lower probability
  58.69962%, with 1.96791 seconds per term.
* With unit weights, query the smaller half of the dense
  ranks. Choose it if the result is positive, otherwise
  choose the complement. Each query costs at most the
  discarded count. At most 24 calls and 13,332,058 terms
  suffice for arbitrary positive counts with the same
  conditional probability bound.

For all labels at once, take \(a=i+1,\ Q=67108879\).
Pack the power sums for exponents \(1,2\), \(3,4\)
and \(5,6\) in pairs with radix \(2^{29}\), reducing
each individual power modulo \(Q\). Three responses
from the same \(p\) recover every list of size at most
six. Since \(\log_2\binom{13332059}{6}=132.5185\),
even two full 64-bit responses cannot recover all such
lists in the response-only model. This claim concerns
complete lists. A single candidate can need less information.

All 255 nonempty subsets of the eight reduced controls
passed the six-hit and paired checks. Eight exceeded the
four-hit capacity. Unweighted bisection found a prime
on all 248 subsets containing one. The tests included
repeated digits, endpoints, six planted hits and an
injected composite defect divisible by \(p\). The last
was falsely selected as expected. The field controls
use known defects. Obtaining those moments within
budget remains open.

## Reproduction and costs

Run from this repository with the existing pinned prior
modules in the application support directory. The build
uses a temporary shared library. The Python entry point
checks the prior digest and both new masks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_band.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_queries.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_branches.py
~~~

Apple M4, single low-priority core. The [sieve driver](quadratic_band.py)
took 12.95 and 13.55 wall seconds, 11.90 and 12.40 CPU seconds
including builds, with peak resident size 296,189,952 bytes.
Prior mask reconstruction used 9.57 and 10.08 CPU seconds.
Two projection runs took 0.37 and 1.96 wall seconds,
0.27 and 1.59 CPU seconds. The covering check took 0.33
wall and 0.23 CPU seconds. Peak for those runs was below
51 MiB. The original Newton decoder regression took 0.43
wall and 0.27 CPU seconds. Development and independent
review were extra. No GPU, Colab, fresh prediction holdouts
or prize-size primality tests.

### Mixed radices after independent review

Prime-researcher independently found a 14-way six-hit
code with base 17 and proposed placing it at levels
one, two and six. Use the 17-way decoder only on levels
three through five. Accept only after exhaustive checks
of the 14-way code, every allowed ambiguity at each new
position, the cost bound and the same reduced controls.
Check that padding and the reverse rank map agree at
the largest rank. Retain the all-17 coarse decoder as a
comparison.

All 27,132 padded multisets in the 14-way code have distinct
responses. At the ordinary final step,
\(14^3\cdot17^3=13481272>13332059\), so at most 14 labels
remain. Even after a double branch there are at most 28.
The earlier 30-way code covers that case. The first possible
double step now costs at most
\(\lceil13332059/(14^2\cdot17)\rceil=4002\) extra terms.
The six-call cap falls to **13,336,060** or **2.019712 seconds
per term** in the same model. All 588 mixed cases passed and
one attained the cap. The full comparison took 0.37 wall
and 0.27 CPU seconds with 56,803,328 bytes peak resident
memory. The independent review also counted 16 ambiguous
responses admitting a shared child and 40 needing two.
The decoder still requires projected divisor coefficients
that are expensive to obtain.
