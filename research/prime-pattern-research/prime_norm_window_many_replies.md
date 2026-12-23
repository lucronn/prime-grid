# Adaptive residue queries on a shared hidden shift

## Protocol · 2026-12-20

Start with the [one-answer draw](prime_norm_window_first_reply.md).
After adaptive public edge columns and all relative words,
also disclose every carry between the hidden common shift
and the other 55 words. Permit up to \(t\) sequential
queries for the full residue of the common shift modulo
any positive integer through \(2^{64}\). Choose each
modulus from all public data and earlier answers. The
selector may stop early, train independently and rank
at any fixed cutoff \(k\). Measure its expected prime
count divided by that of \(k\) uniform slots on the
same draw. Include the cost of producing the answers.

Test whether conditioning on the carry intervals and
charging disjoint CRT classes at the leaves bounds the
optimal first-slot gain by the product of the first
\(2t\) new prime corrections, within \(10^{-11}\).
Try \(B+128t\le61,979,456\) for edge charge \(B\)
and \(t=1,2,23,480000\), including \(B=61,979,200\)
at two queries. Target an upper bound below 1.03 at
the largest depth. Try to match it within \(10^{-11}\)
using a conventional trial sieve on eight independent
quartets with fallback. Price its reductions, inputs,
proof, independent replay and serial budget. Check
whether this improves on conventional sieving at
equal factor information or can reach tenfold gain.

Before any production measurements, exhaust small
adaptive trees with noncoprime and repeated moduli,
variable depths, empty classes, carry intervals and
all cutoffs. Compare leaf masses, selected prime
counts and an excess-mass bound against explicit
enumeration. Require failures for a missing carry and
for charging the product instead of the least common
multiple when representing the information in a leaf.
Use exact trial labels and enumerate small independent
fallback triples. Check the projected trial primes
by a segmented sieve, certify product rounding using
integer arithmetic and compare the first few to trial
division. Reject any bound on an arithmetic mismatch
or a failed inequality. Use a low-priority offline
M4 thread, no training or confirmation samples, no
GPU and no cloud. Target below three CPU seconds.

## Refinement registered after the first replay

The full-transcript comparison passed, with a .02347242
maximum gain above one at 480,000 queries. Now separate
the number of moduli used to compute a reply from the
number of bits sent back. Allow \(b=0,1,2,3\) bits for
the final choice, so at most \(a=2^b\) positions can win
after all public disclosures. Try to prove by discrete
concavity that each new prime correction is most useful
when the live labels have distinct forbidden residues.
Compare all partitions of up to eight labels and all
adaptive choices from small prime menus against the
proposed recurrence. Require equality of the recurrence,
inclusion-exclusion and complete small CRT enumeration.
Deliberately let two forbidden residues coincide and
check for a strict loss. On the physical draw try the
first eight consecutive ranks of the earliest translate,
using their shorter logarithm interval for the lower
bound. Require a gap below \(10^{-11}\) for each
restricted optimum, using the same four query counts.
Price reusing the rank step and upper-bound proof work
on a repeated search. Retain the first independent-
fallback comparison. Allow two more low-priority M4
CPU seconds for this check.

## Results under Dirichlet GRH

At the previous edge budget of 61,979,200, **two adaptive
full 64-bit residues** increase the expected yield in one
position by at most .000011922%. With fewer edge columns,
even **480,000** such queries yield at most **2.348%**.
A conventional sieve comes within \(10^{-11}\) of the
optimum in each row below. No additional gain from learned
ranking is needed to attain the lower endpoints.

| Full residue queries \(t\) | Edge charge \(B\) | Last new prime | First-slot lower ratio | Upper ratio, every fixed cutoff |
|---:|---:|---:|---:|---:|
| 1 | 61,979,328 | 33,554,473 | 1.000000059604579 | 1.000000059608825 |
| 2 | 61,979,200 | 33,554,503 | 1.000000119209106 | 1.000000119213352 |
| 23 | 61,976,512 | 33,555,209 | 1.000001370890419 | 1.000001370894664 |
| 480,000 | 539,456 | 50,400,769 | 1.023472416689015 | 1.023472416693435 |

A second experiment allows the same internal queries but
returns only a few bits. For one nomination, the selector
can choose its possible outputs from all public information,
including the carries, before seeing any residues.

| Bits returned at \(t=480000\) | Slots available | First-slot lower ratio | First-slot upper ratio |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1.000000000004242 |
| 1 | 2 | 1.022934098539965 | 1.022934098544603 |
| 2 | 4 | 1.023472133549226 | 1.023472133554165 |
| 3 | 8 | 1.023472416687822 | 1.023472416693357 |

The first row uses a uniform slot. In the other rows the
lower bound can use just consecutive ranks in one quartet.
The same sieve, allowed to use the same prime divisibility
information, makes exactly the same nominations.

## Carry intervals and a full transcript

Use the [guarded draw](prime_norm_window_bundles.md),
with wheel through \(2^{25}\), 7,284 repeated guards,
\(m=56\cdot2^{17}=7340032\) positions and no prior
exclusions. Recall \(X=2^{332192808}, A=2^{110730963}\),
\(W\) the wheel from five, \(J\) the guard product,
\(K=AWJ,\ C=W/J,\ L=221229713-\operatorname{bits}(C)\).
An accepted wheel word \(y<C\) and an independent
uniform \(L\)-bit word per quartet give the labels
\[
 X+1+4A(3+18(c_*+J^2(y+Cw)))+72(iK+dX/2^{18})
\]
for rank \(i<32768\) and translate \(0\le d<4\).
After disclosing \(j\) low and \(\ell\) high columns
adaptively, \(j+2\ell\le B\), the middle word of a
slot \(i'\) is \(x_{i'}=(z+d_{i'})\bmod H\) where
\(H=2^{L-j-\ell}\). Here \(d_{i'}\) denotes the public
relative offset of its quartet, and \(z\) is uniform
on \([0,H)\) before disclosing carries.

The cuts at \(H-d_{i'}\) give at most 56 intervals
\(I\), counting only nonempty ones. Condition initially
on the relative offsets, then sum over these intervals,
keeping all masses normalized by \(H\). The offsets
have the uniform difference law independent of the
wheel and edge words at each fixed width. The first
offset is zero. Within a given interval all \(x_{i'}\)
are ordinary translates of \(z\). Observing the residue
of any slot word or any of its affine labels is covered
by revealing the residue of \(z\) modulo the same word.

At one interval fix all public information and coins.
Each feasible transcript of an adaptive tree is one
class \(z=a\bmod q\), where \(q\) is the least common
multiple of the moduli along the path. Keep classes even
when they miss the finite interval. At a query modulo
\(v\), a parent class splits into
\(\operatorname{lcm}(q,v)/q\) possible child classes.
Thus
\[
 Q=2^{64t},\qquad q\le Q,\qquad
 \sum_{\rm leaves}1/q=1,\qquad \#\{\rm leaves\}\le Q.
\]
No two leaves represent the same pair \((a,q)\).
There is no union over possible trees. A word can
contain at most two distinct primes above the wheel.
Writing \(p_s\) for the \(s\)-th prime above \(2^{25}\),
\[
 F(q)=\prod_{p\mid q,\ p\nmid M}\frac p{p-1}
 \le F_t=\prod_{s=1}^{2t}\frac{p_s}{p_s-1},\qquad
 M=72K2^j,\quad V=\varphi(M)/M.
\]

### Bounding the cost of adaptive selection

Write \(P=1/(V\log X),\ \eta=2^{-70}\).
For one interval, slot and modulus, let \(e_{i',q,a}\)
be the positive part of the excess of the prime count
in the indicated leaf class divided by \(H\) over
\[
   1_{\rm reduced}\frac{P F(q)}q\left(\frac{|I|}H+\eta\right).
\]
Reduction means the label class modulo \(Mq\) is coprime
to that modulus. The label exceeds \(Mq\) throughout.
Every nonreduced class has zero prime count.

For each fixed interval index, allowing zero errors for
missing intervals, the [character second moment](prime_norm_window_first_reply.md)
gives
\[
 \mathbb E\sum_{a<q}e_{i',q,a}^2\le
       (B+2)2^{B-61979658}=\sigma_B^2.                \tag{1}
\]
To check its applicability, fix \(j,\ell\), the top
word, and relative offsets before averaging over the
wheel and low words. In the slot's coordinates \(I\)
is a single translated interval of integers. Use the
label interval of length \(M|I|\) beginning at the
zero-offset label for this translated interval.
The varying offsets \(72AJ^2(y+C\,\mathrm{low})\)
are distinct below \(M\). Adding \(M\) times the
translated residue gives an injection over the wheel
words, low words and all \(a<q\) modulo \(Mq\).

In the [smoothed bound](prime_norm_window_bundles.md)
use \(\delta=2^{-96-\ell}\). Since \(MH>X2^{-19-\ell}\),
the added integral \(8\delta X\) is at most \(\eta MH\)
even for a short interval. The same per-character bound
\(2^{60}\sqrt{2X}\) applies, since \(97+\ell<2^{25}\),
\(\log(4X/\delta)<2^{28}\) and \(Mq<X\) throughout
the table. Parseval sums the squared errors over all
residues already. Dividing by \(H\log X\) before
squaring and averaging over wheel and low words gives
\(2^{-61979658+j+2\ell}\). Drop the nonnegative sum's
stopping indicator and sum over widths to get (1).
Revealing the offsets before choosing the edge widths
would require a separate argument.

For a returned list of \(k\) positions in each leaf,
there are at most \(kQ\) selected errors per interval,
with no repetition of an index \((i',q,a)\). Cauchy
over these terms and the draws, then (1) over \(m\)
positions and \(Q\) possible moduli, bounds their
expected sum divided by \(k\) by \(Q\sqrt{m/k}\,\sigma_B\).
The principal contribution uses the sum of \(1/q\).
Writing \(p_0\) for the unconditional rate in a uniform
slot, the yield ratio is therefore at most
\[
 \frac{P(1+56\eta)F_t+56 Q\sqrt{m/k}\,\sigma_B}{p_0}.   \tag{2}
\]
The size of the modulus menu and the number of leaf
classes are both charged. The [endpoint bound](prime_norm_window_translates.md)
and [narrow band](prime_norm_window_first_reply.md) give,
for \(\epsilon=2^{-100}\),
\[
 \frac{(1-\epsilon)P}{1+2^{-10}/\log X}\le p_0\le (1+\epsilon)P .
\]
The replay evaluates \(Q^2\sigma_B^2\) in one power
and retains the common \(V\) in the main term.

### A matched sieve using eight independent quartets

Pair the first \(2t\) new primes in \(t\) words.
Every one is below \(2^{26}\) in the table. Their
combined product \(q\) is coprime to the label step.
In each of eight independent quartets draw a uniform
position before disclosure, using 136 random bits.
Choose the first surviving position, defaulting to
the last when all fail. The public offsets and carries
plus the common residues suffice to compute every
strike. For each position, the probability of being
struck differs from \(\rho=1-1/F_t\) by at most
\(q/2^L<\epsilon\), by counting complete periods in
the full word for every fixed wheel value. Each
strike certifies a composite. The fresh positions are
independent before disclosure, so the yield ratio is
at least
\[
             \sum_{j=0}^7\rho^j-28\epsilon
                   = F_t(1-\rho^8)-28\epsilon .
\]
The 28 bounds the derivative on \([0,1]\). This proves
the first table's attainment without assuming prime
independence within a quartet.

## Restricting the number of nominations

Suppose the final message selects among at most \(a=2^b\)
possible positions fixed given the public data. Their
identities can vary by carry interval. For the principal
part of (2) replace \(F_t\) by the following quantity
when \(a\le 8\):
\[
 Y_a=\sum_{j=1}^{a}(-1)^{j+1}{a\choose j}
            \prod_{s=1}^{2t}\frac{p_s-j}{p_s-1}.        \tag{3}
\]
The same error with \(k=1\) still applies.

To see this, use the formal CRT probability on leaves,
of mass \(1/q\) per leaf. The payoff is \(F(q)\)
if at least one proposed label is still reduced, and
zero otherwise. Process one new prime \(p\) at a time,
granting up to \(2t\) freely chosen distinct primes
above the wheel. Repeated digits of a prime power
and factors in the wheel can be simulated by independent
coins conditional on the known residues. They change
neither the reduced labels nor \(F(q)\). Each fresh
residue is uniform under this formal measure, including
after a history of adaptive queries. Each live label
has exactly one forbidden residue since \(p\nmid M\).

For a continuation value \(v(n)\) on \(n\) live labels,
start with \(v(n)=1_{n>0}\). Suppose \(v(0)=0\) and its
slopes \(\Delta_n=v(n)-v(n-1)\) are nonnegative and
nonincreasing. A collision of \(s\) forbidden residues
removes \(s\) labels together, decreasing the value by
\(v(n)-v(n-s)\ge s\Delta_n\). Thus distinct residues
maximize the weighted mean. Their operator is
\[
 T_p v(n)=\frac{(p-n)v(n)+n v(n-1)}{p-1}
          =v(n)+\frac{v(n)-n\Delta_n}{p-1}
\]
at \(n>0\), and zero at \(n=0\). Its slopes are
\(((p-n)\Delta_n+(n-1)\Delta_{n-1})/(p-1)\),
using zero for the second term at one. Each lies
between consecutive old slopes and they remain
nonincreasing. Here \(n<p\).

The added numerator is nonnegative by concavity.
The operators commute because all are the identity
plus a scalar multiple of the same linear map.
Induct on available queries. After a chosen \(p\),
the optimal continuation bound uses the smallest
remaining primes for every possible live count by
the induction hypothesis. Replacing any larger prime
in the resulting product by a missing smaller one
increases or preserves the bound, by moving that
operator to the outside. Stopping early offers no
improvement. Hence the same smallest \(2t\) primes
work in the upper bound for every adaptive tree.
With distinct forbidden residues, \(j\) specified
labels survive one prime with probability \(1-j/p\).
Inclusion-exclusion, multiplied by \(F_t\), gives (3).

### Realizing the distinct residues

In the first quartet choose translate zero and ranks
\(0,\ldots,a-1\). Their differences are \(72K\) times
nonzero integers smaller in magnitude than every new
prime. Each prime therefore sees distinct forbidden
residues. Test the same \(2t\) primes and report the
first surviving rank in \(b\) bits, defaulting to
rank zero if none survive. This calculation needs no
public edge columns.

For each of the \(a\) labels the two-endpoint method
gives a prior rate at least \(P h\), with
\[
 h=\frac{1-\epsilon}{1+(144/2^{22})/\log X}.
\]
Indeed the translate term vanishes and the earlier
band estimate \(K2^L<X2^{-22}\) leaves this smaller
margin including the last step. Over CRT classes
the expected number of survivors times \(F_t\) is
\(a\). The corresponding weighted probability that
a survivor is selected is \(Y_a\). Bound all primes
in **unselected** surviving positions using (1) with
one interval, \(B=0\), and this single fixed modulus.
The summed normalized error is below \(\epsilon\)
after dividing by \(p_0\), since it is at most
\(a\sqrt q\,\sigma_0/p_0\) and \(q\le2^{30720000}\).
Subtracting from all \(a\) prior rates gives a ratio
at least
\[
     \frac{a h-(1+\eta)(a-Y_a)}{1+\epsilon}-\epsilon .
\]
This yields the second table. The direct bound for
one output bit is especially simple:
\(Y_2=2-\prod_{s\le2t}(1-1/(p_s-1))\).

## Arithmetic, proof and calendar

The [replay](prime_norm_window_many_replies.py) generates
the new primes by a segmented odd sieve through the
last requested prime, with base primes below 8,192.
At the largest depth a packed 32-bit array of the
960,000 primes takes 3,840,000 bytes. A matching
array of residues of the fixed rank step takes another
3,840,000 bytes. Scan 32-bit limbs with
\(r\gets(2^{32}r+w)\bmod p\) on inputs below \(2^{58}\).
For the independent fallback policy a scan per visited
position uses 10,381,026 limbs, or 41,524,104 bytes.
At the largest depth its expected reduction count is
at most 10,199,706,017,216, with 79,726,279,680,000
in the worst case. A draw can stop at the first survivor.

For the consecutive ranks, first reduce the common
step \(72K\) once per prime, costing at most
4,777,498,560,000 limb reductions once across all
draws. A single label scan per draw costs
9,965,784,960,000 reductions at the largest depth.
Advance at most seven times per prime, using at most
6,720,000 additions with conditional subtractions,
plus eight zero tests per prime and the final choice.
No model training or learned inference is involved.
These are concrete operation counts for simple
implementations. Faster arithmetic could reduce
the cost of the same sieve. The extra time allowed
by its 2.34724% yield gain over one blind primary
is about 57,370 seconds per draw if only primary time
is credited. Paying for just the reductions in that
time requires about 174 million per second. There
is no measured full-size timing.

Use the [guarded proof and replay](prime_norm_window_first_reply.md).
The remainder guard costs at most \(2^{-86}\) in a
random position, also at a fixed rank and translate
because the full high word is still uniform. Charge
eight such losses in the eight-slot policies. Under
Dirichlet GRH there are over \(2^{221229661}\) prime
starts per position in the original population.
With fresh independent draws and successful execution,
either eight-slot policy at 480,000 queries requires
between **5,052,569 and 5,052,570 draws** for half
odds of a certificate. This uses the two rate endpoints
and \((1-p)\log(2)/p\le\log(.5)/\log(1-p)\le\log(2)/p\).
Prime dependence within the consecutive ranks was
handled by the count above. The analogous range with
one output bit at that depth is 5,055,228 to 5,055,229.

Budgeting one primary at 2,444,125.94 T4 seconds per
draw and a successful independent base-6 replay at
2,555,016.36 gives about **391,320 T4-years** at the
upper eight-slot draw count. The [full draw](prime_norm_window_zero.md)
charges up to 1,548,608,600 bytes of inputs, 224 real
starts at 4,700 seconds, .0010003 seconds per position,
one CPU second per primary and 75 reserve days. A
single draw leaves 19,018,314.47 seconds for acquisition,
assembly, all sieving, transfer, records and overruns.
Serializing the listed preparation and GPU charges
over all draws takes about 561,056 years before those
unmeasured costs. The fixed policies can skip unused
positions. The [direct model](prime_norm_window_reciprocal.md)
still projects about 138,222 calendar years on one T4
with one concurrent M4 thread. No prize-sized candidate
has been tested here.

## Checks and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_many_replies.py
~~~

The two runs used 1.84 CPU and 1.88 summed wall seconds
on an M4, peak RSS 18,300,928 bytes. The 56 toy trees
covered 162 intervals and 25,691 leaves, of which 24,472
missed the finite interval. All 486 cutoff comparisons
passed. Dropping the carry changed 2,066 class checks,
and pretending that the modulus was the full product
miscounted 159 interval masses. On 186,880 independent
toy triples the matched sieve agreed throughout and
selected a prime 119,817 times. The small adaptive
optimization checked 3,168 partition choices including
496 strict losses. All 24 optimum values matched a
separate enumeration of 20,680 CRT sites.

The products use integer endpoints at scale \(10^{29}\).
For (3) each new factor is between zero and one.
Rounding each step upward adds at most one scale unit,
so the cumulative error per product is at most \(2t\)
units. Multiplying by \(2^a-1\) covers all alternating
terms. The full Euler product is rounded outward at
every step. The first 2,000 integers above the wheel
give the independent trial-division control.

These comparisons concern one guarded draw, fixed
cutoffs and the stated joint query and edge charges.
All estimates use the same sieve history. The physical
bounds are analytic, conditional on Dirichlet GRH.
No predictive holdout, cloud, GPU or production search
was used. Independent review of the new proof is pending.
Retire adaptive full residues in this budget as a route
to tenfold enrichment. A next test is to charge only
the **strike flags** at a large number of primes, using
their sparsity to go beyond a bound based on word count.
Compare the resulting yield with a conventional sieve
given the same flags.
