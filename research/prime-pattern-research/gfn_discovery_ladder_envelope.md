# Ordered private gates after free shifted powers

## Protocol before the arithmetic replay · December 21, 2026

Use the [signed private circuit](gfn_discovery_shared_chain.md#unlimited-access-to-shifted-powers)
on the shift-four prime-test exponents with arbitrary shifted
table entries of width w. Allow k independently chosen additional
shifted terms to be injected for free at **every** private
binary operation. As before a gate may add one further unshifted
signed correction of width w. Price a binary operation at the
borrowed 6.480088699 ms. Grant the table, all projections, storage,
selection, screening, other arithmetic, recovery and verification
for free for this restricted lower bound.

Compare two cycle-rank caps on identical candidate lists and
the same [14 physical observations](gfn_discovery_batch_blocks.md#sample-and-observation).
Use the previous uniform coefficient cap as control, now with
the rank restricted by the actual number of private gates.
Test whether ordering the gates by dependency reduces total
multiplicity enough to increase the lower bound for k=1 and
w=1 by at least 20%, and to exclude at least nine free one-bit
terms per gate for the half-chance quota under both densities.
For w=16,384 expect little change in the linear regime.
Also test whether the original binary gate implies more marked
windows by charging its forced constant triples. Check this
for all positive odd witness multipliers through 8,191 and
denominators below \(2^{369}\) as in the earlier argument.

Check small signed circuits with repeated operands, cancellation
and sharing. Require both path coefficients and the ordered sum
bound, and exhibit a failure of a stronger cap omitting one gate.
Check the capacity formula against explicit small integer maxima
and the affine bound at all possible breakpoints. Test the
witness-tag argument with small widths, both types of incoming
carry, and the exact count of lost words with an unmixed triple.
Report the largest excluded k and the thresholds on both sides.
No fresh sampling, prime labels, training or hardware search.
Use one priority-19 M4 thread offline.

## Coefficients at ordered gates

Use the [exact exponent E and arbitrary signed circuit](gfn_discovery_shared_chain.md#unlimited-access-to-shifted-powers).
The free inputs have exponents \(a2^j\) with \(|a|<2^w,\ j\ge0\).
Discard gates outside the output dependency graph, keeping
parallel operand edges. With t binary gates and z distinct
input vertices this connected multigraph has cycle rank
\(r=t-z+1\), with \(0\le r\le t\). Each shifted term injected
at a gate is an independent summand at that gate and adds
no binary edge. As in the [cycle count](gfn_discovery_shared_chain.md#a-signed-count-of-paths),
the absolute coefficient of every summand is at most the
number of paths to its vertex, bounded by \(2^r\).

Order the t gates topologically with the output first, starting
at zero. A path to gate i uses at most i edges. Unfold the
binary graph and stop each path on its first arrival at i.
These paths are distinct leaves at depths at most i. Padding
each leaf to depth i gives disjoint nonempty sets of binary
strings, so at most \(2^i\) paths reach that gate. Thus the
k shifted terms injected there each have coefficient at most
\(2^{\min(i,r)}\) in magnitude. Repeated squarings give \(2^i\)
paths with the same sign, defeating a proposed \(2^{i-1}\) cap.

By the [fractional cover](gfn_discovery_shared_chain.md#counting-positions-through-arbitrary-carries),
a term with bound \(2^d\) covers at most \(b+d\) nonconstant
25-bit tags, \(b=w+26\). Unshifted corrections together charge
less than one over the measured positions, all at offsets at
least \(4\cdot2^{23}-1\), for \(w,t\le65536\). Integrality drops
this remainder. Larger t already fill the row cap used below.
The table inputs contribute at most \(z(b+r)\). Summing the
ordered charges and using \(z=t+1-r\) gives

\[
 F(t,r)=((k+1)t+1-r)(b+r)-k\,r(r+1)/2,\qquad
 f(t)=\max_{0\le r\le t} F(t,r).
\]

For the uniform control omit the final subtraction in F.
Write h equal to k in the ordered case and zero in the control.
The forward difference in r is
\((k+1)t-b-h-(h+2)r\). Take the first nonpositive difference,
clipped to the interval \([0,t]\). At fixed k and b the leading
coefficient of \(t^2\) is \((k+1)^2/(2(k+2))\) in the ordered
case. For the control with \(k\ge1\) it is k. When the maximum
stays at r=0 the two bounds coincide.

## More marks from the same gate

Let \(D=131072\) be the number of low positions in a
[recorded block](gfn_discovery_batch_blocks.md#sample-and-observation).
The original gate requires \(M-8D_0\ge93184\) where \(D_0\)
counts excess copies of the original 25-bit tags. The first
three bits of each eight-update window are the high three
bits, so their low indices run from 5 through \(D-3\).
A tag with an unmixed low triple at one of those positions
removes one distinct window from M. At most seven positions
lie outside this range.

First count C constant 25-bit tags of E. They all have
unmixed low triples. Thus \(M\le D-\max(7,C)\) and
\(D_0\ge C-2\). Combining these gives \(9C\le D-93184+16\),
or at least **126,861** nonconstant tags.

For an integral formal target \(\pm cE/d\), allow any positive
odd \(c\le8191\) and \(1\le d<2^{369}\) for each row. Multiply
the formal equality by d and widen w by 369 for every term.
Count constant tags of cE instead. Put \(Q=2^{25}\). An
original tag T can give a constant word only if
\(cT\bmod Q\in[-c,0]\bmod Q\), since the incoming carry
is between 0 and \(c-1\). The \(c+1\) possible T are
\[
    0,\quad Q-1,\quad \lfloor jQ/c\rfloor\quad (1\le j<c).
\]
Indeed the interior products fall strictly between \(jQ-c\)
and \(jQ\), and the two endpoints supply residues 0 and
\(-c\). These are distinct and odd c acts bijectively modulo Q.
For the interior terms the low three bits equal
\(\lfloor 8s/c\rfloor\) with \(s=j2^{22}\bmod c\), a permutation
of \(1,\ldots,c-1\). Including both endpoints,
\(u=2+2\lfloor(c-1)/8\rfloor\) possible tags have unmixed
low triples.

If C erased positions use l distinct original tags, at least
\(L=\max(0,l-(c+1-u))\) of them force unmixed triples.
Then \(D_0\ge C-l\) and \(M\le D-\max(7,L)\), giving
\[
 C\le l+\left\lfloor(D-\max(7,L)-93184)/8\right\rfloor .
\]
Increasing l by one costs at most one inside the rounded
allowance, so the largest bound occurs at \(l=c+1\).
Checking every permitted c gives at most 12,672 erasures
at 8,191, or **118,400** nonconstant tags. These implications
hold simultaneously for every choice of witness and circuit.
No fresh choice of sample gate or statistical test is needed.

## Prices at the two adjacent thresholds

Use the [one-sided 95% work event](gfn_discovery_batch_blocks.md#one-population-event-for-all-completed-lists)
from the 14 draws with replacement. At least \(G=5391575620\)
blocks pass out of \(R=3600000\) rows times \(B=1855\) blocks.
For m guaranteed tags per pass, clip row capacity at \(Z=Bm\).
For each fixed r the intercept of \(F(t,r)\) is at most b.
Hence \((F(t,r)-b)/t\) is nondecreasing for positive t, and
the admissible set of r expands with t. The same is true for
\((f(t)-b)/t\). For the last u with \(f(u)<Z\) this proves
\[
 \min(f(t), Z)\le b+\rho t,\quad
 \rho=\max\{(f(u)-b)/u,(Z-b)/(u+1)\}.
\]
This includes the rank-restricted control. On any n distinct
rows the compulsory private gate count is at least
\[
  \max(0,\lceil(m(G-(R-n)B)-nb)/\rho\rceil).
\]
At 6.48008869930816857 ms per gate one T4-year buys
4,869,933,339 gates. Use the [separate-summary bound](gfn_discovery_batch_paircheck.md#reproduction-and-limits)
on the all-misses list with one GiB per odd seed, the wider
screen and binary feedback from finished paths. The first
counts leaving 50% gross success open are 1,450,424 / 1,465,113
at nominal / .99 density. These assumptions on odds and
price are separate from confidence in the amount of work.

On the old **126,335** marks at k=1, ordering alone raises the
nominal minimum at the first count from 11,577,300,763 to
14,171,312,513 gates for w=1. The increases at the three
widths are **22.406015%, 12.959841%, 0%** at either density.
The one-bit control excludes k through five. Ordering excludes
k through eleven. Both preregistered predictions passed.

With the stronger marks, each row below gives the last k
excluded at both densities and the one-year limits with k
and \(k+1\) free shifted terms. Probabilities round upward
in percent. The time columns refer to k at the first counts
leaving half open, rounded to nearest. The original head width
is shown before any witness expansion.

| Target | Head bits | k | Paths at k | Paths at k+1 | Gross upper % at k | Private T4-years for half at k |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| E | 1 | 11 | 1,443,634 | 1,476,689 | 49.8374 / 49.4889 | 1.009051 / 1.028633 |
| E | 4,096 | 4 | 1,365,407 | 1,469,950 | 47.9249 / 47.5829 | 1.126530 / 1.148392 |
| E | 16,384 | 1 | 1,372,773 | 1,712,390 | 48.1081 / 47.7654 | 1.114321 / 1.135947 |
| cE/d | 1 | 9 | 1,435,068 | 1,476,857 | 49.6314 / 49.2836 | 1.020707 / 1.040515 |
| cE/d | 4,096 | 4 | 1,422,536 | 1,539,414 | 49.3286 / 48.9818 | 1.038253 / 1.058402 |
| cE/d | 16,384 | 1 | 1,437,686 | 1,809,758 | 49.6945 / 49.3464 | 1.017117 / 1.036856 |

With exact E and one extra one-bit term per gate the stronger
bound is **2.916022 / 2.972610** private T4-years at the first
counts, **3.347492 / 3.408349** at the actual campaign quotas
of 1,562,424 / 1,578,221. Reaching half in one year in that
model requires a price of at most 2.222236 / 2.179932 ms per
gate. The ceiling at \(k+1\) merely leaves this question open.
The calculation gives away every table lookup, cross-row
projection, screening operation and proof. It applies to private
exact exponents. Sharing further dense outputs across jobs would
need its own accounting. A next test is whether the ordered
coefficient widths can be attained simultaneously after removing
powers of two from each coefficient and absorbing them into shifts.

## Reproduction and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_ladder_envelope.py
~~~

The [replay](gfn_discovery_ladder_envelope.py) checks 50,400
signed graphs with 22,944 reused gate occurrences and 10,890
cancelled gate coefficients. The stronger depth-minus-one cap
fails 5,382 times. Of 255,104 small tag and carry pairs, 2,451
defeat dropping the incoming carry. The replay checks all 8,192
preimages for the largest multiplier by modular inversion and
the formula for each small rank maximum by enumeration. It checks
both price breakpoints, adjacent job counts and the previous
uniform slopes.
The M4 replay used .28 CPU / .29 elapsed seconds with peak
22,921,216 bytes. No fresh labels, training, inference, accelerator
or cloud use.

The [bounded-retry comparison](gfn_wave_grant_limit.md#result)
includes generation, screening, transport, retries, proof,
independent replay and audit. It retains 3,129,803 measured
46-bit survivors and conditional later supply, hazards and prices.
Keep **112,535.807783 / 113,653.136004 T4-years** at the modeled
half-chance target. Incremental saving 0%, speedup 1×.

## Independent rank inversion

The [second implementation](gfn_discovery_ladder_audit.py)
holds the rank fixed and directly maximizes the clipped secant
over integer gate counts. For each r it checks both neighbors
of the intersection of the affine line with the cap, starting
at the rank if the crossing is below it. It stops once the cap
divided by the next possible gate count cannot improve the
best secant. The 12 path limits agree. A separate 60-digit
probability calculation reproduced all 12 displayed upper
percentages, all 12 times and both first half-admissible counts.
It checks the printed values. The directed rational bounds
in the primary calculation provide the rigorous enclosures.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_ladder_audit.py`.
The two audit runs used .13 CPU / .16 elapsed seconds on
the M4, peak 19,955,712 bytes.
