# Compatible horizontal indices in a signed interval

## Protocol · 2026-12-20

The [packed product](prime_norm_half_lottery_packed_residues.md)
spends most of its width on absent quadratic degrees.
Keep the same 38,375,000 candidate wheel \(G\), law,
screen, single proposed parity mark, discovery and proof
budgets. At every slot try generating the integer
horizontal indices \(u\) directly. Count a slot with
a proved small divisor as zero enumeration work. Require
the actual signed vertical square test on every emitted
index. Test two competing predictions.

1. Additional small primes might remove essentially
   all compatible indices on the very short slice of
   the large wheel that is occupied by actual signed
   inputs. Average over the true uniform start at
   fixed slope and slot. A two-dimensional Fourier
   bound suggested by both prime-researchers should
   control this even with the extra unit screen.
   Check all conductor types separately. Require a
   rigorous relative error below \(2^{-7000}\) through
   230,250,000 and compare lower as well as upper
   bounds. Never condition the average on finding
   a prime.
2. Price a direct wheel through 114–116 million and
   a split wheel through 219–224 million, step 25,000.
   Use integer log brackets, choose the largest direct
   wheel inside the guaranteed clip length and minimize
   the larger of the four-list pair sweep and expected
   index exponents. Compare full two-list sorting with
   reversible four-list merging. Charge preprocessing,
   nonunit screens, generated tuples, heap and cursor
   work, memory, exact integer square tests and all
   6.4 million slots. Reject a practical shortcut if
   even a prime input needs more than the remaining
   annual bandwidth. Compare leading exponents with
   the earlier [empty-block reader](prime_norm_half_lottery_runs.md).
   A smaller formal width alone earns no calendar gain.

### Finite falsification

Test fresh-prime local means and all frequencies at
5 through 61. Use nondegenerate translated coordinates
and the three screened coefficient ceilings. Require
a failure from treating zero frequency as nonzero.
Use \(G=5,7,35\), disjoint auxiliary products 143, 187,
221 respectively, step \(6\cdot 2^9G\), a translated
start, \(K=3P+7\) and a signed horizontal interval
of length \(G(2P+1)+3\). Compare exact rectangle
sums by periodic counts to direct scanning on selected
rows and the error formula. Make the start step
singular as a negative control.

For the actual reader use the four primes 5, 7, 11,
17, signed clips 95, 233, 667, 1,331, and the last
41 targets of each. Include both covered and empty
windows. Check screened labels by direct divisibility,
all remaining horizontal hits by direct modular
enumeration, and final counts by independently listing
both signed coordinates. Compare sorted two-list and
reversible four-list retrieval. Test losing the wrapped
window and accepting a square without the required
sign class. Use a deliberately shifted test interval
if a negative control has no witness. One short
low-priority offline replay, no fitting or holdout use.

The proposed sign omission has an algebraic control.
A square \(9\bmod32\) already has root \(3\) or
\(13\bmod16\) up to sign, so omitting that check
should always agree. Also test the incorrect rule
requiring the nonnegative root alone to be three
modulo sixteen. Require an actual disagreement there.

## Result

The extra wheel does save millions of bits in the
exponent against [dense packing](prime_norm_half_lottery_packed_residues.md).
At the largest tested wheel the expected number of
compatible indices **per slot**, including zero work
at discarded slots, is still strictly between
\(2^{153440871}\) and \(2^{153440887}\). At the
best split on the grid a single prime input forces
one materialized block above \(2^{76919583}\) entries.
Retire this direct scan. Even the earlier [different
packet reader](prime_norm_half_lottery_runs.md) with
\(2^{99657858}\) initial calls per packet had a smaller
leading exponent and failed the wall budget.

### Exact signed test

For \(401408F\le S\le401409F-1\), take the entire
integer interval \(a_u=u(3u-1)/2\le S\). Its length
is between \(2^{166096400}\) and \(2^{166096401}\)
by the quadratic inequality. Use either endpoint's
fixed interval to bound the changing length by
inclusion. This sandwich is necessary because the
right endpoint depends on the random start. Given
\(u\), check whether \(32(S-a_u)+9\) is a square.
Any square root is three or minus three modulo sixteen
by reduction modulo 32. Exactly one sign is \(16t+3\)
for an integer \(t\). This recovers every actual site
and counts it once.

Let \(W=GP\) be the primorial from five, \(G\) inherited
and \(P\) squarefree and coprime to \(6G\). Discard
a slot if \(\gcd(N,W)>1\), a proof of compositeness.
For every other slot require \(N-4(6u-1)^2\) to be
three times a square modulo every wheel prime, with
zero allowed. This is necessary by the signed identity.
At a unit \(N\) the count of horizontal **indices** is
\[
 H_p(N)=(p-\chi_p(-3)+1+\chi_p(N))/2.
\]
The conic count includes two vertical signs except
at the \(1+\chi_p(N)\) zero vertical points. Thus
\((p-1)/2\le H_p\le(p+3)/2\). All primes in \(G\)
see the same label minus one.

### Counting actual hits with the extra unit screen

Fix the slot and slope, and one permitted class
\(u=u_0+Gv\) modulo \(G\). Write the start as \(a\)
of length \(K=2^{166097000}\). The label has the
form \(N_0+6DG a\). The \(v\) interval at either
fixed clip has length \(V\ge U/(2G)\) for full
interval length \(U\). At a fresh prime \(p\mid P\)
both affine changes are bijections. Set
\[
 f_p(a,v)=1_{N\ne0}\,1_{N-4(6u-1)^2\in3{\rm QR}_0}
       \quad\bmod p .
\]
Its mean is
\[
 \mu_p=\frac{(p-1)(p+1-\chi_p(-3))}{2p^2}.
\]
Without the unit screen there are \(p(p+1)/2\)
permitted pairs. At \(N=0\) remove all \(p\)
indices when \(-3\) is a square, otherwise just one.

For the normalized Fourier coefficient divided by
the mean use the following bounds, with \(k,m\)
the start and index frequencies.
\[
\begin{array}{c|c}
 (k,m)&|\widehat f_p(k,m)|/\mu_p\\ \hline
 (0,0)&1\\
 (k\ne0,0)&5/p\\
 (0,m\ne0)&3/p^2\\
 (k\ne0,m\ne0)&c_p/p,\qquad
 c_p=(1+p^{-1/2}+2/p)/(1-1/p).
\end{array}
\]
For nonzero \(k\) the unnormalized unscreened sum
factors into the square-set transform of magnitude
at most \((1+\sqrt p)/2\) and a complete quadratic
sum of magnitude \(\sqrt p\). The latter follows by
squaring and summing first over a common translation,
which kills every nonzero difference. The square-set
bound follows by adding one to a quadratic sum and
dividing by two. For \(k=0,m\ne0\) the unscreened sum
vanishes. At \(m=0\) the removed slice costs at most
\(p\) and at \(m\ne0\) it costs at most one. Divide
by at least \(p(p-1)/2\) to get the table.

Group the two frequencies by their reduced
denominators \(d,e\mid P\). A length \(K\) interval
has normalized exponential sum at a nonzero frequency
\(j/d\) bounded by \(d/(2K\min(j,d-j))\).
Summing over primitive frequencies costs at most
\(d(1+\log P)/K\). Use the corresponding \(e,V\)
bound on the other axis. CRT multiplies the local
coefficients, with frequency zero precisely at the
primes absent from the corresponding denominator.
Writing \(T=1+\log P,\ t=\omega(P)\), the relative
error against \(\prod_{p\mid P}\mu_p\) is at most
\[
 T\left(\frac{6^t}{K}+
          \frac{\prod_{p\mid P}(1+3/p)}{V}\right)
 +\frac{T^2 P}{KV}
       \prod_{p\mid P}(c_p+6/p+3/p^2).
\]
For the last term both global frequencies are
nonzero. The four possible local supports contribute
\(1,5,3/p,pc_p\) after paying the denominators.
Extending the resulting positive sum to all supports
only increases it.

At the largest endpoint \(t=10314948\),
\(\log_2 W\le332183723\), \(T<2^{28}\).
Each last factor is below \(1+1/6000\), giving a
product below \(2^{2500}\). The three error terms
sum to less than \(2^{-7100}\) using \(V\ge U/(2G)\).
Summing over inherited classes adds at most \(G/U\)
relative endpoint error. Therefore each fixed interval
has expected count within relative \(2^{-7000}\) of
\[
 U\prod_{p\mid G}\frac{H_p(-1)}p\prod_{p\mid P}\mu_p.
\]
Both kinds of density lie between \((1-1/p)/2\)
and \((1+3/p)/2\). Use the previous \(W/\varphi(W)<12\)
and the two clip lengths. For \(h=\omega(W)\)
the true mean lies between \(2^{166096400-h-4}\)
and \(2^{166096401-h+11}\). This is an unconditional
arithmetic average including the screened slots.
There is no independence assumption across positions,
and no claim of near-uniformity conditional on a prime.

### Producing the indices

Take the CRT idempotent of each prime times each
allowed index and reduce all contributions modulo
\(W\). Translate one list by minus the left endpoint.
The allowed class totals now have to lie in
\([0,U)\bmod W\). At the smaller direct wheel
\(W\le U\), stream tuples and take every actual lift.
Every tuple then contributes at least one index.

For \(W>U\) let \(M=\prod H_p(N)\) on a surviving
slot. Greedily assign factors to the smallest current
product. Their log sizes differ by at most 27 bits
because each \(H_p<2^{27}\). In two blocks, sort
the transformed residues and retrieve complements by
two moving endpoints or binary searches. In four
blocks, sort the smaller lists themselves. The largest
block has log size at most \(\log_2 M/4+21\) and
any pair at most \(\log_2 M/2+27\). For each pair,
merge circularly shifted rows of one sorted block
using the other block as the offsets. A single binary
search locates the wrap in each row.

For the four-list case descend on the left pair sum
\(x\) and ascend on the right pair sum \(y\), both
already reduced modulo \(W\). For each of \(o=0,W\)
seek \(o-x\le y<o+U-x\). Skip to the lower endpoint,
emit through the upper endpoint and undo exactly the
emitted steps on the right. The next lower endpoint
is monotone. The skip count over a sweep is bounded
by the right pair count. Maintain the minimum next
and maximum previous entry across rows by two indexed
heaps, updating both on each cursor move and using row
index for ties. Each emitted index costs two moves
plus the square check. The [tiny replay](prime_norm_half_lottery_index_interval.py)
uses explicit row fronts in place of heaps.
This charged traversal requires no buffer of emitted
hits. The two-list method has a similar sweep exponent
but stores the pair lists themselves.

### Physical scale

| Last wheel prime cutoff | \(h\) | \(\log_2 W\) bracket | Mean hit log upper | Log upper per pair list |
|---:|---:|---:|---:|---:|
| 115,125,000 | 6,579,389 | 166,057,713–166,090,000 | 159,517,023 | direct |
| 221,750,000 | 12,213,523 | 319,856,372–319,916,296 | 153,882,889 | 153,851,419 |
| 221,775,000 | 12,214,851 | 319,893,188–319,953,117 | 153,881,561 | 153,869,166 |
| 221,800,000 | 12,216,150 | 319,929,200–319,989,134 | 153,880,262 | 153,886,525 |
| 230,250,000 | 12,655,525 | 332,121,670–332,183,582 | 153,440,887 | 159,764,061 |

The direct neighbor 115,150,000 has a bracket straddling
the guaranteed length. The four-list price uses
\(W2^{-h}/12<M<W2^{-h}12^3\). At 221,775,000 the
largest block has log size between 76,919,583 and
76,934,591 on **every prime**. Thus even a single
bit per entry on the largest block exceeds the
\(2^{66}\)-bit annual traffic allowance at 320 GB/s.
On the direct wheel every prime needs more than
\(2^{166057713-6579389-4}\) tuple visits.

For the grid winner the expected sum of emitted
indices over both packets is below \(2^{153881584}\).
Capping it at \(2^{153881594}\) costs at most \(2^{-10}\)
by Markov, with no conditional independence. All
four-list cursor moves together cost fewer than
\(2^{153881596}\) at this cap by the pair bounds.
Each move additionally pays for comparisons and
heap updates on wheel-length words. Charge the
wheel sieve, label remainders, local root sets, CRT,
tuple generation and sorting, exact square checks,
storage, retries and handoff. Even conditional on
otherwise timely execution, debit the cap to obtain
a discovery floor above .51568 from the [same two
packets](prime_norm_half_lottery_common_guard.md)
under Dirichlet GRH. Zero prior exclusions and over
\(2^{166096976}\) eligible prime starts per position
and slope. The fixed charges including deterministic
proof and independent replay leave 15,618,390–17,611,739
seconds. The explicit lower traffic bound already
rules out this implementation.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_index_interval.py
~~~

All 20,448 nonconstant frequencies passed. The zero
mode failed the index-only bound in all 16 cases.
Relative rectangle errors .003821, .000208 and .000132
were inside the bounds .70650, .55556 and .47659.
A singular step broke all three complete means.
Of 164 toy slots 66 had a proved divisor. The
remaining 98 included three empty lists. Both join
methods matched all 392 emitted indices and all
112 actual sites. Omitting wrap lost 379 indices.
The square alone was exact. Requiring the positive
root to be three modulo sixteen lost 57 sites.

The first census compared upper bounds for equality
despite changed bin boundaries. Retaining the prior
cuts and checking refinement fixed this. Two M4 runs
used **2.49 CPU seconds**, 2.68 summed wall seconds
and 126,173,184 bytes peak RSS. Two prime-researchers
independently derived the joint estimate or traversal.
Their separate controls included 4,882 screened hits
and 279 four-list hits. Auxiliary checks untimed.
No fitting, new labels, GPU or cloud use.
