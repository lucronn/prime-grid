# Service rates for the 15-bit reply with all clipped hits

The [320-block walk](prime_norm_window_sampler_walk.md) at cutoff
\(2^{32000000}\) clears .50 if every prefix of \(t\) complete
blocks can be produced and processed in at most its hit count
divided by 15 million per second, plus the overheads already
charged. With 380 blocks at the same cutoff, 7.2 million per
second suffices. With three primary proofs, 333 blocks and a higher
cutoff, 3.25 million per second suffices. These are service
requirements. The cost of producing the events remains open.

## Interface and charge

Use the existing unwrapped line, with \(w=32767\) positions per
block, \(K=2^{219000000}\), and the wheel through \(W=2^{20}\).
Use one logical event for each pair of a position and a contributing
index \(1<d\le z=2^\ell\), as in the
[pre-cancellation record model](prime_norm_window_sampler_periods.md).
An event means that the index hits that position. Include all
indices coprime to the line modulus \(m\), even ones whose eventual
polynomial coefficient is zero.

A surviving position has no hit. Indeed a hit has a prime divisor
in range, and any such prime itself supplies a hit. Thus a stream
covering every occupied position can use only a 16-bit, one-based
address. One bit per position takes 4,096 bytes, plus a 15-bit
XOR and current address. Initialize the answer to zero, the XOR of
all integers from 1 through 32,767. On the first arrival at an
address, set its bit and XOR the address into the answer. This
removes each occupied position exactly once. The resulting XOR is
the selector's answer, including for empty inputs and repeated
labels. A modular accumulator implementation using a 12-bit delta
and a 15-bit address in a 32-bit word would require 65,534 bytes
for one unsigned 16-bit counter per position.

Multiple indices for one position are charged individually. A
producer that aggregates those indices may emit fewer records.
Replays of an already occupied address are harmless to OR semantics
but still cost time. Omitting every witness at a position or
inventing a hit at an unoccupied position can change the answer.
All time spent generating the stream, finding empty regions, handling
retries, processing duplicates and finishing the block has to fit the
quoted service contract. For instance a producer with at most two
transmissions per logical event must budget twice the wire rate of
the one-transmission case. The schedule also charges .001 second per
position and .25 second per transition. The rate bounds count one
complete logical stream even if the implementation uses a smaller
equivalent set of occupied addresses.

## Uniform moments

Let \(V=\varphi(m)/m\), \(v=.04049846092782\), \(b=\log z\) and
\[
 A(X)=\sum_{\substack{d\le X\\ (d,m)=1}}\frac1d,\qquad
 M=\lceil v(b+251)\rceil,\quad D=\lceil vb+210\rceil .
\]
At \(z\) use the [wheel reciprocal bound](prime_norm_window_sampler_bulk.md),
including its endpoint margin, so each position's expected count
is at most \(M\). A uniform envelope for smaller \(X\ge1\) is
\(A(X)\le v\log X+210\). To see this, let \(s\) range over
positive integers with all prime factors in \(m\). Then
\[
 H_X=\sum_s A(X/s)/s,\qquad
 0\le A(X)-A(X/s)\le1+\log s.
\]
Multiply by \(V\), use \(\sum_s1/s=1/V\), and differentiate the
finite Euler product to bound
\[
 A(X)\le V(1+\log X)+1+\sum_{p\mid m}\frac{\log p}{p-1}
 \le V(1+\log X)+1+\log W(1+\log W).
\]

For one position the sum of reciprocal pair periods is bounded by
\[
 \sum_{d,e}\frac1{[d,e]}
 \le\sum_{\substack{g\le z\\ (g,m)=1}}\frac{A(z/g)^2}{g}
 \le 210 D^2+D^3/3=S.
\]
The first inequality groups by gcd and drops the remaining
coprimality between private parts. For the second, integrate
\((D-vt)^2\) against the mass function \(A(e^t)\) on \([0,b]\).
The integrand is positive and decreasing, so the envelope bounds
this by an atom of 210 at zero plus density \(v\) up to \(D/v\).

For distinct positions the gap is below the wheel, so the same
invertibility argument as in the [full-line moments](prime_norm_window_sampler_periods.md)
bounds each cross moment by the square of the reciprocal mean plus
the endpoint error. At a fixed target prime position in the last
block the count is zero there. For other positions the
[conditional moment argument](prime_norm_window_sampler_records.md)
still applies. At two distinct off-target positions a common prime
of the two hitting indices would divide the target prime times
the gap, which is impossible here. With coprime indices the joint
term is bounded by the product of the reciprocal weights plus the
endpoint error. A single conditioned position has the same upper
second-moment bound \(S\) up to endpoints.

Both the unconditional and the target-conditioned block therefore
have mean at most \(wM\) and variance at most \(w(S+1)\). For
example, after conditioning, the summed pair error for each pair
of positions is at most \(w z^2/(K\rho)\) where the prime probability
\(\rho>2^{-24}\). The corresponding first-moment error is at most
\(wz/(K\rho)\). Center at the unrounded reciprocal mean on the
non-target positions, below \(2^{24}\). All endpoint terms are
covered by \(2^{30} w^3 z^2 2^{24}/K<1\) at the listed levels.

The walk has contraction \(\lambda=(6843750-1)/2^{64}\).
Its covariance sum over whole blocks gives variance at most
\(n R\) over \(n\) positions, where
\[
 R=\left\lceil (S+1)(1+2\lambda/(1-\lambda))\right\rceil .
\]
The same bound holds for the sum of a walk prefix and an independent
target-conditioned block. For \(n\) positions use the Cantelli bound
\[
 F(n,c)=\frac{nR}{nR+(c-nM)_+^2}.
\]
For the 320-block, 32-million-level plan \(M=898295\),
\(R=241952518972047239\), and the expected full count is at most
9,419,018,324,800. With \(c=3128750\cdot20000000\), full-stream
overflow costs at most .000897063, leaving a net above .50000664.

## Stopped cost

The chance lost to overflow only needs to charge the path through
the first successful block. Write \(C\) for the hit budget, \(B\)
for the number of blocks, \(p=1.086\cdot10^{-7}\) for the
[upper probability of a prime](prime_norm_window_sampler_records.md)
at a specified position under Dirichlet GRH, and \(J=65536\).
The debit is at most
\[
 B w\lambda\sqrt{(J+1)p}+
 w p\sum_{j=1}^B F(jw,\lfloor C(1-1/J)\rfloor).
\]

Indeed, take a possible winning position in block \(j\). Allow every
prime there to count, even if another mark would have precluded
selection or the process would already have stopped. Let \(X\) be
the preceding cost and \(Y\) the entire cost in block \(j\). Bucket
\(Y\) into \(J\) intervals of width \(C/J\) on \([0,C]\) and one
overflow bin. For each finite bin with right endpoint \(u\), replace
\(X+Y>C\) by \(X>C-u\). For the overflow bin accept every prefix.
The resulting event implies \(X+Y>C(1-1/J)\).

For each bin, condition the prefix indicator on its last state and
pair it across one walk transition with the prime-and-bin indicator
on the next state. Replacing that transition by an independent draw
costs at most \(\lambda\sqrt{p_i}\) for bin probability \(p_i\)
including the prime. By Cauchy–Schwarz the total cost per possible
winning position is at most \(\lambda\sqrt{(J+1)p}\). With the
independent last block, condition on the specified prime and use
the combined variance above. Summing over winning positions gives
the stated debit. The bins are analytical and need no extra input.

## One-year schedules

The [stopping law](prime_norm_window_sampler_iid.md) uses the
singleton-prime lower bound of the XOR selector. Charge the
[walk error](prime_norm_window_sampler_walk.md), .002102 and
\(2^{-60}\) in prior losses, 75 reserve days, three setup hours,
120 input seconds, slot costs, transitions, all primary proofs and
one independent replay. The .0001 arithmetic component of the prior
losses is retained conservatively even for exact OR. Use whole
remaining seconds times the quoted rate for \(C\). The net floors
below round down, and the stopped debits round up.

| Proofs | Blocks | Level | Positions | Input bytes | Seconds left | Hits/s | Before traffic | Stopped debit | After traffic |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 320 | 32,000,000 | 10,485,440 | 54,755,104 | 3,128,750 | 15,000,000 | .50090370 | .00088423 | .50001948 |
| 4 | 380 | 32,000,000 | 12,451,460 | 54,756,064 | 3,126,769 | 7,200,000 | .51031061 | .00970638 | .50060423 |
| 4 | 320 | 38,000,000 | 10,485,440 | 54,755,104 | 3,128,750 | 5,000,000 | .54846433 | .04442191 | .50404243 |
| 3 | 333 | 51,000,000 | 10,911,411 | 54,755,312 | 7,493,590 | 3,250,000 | .54149648 | .03726069 | .50423579 |

For the final row, \(C=24354167500000\). Markov on all hits costs
.641424 and full-cap Cantelli costs .122859. The stopped bound
permits this smaller rate because it charges only successful paths
that the service cutoff might lose. The address stream at 3.25
million hits/s would use 6.5 decimal MB/s. A higher cutoff may make
producing each hit much more expensive.

## Replay

The [control](prime_norm_window_sampler_service.py) checks the
schedules with 180-bit intervals and integer variance bounds. It
checks reciprocal sums on 2,468 ordered period pairs. On the
16-state walk it compares 160 exact dependent cost tails to the
bucket-relaxed independent tails. In 49 cases the dependent cost
probability was higher even after relaxing the budget, illustrating
the need to charge dependence. The OR replay checked all 128
supports at width seven with repeated updates. Removing the sole
witness at one occupied position changed the answer in all 127
nonempty supports.

Three low-priority offline script runs, including a control whose
chosen states showed no positive discrepancy and the revised
positive-covariance case, used 1.41 CPU seconds, 1.47 summed wall
seconds and peak RSS 72,220,672 bytes. Four scalar probes used 2.02
CPU seconds, 2.09 wall seconds and peak RSS 71,860,224 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_service.py
~~~
