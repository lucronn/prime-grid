# Independent audit of the single-progression census

## Protocol before checking · December 21, 2026

On the [line](gfn_theta_line.md) use all 5,510,000 indices,
starting at 631,914,000,005 with increment 150 and shift 40.
Predict at least \(2^{22}\) live cells at 37 bits and no
square strike. Reject the audit on any missing or extraneous
root, unclosed orbit, bad lift, repeated index within one
prime, or disagreement with the independent integer census.
Record cumulative hits, first strikes, live count, last raw
index of the first \(2^{22}\) live and SHA-256 over all
live bytes at 32, 36 and 37 bits.

Use one low-priority M4 CPU. First measure the 32-bit pass.
Use its orbit cost to estimate the 1,264-prime audit with
an eight-second target and a ten-second computation limit.
Use centered binary64 fused products in independent chains,
check both signs, and lift every report by integer arithmetic
from the original base. Check the lift against direct powers
on all residues of a toy prime square. Compare direct powers
at every physical prime on fixed raw controls spanning the
two ends and the middle of the interval. No cloud or GPU.

### Pilot timing refinement

The initial 32-bit pilot used .58 CPU seconds for 44 primes
and 755,872 hits. Per-prime scaling would give 16.2 seconds
for the scan, but those primes already account for about
half the predicted hits on the full interval. Before the
37-bit replay, queue each prime's hits and time the orbit
and lift phases separately. Project the orbit by prime
count and the lifts by their expected hit count.

## Exhaustive orbit and numerical guarantee

Let \(L=2^{22},\ D_0=631914000005,\ D_i=D_0+150i\)
and \(B_i=2^{40}D_i\). Every prime q dividing
\(N_i=1+B_i^L\) sees \(B_i\) of order \(2L\).
The [audit](gfn_theta_line_audit.cpp) sieves multipliers
in \(q=1+2Lk\) by striking \(k=-(2L)^{-1}\bmod p\)
for every odd prime p through the square root of the
cutoff. All candidate q exceed that square root.

For each surviving q find \(\zeta=a^k\bmod q\) with
\(\zeta^L=-1\). It has exact order \(2L\). The L
distinct odd powers exhaust the roots. Normalize by
putting \(w_j=\zeta^{2j+1}/(150\cdot2^{40})\) and
\(b=D_0/150\) in the field. Then
\[
  q\mid N_i\quad\Longleftrightarrow\quad
  i\equiv \pm w_j-b\pmod q
  \quad\text{for some }0\le j<L/2 .
\]
There is one representative per opposite pair because
\(w_{j+L/2}=-w_j\). Sixteen interleaved chains start
at the first sixteen terms and advance by \(\zeta^{32}\)
for 131,072 iterations each. All end at their negated
starts modulo q. Every q exceeds the 5,510,000 raw
positions, so one sign at one root gives at most one hit.

Write \(f(t)=\min_{m\in\mathbb Z}|t-mq|\) and
\(R=(5510000-1)/2\). The raw interval has midpoint
\(b+R\) modulo q. The smaller circular distance of
the two signs of w to this midpoint is
\(|f(w)-f(b+R)|\). Indeed for \(u,v\in[0,q/2]\),
\(|u-v|\) is at most both \(u+v\) and \(q-u-v\).
Thus the minimum of the sixteen folded differences
exceeding R proves that a batch has no hits. Otherwise
the checker resolves both signs of every term by integer
subtraction. This includes an interval crossing zero
or half the modulus, and allows both signs to hit.

### Exact centered recurrence

Let c be the centered jump, \(|c|<q/2\). The binary64
chains maintain integer x with \(|x|\le .501q\).
With nearest rounding, set
\[
 t=\operatorname{nint}(\operatorname{fl}
      (x\operatorname{fl}(c/q))),\quad H=\operatorname{fl}(xc).
\]
The error before rounding to an integer is below
\((2u+u^2)\cdot .2505q<2^{-16}\), with \(u=2^{-53}\).
It follows that \(|xc-tq|<.501q\) even at a rounding
boundary. Form the next residue by
\[
       \operatorname{fma}(-t,q,H)-\operatorname{fma}(-x,c,H).
\]
The two fused results are integers. Since \(|xc|<2^{73}\),
\(|H-xc|\le 2^{19}\), and
\(|H-tq|<.501q+2^{19}<2^{37}\). Both fused results
and their difference are therefore exact. The recurrence
preserves the bound, and \(\min(|x|,q-|x|)\) recovers
the folded value even after a near-half quotient. All
interval operations involve exact integers or half-integers.

For every hit start over with the physical base in
128-bit integers. Write the residue as \(a+qb\) with
both digits in \([0,q)\). A squaring replaces it by
\[
 \left(a^2\bmod q,\quad
     \big(\lfloor a^2/q\rfloor+2ab\big)\bmod q\right).
\]
After 22 steps require \(a=q-1\). A square strike would
also have \(b=q-1\). The same recurrence agreed with
direct eighth powers on all 289 residues modulo \(17^2\),
including 136 hits and eight square hits. The physical
check used 32 indices at each end and 32 about the middle
for every prime, comparing direct powers to that prime's
hits even at positions with previous strikes.

## Reproduction and counts

The timed pilot repeated the original 32-bit digest and
counts. Its .107316 seconds for orbits predicted 3.083
seconds at 1,264 primes. Lifting took .353062 seconds,
projecting .701 seconds at 1.5 million hits. The complete
run used 1.875 and .808 seconds for these phases.

| Bits | Primes | Hits | First strikes | Live | Last panel index | Direct checks | Positive checks |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 44 | 755,872 | 708,940 | 4,801,060 | 4,813,364 | 4,224 | 11 |
| 36 | 630 | 1,341,896 | 1,193,367 | 4,316,633 | 5,353,706 | 60,480 | 20 |
| 37 | 1,264 | 1,488,947 | 1,306,894 | 4,203,106 | 5,498,434 | 121,344 | 22 |

The 2,650,800,128 half-orbit positions cover 5,301,600,256
signed roots. All closure and direct checks passed. No
index repeated within a prime and **zero square strikes**
occurred. The 37-bit live fraction was .7628141561,
leaving 8,802 extra survivors after the panel. Raw
indices start at zero. The independent integer census
agreed on all three hit and survivor counts and on the
final panel index and full 37-bit digest. In order of
increasing cutoff the SHA-256 digests use all 5,510,000
raw bytes, one per live
index and zero per struck index.

~~~text
dbd26d0830d6c276719407de2384fac2174333c3056d43c498bee856ad0e0a7e
33e969103186031619c29515856daec67b7b8f3f7340c2161216cf2d0c9620a6
77681e3c590392aedf1caaf66d59bac821eb74535c1b9a7b890b33563c087819
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra -mcpu=native -ffp-contract=off gfn_theta_line_audit.cpp -o /tmp/gfn-theta-line-audit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn-theta-line-audit 32
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn-theta-line-audit 37
~~~

The final Apple M4 compilation took .77 CPU / .87 elapsed
seconds. The full audit took 2.78 CPU / 2.92 elapsed
seconds with peak RSS 19,759,104 bytes. Including the
original build and both pilots, the experiment used
5.59 CPU / 6.05 elapsed seconds, peak RSS 119,898,112
bytes during compilation. No cloud, GPU or learned
ranking. These exact counts establish supply for the
[interval policy](gfn_theta_line.md). All survivors
remain unlabeled. No prime-yield estimate or campaign
saving follows from the census alone.
