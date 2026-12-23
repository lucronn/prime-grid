# Independent starts and short lines with a shared proof budget

At cutoff \(2^{30613116}\), **1,536 independent lines of 8,192 slots**
give a conditional success floor above .50249 using at most four primary
proofs. This prices 12,582,912 no-hit bits over the whole run. The
[earlier long-line calculation](prime_norm_window_sampler_smooth.md)
uses four lines of \(2^{26}\) positions at this cutoff. The shorter
lines use 84,096,024,576 bytes of random input.

## Sampling rule

Use the [same population and wheel](prime_norm_window_sampler_bulk.md)
and assume Dirichlet GRH for the supply of primes. A mark means that
the label has no prime divisor through \(2^\ell\). Fix a budget of
\(B\) independent blocks, \(w\) slots per block, \(Bw\le2^{26}\).

* For the independent-position benchmark, \(w=1\). Each block uses
  a fresh uniform index \(x\) in \([0,2^{219000000})\) and the label
  \(o+mx\).
* For the line sampler, draw fresh independent \(x,y\) in that range
  per block and use \(o+m(x+iy)\), \(0\le i<w\). On a nonempty
  block choose one mark by uniform rank, counting repeated labels by
  position. Equivalently a uniformly random permutation of positions
  gives the same law by taking its first mark. The calendar uses
  full block scans and a 128-bit rank draw.

Process blocks in order. Skip empty blocks. Stop at the first
successful proof, the \(d\)-th nonempty block or the block cap,
whichever comes first. In particular an empty block uses no proof
attempt. All blocks have independent randomness. Within a line the
slots may be dependent, even identical for zero slope.

## Three outcomes per block

Write \(S_*\) for the [smooth harmonic lower bound](prime_norm_window_sampler_smooth.md)
and \(V_-=.04049846092781,\ V_+=.04049846092782\) for the
wheel enclosures. Set
\[
 f=\frac{1+2^{-122}}{V_- S_*},\qquad
 \rho=\frac{1}{V_+\cdot332192840\log 2}-2^{-180}.
\]
At any slot, freeze the slope and average over \(x\). The smooth
majorant with step \(m\) gives mark probability at most \(f\).
The conditional bound at another slot given a prime at \(i\)
is \((1+2^{-20})f\) because the step then includes the slot gap.
Write \(u=(w-1)(1+2^{-20})f\). All reported cases have \(u<1\).

The probability of a nonempty block is at most \(q=wf<1\)
by the union bound. The probability that it outputs a prime is
at least
\[
               g=w\rho(1-u/2).
\]
Indeed, for every prime position, the chance it wins among \(1+F\)
marks is \(1/(1+F)\ge1-F/2\) for integer \(F\ge0\). Its conditional
mean number of rivals is at most \(u\). Sum over the prime positions.

To make the whole process conservative, assign each block the three
probabilities \(g,q-g,1-q\) for prime, composite, and empty. This is
a stochastic lower bound. One can replace some actual prime outputs
with composite outputs until the prime probability reaches \(g\),
then fill some empty blocks with composites until nonempty probability
reaches \(q\). Neither operation creates success. This couples each
independent block separately.

For \(C\sim{\rm Bin}(B,q)\) and \(r=1-g/q\), the resulting success
probability is \(1-\mathbb E[r^{\min(C,d)}]\). Compute it as
\[
  1-r^d-\sum_{j=0}^{d-1}\Pr(C=j)(r^j-r^d).
\]
This charges the chance of running out of nonempty blocks. Sampling
several marks without replacement from one correlated line would
require additional information about their joint law.

Subtract the [arithmetic and execution debits](prime_norm_window_sampler_log.py)
\(.002102+2^{-60}\) once and at most \(Bw/2^{128}\le2^{-102}\)
for finite rank sampling. Each additional block weakly improves the
bound. Increasing \(\ell\) increases \(S_*\), lowers \(q\) and
increases \(g\), also weakly improving the bound.

## Full-cap benchmark

The replay checks both consecutive integer levels bracketing each
crossing at \(Bw=2^{26}\). Every row charges the full slot cap
and all \(d\) primary proofs, even when stopping early.

| Proofs | Slots per block | First level | Net at preceding level | Net at crossing | Input bytes |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 29,915,441 | .49999999432 | .50000000671 | 1,837,105,152,000,000 |
| 3 | 1 | 39,473,057 | .49999999862 | .50000000730 | 1,837,105,152,000,000 |
| 2 | 1 | 66,348,074 | .49999999874 | .50000000150 | 1,837,105,152,000,000 |
| 4 | 8,192 | 29,999,522 | .49999998877 | .50000000115 | 448,512,131,072 |
| 4 | 65,536 | 30,589,576 | .49999999176 | .50000000409 | 56,064,016,384 |

At level 30,613,116 the four-proof floors for widths 1, 8,192
and 65,536 are .50856549, .50753687 and .50029010, respectively.

## Shorter schedules

Use four primary proofs, one independent replay, three setup hours,
75 reserve days and .001 second per position as in the
[proof calendar](prime_norm_window_sampler_bulk.md). Assume a stream
of independent random bytes at \(10^9\) bytes per second. Charge
the larger of 120 seconds or total packed input divided by this
rate. A single-position block takes 219,000,000 bits and a longer
block takes 438,000,128. At the full four-proof independent-position
cap, streaming alone would take 1,837,105 seconds. The stream rate
is a modeling assumption.

| Level | Slots per block | First block count | Planned blocks | Full slot cap | Net floor | Seconds left per bit |
|---:|---:|---:|---:|---:|---:|---:|
| 30,000,000 | 8,192 | 3,049 | 3,072 | 25,165,824 | .50000060 | .12374 |
| 30,613,116 | 8,192 | 1,433 | 1,536 | 12,582,912 | .50249701 | .24849 |
| 32,000,000 | 65,536 | 158 | 160 | 10,485,760 | .50139045 | .29838 |
| 109,499,900 | 65,536 | 102 | 104 | 6,815,744 | .50766049 | .45959 |

The [offline replay](prime_norm_window_sampler_iid.py) checks the
calendar and probability crossings with 180-bit Arb arithmetic.
It matches 24 exact stopping laws against 19,656 ordered outcomes,
then checks 64 small correlated lines and 132 priority orders.
One low-priority run used .56 CPU seconds, .57 wall seconds and
73,187,328 bytes peak RSS. Acquisition of the physical no-hit bits
within the remaining time is still open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_iid.py
~~~
