# Supply and proof price on the Lucas multipliers

## Frozen comparison · December 20, 2026

Test every position of the [quadratic-unit panel](prime_norm_window_wheel_unitfold.md)
at \(166096404\le r\le166374058\) and
\(2\le k\le4096,\ k=2,10\bmod12\). Require
\(4\nmid r,\ \gcd(r,k/2)=1\) in every arm. Compare
the 6M and 6.3125M deterministic proof paths on
identical positions. The new population has distinct
local restrictions. A high survival rate alone earns
no prime enrichment.

1. Check the independent small-prime census already
   reported by the prime-researcher agent. Require
   129,688,382 eligible pairs, 77,258,486 survivors
   through 31 and 51,200,734 through 127, with matching
   counts by \(r\bmod4\). Count the exact lists through
   \(2^{14},2^{15},2^{16},2^{17}\). Compare with direct
   modular evaluations on both endpoints, adjacent
   positions and 12 random exponents crossed with six
   multipliers. Require nesting by bin and residue. Use
   4,096-exponent bins clipped at the actual endpoint.
2. Draw 32,768 independent raw positions with replacement
   using Python Random seed 20261220349 before the
   separate modular checks. Among TF17 survivors
   check the unsieved ideal content by both Fibonacci
   and Lucas gcds. Report an exact one-sided 99% upper
   confidence limit under uniform sampling. Retain all
   TF17 positions and charge a power even for unresolved
   content. Debit the confidence limit as a sensitivity
   on the full-panel expected count alone. Any content
   found is a proved composite.
3. As a conditional price model assign independent
   probabilities \(17e^\gamma/(2r+1)\) to TF17 survivors
   only, zero to known strikes. Report half and double
   rates and the rate required for .50 across the panel.
   Use upper bin endpoints and the original .002002
   execution debit. Cover identical bins in increasing
   order for all earlier lists. Charge every primary
   plus one independent base-six replay, exact binary
   weight of \(V_k\) for primary corrections, maximum
   weight and exponent for replay, .002/.003 seconds
   per respective correction, one second per handoff,
   1,000 seconds setup, .001 seconds per raw slot,
   \(4^j/4\) microseconds for the depth-\(j\) phase
   budget, eight bytes per raw input and reply at
   320 GB/s, and 75 reserve days. Use the
   [signed price model](prime_norm_window_wheel_signedfold.md)
   including both fields, transform, checks and carry
   scans. Price a full extra spectral read and write,
   a 100-fold correction cost and the break-even price
   against the leading direct projection. Require
   matched throughput before crediting a real saving.
4. Aim below six CPU seconds including compilation and
   checks, one low-priority M4 thread. No production
   powers, GPU, cloud, training or ranking labels.

## Census

The [strike pass](prime_norm_window_wheel_unitsieve.c)
represents each \(k\) by a row of exponent bits.
Remove multiples of four and of each prime dividing
\(m=k/2\). For each remaining sieve prime \(p\), bucket
the even Lucas traces using \(V_{j+2}=3V_j-V_{j-2}\).
Walk \(x=2^i,y=2^{-i}\bmod p\) by doubling and
halving for \(0\le i\le(p-1)/2\). Strike rows with
\(V_k=-(x+y)\) at \(r=\pm i\bmod(p-1)\).
For \((5/p)=-1\), \(V_k^2-4=5F_k^2\) can be a square
only at \(F_k=0\bmod p\), so skip the prime if neither
trace \(2,-2\) occurs. This counts every small-prime
strike, including nonprimitive ideals.

| Through | \(r=1\bmod4\) | \(r=2\bmod4\) | \(r=3\bmod4\) | Total |
|---:|---:|---:|---:|---:|
| Algebraic | 43,229,722 | 43,229,675 | 43,228,985 | 129,688,382 |
| 31 | 22,421,922 | 32,415,051 | 22,421,513 | 77,258,486 |
| 127 | 13,032,878 | 25,135,289 | 13,032,567 | 51,200,734 |
| TF14 | 7,370,576 | 15,821,343 | 7,370,239 | 30,562,158 |
| TF15 | 6,834,126 | 14,934,979 | 6,834,531 | 28,603,636 |
| TF16 | 6,431,947 | 14,008,915 | 6,432,206 | 26,873,068 |
| TF17 | 6,064,383 | 13,205,368 | 6,064,598 | 25,334,349 |

The independent agent used \(5F_m^2-2\), the actual
period of two and Python integer masks. The first
three rows matched exactly. The [direct audit](prime_norm_window_wheel_unitsieve.py)
checked 96 positions with ordinary modular powers at
every cutoff, including 12 TF17 survivors. All matched.
Of 32,768 random draws, 4,352 passed TF17. None had
nontrivial \(\gcd(2^r-1,F_m)\gcd(2^r+1,V_m)\).
Given the survivor sample size the one-sided 99%
upper bound on the fraction with residual content is
\(1-.01^{1/4352}=.001057614\). This bound applies
to the whole list. It gives no bin-specific guarantee.

## Why the classes differ

For a primitive divisor \(p\ne2,5\), the two roots
of the quadratic unit polynomial split and one
satisfies \(2^r=-t^{2m}\). At odd \(r\) this implies
\((-2/p)=1\). At \(r=2\bmod4\), \(p=1\bmod4\)
and \(2^{r/2}=\pm i t^m\) with \(i^2=-1\).
Both exponents are odd. As \((i/p)=(-1)^{(p-1)/4}
=(2/p)\), the unit \(t\) must itself be a square.
The conjugate \(-1/t\) is then also a square.
This last restriction comes from the prime-researcher
agent. The field \(\mathbb Q(\sqrt5,i,\sqrt\theta)\)
has degree eight. Neither sign of \(\theta\) can
be a square in the real quadratic field by its norm
minus one, so adjoining \(i\) still leaves the last
quadratic step. Both conjugate square roots lie in
this field. Complete splitting has prime density
\(1/8\), versus \(1/4\) for the odd class's two
independent quadratic conditions.

On complete periods before the gcd restriction write
\(r=r_0+\delta a,\ m=m_0+6b\), for
\(\delta=2,4\) in the odd and even classes. With
\(H=\langle 2^\delta,t^{12}\rangle\) each sign
of \(2^r t^{\pm2m}=-1\) has frequency \(1/|H|\)
if its target lies in the subgroup and zero otherwise,
by the equal fibres of a homomorphism. Their overlap
requires \(t^{4m}=1\) and gives nonprimitive content.
If the subgroup fills the squares or fourth powers
respectively, the two signs together before overlap
give \(4/(p-1)\) or \(8/(p-1)\) at compatible primes.
Thus fewer compatible primes can coincide with more
strikes at each. The gcd condition, smaller subgroups,
finite exponent windows, repeated strikes and
correlations prevent using this calculation to infer
the prime density. In particular the more than twofold
difference between the even and either odd survivor
count does not establish a ranking gain.

## Conditional discovery price

For the TF17 list the assumed mean is 2.307182
primes across the panel. Charging the content bound
at the most favorable individual rate lowers that
mean to 2.304740. With the stated independence model
the whole panel crosses .50 at .302169 times the
reference rate. Half, reference and double rates
give .682496, .898457 and .988090 after execution
loss. These are scenarios, with no validation at
target size. The reference crossing is from .491918
to .508861 through zero-based bin 20 ending at
\(r=166182419\). The half and double scenarios cross
at bins 40 and 10. Every preliminary sieve covers
exactly the same potential discoveries through each
fixed bin because every additional strike is proved.

| Sieve | Primaries | Primary corrections | 6M years | 6.3125M years |
|---|---:|---:|---:|---:|
| TF14 | 9,468,911 | 6,750,915,965 | 618,666.73 | 650,888.90 |
| TF15 | 8,861,303 | 6,318,072,101 | 578,967.68 | 609,122.20 |
| TF16 | 8,324,851 | 5,935,256,091 | 543,917.74 | 572,246.75 |
| TF17 | 7,847,867 | 5,594,717,344 | 512,753.23 | 539,459.09 |

The exponent \((N-1)/2=2^{2r-1}+V_k2^{r-1}\)
requires \(2r-1\) squares and the popcount of \(V_k\)
small products. The TF17 charge is 2,607,712,558,073,388
squares including one independent base-six replay,
with up to 1,455 extra products for that replay.
Use one T4 with one M4 thread, charging setup and
publication for all 189,638,365 raw positions and
the full reserve even when the search stops early.
The narrower plan saves 4.9505% or 1.05208 times
at equal modeled probability. At 6M screening to
TF17 saves another 17.1196% or 1.20656 times compared
with TF14 on that width.

At 6.205145 ms per square the margin against 6.3125M
is 323.185 microseconds. A separate full spectral
read and write costs at least 629.146 microseconds
at 320 GB/s, raising the estimate to 564,742 years.
Charging 100 times the correction prices yields
512,788 years. The 6M square would need to fall to
1.670017 ms inclusive to match the [leading direct
projection](prime_norm_window_queueprice.md) near
138,000 years. No device saving or revised overall
discovery time is established.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_unitsieve.c -o /tmp/prime_norm_window_wheel_unitsieve
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_unitsieve.py
~~~

One M4 thread including compilation used 1.69 CPU and
1.74 wall seconds, peak RSS 52,674,560 bytes. The
independent check through 127 used .46 CPU and .49
wall seconds, peak 60,686,336 bytes. No target powers,
GPU or cloud. Next test the local-density model on
a new prime band, keeping parity and ideal content
explicit.
