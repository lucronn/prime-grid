# Adaptive binary shifts in a shared Euler test

Extending the [sieve](grid_heritage_crossstep.md) through \(2^{20}\) proved **336,382 more inputs composite**, leaving **11,141,047**. Direct GMP powers checked every new exclusion. The updated model estimates 581,151 T4-years to reach 50% discovery under the borrowed timing.

I also tested one shared fraction whose interpretation can change independently at every label on every square. On 478 paired states, choosing short shifts saved 4.02% of the bits in the larger component and increased CPU time. If the updated fixed prefix contains a prime, writing the larger component of a common fraction every square would take over **1.31 years** at 320 GB/s even with the wider adaptive shifts below. The proof grants free arithmetic and independent choices across labels. It concerns dense writes for this representation. Skipping states, splitting the batch or directly extracting a prime signal needs separate analysis.

[Replay](grid_heritage_rebase.py) · [Selector](grid_heritage_selector.md) · [Earlier height argument in another field](proth_cm58wrapheight.md)

## Additional trial primes

Keep \(N_j=1+127\cdot2^j\) for even \(332192804\le j\le466410530\). The [same block sieve](grid_heritage_sanity.py) screened 26,269 additional trial primes through 1,048,576 in 1.75 CPU seconds on one run, excluding setup and the independent checks. A second enumeration used FLINT primality to select the trial primes and GMP for the congruence \(127\cdot2^j=-1\bmod q\) at each of the 336,382 newly removed exponents. The packed little-endian mask SHA-256 is ece59e24fdb5a3272cf3731aa2f55ff25ef9bfb5288d6f0f444e34b8fca467de. The replay provides the mask through `extended()`.

| Screen | Through exponent | Tests | Updates | Projected T4-years |
|---|---:|---:|---:|---:|
| 65,536 | 420,552,290 | 9,112,366 | 3,429,611,525,673,732 | 727,544 |
| 689,261 | 420,552,290 | 7,555,680 | 2,843,741,486,203,846 | 603,260 |
| 1,048,576 | 420,552,290 | 7,334,068 | 2,760,328,580,689,024 | 585,565 |
| 1,048,576 | 419,956,650 | 7,284,554 | 2,739,520,084,813,876 | 581,151 |

The first three rows cover identical potential hits over the [original modeled 50% interval](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing). At the same endpoint this extension saves 2.93% of the work relative to the preceding screen and 19.51% relative to the 16-bit screen. The last row re-estimates the crossing using independent probabilities \(20e^\gamma/(j+\log_2 127)\) on the new survivors. The full pool gives modeled discovery probability 63.34%. Actual density, independence and the extrapolation of the [6.689922 ms Mersenne timing](grid_census.md#costs-and-assumptions) to this family remain uncertain.

## The shifted representation

Take \(X_t=3^{127\cdot2^t}\). At a prime label the order of \(X_0\) is exactly \(2^j\) since \(N_j=5\bmod12\) and three is a quadratic nonresidue. The condition \(X_{j-1}=-1\bmod N_j\) is also sufficient by Proth's theorem.

Represent all labels at a given stage by one rational \(R_t\), with denominator invertible at each label. Allow local signs and offsets such that
\[
 R_t\equiv\epsilon_{t,j}2^{r_{t,j}}X_t\bmod N_j,\qquad
 0\le r_{t,j}<j,\qquad \epsilon_{t,j}\in\{-1,1\}.
\]
Starting offsets are unrestricted. At each step choose any set of at most 32 integers d in \([-332192804,332192804]\), allowing the set to depend on previous outcomes. Each label independently chooses any d from that set and any new sign. Use
\[
 2r_{t,j}+d=cj+r_{t+1,j},\qquad
 R_{t+1}\equiv\epsilon_{t+1,j}2^d(-127)^cR_t^2\bmod N_j.
\]
Indeed \(2^{-j}=-127\bmod N_j\). For fixed d the carry c is among \(-1,0,1\) if d is negative and \(0,1,2\) otherwise. The whole collection therefore uses at most 192 different rational multipliers per step. Signs and offsets count as free.

In the experiment I used the label pairs \(j,j+2\) for \(j=24,34,46,54,62,72,80,114\). Each pair is coprime, since any common divisor divides three and neither label is a multiple of three. At each step the replay squares the fraction, multiplies by each local correction and combines the residues by the Chinese remainder theorem. To choose shifts it minimizes the larger component of a [short fraction](grid_parallel_regroup.md#optimization-experiment) for one label at a time, holding the other's choice fixed. The first pass starts from the first available choice on both labels. This is a greedy search. Every state agreed with direct independent modular powering, and restoring both signs and rotations at the end recovered four primes out of 16 labels, agreeing with FLINT.

| Options | Larger-component bits summed over 478 states | Nonzero local offsets | CPU seconds including checks |
|---|---:|---:|---:|
| No shifts or sign changes | 38,398 | 0 | 0.0114 |
| Signed shifts \(d=-16,\ldots,15\) | 36,853 | 931 | 0.3949 |
| Signed shifts \(d=\lfloor ja/16\rfloor,\ -16\le a<16\) | 36,978 | 939 | 0.4069 |

## Why repeated shifts still require wide fractions

Use the fixed endpoint \(J=420552290\) for both sieves. Across this prefix the [LCM redundancy bound](grid_heritage_selector.md#why-the-lcm-enters-even-after-elimination) at span \((J-332192804)/2\) gives at most 4,423,101,002,332 lost bits. Subtract this from \(\sum(j+6)\) to get a lower bound \(\ell\) on the binary logarithm of the LCM. The height \(h_t\) is the base-two logarithm of the larger absolute numerator or denominator of \(R_t\) in lowest terms. None of the \(R_t\) can vanish because every \(X_t\) is a unit.

For a multiplier set of size at most K, set \(A=\lfloor\ell/K\rfloor\), \(w=\lfloor\log_2 A\rfloor+1\). Write \(B=332192819\) for shifts and \(B=1\) for plain squaring. Every multiplier has log height at most \(B-1\). A transition is exact when \(R_{t+1}=mR_t^2\) as rational numbers for an allowed multiplier m. At an exact step \(h_{t+1}\ge 2h_t-B\).

At an inexact step, clear the denominators of \(R_{t+1}-mR_t^2\) separately for each possible m. Each resulting integer is nonzero and its binary log magnitude is bounded by \(2h_t+h_{t+1}+B\). Their product is divisible by every label, even when labels share factors. Thus \(2h_t+h_{t+1}\ge A-B\).

Call a state exceptional if \(h_t<A\) and \(R_t=\pm2^a127^b\) with both exponents integral. On any w consecutive states free of exceptions, use indices 0 through \(w-1\) locally. Then
\[
                 h_0+\sum_{i=0}^{w-1} h_i \ge A-wB .
\]
A component at height A already suffices. Otherwise if the first inexact step is i, sum \(2h_s\le h_{s+1}+B\) over preceding steps to give \(h_0+\sum_{s=0}^i h_s\ge 2h_i-iB\). Adding \(h_{i+1}\) suffices. If all transitions are exact, remove all factors of two and 127 from numerator and denominator. The larger remaining component starts at least two and squares exactly. Thus \(h_i\ge2^i\), giving a sum including the extra first term of at least \(2^w>A\).

### Exceptional states

In the preceding sieve \(q=690397\) divides the surviving label at \(j=333790320\). For \(e=920528\) the replay verifies \(2^e=127^e=1\bmod q\) and \(3^{127e}=434119\bmod q\) of order three. Raising the shifted representation to e at q therefore excludes every exceptional state. The new sieve removes this witness.

For the updated sieve suppose at least one label p in the fixed prefix is prime. Count \(T=332192803\) states with \(1\le t\le T\). At p their orders \(2^{j-t}\) are distinct powers of two above one. All subset products of the corresponding \(X_t\) are distinct. Otherwise cancel common indices and raise to half the largest order appearing to get \(-1=1\bmod p\).

For an exceptional state, \(127=-2^{-j}\bmod p\) gives \(X_t=\pm2^u\bmod p\) for \(|u|\le D=(A+1)(J+1)\). With E exceptions, the subset products therefore satisfy \(2^E\le 2(2TD+1)\). This argument uses only one prime in the prefix, placed anywhere.

### Dense write cost

At most \(wE\) windows contain an exception. Each height appears with total weight at most \(w+1\) in all remaining windows. The resulting minimum bit volume is
\[
         \frac{(T-w+1-wE)(A-wB)}{w+1}.
\]

| Prefix labels | \(\ell\) | K | w | Upper bound on E | Years for writes alone |
|---:|---:|---:|---:|---:|---:|
| 7,555,680 | 2,839,318,392,757,194 | 1 | 52 | 0 | 220.43 |
| 7,555,680 | 2,839,318,392,757,194 | 192 | 44 | 0 | 1.350 |
| 7,334,068 with a prime | 2,755,905,487,020,760 | 1 | 52 | 111 | 213.95 |
| 7,334,068 with a prime | 2,755,905,487,020,760 | 192 | 44 | 103 | 1.311 |

Figures round down using 365 days and 320 billion bytes per second. Each state incurs one fresh dense write of just the larger component. The argument allows a different reduced fraction and different shift choices at each step.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_rebase.py --grid
~~~
