# Fifteen-way terminal supply at twelve fields

## Protocol before screening · December 21, 2026

Use \(N=(2^u v^{15})^{2^k}+1\), \(1\le u<15\), \((u,15)=1\).
Test the [weighted square](gfn_discovery_odd_twist.md#exact-deterministic-lift)
with \(s=17\) at the twelve largest fields below or equal to
1,103,626,241 congruent to 1 modulo \(2^{18}\), −1 modulo 3,
and ±1 modulo 5, requiring 2 to be a fifth power when the
last sign is positive. Keep the two-sweep digit margin, the
exact parity lift, .99 of the field product and the original
100-million-digit to 333,192,839-bit strip. Check every phase
at k = 19 and 20. Bound larger exponents without granting
credit for unverified rows.

The size pilot gave a v interval of relative width .05389
at \(k=19,u=2\), and a local prime-product retention of
.651773 through 32 bits. A geometry pilot gave 2,554
and 2,680 available signatures for axes with primes up to
4,000 and a shared small part through 31. Raise the maximum
to 6,000 and freeze 2,800 keys per side. Consider every
integer x in [2,176,510, 2,234,380] coprime to three.
Allow powers of primes through 31 freely. Above 31 use a
nonempty square-free product from a single parity of the
zero-based prime index starting with two at zero. Keep
only the smallest representative of each such product.
Select the 2,800 smallest by largest prime and then value
on each side. No prime labels or sieve outcomes enter
the key choices.

Check both endpoints of \(v=xy\) and every 32-bit prime
progression position, with a separate direct replay on
the full diagonal. Require 1.62 million diagnostic jobs
under \(.90\cdot32/(80+\log_2 13)\). Price seed sharing,
the higher progression count, proof and the conditional
gcd gate before considering a deeper screen. Use under
one low-priority M4 CPU second and no device allocation.

After the shallow census, check the proposed prefix count
on the high Proth control \(25\cdot2^{78}+1\). Require all
5,600 outputs to agree with direct powers, with no exemption
for the shortest repeated primes or canonicalization of the
inverse seed. Keep this arithmetic check separate from
the progression-prime frequency estimate.

## Integer guard and supply

Let \(n=2^{k-17}\), \(b=un\), \(t=2b\bmod 15\),
\(H=29\cdot2^{17}\) and \(R=v^n2^{\lfloor b/15\rfloor}\).
The [worst row](gfn_discovery_odd_check.md#a-sharp-phase-and-a-check-on-integer-endpoints)
at half radix is
\((14+t)2^{16+\lfloor 2b/15\rfloor} v^{2n}\).
For \(\beta=1/2+(H+2)/R\), multiply this by \((2\beta)^2\).
The [driver](gfn_discovery_odd_fifteen_supply.py) checks
\[
 100(14+t)2^{16+\lfloor2b/15\rfloor-2\lfloor b/15\rfloor}
       (R+2(H+2))^2 < 99Q
\]
at adjacent endpoints with integer arithmetic. This is
monotone in v. Both sweeps have \(R\ge16(H+2)\) by the
target lower bound \(R>(N-1)^{1/(15\cdot2^{17})}/2\).
The candidate and field progressions were independently
sieved by multiplier using trial primes through 65,536.
Of 60 admissible fields the top twelve give
\(\log_2 Q=358.3844940935975\).

~~~text
862978049  914096129  925892609   938475521
957349889  958136321  969146369  1004535809
1036779521 1051721729 1052508161 1091043329
~~~

At k = 19 all eight shifts together admit **1,482,600,684,791**
raw v. At \(u=2,\ t=1\) the exact inclusive band is
[4,737,182,237,367, 4,992,459,943,469], giving 255,277,706,103.
At k = 20 the total is just **321,952**. For each of k = 21
through 28, the bit ceiling alone gives \(v<1,474\), hence
at most 11,784 raw positions across the eight shifts. Larger
k fail the bit ceiling even at base two. Even pooling all
k above 19 with free survival fails the incumbent quota.

## Complete shallow census

The two sides offered 2,986 and 3,106 signatures. Selected x
run from 2,176,510 to 2,234,333, y from 2,176,525 to 2,234,359.
Thus \(v=xy\) ranges from 4,737,228,427,750 to 4,992,302,047,547.
The largest adjusted row uses .9897495428501505 of Q.
The two disjoint prime classes above 31 recover each chosen
signature from the product, establishing uniqueness. Every
product contains at least one prime with exponent one. Its
valuation in B is 15, coprime to \(2+15v_2(v)\). The known
nonsquare witness is three since \(N\equiv5\bmod12\).

At prime \(p=1+2^{20}j\), set \(g=\gcd(15,j)\). The
[cyclic group criterion](gfn_discovery_odd_supply.md#local-factors-and-conditional-survival)
requires \(2^{(p-1)/g}=1\bmod p\). The census compares
\(4^{2^{19}}x^{15\cdot2^{19}}\) with \(-y^{-15\cdot2^{19}}\)
on compatible primes, skipping nonunits. It separately squares
the full product on all diagonal positions at all primes.

| g | Progression primes | Compatible |
| ---: | ---: | ---: |
| 1 | 148 | 148 |
| 3 | 144 | 47 |
| 5 | 60 | 15 |
| 15 | 49 | 1 |
| Total | 401 | 211 |

The exact mask retained **5,108,711 of 7,840,000** (65.1621%).
All 2,800 diagonal decisions matched, including 1,839 survivors.
The full-period independent product gave 65.1773%. The frozen
retention diagnostic gives **1,757,826.81** jobs. Its transfer
to the high band is an assumption.

At a compatible prime and prescribed compatible quadratic sign,
a uniform higher coordinate would give strike probability g/j.
Condition on all small-prime coordinates. Any two distinct
products have distinct nonempty binary signatures above 31.
Choose a column of their symmetric difference, then any column
present in the other signature. The resulting two by two
minor has determinant ±1. Thus independent higher seed
coordinates would give pairwise independent product coordinates
even for nested supports. This gives a variance argument once
the translated sign and gcd masses have been measured. No
prime-density calibration follows from the shallow cut.

## Price of the progression

At \(R_{\rm M}=2^{87}\) encode \(p^5<R_{\rm M}\) on the
forward side, cube it, then square 19 times. Encode \(2^{64}\),
square 14 times and negate to attach \(-4^{2^{19}}\) to
each possible first factor. On the inverse side use
\((R_{\rm M}+ap_{\rm test})/p\) with \(a=-R_{\rm M}/p_{\rm test}
\bmod p\), reduced canonically before the first multiplication.
Take powers 2, 3, 6, 12, 15, then 19 squares. The high
control required 17 seed reductions. Retain ordinary unscaled
seeds for later factors even when the first prime repeats.
Charge each distinct sorted prefix of length at least two
one product. This includes the final keys.

| Side | Seeds | Largest | Prefix products | Total modular products |
| --- | ---: | ---: | ---: | ---: |
| Forward | 341 | 5,021 | 4,355 | \(22(341)+15+96+4355=11968\) |
| Inverse | 310 | 4,493 | 4,448 | \(24(310)+4448=11888\) |

All 5,600 outputs matched direct powers on the Proth control,
including the signed scale on x. The **23,856** scalar products
are 55.2721% more per join than the [15,364-product path](gfn_group_seeds.md#work-and-storage),
or .64403× speed on this count. This comparison grants
free small-prime inverse setup, canonical reductions, traffic,
gate calculation, hash lookups and confirmations. The simple
prefix cache also needs storage or tiling.

At common depth the progression is 16 times as long. For
prime positions, uniform reduced residue classes modulo 15 give
g = 1, 3, 5, 15 with probabilities 3/8, 3/8, 1/8, 1/8.
Assuming a fraction \(1/g\) of each class passes the power
test gives total \(8/15\). The finite high band and composite
gate passes need their own measurements. Grant the entire
gate for free, scale the incumbent's variable fee by only
\(16(8/15)(23856/15364)=13.24988\), and keep the same
depth. This sensitivity gives 24,619.26 instead of 1,858.07
T4-years for the variable screen. Even if **all** other costs
scaled with the square, the required reductions to tie are
20.567% nominal and 20.362% at .99 density. These are model
sensitivities, with no measured throughput transfer.

## Proof and comparison

Write \(M=N-1\). For each odd prime p of v take the least
p-power \(w_p\ge2^{42}\) and set \(W=\prod w_p\).
There are at most 18 such primes since each is at least
five and \(v<5^{19}\). The [order proof](gfn_order_remainders.md#a-deterministic-order-bound)
applies with \(F\ge2^{2^{20}}\) and
\(U=\prod(w_p/p)<2^{756}\). Compute \(z=3^{M/(2W)}\).
Require \(z^W=-1\) and every \(z^{W/w_p}\ne-1\bmod N\).
An unresolved side requires another proof. Since every p
is below \(2^{13}\), \(W<2^{990}\). Direct binary evaluation
of at most 19 terminal powers uses at most 37,582 modular
operations per copy, or 112,746 for three copies. The uniform
nonsquare side-miss bound is \(18/2^{42}\). The fixed witness
and the late prime-density assumption require calibration.

At the slower [inherited step price](gfn_ring_sustained.md)
the largest candidate's main phase would cost at most 25.113
T4-days. This extrapolation omits the new transform timing.
There is no basis to lower the [funded 50% comparison](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years including full
generation, screening, transfers, retries, proof, independent
verification, recovery and audit. Credit 0%, 1×. A shallower
screen or a different generation method requires a new price
and independent survival estimates.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_odd_fifteen_supply.py
~~~

The M4 census used .40 CPU / .44 elapsed seconds. The added
high-control replay on both axes used .21 / .23 seconds.
Peak RSS 46,956,544 bytes. No GPU, cloud, full-size prime
label or target proof.
