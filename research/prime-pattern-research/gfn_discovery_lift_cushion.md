# A short exact tail for small-order errors in a discovery run

## Protocol · December 23, 2026

Use the current [checkpoint prices](gfn_family_intervals.md)
and [terminal powers](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
A random check across a block of squarings can have trouble
detecting errors in a small subgroup. Suppose that every sample
is a unit and every error ratio has order at most $2^{37}$.
Allow arbitrarily many such errors, including ratios whose
orders are relatively prime to each other. Try to absorb their
effect before the full sign and **every** side power by moving
a divisor Z of the discovery exponent to the reliable terminal
stage. Preserve the original W, proof conditions and separate
exact confirmation.

* Prove the claim for every true prime. Determine whether
  a unit trajectory on a composite could produce a false proof.
  Check repeated prime factors of the multiplier, zero or
  nonunit inputs, missing factors of Z and the difference
  between preserving one sign and preserving all side powers.
  Bound the necessary unit and reliability assumptions.
* Use short integer examples with $N=C^n+1$, including
  composite moduli. Enumerate bounded ratios and the subgroup
  they generate. Test prime cases where omitting just one
  factor changes a decision. Include an error outside the
  stated range and an explicit composite on which the tail
  leaves a nontrivial discrepancy. Compare two ways to recover
  the terminal values and check the order argument directly.
* Reproduce the old total steps and enclose the revised mixed
  and plain lengths on the archived 484 and 538 arithmetic
  plans. Rebuild lengths independently by shifted integers.
  Check a conservative operation and price bound covering all
  61 multipliers and 58 field choices, including three terminal
  copies. Also bound variants with up to 60-bit error orders.
  Give no throughput credit for the displaced steps. Use one
  low-priority host thread with no new candidate outcomes or
  accelerator time.

## Result

Moving a short exact power to the terminal stage protects
all original signs at a prime for any number of small-order
errors. On a composite, some errors can survive. Nevertheless
a unit trajectory with only such errors cannot satisfy every
terminal test. At 37 bits the added power costs at most
4.161343 modeled seconds per protected copy. This prices
the tail alone. It leaves the cost of a randomized check,
rejection rates, replay and dispatch to a separate comparison.

## Preserving all sides

Write $N=C^n+1$, $M=C^n$, $n=2^{21}$ and $C=dS$ as in the
[parity grid](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
For each odd prime $p\mid C$ let $w_p$ be its least power
at least $2^{37}$. This gives $q^2$ for each of the five
field primes in S. Write $W=\prod w_p$ and
$V=\prod(w_p/p)$. The original proof tests $H^W=-1$ and
$H^{W/w_p}\ne-1$ for every p with $H=3^{M/(2W)}$.

For an order cap $D=2^b$ set

$$
z_p=\max\{p^j:p^j\le D,\ j\ge0\},\qquad
Z=\prod_{p\mid C} z_p .
$$

Include two in this last product. At $b=37$ one gets
$Z=2^{37}V<2^{261}$ because each odd power crosses the
threshold strictly. The current exponent is divisible
by Z. Even at $b=60$ the multiplicity of every prime of
C in $2WZ$ is below n. Run the checked blocks to compute
$A=3^{M/(2WZ)}$ and then compute the power Z reliably
before using the original terminal tree.

For any unit sample path with correct seed, write the i-th
observed output as its intended update from the observed
input times $e_i$. Every later step squares this ratio.
The value before the exact tail is consequently
$A E$, where $E=\prod_i e_i^{2^{t_i}}$ and $t_i$ counts
remaining steps. Suppose each $e_i$ has order at most D.
The order of E can exceed D, but divides
$L=\operatorname{lcm}(1,\ldots,D)$. At a prime it also
divides M. Hence it divides $\gcd(L,M)=Z$, and the
restored value $(A E)^Z$ equals H. All signs, including
an inconclusive side at a true prime, agree with the
old run. L is used only in the proof.

### Why composites cannot give a false hit on this path

For any modulus in this family $g=L/Z$ is coprime to M.
Thus the observed value $Y=(A E)^Z$ satisfies

$$
Y^g=H^g=(3^g)^{M/(2W)}.
$$

If $Y^W=-1$, the order of Y divides $2W$. Raising to g
permutes this subgroup and fixes $-1$, so it also preserves
every side inequality. All tests would then pass for the
witness $3^g$. The [order bound](gfn_order_remainders.md#a-deterministic-order-bound)
applies to any such witness. In this case its index bound is
$V<2^{224}$, with $V^2<N$ and $V\le(2^{n v_2(C)})^2$.
Consequently N must be prime. This argument never computes
g or the order of an individual error. A search hit still
requires independent exact proof and replay.

### Ensuring unit samples

At a prime the trusted nonzero checks suffice. Over a
composite, equality of two weighted products can reduce
to zero on both sides. For example, take modulus 785,
samples $(3,5,157,1)$, width two and zero chunks. With
weights $(1,3,5)$, both products are zero while the
last sample is a unit and differs from $3^{64}$.

One way to propagate units without a separate gcd is
to test a rearranged equation. For widths $a,B,\ldots,B$
with $B\ge2$, intended chunks $c_i$, and $t$ transitions,
draw independent weights $D\le s_i<2D$. Define

$$
P=\prod_{i=1}^{t-1}X_i^{s_{i+1}},\qquad
Q=\prod_{i=1}^{t-1}X_i^{2s_{i+1}-s_i}.
$$

Check

$$
X_t^{s_t}
=X_0^{2^a s_1}\,
P^{2^B-2}\, Q \,3^{\sum_{i=1}^t s_i c_i}\pmod N .
$$

The exponents in Q are in $[1,3D)$, so the two
accumulators take at most $b+1$ and $b+2$ bits per
weight. A unit last sample forces every interior and
seed to be units by positivity. A final sign pass gives
a unit last sample and this implication propagates back
through intact comparisons to the initial seed.

On units the equation is equivalent to
$\prod_i e_i^{s_i}=1$. For any fixed error vector with a
ratio of order greater than D, fixing the other weights
leaves at most one value of its weight satisfying the
equation. This gives miss probability at most $1/D$
for that fixed vector under independent draws. A budget
over many checks requires a separate argument for the
actual retry policy, trustworthy arithmetic and blindness
of the errors to the weights. Even a harmless low-order
error can trigger a retry.

## Validation

The [integer replay](gfn_discovery_lift_cushion.py) used
$D=8$, $n=2$, bases 20, 28, 40, 56, 100, 140, 196 and
200, with each full odd prime power of the base as a
toy side. Across these moduli it found 478 ratios and
closed them under multiplication. Of 7,288 elements
6,810 had order above eight. All 136 prime cases preserved
the old result. Of 7,152 composite cases, 6,304 retained a
discrepancy after Z and every case rejected. Each terminal
tree output matched direct powers. At 785 the order-three
ratio 301 becomes 326 after the power 56 and disappears
after one further power of three. The positive equation
matched direct exponents for 1,536 unit and 512 nonunit
controls. Every nonunit case rejected the unit endpoint.

At the prime $2900^2+1=8{,}410{,}001$, take sides 29 and
25 and $Z=40$. Removing just five from Z and adjusting
the prefix accordingly allows ratio 7,606,666 of order
five to preserve the full sign while changing the
25-side from 1,105,109 to minus one. At 401 removing
a single two lets an order-eight ratio flip the full
sign. Keeping $Z=40$ at 401 still allows an order-25
ratio to spoil the side, outside the toy cap.

## Schedule and cost

Two independent length checks used outward-rounded
integer squarings and 192-bit ball logarithms. They
also checked the exponent split by exact division
modulo two small prime predecessors on each plan.

| d | Old mixed steps | New mixed steps | Old plain steps | New plain steps | Z squares | Z products | Added seconds per copy |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 484 | 328,310,587 | 328,310,403 | 4,194,303 | 4,194,266 | 221 | 106 | 2.691557 |
| 538 | 330,619,678 | 330,619,496 | 2,097,151 | 2,097,114 | 218 | 89 | 2.483549 |

To preserve the mixed schedule, left-pad the new odd
exponent with zeros to the previous bit length. Start
at one for the leading zero and update the real leading
one by the ordinary multiply-by-three rule. This keeps
all mixed steps and the phase switch in their original
positions. Only b final plain steps disappear. In the
[old span accounting](gfn_family_intervals.md#recount-of-the-existing-schedule)
the 316-full class has at least 842,413 tail steps, so
losing up to 60 leaves the full-span count intact.
The 317-full class can enter the exceptional split or
lose its last partial span. The old two-tail fee covers
both possibilities. A real warm-up, launch sequence and
restart with the changed exponent still need validation.

For each b use the five largest eligible field powers
and all 61 multipliers to bound the odd part of Z. Every
field is one modulo $2^{19}$, fixing the low 19 bits of
that odd part given d. Charge all remaining bits as ones
in the binary product count. A pilot tried $2^{22}$ and
failed the field congruence. The octet design uses
$2n/8=2^{19}$. Charge one conversion and one comparison
in addition to the squares and products at the
[existing rates](gfn_coded_rows.py). The counts shown
are the pair giving the largest price bound for each b.

| b | Squares | Products | Extra seconds per copy, rounded up | Three copies over 1,582,313 jobs, T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 37 | 260 | 215 | 4.161343 | 0.625956 |
| 40 | 269 | 221 | 4.289434 | 0.645223 |
| 48 | 292 | 237 | 4.624127 | 0.695568 |
| 58 | 318 | 256 | 5.012537 | 0.753993 |
| 60 | 477 | 412 | 7.826526 | 1.177278 |

At 37 bits, charging the same extra power for all 41
recoveries, 164 generic replays at 1.10 and 12,000
terminal retries at 1.05 lifts the three-copy increment
to at most 0.631028 T4-years. Keep the existing fixed
terminal fee. Additional setup, reliability and random
checking costs require their own measurements.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_cushion.py
~~~

The final low-priority M4 run used 0.94 CPU seconds,
1.09 elapsed seconds and 79,380,480 peak resident
bytes. Exploratory runs were additional. This is a
scalar and cost-model check only.
