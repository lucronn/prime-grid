# Five-error verification with six geometric rows and one coded row

## Claim and scope · 2026-12-21

For the [streamed GFN schedule](gfn_stream.md), take the first
six geometric checks and add one independently computed check with
positive coefficients \((1,1,2,1,4)\). At any spacing
\(B\equiv8\pmod {12}\), passing all seven checks guarantees the
correct unit endpoint under either of these per-interval budgets.

* At most five broken transition equations and one arbitrary bad row.
* At most five faults in total among transition equations and rows.

The proof works in any abelian group, including groups with even
order. The ring argument below requires an invertible base, a trusted
starting point, identical immutable samples, trusted exponent bits,
schedule, comparison and commit logic. Each damaged check can report
either result. Count a defect by the number of equations and rows
it can corrupt. A common interior sample change can break two
transition equations. The theorem allows errors that heal by the
endpoint. It gives no bound on physical fault rates.

At \(B=2372\) the preliminary estimate is **99,470.29 seconds**
of verification per full upper-end power, down 25.42% from the
nine-row, 3,276-step estimate. Both the check design and spacing
change in that comparison. These are operation prices applied to
a proposed schedule. The two extra accumulator buffers, memory
traffic, complete GPU execution and fault isolation need testing.

## Exact rows

Let \(T=n+1\ge2\) be the transition count, \(b_1=a\) with
\(1\le a\le B\), and \(b_j=B\) thereafter. An intact transition
computes \(X_j=X_{j-1}^{2^{b_j}}3^{c_j}\) modulo the candidate,
where the integer \(c_j\) encodes the scheduled bits of that step.
For each \(k\), define

\[
 J_k=\prod_{i=1}^{n}X_i^{2^{k(n-i)}},\quad
 E_k=\sum_{j=1}^T c_j 2^{k(T-j)},\quad h_k=a+kn .
\]

Initialize \(J_k=X_1\), then update \(J_k\gets J_k^{2^k}X_i\)
for each subsequent interior point. The first five rows
\(k=0,\ldots,4\) use the [direct comparison](mersenne_direct_checks.md)

\[
 X_T=J_k^{2^B-2^k} X_0^{2^{h_k}}3^{E_k}.
\]

Row 5 uses the ordinary comparison

\[
 J_5^{32}X_T=J_5^{2^B}X_0^{2^{h_5}}3^{E_5}.
\]

The seventh row recomputes five **fresh** accumulators \(K_k\)
and corrections \(C_k\) from the immutable stream, with the same
mathematical values as \(J_k,E_k\) for \(0\le k\le4\). Give this
row its own mutable state and arithmetic. Reusing a damaged
accumulator from another row would allow one fault to affect two
checks. Define

\[
 \begin{aligned}
 P&=K_0 K_1 K_2^2 K_3 K_4^4,\\
 H&=C_0+C_1+2C_2+C_3+4C_4,\\
 L&=2^a(1+2^n+2^{2n+1}+2^{3n}+2^{4n+2}).
 \end{aligned}
\]

Require

\[
 X_T^9 K_0 K_1^2 K_2^8 K_3^8 K_4^{64}
       =P^{2^B} X_0^L 3^H.
\]

Use all seven comparisons and a separate zero-endpoint rejection.
For a prime candidate every nonzero endpoint is a unit. For a
positive certificate ending at \(-1\), propagate the unit property
backward along the exact shared boundaries. With a unit endpoint,
at least one intact direct row forces every interior sample and seed
to be a unit because every exponent on its right is positive. This
holds for \(f>0\) since then at most four rows can be faulty. For
\(f=0\) the exact transitions give the same implication directly.
This step also works for a composite modulus coprime to three.

## Proof in the group of units

For broken transitions write \(x_i\) for the ratio of observed to
intended output from the observed preceding state. Use additive
notation for the group of these ratios. Let \(t_i=T-j_i\) for a
broken transition at position \(j_i\), \(u_i=2^{t_i}\), and

\[
 A_k=\sum_{i=1}^{f}u_i^k x_i,\qquad
 G=A_0+A_1+2A_2+A_3+4A_4 .
\]

Expanding each equality shows that its left-to-right ratio is
\(A_k\) or \(G\) in this notation. In particular \(A_B\) is the
actual endpoint divided by the correct endpoint from the same
seed. No division is needed in the implementation. Each intact
passing row gives a zero. We prove \(A_B=0\).

The polynomial \(\prod_i(z-u_i)=z^f-\sum_{j=1}^f d_j z^{f-j}\)
gives the integral recurrence

\[
 A_{s+f}=d_1 A_{s+f-1}+\cdots+d_f A_s,\qquad s\ge0.
\]

Any run of \(f\) zeros forces all later terms to vanish. Distinct
transition indices give distinct powers of two. At most one
\(u_i\) is odd, so \(2^{j-1}\mid d_j\), and \(|d_f|\) is a
power of two. We use these divisibilities without dividing group
elements by an even integer.

### One damaged row, up to five broken transitions

For \(f<5\) pad the polynomial to degree five with additional
distinct powers of two and zero error terms. If the coded row is
bad, the first five geometric rows are intact. A single geometric
hole at 0 or 5 also leaves five consecutive intact rows. With a
hole at 1 or 3 the coded equality recovers the missing zero.

* Hole 2 gives \(2A_2=0\). Every coefficient multiplying this
  term in the recurrence from index 6 onward is even. All other
  initial terms are zero, so every term from 6 onward is zero.
* Hole 4 gives \(4A_4=0\) and \(0=A_5=d_1 A_4\). If one root
  equals 1, \(d_1\) is odd and Bézout gives \(A_4=0\). Otherwise
  all roots are even and \(4\mid d_j\) for \(j\ge2\). Thus
  \(A_6,A_7,\ldots\) vanish in either case.

This covers \(f=4,5\) in the combined budget too. The remaining
cases use the actual order \(f\) of the recurrence.

### Three broken transitions and up to two damaged rows

Losing the coded row leaves at least five of six geometric checks,
including three consecutive ones. Otherwise allow exactly two
geometric holes by treating extra intact rows as erased. The six
pairs below exhaust the placements with no three consecutive
intact indices. Write \(x,y\) for the values in the two holes in
ascending order.

* **0,3.** Here \(y=d_3x\), \(d_1y=d_2y=0\). From index 3
  onward only multiples of 3 can be nonzero.
* **1,4.** Here \(d_2x=0\), \(y=d_3x\), \(d_1y=0\), hence
  \(d_2y=0\). Only indices congruent to 1 modulo 3 can be
  nonzero. The chosen spacing is 2 modulo 3.
* **1,3.** We have \(y=d_2x,\ x+y=0,\ 0=A_5=d_2y\).
  Thus \(d_2x=0\) and both holes vanish.
* **2,3.** Now \(y=d_1x\), and \(A_4=A_5=0\) imply
  \((d_1^2+d_2)x=(d_1d_2+d_3)x=0\). Every term belongs to the
  cyclic subgroup generated by \(x\). Expanding the recurrence
  twice therefore gives \(A_{s+4}=d_1d_3 A_s\). Since
  \(4\mid B\) and \(A_0=0\), the endpoint is correct.
* **2,4.** We have \(d_1x=0,\ y=d_2x,\ 0=A_5=d_3x\).
  The coded row gives \((1+2d_2)2x=0\). The odd coefficient
  is coprime to \(|d_3|\), a power of two annihilating \(x\).
  Hence \(2x=0\) and \(y=0\) since \(d_2\) is even. Rows 3
  through 5 now vanish.
* **2,5.** The code gives \(2x=0\). Then \(y=d_3x=0\)
  since \(d_3\) is even. Again rows 3 through 5 vanish.

### Two broken transitions and up to three damaged rows

If the code is lost, four intact geometric rows contain an
adjacent pair. Otherwise take any three intact geometric rows.
The following triples exhaust the cases without adjacent indices.

* **0,2,4 or 0,2,5.** Since \(A_0=A_2=0\), the order-two
  recurrence on the even subsequence with roots \(u_1^2,u_2^2\)
  forces \(A_B=0\).
* **0,3,5.** We have \((d_1^2+d_2)A_1=A_3=0\),
  \(A_4=d_2d_1 A_1\), \(0=A_5=d_1 A_4\). Combining these
  equations gives \(d_2^2 A_1=0\), whence \(A_6=d_2 A_4=0\).
* **1,3,5.** Write \(u,v\) for the roots, \(x=A_0\). Then
  \(A_2=d_2x,\ A_4=d_2^2x,\ d_1d_2x=0\). The code gives
  \((1+2d_2+4d_2^2)x=0\), so \(x\) is a multiple of \(d_2x\)
  and \(d_1x=(u+v)x=0\). Consequently \(d_2x=-uvx=u^2x\).
  Multiplying the coded equation by \(2d_2-1\) gives
  \(((2u^2)^3-1)x=0\). For \(u=2^t\), the order \(m\) of
  \(x\) divides \(2^{3(2t+1)}-1\). If \(m>1\), it is odd and
  the order of 2 modulo \(m\) is odd. Yet \(u+v=0\bmod m\)
  puts \(-1=u/v\) in that odd-order subgroup, a contradiction.
  Thus \(x=0\).

With one broken transition and up to four damaged rows, at least
one intact geometric check gives \(u^k x=0\) with \(k<B\), so
\(u^B x=0\). With no broken transitions the claim is immediate.

## Counterexamples and spacing restrictions

A list of distances \(t\) and additive errors \(x\) in
\(\mathbb Z/m\mathbb Z\) specifies a trajectory for any
\(T>\max t\). Apply the errors at positions \(T-t_i\). Each
nonzero row must be masked for an undetected error.

**Six consecutive geometric rows fail for every B.** In order 3
take \(t=(0,1)\), \(x=(1,(-1)^B)\). Exactly three of any six
consecutive indices have \(A_k\ne0\) and \(A_B=2\). Three lost
rows and two transition errors fit the combined budget. In order
7, using distances 0, 1, 2 and coefficients \(2^{-Bt_i}\) modulo
7 isolates indices congruent to B modulo 3. This costs three
transitions and two lost rows. Both examples also rule out the
five-row prefix under this budget.

**Seven geometric indices 0 through 6 fail with one lost
row and five transition errors.** The following examples have
exactly one nonzero term among those seven, of value 1. They
also show why each central position 2, 3 and 4 needs protection.

| m | Distances t | Errors x | Hole | \(A_{2372}\) | \(A_{3276}\) |
|---:|---|---|---:|---:|---:|
| 59 | 0,1,2,15,23 | 10,20,58,41,48 | 2 | 56 | 18 |
| 47 | 0,2,4,7,20 | 13,42,22,26,38 | 3 | 1 | 7 |
| 59 | 0,1,2,37,45 | 43,5,30,21,19 | 4 | 27 | 46 |

**The spacing condition is sharp for this code when \(T\ge11\).**
Each witness below has \(G=0\). Its displayed period repeats
from index 0. For indices 0 through 5, the first witness needs
three damaged comparisons and each remaining witness needs two.
The first two require \(4\mid B\). The last two require
\(B\equiv2\pmod3\). Together these give \(B\equiv8\pmod{12}\).
In particular, retaining the old spacing of 3,276 would fail.

| Wrong B | m | Distances t | Errors x | Period of \(A_k\) |
|---|---:|---|---|---|
| Odd | 5 | 1,3 | 1,4 | 0,4,0,1 |
| 2 modulo 4 | 5 | 0,2,3 | 1,2,2 | 0,0,1,3 |
| 0 modulo 3 | 13 | 2,6,10 | 1,1,1 | 3,0,0,10,0,0 |
| 1 modulo 3 | 27 | 1,3,5 | 1,4,22 | 0,9,0,0,18,0 |

Use the following pure Python check for either table. Equality of
the first \(f\) terms after a proposed period proves repetition by
the monic recurrence.

~~~python
def witness(m, t, x):
    def row(k):
        return sum(v * pow(2, k * j, m) for j, v in zip(t, x, strict=True)) % m

    a = [row(k) for k in range(7)]
    code = (a[0] + a[1] + 2*a[2] + a[3] + 4*a[4]) % m
    return a, code, row(2372), row(3276)


assert witness(47, (0,2,4,7,20), (13,42,22,26,38)) == ([0,0,0,1,0,0,0], 1, 1, 7)
assert witness(13, (2,6,10), (1,1,1)) == ([3,0,0,10,0,0,3], 0, 0, 3)
~~~

## Preliminary cost and checks

Use [the six existing row prices](gfn_checks.py) with five direct
rows, including the spare product. Add the following operations
for the independent coded row, with S denoting an ordinary square
and P a general product.

* Building the five \(K_k\) costs \(10(n-1)\) S and \(5(n-1)\) P.
* The left side is
  \(((K_4^8 K_2 K_3 X_T)^4 K_1)^2 X_T K_0\),
  requiring 6 S and 6 P.
* Form \(P=(K_4^2 K_2)^2 K_0 K_1 K_3\) with 2 S and 4 P.
  Merge the power of P with seed injections at shifts
  \(a+[0,n,2n+1,3n,4n+2]\). Start with the operand of
  greatest shift and square down to each insertion, including
  repeated shifts. This costs \(\max(B,a+4n+2)\) S and 5 P.
* On mixed intervals \(H<9(n+1)2^{B+4n}\). Allow
  \(B+4n+\lceil\log_2(9(n+1))\rceil\) fused correction steps
  and one product. Charge one final comparison for this row.

Use 317 intervals of \(2^{20}\) steps and one of 794,245.
The first 106 require mixed corrections. Each interval pays for
\(n+2\) widenings, eight comparisons including the zero check and
ten seconds of overhead. The [T4 operation prices](gfn_product.md)
in milliseconds are 6.885231 per S, 11.020750 per P, 0.917122 per
widening and 0.803926 per comparison. The denominator is the
[revised primary](gfn_tail.md) of 2,001,734.948 seconds.

| Spacing | Squares | Products | Widenings | Seconds | Share of primary |
|---:|---:|---:|---:|---:|---:|
| 2,372 | 11,447,428 | 1,573,456 | 141,084 | 99,470.288 | 4.9692% |
| 2,960 | 12,311,976 | 1,268,934 | 113,122 | 102,041.195 | 5.0976% |

At 2,372 the full intervals have \(n=442,a=152\), the last
\(n=334,a=1997\). The crossing in interval 106 is transition
336, comprising 1,846 mixed and 526 plain bits. Applying the
[existing check-cost envelope](gfn_guarantee.py) to the first
316 intervals and two worst-case plain tails gives 99,598.42 s.
The coded tail uses the upper bounds \(n=442,a=B\). This
estimate keeps the full 10% provision for checking and retries.

An in-memory integer enumeration at each of the two spacings
covered all cyclic orders 2 through 8, choosing one through five
distinct distances from 0 through 7 and all nonzero error values.
Of 1,999,816 cases per spacing, 1,397,844 had a wrong endpoint.
The minimum numbers of failed checks at each positive error count
were 6, 4, 3, 2, 2 among those wrong endpoints.

A Python integer check (seed 617) also compared the grouped
left and right expressions separately with the corresponding
products of five ordinary rows. It covered 120 combinations of
four spacings, six interior counts including 1, and five moduli,
with unfiltered inputs. Both sides agreed in every case. The
same run checked all seven tabulated witnesses and took 0.08
CPU seconds on one low-priority M4 thread. A separate streamed
implementation should verify the two sides using fresh
accumulators and exercise lost rows, the exact crossing, the
uneven end and the negative spacing controls. The possible time
saving concerns checking work alone.

## Joint scan protocol

Use the [joint correction](gfn_live.md) on all seven rows.
Fix B = 2,372 for this comparison. Test the six geometric
equations independently from the five fresh accumulators for
the last equation. Compare both grouped sides with the product
of five ordinary equations on rings including zero divisors,
the n = 1 shift collision, and ties at B. Check all 333,192,837
exponent steps on two small moduli via the streamed scalar
trajectory. Require agreement at every interval with separate
whole-interval exponentiation. Test the crossing and uneven
final interval with 1–5 wrong transitions, all permitted masks
of lost rows and damage to only the coded accumulator. Verify
the small spacing counterexamples. Price the result against the
same seven checks with a separate correction and the optimized
nine-check schedule. This CPU comparison gets no additional
GPU budget or discovery credit.

### Separate fixed-retry sensitivity

Retain the 10% provision in the reference. For a sensitivity only,
test reducing both full job prices by 1.9% with the same 318
intervals, quotas and total retry count in the [two-witness
study](gfn_witness_budget.md). The equal proportional adjustment
must preserve which jobs fit in every realization, including
integer rounding. Require that both classes individually keep at
least their old retry allowance in seconds after checking, and
that no retry costs more than the old upper bound. Price a full
extra ordinary product at every possible correction bit on the
base-five path. Keep all setup, screening, proof, audit and
confirmation charges. If any bound fails, discard this price.

## Joint replay results · 2026-12-21

The [streamed replay](gfn_coded_rows.py) matched separate
interval powers on both small moduli for all 318 intervals
of the 333,192,837-step schedule. The final residues were
764,453,115 and 358,850,229. At interval 106 the mixed
portion ends 1,846 bits into transition 336. At both that
interval and the short final interval, 416 fault-mask
comparisons passed. Damaging only the extra accumulator
gave mask 64 on each modulus. All 540 grouped-expression
checks passed. The four spacing witnesses left only
8 modulo 12. Independent review reproduced the recurrence
argument and the operation price.

At spacing 2,372 the schedule uses 10,150,518 squares,
1,573,456 products, 141,084 widenings and 2,544 comparisons.
Including 3,180 seconds for interval overhead, this costs
**90,540.76 projected T4 seconds** or 4.523% of primary work.

| Comparison for the same exponent | Check seconds | Reduction with seven joint rows |
| --- | ---: | ---: |
| Original nine, separate corrections | 133,372.05 | 32.114% |
| Nine, joint corrections and two spacings | 110,263.01 | 17.887% |
| Seven, separate corrections | 99,470.29 | 8.977% |

These are alternative comparisons for the same checking work.
The replay uses full-length exponent data with small residues.
The [full-width T4 trial](gfn_live.md) used nine checks.
The seven-check schedule still needs a full-width measurement
including its five independent accumulators.

### Price sensitivity with fixed retries

For base three and base five, apply the uniform bounds for
106 mixed intervals, 210 plain intervals and two possibly
short plain tails. Charge one extra generic multiplication
per possible correction bit for five. The largest checking
charge in a retry drops from 1,146.68 to 619.20 seconds.
Setup and primary work in a retry retain their prior prices.

| Base | Old check bound (s) | New check bound (s) | Old retry reserve (s) | Reserve after 1.9% cut (s) |
| --- | ---: | ---: | ---: | ---: |
| 3 | 133,569.91 | 90,668.90 | 66,603.58 | 67,580.46 |
| 5 | 181,565.39 | 119,873.88 | 27,011.88 | 45,022.86 |

For a job priced at \(P\), the new reserve is its old
reserve plus the reduction in checking cost minus \(0.019P\).
The smaller of the two break-even reductions is 1.94427%.
The base-three margin above the previous reserve is only
976.88 seconds per job. Extra accumulated costs above that
margin would invalidate the fixed-reserve comparison for
that class at the proposed discount.

For the [two-witness plans](gfn_witness_budget.md), multiplying
both prices and the corresponding job budget by 0.981 preserves
every integer allocation. The old retry count remains covered
because the per-job reserves increase, and an unfilled funded
slot still releases more than the minimum reserve. Only the GFN
job budget receives the reduction. The prices include screening,
proof and independent verification at the earlier rates.

| Plan | Reference T4-years | Conditional T4-years | Saved | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 134,637.07 | 132,184.68 | 1.8215% | 1.01855× |
| GFN only, two execution debits | 134,722.32 | 132,216.42 | 1.8600% | 1.01895× |
| GFN only, one execution debit | 133,921.81 | 131,430.83 | 1.8600% | 1.01895× |

The mixed plan funds 1,838,566 GFN slots and 35,840 Mersenne
tests. Its modeled success floor is 0.500087571737. The
single-debit variant assumes a shared risk budget across
both witnesses and all recoveries. Actual incident rates,
deep survivor counts, conditional prime rates and sustained
GPU throughput remain open. Retain the reference prices
until the timing and reliability assumptions are tested.

The complete offline run used 10.31 CPU seconds and 10.58
wall seconds with 498,204,672 bytes peak RSS on the M4.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_coded_rows.py
~~~
