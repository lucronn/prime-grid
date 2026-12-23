# What the Prime Grid parity equations can recover

The grid equations recovered **273 withheld answers**, including
**86 primes**, across three examples. The last example adds an equation
family based on the trace modulo three. Together the runs took 0.984 s
against 0.373 s direct in one replay. On 12,266,645 prize-size candidates
the expanded system gives eight distinct columns and rank five.
The smallest group still contains 1,225,613 candidates.
The [additional equations modulo 105](grid_sphere_oddprobe.md)
raise the rank to 35 and reduce the smallest group to 244,508.
[Replay](grid_sphere_holdout.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Initial pair of tests

For each positive odd \(a\), take \(n=2^e-a^2>536838145\). Set \(t=\pm a\)
with \(t=1\bmod4\), \(C=(t-1)/4\), \(D=e-2\) and \(m=(D-1)/2\).
The two fixed source and target exponents were 23 to 39 and 25 to 41.
The trial cutoff stayed at 193. At each target, remove square multiples,
then take independent columns in descending order of n. This selects the
withheld set using only the equations and factor screens. The largest
withheld \(|t|\) was 837 at the first target and 777 at the second.

| Target | Above the grid | Pass 193 | Further square exclusions | Other direct tests | Withheld | Primes withheld |
|---:|---:|---:|---:|---:|---:|---:|
| 39 | 370,547 | 142,882 | 109 | 142,692 | 81 | 36 |
| 41 | 741,365 | 285,945 | 239 | 285,622 | 84 | 27 |
| Total | 1,111,912 | 428,827 | 348 | 428,314 | 165 | 63 |

A mark counts \(p u^2\) with p prime and \(v_p(u)\) even. For each
square multiple, strip its largest square and check the cofactor
to remove composite marks. Every cofactor tested is strictly below
the smallest withheld number. The viewer's mapping and small-factor
code supplied 5,876 and 7,385 lookups respectively, including the
two source tables. The corrections needed another 17,359 and 38,793
primality calls above the grid. This gives 484,466 total FLINT calls
for prediction versus 428,827 direct calls after the common screen.
Even with all square corrections supplied, the equations recover at
most 165 of 428,479 remaining flags, about 0.039%.

Both predictions were finalized before checking any withheld labels.
Trial division through the square root and FLINT agreed on every one.
An enumeration of all signed t above the grid without the screen
confirmed the two prime totals of 51,838 and 98,465. The first run
took 0.533 s for prediction against 0.205 s direct. A replay took
0.513 s against 0.206 s. Both include the common screen. Prediction
includes the viewer subprocess, table generation, corrections, other
tests and elimination. Timings exclude independent trial division and
the separate prize-size count. These are small-integer timings.

## Which equations were used

Use the parity of the sum of \(\binom Ck\) over marked traces. For
the complete trace the values for \(0\le k\le D\) are one at \(0,D\)
and zero between. For the part with \(3\nmid t\) through \(k=m\)
the only one is at m. Add the 24 bits from the three rotating rows
modulo seven, using two steps of eight in e. This gives \(D+1+m+1+24\)
equations, all independent on the chosen columns for both tests.
[Trace transfer](grid_sphere_tracegroup.md) · [Filtered moments](grid_sphere_sections.md) · [Rotation](grid_record_level7_rotation.md)

For the complete trace, the transfer gives
\(1+X^D+O(X^{D+1})\) in its unit-root coordinate. To change coordinates
through this non-dyadic endpoint, choose the next power of two
\(L>D\). Here \(4L\mid2^D\), so the new coordinate modulo L is the
isometry \(-\log(1+4C)/4\), which fixes zero. Each output bit i of
an isometry is the corresponding input bit XOR a function of lower
bits, because it permutes the two children of each residue. By Lucas'
theorem the k-th binomial coefficient modulo two is the product of
bits selected by k. Substitution gives the same product plus products
indexed strictly below k. In each changed product the highest replaced
bit disappears and only lower bits can enter. No constant term occurs
for \(k>0\) since the isometry fixes zero. Triangular elimination thus
preserves both the zero prefix and the first nonzero term after it.

## Additional test with the signed rule

After the first two experiments, add the moments restricted to
\(t=-1\bmod3\) through index m. The coefficients at \(m-1,m\) are
\(\lceil m/2\rceil\bmod2,1\), with all earlier ones zero. Direct
divisor counts verified the nonzero indices 17 and 18 at \(e=39\),
19 at \(e=41\) and 20 at \(e=43\).
[Derivation](grid_sphere_traceodd.md#the-cubic-expansion)

Use source 27 for the new target 43 and the same selection rule.
Of 1,482,865 labels above the grid, 572,008 passed the screen.
The square scan excluded 442 more. The 21 additional equations
increased the rank from 87 to 108. The largest withheld \(|t|\)
was 967. Trial division and FLINT confirmed all **108** answers,
including 23 primes. An unscreened pass found 188,213 primes.
The calculation used 10,439 viewer lookups, 571,458 other direct tests
and 81,779 cofactor tests. It took 0.515 s against 0.216 s direct.

Across the three cases there were **999,772** other direct tests and
**137,931** cofactor tests. The direct procedure used **1,000,835**
primality calls after the same small-prime screen. These are counts
of calls on varying input sizes.

## What changes at prize size

For \(t=1+2^{166096393}j\), every C is a multiple of \(2^{166096391}\).
Every positive moment index used here is smaller than that power of
two, so all its column entries vanish. Both constant entries equal one
since every eligible t is coprime to three. All t share the same
column modulo 32. Within the initial equations only the row
\(2^{-m}t\bmod7\) distinguishes them. The table uses the surviving
candidates after the [Lucas sign screen](grid_sphere_orbitsigns.md).

| Rotated row | Original groups | \(t=1\bmod3\) | \(t=2\bmod3\) |
|---|---:|---:|---:|
| 0 | 2,453,899 | 1,226,523 | 1,227,376 |
| 2 | 2,453,431 | 1,225,926 | 1,227,505 |
| 5 | 2,453,001 | 1,225,613 | 1,227,388 |
| 3 and 4 together | 4,906,314 | 2,453,036 | 2,453,278 |

Rows 1 and 6 were excluded by divisibility by seven. The first three
groups each have one extra indicator. The last has only the shared
constant bits. The initial matrix has rank four. The signed rule adds
one independent indicator since both residues occur within each group.
Every positive moment index of the extra rule still vanishes on these
candidates. Even if every
outside label and square correction were known, flipping two flags
in the same group preserves all these equations. No individual flag
is determined in this linear system. Other arithmetic identities can
supply additional information. [Further residue tests](grid_sphere_tracelevels.md)

A smaller example shows that actual primes and composites can share a
column. At exponent 41, \(t=1\) gives \(2199023255551=13367\cdot164511353\).
The trace \(t=5377\) gives the prime \(2198994343423\). They differ by
\(4\cdot64\cdot3\cdot7\), preserving every tested coefficient.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_holdout.py
~~~
