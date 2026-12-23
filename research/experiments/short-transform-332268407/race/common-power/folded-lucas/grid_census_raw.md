# Do the early Pell residues identify a winner?

The 64 traces give a single 3,212-bit modulus. Its small divisors
eliminate **zero** prize-size Mersenne candidates. Two batches of 192
exponents give the same 133 quadratic signs as the entire archive. One
batch contains a known Mersenne prime and the other consists of recorded
composites. The full residues distinguish the batches.

[Offline calculation](grid_census_raw.py) · [Original sequence](grid_census_stream.md) · [Archive and cost model](grid_census.md)

## What the divisibility test can see

Write \(M_p=2^p-1\), \(\alpha=2+\sqrt3\), \(T_n=\alpha^n+\alpha^{-n}\).
Let \(d_n\) be the odd part of \(T_n\) and \(D=\mathrm{lcm}(d_1,\ldots,d_{64})\).
There are 133 distinct primes q in D. Only 7, 13 and 103 occur squared.
The replay checks primality and reconstructs every odd part and the LCM.

All these primes are 1 modulo 3. Indeed \(T_n\equiv 2(-1)^n\bmod3\).
For any odd prime q dividing the trace, \(\alpha^{2n}=-1\bmod q\)
in the field containing the square root. Its order is divisible by
four and divides \(q-(3/q)\) by Frobenius. Thus \((3/q)=(-1/q)\)
and quadratic reciprocity gives \((q/3)=1\).

For each q, remove all prime factors at most 2,267 from \(q-1\) with
multiplicity, leaving e. If \(q\mid M_p\) for a prime \(p\ge100000\),
the order of 2 is p, so \(p\mid e\) and \(2^e=1\bmod q\). Only
\(q=17927599,\ e=229841\) passed both the size and power checks.
This e is prime and the factor occurs at positions 20 and 60.
This proves the exclusion for all qualifying exponents independently
of the archive.

A single measurement at position 19 already distinguishes every
individual exponent in the archive. Here \(d_{19}=18405321661\)
is prime and 2 has order \(d_{19}-1\). The replay checks each prime
divisor of that period. The period exceeds the entire exponent range,
so a lookup table can memorize training results.

## Matching every multiplicative binary character

On the units modulo D every multiplicative map into \(\{1,-1\}\)
is a product of the 133 local Legendre symbols. This follows by
the Chinese remainder theorem and cyclicity for odd prime powers.
For prime exponents greater than three, the signs modulo 7 and 13
agree, as can be checked on the four unit classes modulo 12.

The target is the signature of the actual product of 2,329,806 candidates
modulo D. In increasing prime order, with the low bit first and minus
encoded as 1, its value is 0x1d5c575b0f8b1eb3b618725096d6956174.

* Append a parity bit to each signature. The first 160 archived negative
  controls span the signature of the prime at exponent 136,279,841
  using 57 columns. Put 28 on the prime side and 29 on the other side.
* Add common endpoints 100,000,223 and 400,000,283. For the first,
  \(2^{100000223}=1\bmod 200000447\). The other negative labels use
  [verified type-1 archive records](grid_census_stream.md#what-information-is-lost).
* Choose one member from each of 161 additional control pairs for
  both sides. Switching the member adds a binary difference. Their
  rank is 132, attaining the maximum allowed by the 7 and 13 relation.
  Solve for the switches yielding the target.

Direct modular powers in Python checked all 133 symbols on both
products and verified distinct labels and equal endpoints. The two
products modulo \(d_{19}\) were 227,909,212 and 8,581,627,623.
The cubic markers differed at 85 of 133 positions. The collision
rules out a universal decision from the binary characters plus
batch size and endpoints. The examples include historical exponents
below the prize threshold. The archive's own outcome remains open.

## Ranking historical discoveries

Use ten earlier winners with \(10^5\le p<10^7\) as references.
Each later winner competes against surviving prime exponents in
its million-wide interval with the same residue modulo 24. The
[matching procedure](grid_select_conditional.md#populations-and-fixed-score)
checks divisors below \(40p+1\). There are 87,464 evaluation exponents
in 14 disjoint groups. The last two groups are sensitivity checks.

Rank by ascending sum of Hamming distances to the ten references,
breaking ties by smaller exponent. Compare the bits of \(M_p\bmod D\),
the 64 trace signs, the 133 local Legendre signs and the 133 cubic
markers \(M_p^{(q-1)/3}\bmod q\). A cubic position contributes one
for any unequal values. Quadratic reciprocity flips some whole sign
columns, preserving all distances.

| Winner | Group size | Raw | Trace | Local | Cubic | Best with hindsight |
|---:|---:|---:|---:|---:|---:|---:|
| 13,466,917 | 6,814 | 344 | 3,370 | 989 | 5,085 | 9 |
| 20,996,011 | 6,820 | 3,199 | 3,895 | 4,996 | 830 | 185 |
| 24,036,583 | 6,753 | 6,416 | 3,214 | 6,201 | 1,993 | 43 |
| 25,964,951 | 5,727 | 1,817 | 1,465 | 5,377 | 955 | 88 |
| 30,402,457 | 6,524 | 2,746 | 4,418 | 3,519 | 2,901 | 239 |
| 32,582,657 | 6,242 | 1,997 | 341 | 3,229 | 2,477 | 18 |
| 37,156,667 | 5,630 | 4,856 | 645 | 3,773 | 5,504 | 81 |
| 42,643,801 | 6,523 | 2,062 | 3,161 | 1,862 | 1,917 | 57 |
| 43,112,609 | 6,202 | 2,690 | 2,635 | 2,322 | 3,133 | 32 |
| 57,885,161 | 6,105 | 3,459 | 2,158 | 1,106 | 3,168 | 130 |
| 74,207,281 | 6,362 | 4,015 | 568 | 4,704 | 226 | 5 |
| 77,232,917 | 5,909 | 3,361 | 3,107 | 2,580 | 2,171 | 94 |
| 82,589,933 | 6,012 | 704 | 5,753 | 3,356 | 3,359 | 117 |
| 136,279,841 | 5,841 | 1,120 | 917 | 2,699 | 4,329 | 32 |

The four fixed rankings put **1, 2, 0 and 1** of 12 primary winners
in their top tenths. Uniform ranking would average about 1.2 per rule.
Both later winners missed all four cutoffs. The best fixed rank was
226. An independent implementation reproduced the rankings.

The last column tunes a different nondecreasing function of the four
distances to each known answer. Any earlier exponent at least as close
in all four coordinates must precede the winner. The bound is attained
by tying every point inside the box bounded above by the winner's four
distances, charging one outside and breaking ties by exponent.
This calculation requires the answer in advance.

## Offline replay

Run in this directory with the archived data, a C compiler, GMP and cached packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_raw.py
~~~
