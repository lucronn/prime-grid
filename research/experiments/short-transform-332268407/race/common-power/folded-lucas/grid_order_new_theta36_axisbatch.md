# Clipping the parity calculation to one progression

A native implementation can compute a 50-bit answer for a line near
\(2^{31}\) in **604 µs**. The common cutoff missed 186 prime labels
on that reduced benchmark. Moving the cutoff and clearing square multiples
gave an exact prime mask in **703 µs**. A direct progression sieve took
**431 µs** and individual FLINT calls took **2,840 µs**. All three exact
methods agreed at every sampled position.

The progression sieve beat corrected parity in all 15 timing cases.
An independent repeat gave the same ordering in all 15 cases and
reproduced the counts. Near \(2^{31}\) with 46,902 distinct labels,
the repeat took 421 µs for the sieve and 685 µs for corrected parity.
The native parity calculation still visits a number of rows proportional
to the square root of the largest label. At prize size the first positive
form alone requires at least \(2^{166096404}\) row visits. Its residue
table also grows with the entire stride. This rules out scaling this
implementation to the prize line.
[Native code](grid_order_new_theta36_axisbatch.cpp) ·
[Replay](grid_order_new_theta36_axisbatch.py) ·
[Parity identity](grid_order_new_theta36_axisparity.md)

## Clipped rows

Use \(n_i=A+iB\) for \(0\le i<T\), \(L=A+B(T-1)\).
For each odd \(r\) in \([1,2B)\) store r in the list indexed by
\(r^2\bmod B\). For a term \(x^2+c\) take the list at \(A-c\bmod B\).
Visit every \(x\equiv r\bmod 2B\) between
\[
 \max\{1,\lceil\sqrt{\max(0,A-c)}\rceil\}
 \quad\text{and}\quad
 \lfloor\sqrt{L-c}\rfloor .
\]
Toggle the byte at \((x^2+c-A)/B\). This lists each valid pair once.
The step \(2B\) preserves parity for odd and even B. The positive shifts
are \(4y^2\) for all positive y and \(2y^2\) for odd positive y.
The common negative shift uses odd y with \(2y^2<A\). The moving negative
shift extends to \(2y^2<L\) with the further lower bound \(x\ge 2y+1\).

For B prime there are at most two representatives per row. Across one
positive form the sum of continuous x interval lengths is
\(O(L-A+\sqrt L)\) by summing the difference of the two decreasing
quarter-ellipse profiles. Each profile differs from its integral by
at most its height. For the negative form each interval has length at
most \((L-A)/\sqrt L\) by rationalizing the difference of square roots.
The total row work including rounded ends is \(O(\sqrt L+T)\). Building
the table and reading k distinct positions gives \(O(B+\sqrt L+T+k)\)
word operations and \(O(B+T)\) working space. Composite B can have
longer residue lists. The replay accepts composite strides for the parity
product and tests their outputs against the earlier shifted-bitset code.

## Independent controls

The moving mask on odd nonsquares marks exactly \(p m^2\) with p prime
and \(v_p(m)\) even. Clearing every multiple of a prime square removes
all extra marks and every square, preserving odd primes. The control
handles 2 separately. For the tested lines with B prime and \(A=1\bmod B\),
use a small prime sieve through \(\sqrt L\). For each prime \(p\ne B\)
and divisor \(d=p^2\), the cofactor of d must equal \(d^{-1}\bmod B\).
Start at the first such cofactor with product at least A and step by B.
For the direct progression sieve use \(d=p\) and start no earlier than
\(p^2\). Both handle \(B=1\) by allowing every cofactor. Both skip
primes covered by the input wheel when all queried labels pass it.

- The common and moving outputs each passed **17,606** position checks
  against direct bit shifts, including composite strides and repeats.
- Both prime masks matched FLINT at **393,216** consecutive progression
  indices for strides 1, 2, 3, 5, 7 and 67.
- On 128 small lines of seven slots, 260 slot occurrences repeated a
  previous address. All 56 cases with at most two marks decoded correctly.
  Of 62 order-proof attempts, 43 certified a prime independently checked
  with FLINT. [Sampling and decoding](grid_order_new_theta36_axisfive.md)
- Independently reconstructing all 30,030 labels of the line
  \(A=2147482182,\ B=1627\) from primality and prime-times-square
  enumeration gave **1,380 primes and 384 extra marks**. Directly
  enumerating the omitted strip gave nine flips and two missed primes,
  \(2177697199=65799^2-2\cdot32801^2\) and
  \(2176916239=65817^2-2\cdot32825^2\). Both satisfy \(A\le 2y^2<n\).
  These small lines have much wider relative slopes than the proposed
  prize draw. Their missed-prime fractions apply to these fixtures only.

## Timings

Median CPU microseconds across five shuffled orders on one low-priority
Apple M4 thread. \(T=17\#=510510\), \(A=1+B\lfloor 2^a/B\rfloor\).
The 612-byte matrix and CRT sampler produced 128, 8,192 or 65,536
occurrences. Each repeated address keeps the XOR of all its distinct
50-bit slot tags. Each method receives the same sorted unique indices
and combined tags. Checks expand all occurrences and verify the answer
again. Timings include the mask construction when used, the bit reads
and the weighted XOR. Address generation, tags, duplicate grouping,
decoding and final proof are excluded everywhere. FLINT uses its native
word primality function inside a compiled loop.

| a | B | Distinct | Common | Moving | Corrected | Prime sieve | FLINT |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 26 | 1 | 128 | 219 | 220 | 233 | 199 | 5 |
| 26 | 1 | 7,814 | 224 | 225 | 238 | 217 | 304 |
| 26 | 1 | 46,902 | 308 | 319 | 332 | 297 | 1,939 |
| 26 | 809 | 128 | 258 | 281 | 310 | 253 | 6 |
| 26 | 809 | 7,814 | 283 | 319 | 340 | 256 | 358 |
| 26 | 809 | 46,902 | 368 | 394 | 420 | 332 | 2,160 |
| 31 | 1,627 | 128 | 441 | 506 | 583 | 338 | 8 |
| 31 | 1,627 | 7,814 | 432 | 458 | 540 | 352 | 460 |
| 31 | 1,627 | 46,902 | 604 | 623 | 703 | 431 | 2,840 |
| 35 | 4,099 | 128 | 2,091 | 2,130 | 2,547 | 721 | 17 |
| 35 | 4,099 | 7,814 | 2,037 | 2,100 | 2,534 | 695 | 807 |
| 35 | 4,099 | 46,902 | 2,359 | 2,428 | 2,710 | 778 | 4,813 |
| 39 | 10,331 | 128 | 8,433 | 8,364 | 9,881 | 2,051 | 20 |
| 39 | 10,331 | 7,814 | 8,433 | 8,461 | 9,828 | 2,065 | 888 |
| 39 | 10,331 | 46,902 | 8,474 | 8,533 | 9,863 | 2,144 | 5,227 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisbatch.py
~~~
