# Five direct checks at the existing incident limits

## Protocol · December 21, 2026

At the [clipped retry cap](gfn_clipped_pool.md)
both original Poisson scenarios appear to allow one
fewer fault in the deterministic interval guarantee.
Test the combined budget \(f+e\le4\), where f
counts incorrect transitions and e damaged check
rows. Keep both incident means, both risk limits,
the independent winning proof and both execution
debits. Keep the new hard cap. Reject if any cap,
overload, discrepancy or zero-component control
fails. Preliminary spot checks at five spacings
suggest about 30,000 seconds of verification savings
per job compared with two coded rows.

* Use direct rows 0 through 4 independently, with
  even spacing B at least 30 and B modulo 3 unequal
  to 2. Count the first gap separately and allow
  arbitrary intended chunks. Prove the group, unit
  and zero-component statements including trials
  ending in a rejected composite. Challenge both
  congruence restrictions and the four-row prefix.
  Independently reproduce the proposed obstruction
  to four geometric rows spanning at most 20, at
  spacings up to 8,192.
* Use small exhaustive cyclic groups of orders
  3, 4, 5, 7, 8 and 9 on at least two supports
  per group. Count every row failure at wrong
  endpoints and require more than the remaining
  budget. Check altered trajectories and row
  erasures on a genuine small generalized Fermat
  prime. Include a composite with a zero component.
* Use the joint correction and direct cache from
  the existing stream. Compare mixed and plain
  full intervals separately. Retain the same
  two worst plain tails, one spare product,
  six comparisons, setup, widening and other
  charges. Search even spacings from 1,200 through
  3,600 satisfying the residue condition. Minimize
  the complete bound including worst retries.
  Certify the counts at the selected spacings with
  the original optimizer. Test maximum, partial and
  zero corrections and a full interval at each
  chosen spacing on two small moduli. A mutation
  of a single independent accumulator or correction
  must affect exactly its row.
* Require 1% end-to-end savings against the
  [pooled two-code plan](gfn_clipped_pool.md)
  and a saving even at 10% higher checking prices.
  Include the stress quota and compare at equal
  odds. No timing credit from scalar arithmetic
  or easier candidate distribution.

## The combined four-fault guarantee

Use the [stream definitions](gfn_stream.md), including a
trusted seed, immutable samples, intended schedule, protected
publication decision and separate nonzero guard. Each check
has its own accumulator and correction. An interval has T
transitions of widths \(a,B,\ldots,B\), words \(c_j\)
and observed states \(X_j\). For \(0\le k\le4\) check

\[
 X_T=J_k^{2^B-2^k}X_0^{2^{a+k(T-1)}}3^{C_k},\qquad
 J_k=\prod_{j=1}^{T-1}X_j^{2^{k(T-1-j)}},\quad
 C_k=\sum_{j=1}^{T}c_j2^{k(T-j)} .
\]

If at least one transition is faulty, at least two rows
are intact. At a unit terminal any one of them forces
all samples and the seed to be units. With no transition
fault this follows from the transitions themselves.
On a prime-power component a zero or unit seed gives
a zero or unit accepted endpoint. Indeed a nonunit
interior contributes zero because the exponent on
\(J_k\) exceeds the entire modulus bit length at these
spacings. A zero seed also gives zero. Thus a nonzero
accepted boundary retains at least one unit component
and clean work cannot suddenly give a zero terminal.

In additive notation on the group of units let
\(x_i\) be the ratio of the actual to the intended
output of a faulty transition given its observed input.
At distance \(t_i\) from the end put \(u_i=2^{t_i}\).
Expanding gives discrepancies \(A_k=\sum_i u_i^k x_i\)
and endpoint discrepancy \(A_B\). The monic polynomial
with roots \(u_i\) gives the order-f recurrence
\(A_{j+f}=\sum_{i=1}^f d_i A_{j+f-i}\), with integer
coefficients. A run of f zeros forces all later terms
to vanish. This also applies to nonconsecutive samples
taken on a fixed arithmetic progression, after powering
the roots and shifting the origin.

* With four broken transitions no row can be bad.
  Three broken transitions allow one bad row. Only
  a loss of row 2 can leave no run of three. Here
  \(A_0=A_1=A_3=A_4=0\) implies
  \(d_1A_2=d_2A_2=0\). Induction gives
  \(A_{2+3j}=d_3^j A_2\), zero elsewhere.
  Hence \(B\bmod3\ne2\) suffices.
* With two broken transitions at least three rows
  are intact. The sole triple with no adjacent
  pair is 0,2,4. The order-two recurrence on
  the even subsequence suffices at even B.
* One broken transition needs only one intact
  row because \(u^B x=u^{B-k}(u^k x)\).
  Zero faulty transitions give exact work.

Thus a unit endpoint is correct for \(f+e\le4\).
Apply the unit argument backward from an apparent
minus one, then correctness forward from the trusted
start. A prime candidate has only unit nonzero states.
Independent exact verification is still required.
This theorem does not give the earlier five-fault
guarantee or protect arbitrary common inputs.

## Boundary cases and four-row obstruction

In the units modulo \(1601=40^2+1\), 42 has order 5.
Take equal errors 42 at distances 0 and 2. In exponent
notation \(A_k=1+4^k\bmod5\), nonzero only on even
indices. At B = 30 masking rows 0 and 2 defeats the
four-row prefix. For B = 31 invert one error and
mask rows 1 and 3. Even all five rows can then pass
at a wrong endpoint. At B = 32 use the order-seven
element 36 modulo \(197=14^2+1\), with errors
\(36,36^2,36^4\) at distances 0,1,2. Only row 2
needs masking. Both spacing restrictions matter.

Modulo \(65=8^2+1\) multiply the first interior by
40 and continue cleanly. The five checks all pass
at 55 instead of 42. The lost component modulo 5
cannot recover, while modulo 13 the result is still
correct and nonzero. Multiplying by zero instead
makes all five equations pass with zero terminal,
which the separate guard rejects.

A second enumeration rules out every choice of
four distinct nonnegative geometric indices with
span at most 20 and largest index below
\(B\le8192\) as a universal abelian-group test
for \(T\ge7\). Subtract the least index from
all indices and B. The witnesses below have odd
group order so the shift is undone by rescaling
each error by the corresponding inverse root power.

1. For any pair \(a,a+d\), use discrepancy
   \(4^{k-a}-1\) at distances 2 and 0. For
   \(2\le d\le20\), removing all powers of 3
   from \(4^d-1\) gives a modulus where the order
   of 4 is d, checked directly. Thus every pair
   forces \(B\equiv a\bmod d\), since the other
   two rows can be masked.
2. For a triple \(a<b<c\), put
   \(y=2^{k-a},v=2^{b-a},w=2^{c-a}\). Define
   \(P_z(y)=y^z-1-(y-1)(v^z-1)/(v-1)\)
   for \(3\le z\le6\). Use the part of \(P_z(w)\)
   coprime to six as cyclic group order. Then
   \(P_z(y)\) is an error discrepancy supported
   on distances \(0,1,z\), zero on every row of
   the triple. Mask the fourth row.

Of 1,140 normalized shapes, 442 meet the pair
congruence compatibility conditions and 355 have
a spacing in range. All 11,311 surviving combinations
gave a nonzero endpoint for some triple witness.
This finite obstruction concerns the universal
proof. It does not assert that every witness group
occurs inside a specific target modulus.

## Controls and prices

The [replay](gfn_five_direct.py) checked 168,240
cyclic patterns across four spacings. At all 131,536
wrong endpoints, the number of failed checks plus
faulty transitions exceeded four. For 3,775 small
prime trajectories with admissible erasures, all
3,020 wrong endpoints were detected. Three independent
\(2^{20}\)-step scalar controls at the selected
spacings had the following terminal residues modulo
1,000,000,007 and 1,000,000,403. All 60 isolated
accumulator and correction mutations failed their
targeted comparison while the original comparisons
passed.

| Supplied after leading one | Residue 1 | Residue 2 |
| --- | ---: | ---: |
| 1,048,576 ones | 260,573,751 | 682,175,873 |
| 524,305 random bits, then zero | 787,356,355 | 664,841,019 |
| All zero | 453,369,825 | 569,411,654 |

The grid has 801 spacings per phase. For each
allowable B use the original direct optimizer
minimizing twice the extra squares plus three
times the products, breaking ties on extra
squares and then width. Charge the extra leading
correction work from the maximum chunk words.
The mixed minimum works for every plain choice
because the retry bound is the maximum of the
mixed cost and plain tail cap. Scan the plain
choices at this minimum. The tail cap permits
the largest first gap and interior count together.
Its operation price uses the larger of half a
square price and one third of a product price.
The latter dominates here, so integer thirds
of nanoseconds suffice until ceiling to microseconds.

| Phase | B | First width | Squares | Products | Widen | Compare | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 2,346 | 2,260 | 20,965 | 2,454 | 448 | 6 | 181.809483 |
| Plain | 2,052 | 4 | 15,415 | 2,643 | 513 | 6 | 145.738986 |

The cap on a plain tail is 186.352451 seconds.
Use the mixed schedule for the initial 126 full
spans even on shorter prefixes. A complete job
pays 50,971.106910 s for checks. The [same reserve
calculation](gfn_clipped_pool.md) gives 2,079,396.389365
s per job and 11,766.969913 s per extra attempt.
The original optimizer agreed on all counts at the
optima and five other spacings. An independent
implementation using a decreasing product-count
frontier reproduced both minima and the prices.

For one fault per incident the overload bound
is now \(T\lambda^5/120\) with T the total
attempt limit. For two it is \(T\lambda^3/6\).
The nominal bounds are .000041865 and .000439429,
respectively, below .0005. Under supply stress
they are .000042296 and .000443950. Three-fault
protection fails the same search-wide bound.
The existing hard retry caps, two debits, additional
lookup allowance, 78-bit screen and all proof
and replay charges stay in the comparison.

| Projected T4-years | Base price | Checks +10% |
| --- | ---: | ---: |
| 1,682,284 jobs | 114,965.71 | 115,239.51 |
| 1,699,593 jobs under supply stress | 116,119.07 | 116,395.68 |

The reduction is 1,807.36 years or **1.548%**
(1.01572×) against the pooled seven-row schedule,
5.511% against 121,671.59. The nominal score is
.5000876812263. The [first-prime-only approach](gfn_discovery.md)
has a lower estimate under its separate conditioning
assumption. These costs remain projections. Long
device runs, deep supply and physical incident rates
are open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_five_direct.py
~~~

The low-priority M4 replay used 1.13 CPU / 1.23
wall seconds, peak RSS 70,385,664 bytes. The
independent grid calculation used .309 CPU
seconds. No new device runs or target labels.
