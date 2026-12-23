# Exact prefix divisors on the physical shift-four exponent

## Protocol before the first full scan · December 21, 2026

Use the preselected [shift-four timing point](gfn_grid_t4.py)
with \(d=55,826,137,939,\ s=4,\ L=2^{23}\), the retained side
product W from the existing proof schedule and \(H=d^L/W\).
The [quotient certificate](gfn_prefix_lcm.md#one-certificate-for-the-entire-strict-chain)
predicts that no positive strict binary prefix is divisible by
the first power of any \(q\mid d\) reaching \(2^{64}\). Test this
on the **entire** exponent and find the exact maximum power of
each q among the prefix gcds. Inspect the integer exponent only.
The benchmark supplies no primality label to this comparison.

* Compute H once with GMP. Require exact division, agreement with
  the pre-existing 3,197 leading bits from directed rounding and
  two independent checks of the low residue. Scan the positive
  strict prefixes in 16-bit groups using modular remainders.
  Record the first position achieving each maximum. Verify the
  witness using a direct shift followed by integer division.
* Independently exclude the next power using zero runs in a
  different integer, the exact quotient by that power. Require
  agreement with exhaustive prefix checks on every odd H from
  3 through 16,385 at each of its odd prime divisors, and on
  planted high powers with runs crossing limb boundaries.
  Reject any disagreement or missed endpoint. Record the
  actual lcm and the upper bound on the projected index.
* Compile and run on one local low-priority CPU thread with
  temporary outputs. Avoid a decimal or binary string conversion
  of H and a separate copy for each prefix. Charge the complete
  local test. A passing result strengthens the obstruction to
  proposed order-based screens and earns no discovery-time saving.

## How the two checks work

Let \(\ell=\operatorname{bits}(H)\) and
\(e_i=\lfloor H/2^{\ell-i}\rfloor\) for \(1\le i<\ell\).
For each prime q the [streaming scan](gfn_prefix_physical.cpp)
tracks the prefix modulo R, the largest q-power below
\(2^{48}\). Appending at most 16 bits fits an unsigned
64-bit word. If the next record would require divisibility
by Q, use Q capped at R. Both divide R. At the first record
inside a block of width b the remaining suffix has at most
\(b-1\) bits. Hence the remainder at the block end modulo
Q is below \(2^{b-1}\). Otherwise skip the whole block.
Replay each possible block one bit at a time, ignoring the
final bit of H. If the residue vanishes modulo R, remove
the q-factors from the exact shifted integer. The fallback
uses R as the next threshold until the end.

For the independent upper bound set Q to q times the
proposed maximum and \(Y=H/Q\). Any hit at a cut j requires
\(0<Q(Y\bmod 2^j)<2^j\) and \(j<\operatorname{bits}(Y)\).
If bit j of Y is zero, move the cut up to the next set bit.
The remainder stays fixed and the inequality still holds.
Thus it suffices to inspect set bits followed toward the
low end by at least \(\min(64,\lfloor\log_2 Q\rfloor)\)
zeros. The quotient is odd, so those zeros cannot extend
past its unit bit. A pair of adjacent 64-bit words catches
all such starts by shifts and bitwise unions. Check every
surviving cut by exact divisibility of the corresponding
prefix of H. This also handles a run of the ambiguous
minimum length. Repeat at the original 64-bit threshold.

## Results at the timing point

The [driver](gfn_prefix_physical.py) reproduced the 198-bit
retained divisor, omitting the 11 component. The exponent
has **299,474,969 bits**. The first 3,197 bits agreed with
the independent directed calculation. Residues modulo
1,000,000,007 and 1,000,000,009 were 454,876,858 and
553,121,210, also obtained by small modular powers and
division. Every positive strict prefix was covered.

| q | Largest valuation | First prefix length | Blocks replayed | Runs at next power |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 7 | 1,781 | 2,812 | 0 |
| 13 | 9 | 184,906,256 | 25,591 | 0 |
| 17 | 6 | 103,087,292 | 16,056 | 0 |
| 101 | 3 | 1,254,802 | 8,837 | 1 |
| 271 | 3 | 1,206,098 | 933 | 0 |
| 839 | 2 | 2,585,173 | 8,722 | 0 |

The scanner replayed 62,951 of 112,303,116 blocks, skipping
99.943945% of the bitwise loops. All blocks still required
the remainder update. No physical fallback occurred.
Each peak passed the direct shift check. At \(101^4\) one
candidate zero run failed the exact divisibility test.
All six larger-threshold quotient scans had zero candidate
runs. The [all-prefix bound](gfn_prefix_lcm.md#one-certificate-for-the-entire-strict-chain)
therefore applies. The exact value is
\[
 D=\operatorname{lcm}_{i<\ell}\gcd(e_i,H)
   =71999322656780988591901014166574399853591637
\]
with 146 bits. Since each prime has exponent L in \(d^L\),
every q-power in \(W_*D\) fits with room for another W.
The common subgroup index is exactly \(m=2^{4L} W_*D\).
The odd part has 381 bits, and \(W\mid(p-1)/m\) if the
tested integer p is prime.

Conditionally on primality and the full-side event,
the same family of varied entries preserves all strict
orders and projections. Every permitted strict window
therefore admits the [digit and sign comparison](gfn_prefix_digits.md)
with the full dyadic projection. This result concerns
one exponent with a fixed literal multiplier in the updates.
The varied trajectories need not reach the required terminal
sign. Testing the terminal condition on that family is the
next mathematical check.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_physical.py --physical
~~~

Omit the flag for just the small controls. All 16,901
small integer and prime pairs and 27 planted high-power
fixtures passed. These included cuts at 63, 64, 65, 127,
128, 129, 511, 512 and 513 bits from the low end. A
separate researcher reviewed the block criterion, the
word mask and the six power bounds.

The physical run took 3.67 M4 CPU / 4.03 wall seconds
with peak RSS 330,334,208 bytes. Within it the generation
used .914 CPU seconds, the remainder scans .528 and the
two layers of quotient verification and witness checks
1.054. Two compile diagnostics and the preliminary
small run bring the total to 4.98 CPU / 5.73 wall seconds.
No GPU or cloud use. No physical primality test, candidate
elimination or timing credit. Keep the [previous prices](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
at .500088250031 modeled discovery and proof probability.
