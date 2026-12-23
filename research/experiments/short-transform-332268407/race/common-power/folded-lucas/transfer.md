# Reusing the Proth archive to rule out Riesel candidates

The [archive](../aggregate-collision/result.json) gives 317,147 pairs
\((j,q)\), where the prime \(2^{27}<q<2^{28}\) divides
\[
 P_j=5^{24}(6j+1)2^{332192752}+1.
\]
The [Riesel block](sieve.json) has \(R_i=(K+6i)2^{332192808}-1\),
\(K=2^{30}+1\), \(0\le i<2^{27}\). The exponents differ by 56.
Adding the two integers and dividing out a power of two gives
\[
 q\mid R_i\quad\Longleftrightarrow\quad
 2^{56}(K+6i)+5^{24}(6j+1)\equiv0\bmod q .
\]
Thus each source record gives the single residue
\[
 i\equiv -(2^{56}K+5^{24}(6j+1))(6\cdot2^{56})^{-1}\pmod q.
\]
Since \(q\) exceeds the block length, its least nonnegative representative
is the only possible hit. No large power is needed in this transfer.
For example the factor **205,662,433** at source index 43,363,973
also divides \(1073748797\cdot2^{332192808}-1\) at index 1,162.

| Step | Count |
| --- | ---: |
| In-range pairs | 229,219 |
| Distinct in-range indices | 229,006 |
| Pairs on the original Riesel survivor mask | 20,826 |
| Newly excluded Riesel indices | 20,815 |
| Riesel candidates left after the transfer | 12,061,705 |

Eleven excluded indices have two reported factors and the rest have
one. Every exclusion has a proper divisor, so the set of possible
prime discoveries is preserved. This removes **0.17227%** of the
12,082,520 previously screened Riesel positions. The archive contains
only the trial primes with hits in the selected Proth pool. The Riesel
coverage above \(2^{27}\) is partial. Even perfect overlap with this
file could remove at most 317,147 positions, so this particular reuse
strategy has a limited role in the time budget.

## Verification and replay

The [replay](transfer.py) checks both input hashes. It recomputes the
source powers, independently derives every target from \(2^{-332192808}\)
modulo \(q\), and matches the sorted list before applying the original
mask. For every retained factor it verifies the primality of \(q\) and
uses a positive modular power to confirm divisibility. The saved
[certificate file](transfer.u32le) consists of sorted pairs of unsigned
little-endian 32-bit integers, Riesel index first and prime divisor
second. Calling `transfer.apply_to_mask(raw)` on the original Riesel
bitmap checks the records and returns an updated copy.

On one low-priority Mac CPU thread, projecting the records and applying
the sieve mask took 0.48 seconds combined. Reconstructing the existing
mask, including compiling the sieve, took 3.96 seconds. The independent
checks took another 0.99 seconds. [Counts, hashes and timings](transfer.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B transfer.py
