# A shared Lucas–Lehmer checkpoint for 39,197 Mersenne candidates

I computed one 63,752,369-byte integer from seed 4 and used it to read four exact 64-bit words of the step-28 residue for each of the **39,197 archived exponents**. The shared calculation, conversion and reads took 0.68–1.21 CPU seconds in two runs after loading the exponents. Both runs produced the same digest. All candidates have the same **154,455,772 consecutive bits** at this stage. The recurrence itself explains that overlap.

[Replay](principal_trace_fold.py) · [Archived inventory](../../broad-screen/refresh-8m/result.json) · [Randomized-seed analysis](principal_trace_windows.md)

## How to read the checkpoint

Let \(C_0=4,\ C_{j+1}=C_j^2-2\) over the integers. The complete Lucas–Lehmer state for \(M_p=2^p-1\) equals \(C_j\bmod M_p\). At step 28 the integer \(C=C_{28}\) has 510,018,945 bits. The December 16 archive has prime exponents from 332,237,359 through 999,999,751. For 38,136 of them C exceeds the modulus, and for 1,061 the whole state is C.

Write \(A=C\bmod 2^p,\ H=\lfloor C/2^p\rfloor\). Then the exact state is \(A+H\). Indeed \(H<2^{177781586}\) at every exponent. Bit 177,781,586 of C, with bit zero least significant, is zero. Even an incoming carry stops there. The next 64 bits include another zero, so the sum is strictly below \(M_p\). Consequently every bit at positions 177,781,587 through 332,237,358 comes from the same part of C. No per-candidate addition is needed in that interval.

For a lower 64-bit window sum the appropriate words of C at offsets i and \(i+p\), plus the carry from lower positions. To determine that carry, inspect the preceding pair of words. If their sum is above \(2^{64}-1\) the carry is one, and below it the carry is zero. Equality propagates the earlier carry, so continue towards position zero. The replay handles partial words and a constructed 192-bit carry chain. Every sampled archive position required at most one lookback.

## Results

The words start at 0, 101,010,101, 255,009,441 and \(p-64\). Direct FLINT integer division verified all four at each of these three exponents.

| Exponent | Low | Second | Shared middle | High |
|---:|---|---|---|---|
| 332,237,359 | 356c36d41f489c45 | 56dda209d857dd33 | aa4fc7aea28a0a1f | b7555408f8b9fe12 |
| 332,268,407 | 9b065a0036f924b5 | fc18725820641196 | aa4fc7aea28a0a1f | f5fcab737e0245cb |
| 337,223,773 | e9ce5ea33b8d76de | af402ecbd26c0332 | aa4fc7aea28a0a1f | fac1f00aed556f7d |

The low and high windows each produced 38,137 distinct values. The SHA-256 of the sorted tuples packed as a little-endian 32-bit exponent and four 64-bit words is 95256c54000eaf2ed11fe62d8348d3681dc8ea608bcfebfb8153a28a4441d192. A separate reduced control made 23,117 comparisons against modular iteration from seed 4.

In the first run the shared trace took 0.924 CPU seconds, conversion took 0.138, and the 156,788 word reads including the digest took 0.153. Three direct remainder controls added 1.794 CPU seconds. These are local single-threaded timings. The compact state supports on-demand reads. Continuing a conventional Lucas–Lehmer run needs the full residue for each exponent.

## Limit on the saving

Even free initialization through step 28 removes at most **0.00000843%** of the Lucas–Lehmer steps on this list. If C has L bits, then after d further iterations the bit length is between \(2^d(L-1)+1\) and \(2^d L\). This follows by squaring an integer strictly between the bounding powers of two and subtracting two. A single dense unreduced state exceeds 16 decimal GB at step 36 and 16 GiB at step 37, before any workspace. This approach saves a few early steps and provides no full primality verdict.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_fold.py
~~~
