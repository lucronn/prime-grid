# Host scaling at a signed checkpoint

## Protocol · December 21, 2026

Test [the two-group square](gfn_skip_scale_split.md) at its
boundaries. Import an ordinary signed field image by multiplying
by S. Export a scaled image by dividing it by S modulo C^n + 1.
Retain all eleven residue planes and regenerate parity. Require
an exact integer identity at restart, including the sign of the
negacyclic wrap. Stage a fresh output and use the generated
signed-digit exit on both images.

Check both physical timing bases, edge digits, signed field
representatives and arbitrary dense input in both directions.
Check short vectors against direct integer arithmetic, including
the negative unit and both signs of wrap. Challenge the result
with a damaged source, stale parity, changed scale, wrap and
interrupted conversion. Time both directions and their checks
on one low-priority CPU at full length. Count the six-plane
prefactor scan separately. No campaign timing credit.

## Exact conversion

Use the [C++17 host bridge](gfn_skip_scale_bridge.h) with the
generated signed export for the same base. A Source contains
eleven field-major planes of N words representing signed digits
divided by \(2^{64}\) in their fields, plus N parity bytes.
Use the current signed eleven-field basis on both sides. The
older basis still needs the [basis change](gfn_skip_bridge.py).

For \(C=(d\,2^s)^4,\ M=C^N+1\), S is the product of the first
six primes. [S is a unit](gfn_skip_scale_split.md#scaled-invariant)
for the physical length. The constructor checks invertibility
for the selected length. A digit is signed and may have
magnitude up to \(L=C+\lfloor C/2^{19}\rfloor+64002\). The
generated exit unpacks the last six fields to a pair in radix
\(\sqrt C\). Check every signed field representative, the
entire image of the pair, its range, and parity. Re-encode
each new digit in all fields with fresh parity. The new digit
bound is C, suitable for the existing guarded refresh.

For positive D write \((q,r)=B_D(a)\) if \(a=Dq+r\) and
\(-\lfloor D/2\rfloor\le r<\lceil D/2\rceil\). For ordinary
X and scaled Y require the exact equality

\[
 S X=Y+w(C^N+1).
\]

* **Import.** Set \(c_0=0\). In ascending order compute
  \((c_{i+1},r_i)=B_C(Sx_i+c_i)\). Then
  \(S X=\sum r_i C^i+w C^N\) for \(w=c_N\). Write
  \((t_1,t_0)=B_C(w)\) and subtract \(t_0,t_1\) from the
  first two digits. This implements the negative wrap without
  a carry cascade. The induction \(|c_i|\le2S\) follows from
  \(SL/C+2S/C+1/2<2S\). Thus \(|t_1|\le2S/C+1/2<C/2\)
  at both timing bases, and all output magnitudes are at most C.
* **Export.** Horner-scan each of the first six planes modulo
  its prime and use CRT. Combining the factor \(2^{64}\)
  with the negative modular inverse of M gives
  \(w=\operatorname{center}(-Y/M\bmod S)\). The scalar inverse
  belongs to the plan. The six scans cost \(6N\) word visits.
  Set \(c_N=w\). Descend through
  \((x_i,c_i)=B_S(Cc_{i+1}+y_i+[i=0]w)\). The residual \(c_0\)
  must vanish because it is centered and zero modulo S. Since
  \(|c_i|\le(S-1)/2\) and \(L<S\), each \(|x_i|\le C/2+1\).
* **Verify.** Read both images again and enforce the tighter
  output bound. Starting at \(h_0=w\), require exact division
  \(h_{i+1}=(y_i-Sx_i+h_i)/C\) and \(h_N=-w\). Telescoping
  proves the integer equality above. The conversion owns its
  staging vectors. A failure discards the staged output and
  leaves the frozen input available for replay. A caller still
  needs authenticated checkpoint identity, the correct scale
  flag and the original protected commit protocol.

For a scaled input call `bridge.convert({words, parity}, scale_bridge::Direction::unscale)`
on a `scale_bridge::Bridge<skip_refresh::size>` instance.
The returned result owns the word and parity vectors and the
wrap. For the opposite direction use `Direction::import`.
A round trip preserves the residue. Different signed
representatives of it can have different words.

## Host results · December 21, 2026

The [test](gfn_skip_scale_bridge.cpp) exercised 128 inputs per
direction, base and length at \(N=2,8,32\). All 1,536 direct
checks and 1,536 reverse conversions passed. The separate
first-six CRT oracle compared full integers with direct
modular multiplication or inversion. Inputs included both
signs of C and L, the half-radix ties, zero, three, the
negative unit \(C^N\), dense digits, negative field words and
both signs of w. The generated refresh and signed wide exit
passed on each short result. The wrong-scale identity failed
on the seed-three controls. The implementation rejected 72
damages across the wrap, direction, output parity, output word,
late source parity and source word. All 12 restarts gave the
same words, parity and wrap. This tests an in-memory retry.

Each full run used a permuted 4,096-digit panel with signed
field aliases at all 2,097,152 positions. Both directions
used this input directly. Verification checked every one of
23,068,672 words and 2,097,152 parities on each side. Elapsed
milliseconds on the M4, one low-priority CPU, one observation
per cell, optimized C++17 with undefined-behavior sanitizer.

| Shift | Direction | Allocate | Prefactor | Convert | Verify | Total |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 4 | import | 18.931 | 0 | 758.393 | 779.349 | 1556.673 |
| 4 | export | 12.609 | 56.953 | 731.268 | 1221.423 | 2022.253 |
| 1 | import | 21.417 | 0 | 793.199 | 840.946 | 1655.562 |
| 1 | export | 14.047 | 68.190 | 861.000 | 1186.744 | 2129.981 |

Plan construction took .007 ms at each base. The complete
driver including two compiles took 13.50 CPU seconds and
15.10 elapsed seconds, maximum RSS 218,234,880 bytes. No
device transfer, persistence or GPU execution is timed here.

At the [local price sensitivities](gfn_skip_scale_split.md),
a hypothetical 1% uniform elapsed gain leaves about 102 ms
per export for all additional work if other fees stay fixed.
The serial host conversion exceeds that budget by itself.
Check the [two geometric equations](gfn_discovery.md#two-intact-equations-or-one-good-equation)
directly on scaled checkpoints with row-specific constant
powers of S. That separate route needs validation, pricing of
the constants, tail handling and fault coverage. The bridge
can still serve conventional boundaries and independent tests.

## Reproduction

Run the [driver](gfn_skip_scale_bridge.py) from this directory
with the Homebrew GMP headers and libraries and the pinned
offline Python environment. Remove the final flag for short
checks only.

```sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B -u gfn_skip_scale_bridge.py --full
```
