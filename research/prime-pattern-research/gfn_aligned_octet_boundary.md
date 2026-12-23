# Checkpoint conversion for five variable fields

## Protocol before the first run · December 21, 2026

Use the low and high 32-bit survivors in the
[5,300-key grid](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
and the surviving cell with the largest overlap with the
[twelve ordinary replay fields](gfn_aligned_octet_price.md#certificate-and-charges).
Break ties by the first pair then the first triple in grid order.
The old two-digit export requires a square radix. Test direct
conversion to twelve unscaled residues at the actual radix.

* Predict five centered field weights and a single correction
  of magnitude at most 514 suffice. Require a signed 64-bit
  dot per output and exact equality with integer arithmetic.
  Check the staged image independently by mixed-radix lifting
  from six ordinary fields disjoint from all input fields.
  Verify the range and every input and output word. Allow both
  signed representatives within the open input intervals.
* Use 13-bit midpoint draws. Require agreement with the exact
  rational floor on both nearest integers around every midpoint
  threshold, including every positive and negative crossing at
  the two endpoint radices. Exercise a fixed-point decision
  and a split exact fallback. Require both fallback signs,
  all nine pairs of outgoing and signed incoming corrections,
  both wrap signs, the negative unit, zero, inclusive endpoints,
  and rejection of out-of-range and damaged words on each plane.
* With Random(20261222017) at each selected cell test fresh
  draws on 256-word rings. Include a random input, simultaneous
  endpoints, and near-ties. For 32-word rings connect the
  [five-field carry](gfn_aligned_octet_carry.py), refresh,
  export and restart using both multipliers. Compare each
  result with direct modular squaring. Charge the extra plan,
  validation and transfer explicitly. No timing assumption
  or gain in prime density from these arithmetic tests.

## Direct ordinary export

For \(B=512S\), \(S=\prod_{j=0}^4 q_j\), take one further
field \(r=q_5\) from the six fixed fields. A signed word
\(-q_j<w_j<q_j\) represents \(d/R^2\) modulo \(q_j\),
\(R=2^{32}\). The [carry bound](gfn_aligned_octet_carry.md#lift-and-rounding-certificate)
is \(|d|\le B\). Let \(M_j=S/q_j\) and use centered residues.
Compute the following with constants fixed for each candidate.

\[
 t_j=[w_j R^2 M_j^{-1}]_{q_j},\qquad
 k=\left[w_5R^2 S^{-1}-\sum_{j<5} t_j q_j^{-1}\right]_r.
\]

The integer \(U=\sum t_jM_j\) agrees with d modulo S. Thus
\((d-U)/S\) is an integer of magnitude below \(512+5/2\).
Its residue modulo r is exactly k, with \(r>1029\). This
proves \(d=U+kS\) and \(|k|\le514\). The input sign needs no
extra bit. Reject a larger k before the export dot.

For each of the twelve largest primes \(p<2^{30}\) with
\(2^{22}\mid p-1\), emit

\[
 d_p=\left(\sum_{j<5}t_j[M_j]_p+k[S]_p\right)\bmod p
\]

in the ordinary interval \([0,p)\). This includes \(p\mid S\)
without a division by S modulo p. The six input products for
the correction and each of the twelve six-term output dots
use signed 64-bit accumulators. With \(q_*=1226309633\) and
\(A=\lfloor q_*/2\rfloor\), the absolute sums are bounded
by \(q_* A+5A^2\) and \((5A+514)p/2\), each below \(2^{62}\).
With the five initial weight products this is 83 products
before the reductions per digit. No digit split or wrap
operation is needed at export.

For independent validation, take the first six ordinary fields
disjoint from all eleven inputs. At most five can overlap.
Rebuild the centered integer by successive mixed-radix lifts.
Their product exceeds \(2B\), so a valid digit is unique.
Reject outside \([-B,B]\), recompute all twelve ordinary
residues and check all eleven input ranges and congruences.
These checks use the candidate's exact field order. The
reconstruction uses up to 180 bits in the integer oracle.
Each single changed residue fails, since even six unchanged
ordinary residues would pin the same digit. An alternative
legal signed representative keeps the same residue. A fully
consistent but wrong input needs the independent transition
checks already in the cost model.

## Exact midpoint refresh

Freeze the verified image, then draw \(u=8j+4\) for
\(0\le j<8192\). The outgoing integer
\(h=\lfloor d/B+u/65536\rfloor\) is in \(\{-1,0,1\}\).
Take \(W=2^{50}, F=512W\), and compute

\[
 V=kW+\sum_{j<5} t_j\operatorname{round}(W/q_j)+uW/128,
 \qquad E=\left\lceil\frac12\sum_{j<5}\lfloor q_j/2\rfloor\right\rceil.
\]

V differs from \(F(d/B+u/65536)\) by at most E. The absolute
sum is below \(2^{61}\), and \(E/F<2.660\cdot10^{-9}\).
Let b be the integer nearest \(V/F\). When \(|V-bF|>E\),
take \(h=\lfloor V/F\rfloor\). Otherwise set
\(m=32(k-512b)+u/4\). Then

\[
 32B(d/B+u/65536-b)=32\sum t_j M_j + mS.
\]

Here m is odd, and \(|m|<80+64E/F<81\) by
\(\sum |t_j|/q_j<5/2\). The right side cannot vanish
since S is odd. Compute its sign by splitting each of
\(M_j,S\) at bit 80. The two signed dots have magnitude
below \((160A+81)2^{80}<2^{118}\). Add the arithmetic
right shift by 80 of the low dot to the high dot. This
is the exact floor after division by \(2^{80}\), so a
negative result selects \(h=b-1\) and the other selects b.
For a frozen digit, the estimates as u varies are equally
spaced modulo F with step \(F/8192\). Since \(2E<F/8192\),
at most one draw needs the fallback. With uniform marginal
draws the expected count at physical length is at most 256.
The worst case requires testing every coordinate.

For each position i take \(v_i=h_{i-1}\) except
\(v_0=-h_{n-1}\). Add the precomputed centered adjustment
\((v_i-Bh_i)R^{-2}\) in each of the eleven input fields.
The sum fits a signed 32-bit word before a single correction.
The resulting digit \(d_i-Bh_i+v_i\) lies in \([-B,B]\),
since the interior draw keeps \(|d_i-Bh_i|<B\) and
\(|v_i|\le1\). Evaluating at B changes the value by
\(-(B^n+1)h_{n-1}\). These exact thresholds work even
though 65,536 does not divide B. The
[conditional guard calculation](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
still requires fresh draws at each frozen start.

## Arithmetic results

The [driver](gfn_aligned_octet_boundary.py) rebuilt the
4,301,440 shallow survivors and used the following zero-based
row and pair indices. The last row shares four ordinary fields,
880803841, 918552577, 985661441 and 998244353.

| Fixture | Row | Pair | Fields shared with replay |
| --- | ---: | ---: | ---: |
| Smallest surviving S | 1428 | 1890 | 0 |
| Largest surviving S | 2660 | 1809 | 0 |
| Maximum overlap | 454 | 310 | 4 |

All 65,536 directed crossing tests passed. Including the
deliberately near-tied restart fixtures, the exact branch
took the lower side 33,122 times and the upper side 33,182
times. It corrected 39,560 provisional floors. The remaining
5,088 took the fast branch. These counts reflect the adversarial
inputs. Every draw agreed with direct rational division.

The restart tests independently checked 11,712 before and
after digits, including 128,832 signed input and 140,544
ordinary output words. All nine adjustment pairs appeared
at each test point. Wrong wrap changed 16 restart values.
The twelve subsequent short-ring squares checked 4,224
carry words and agreed with direct modular powers. These
tests re-encode carry digits with independently selected
legal signs. All 492 malformed images and 12 invalid draws
were rejected, including incorrect scaling in each direction,
coherent out-of-range digits and a false six-field zero.

## Boundary cost at matched odds

At \(n=2^{21}\), the eleven-plane input is 88 MiB and the
twelve-plane export 96 MiB. A separate verification pass
reads both. Counting one full input read and output write
at staging gives 368 MiB for the two passes, before status,
scratch, transfers or publication. A separate redraw reading
the input and 4 MiB of draws and writing a new image adds
180 MiB at minimum. Recomputing the six weights avoids
keeping their full 48 MiB intermediate between stages.
The per-candidate constants fit 2 KiB in packed form,
including 72 dot coefficients, 99 field adjustments, twelve
80-bit split constants and six mixed-radix prefixes.
Generation, upload, independent reverse validation, launch
and storage costs remain open.

The [tariff](gfn_cell_budget.py) includes 318 spans per
primary and 1.05 per retry start, with 683 redraws at
23.203218 ms and 684 exports at 7.853344 ms in each span.
Applying this unchanged to the [fixed quotas](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
already charges 344.373 and 347.854 T4-years respectively.
Each additional millisecond per redraw or per export adds
the following T4-years. The last columns give the allowable
extra **export** time alone before consuming the entire
[.62 late-screen sensitivity](gfn_aligned_octet_screen.md#matched-carry-check-and-sensitivity)
margin, assuming no other surcharge.

| Density | T4-years per draw ms | T4-years per export ms | Local extra ms | Forward extra ms |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 11.08447 | 11.10070 | 6.74614 | 30.39086 |
| .99 | 11.19652 | 11.21291 | 6.71281 | 30.35742 |

Keep the 112,353.623 historical and 113,261.547 cooperative
T4-year estimates at .500088250031 modeled success, with proof
and independent replay. This check grants zero timing credit.
Next test the exact export on a full signed physical image,
validate the reverse path independently and require the
twelve-field direct checker to consume it before transfer of
any native timing. Persistent checkpoint identity and recovery
also need end-to-end checks.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_boundary.py
~~~

The final single-thread M4 run used 2.28 CPU / 2.52 wall
seconds with peak RSS 91,635,712 bytes. Including the earlier
run before adding price and scale controls, 4.56 CPU / 5.19
wall seconds, peak 91,897,856 bytes. No GPU or cloud work.
