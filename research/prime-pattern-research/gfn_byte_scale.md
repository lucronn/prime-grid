# Feeding signed inverse words directly into an integer matrix carry

## Protocol before the connected experiment · December 21, 2026

The [earlier byte carry](gfn_byte_quad.md) missed the 10% local
work gate even after assigning four adjacent digits to each
field owner. On the current [signed square](gfn_warp_floor.md),
try absorbing all eleven recoveries into the incoming digit
scale and the constants of the byte matrix. Also try replacing
eleven shift and multiply pairs with dot products of the upper
two bytes against two signed halfwords. Preserve both multipliers
and the guarded 54-bit rounding rule. The goal is a faster
primality test on the same screened population.

For each transform prime \(q_j\), use the smallest positive
\(b_j\) making \(b_jM_j\) a quadratic residue, \(M_j=Q/q_j\).
A preliminary field calculation gave \(1,3,1,1,3,1,11,5,1,3,5\).
Use the smaller root of \(\lambda_j^2=R/((n/8)b_jM_j)\)
in that field with \(R=2^{32}, n=2^{21}\). Test each identity
including the effect of setting every multiplier to one.
Use the unmodified octet transform and a separate physical
host check of its final inverse scale on all eleven planes.

* Require bounds throughout the old scalar strip with raw
  inverse words including ±q, positive and negative wrap,
  all signed intermediates, the guard margin .005 and the
  prior \(2^{-19}\) error and checkpoint limits. Test both
  strip endpoints and both [existing shapes](gfn_grid_t4.py).
  Include exact lift extrema, arbitrary lazy signs, carry
  residuals, a lost high byte and a wrong scale. Retain the
  existing linear forms on the reweighted cofactors. Seed
  20261221358. Check the actual 8 by 8 by 16 signed-byte
  tile permutations and the two-halfword dot, including
  the optional exact 256 coefficient adjustment.
* On rings of 32 and 256 positions check every coefficient,
  every quotient and final residue against independent
  integers and a complete modular square. Exercise a sustained
  sequence of plain and mixed multipliers, all-half data,
  random input and the negative unit. Test the signed export
  and redraw through the existing host implementations with
  changed constants. Check corrupted images and restore.
  Require a separate arithmetic review.
* Count affected work using the same 16 byte MACs per unit,
  2 units per wide multiply-add and 128 shared bytes per 64
  units as the earlier study. Include the original four
  recovery operations per field, the packing, the dummy field,
  owner transfers, and compare separate constant-loading
  scenarios on the [three-slot schedule](gfn_ring_split.md).
  Keep the 10% local gate. Estimate the complete-step impact
  and threshold at [matched odds](gfn_wave_quantile.md).
  No speed credit until full native arithmetic, occupancy,
  drift, replication and campaign tests pass.

## A different input scale removes eleven recoveries

For \(Q=\prod q_j\), let \(m_j=b_j Q/q_j\), with the b values
above, and \(m_{11}=Q\). Six fields have no solution with
\(b_j=1\). The smaller roots in field order are

~~~
213943913 304367033 429179365 323971248 80997848 568660430
319471652 72952878 208220258 164110036 217133328
~~~

Store digit x as \(\lambda_j x\bmod q_j\). The unmodified
[octet square](gfn_warp_floor.md) of an input in this form gives
\(t_j\equiv(n/8)\lambda_j^2c/R=c/m_j\bmod q_j\) for integer
convolution coefficient c. This removes a multiply, two high
products and a subtraction in each field. It permits
\(|t_j|\le q_j\), including both representatives at the endpoints.
The adjustment of the input format must also reach the output,
the signed checks and the six-field reconstruction.

### Lift and range proof

Use [the paired projections](gfn_pair_envelope.md) with
\(a m_j\) for multiplier a and radix C. The rounded integer
part is \(A_j=[a m_j/C]\). The fraction and slope are
\(F_j=[2^{54}(a m_j/C-A_j)]\) and \(P_j=[2^{54}a m_j/C^2]\).
Split each fixed-point word around the nearest multiple of
\(2^{24}\). With \(H_j=[P_j/2^{24}]\), \(J=H_{11}\), take
\[
 T=\sum_{j<11} t_j H_j,\qquad
 h=-\left\lfloor
   \lfloor(T+\lfloor J/2\rfloor)/2^{29}\rfloor
   [2^{61}/J]/2^{32}\right\rfloor .
\]
The sum of the b values is 35. Put \(W=\sum q_j+35=12740198446\)
and \(J_*=64000\cdot2^{30}\). Each rounded high word is
within one unit of its ideal value. The ratio error from the
eleven numerator words and the denominator is bounded using
\(\left|\sum t_j b_j/q_j\right|\le35\). Including truncation of
the numerator and rounding the reciprocal, the error before
the final floor is bounded by
\[
 \frac{W+2^{29}+2}{10953\cdot2^{30}}
 +\frac{35.5 J_*+W+2^{29}}{2^{62}}
 <.001658<.005.
\]
This gives \(|h|\le35\) everywhere and
\(c=\sum t_jm_j+hQ\) for \(|c|<.495Q\). At the half-modulus
cut only the range is guaranteed. For \(v=(t,h)\) and
negacyclic shift S, compute
\[
 s_i=\lfloor(v_i F+S(vP)_i+2^{38}u_i)/2^{54}\rfloor,\quad
 Z_i=v_i A+s_i,\qquad D_i=a c_i-C Z_i+(SZ)_i .
\]
The two fixed-point dots together contribute error at most
\(W/2^{54}=7.072231\cdot10^{-7}<2^{-19}\). The original
digit bound \(C+\lfloor C/2^{19}\rfloor+64002\) and the
conditional fresh-draw argument apply. The quotient can change
at a rounding tie. The signed shift still makes the output
an exact square times a modulo \(C^n+1\) on the guard.

The paired common product sum has magnitude at most
6,886,069,848,126,783,528. Use unsigned 64-bit wrap on paired
cross terms. The final signed interpretations are bounded by
the dense sums. Handle the large slope coefficient J separately.
The [connected replay](gfn_byte_scale.py) checks the split dots
against integer arithmetic, with the high slope on the first
ten words paired and the last two products explicit.

### Byte packing and output

Choose \(e_j=[256F_j/2^{54}]\) and
\(d_j=[65536F_j/2^{54}]\) clipped to signed 16 bits. Write
the four little-endian bytes of t as \(x_0,x_1,x_2,x_3\)
with only the last signed. Apply XOR 0x00808080. One
signed DP2A.hi per field can then accumulate
\[
 u'=128\sum e_j+\sum((x_2-128)e_j+x_3 d_j).
\]
Use the low 24 bits of \(s-256u'\) and the signed high byte h
as the last input word, reversing only the two bottom sign
bits in that word. A rounding error of at most 1/2 for e
and 1 for d, together with the omitted low half, costs at
most \(32768+255\cdot128+128\cdot256\) per field. Include
18 for h, three for slope rounding, draw and floor, and
\(64000\cdot.495\) for a guarded predecessor. This gives
1,111,637. Allow \(70\cdot64000\) for a completely unrestricted
predecessor dot to obtain 5,559,957, still below \(2^{23}\).
The rounding correction itself stays in 64 bits until packing.

The four byte coefficients per field are
\[
 (A_j,256A_j,65536A_j+256e_j,2^{24}A_j+256d_j).
\]
Use \((1,256,65536,A_{11})\) for the packed word. In each output
field k multiply every coefficient by \(\lambda_kR^2\) before
centering and expanding into four balanced bytes. The matrix
then gives \(\lambda_kR^2 Z_i\bmod q_k\). The old bias preload
works. Alternatively, start the dot at zero. Combine the four
preloads into their value K in base 256. Add
\(2^{30}+\operatorname{center}(K-2^{30},q_k)\) to the low
chunk. Each unadjusted chunk has magnitude at most
\(48\cdot128^2\cdot257\), so the adjusted low chunk is
positive and below \(2^{31}\). This trades nine bias registers
for twelve additions per lane.

For both versions, one signed Montgomery reduction gives
\(z_i\equiv\lambda_kRZ_i\). The replay bounds \(|z_i|\) by
612,371,468. The numerator
\[
 t_{ik}\operatorname{center}(a m_k\lambda_k R,q_k)
 +z_i\operatorname{center}(-C,q_k)+(Sz)_i
\]
has magnitude below \(Rq_k/2\) in every field. Reducing once
more returns \(\lambda_k D_i\) strictly between the two
signed endpoints. Use the same byte tile on the 32 initial
halo positions of each 16-row group, retaining the odd results.
This avoids multiplying the unsplit scalar correction by a
large constant during initialization.

## Checked results

* The [full-width host test](gfn_byte_scale_transform.py)
  matched all 23,068,672 inverse words against the exact
  negacyclic square of a signed ramp. Doubling the first root
  caused all 2,097,152 expected discrepancies. A separate
  archived-source test started with alternating representatives
  of the unit in every position, emitted three times its square
  with analytically zero quotient and squared again. All
  46,137,344 inverse words matched. One reached magnitude q.
* The [matrix and chain tests](gfn_byte_scale.py) passed
  51,200 guarded lifts, 18,432 stress rows and 96 connected
  steps with 152,064 field outputs. Both physical bases used
  negative unit, half and random starts. The 32- and 256-place
  tests squared the emitted planes independently by 80-bit
  polynomial packing and compared the full value with GMP.
  Residual peaks were 4,642,809 under stress and 177,798 on
  the trajectories. The checks distinguished lost high byte,
  missing correction, missing bias, wrong scale, stale owner
  and incorrect wrap. Separate implementations checked 144
  short steps with 27,896 congruences and another 5,632
  two-plane field comparisons.
* The [checkpoint harness](gfn_byte_scale_boundary.py)
  regenerated temporary constants from both pinned payloads.
  With P the last-six product, use \(R/(\lambda_j P/q_j)\)
  in the input recovery, \(\lambda_j(v-Ch)\) in the redraw
  table and \(1/\lambda_j\) in the export check. The existing
  operations suffice. Sanitized C++ replay matched 7,680
  redrawn digits in eleven fields, all 20 adjustment slots,
  and 88 exact wide exports. It detected and restored 264
  corruptions and rejected 236 malformed images. This tests
  the boundary separately from the repeated short powers.
  Full-width nonzero carries on a device are still untested.

## Constant loads decide the work threshold

The [sensitivity calculation](gfn_byte_scale_cost.py) uses
354 affected units on the original path, 310 plus the eleven
four-operation recoveries. The new arithmetic charges 144
tensor, 12 XOR, 48 assembly, 48 transpose, 12 predecessor,
10 dummy and 16 correction units, totaling 290. Allow 12 more
to undo the XOR for the original words at emission. The
48 by 48 byte panel needs 18 words per lane. Keeping k of
those for the 128 tiles of an interval step costs
\(2(18-k)+2k/128\) shared units per digit. Count 12 bias
and nine field-constant words per lane, each with four
distinct addresses per warp. The distinct-byte lower bound
charges 5.25 units. An optimistic vector-load model charges
six shared waves at two units each. Scalar loads charge 42.

Include an extra 1,024 startup lanes. Charge one ordinary
exit per 1,584 mixed or 1,537 plain steps at 8,323 blocks
against 8,257, reloading the entire panel. For the whole-step
sensitivity use the [8,033,501,696 count](gfn_warp_floor.md)
with the ordinary carry replaced by its live ring width for
internal steps. Treat each proxy unit as one count. Apply
the fractional changes to the original rates at the two
[matched prices](gfn_wave_quantile.md), holding all other
charges fixed. This hypothetical transfer mixes instruction
counts with throughput assumptions. No measured ratio for
it is available.

| Loads | k | Affected saving | Mixed | Plain | T4-years saved if proportional, nominal / .99 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Distinct bytes | 13 | 10.2802% | .9457% | .9457% | 1,021.79 / 1,032.12 |
| Vector | 0 | 1.0817% | .0947% | .0947% | 102.33 / 103.37 |
| Vector | 15 | 9.4941% | .8729% | .8729% | 943.11 / 952.65 |
| Vector | 16 | 10.0550% | .9248% | .9247% | 999.16 / 1,009.26 |
| Vector | 18 | 11.1766% | 1.0285% | 1.0285% | 1,111.26 / 1,122.50 |
| Scalar | 18 | 2.6979% | .2437% | .2437% | 263.32 / 265.98 |

Only counting distinct bytes understates the separate loads.
Under the vector assumption at least **16 of 18 words** must
survive across tiles. Even keeping all 18 misses the local
10% gate with folded offsets or scalar loads. The split kernel
already uses 64 registers. Long-lived panel words may interfere
with the column path across the common grid barrier. The
three-slot schedule also prevents batching arbitrary adjacent
epochs. One transpose buffer of 8,192 bytes fits alongside
8,704 bytes of slopes and 7,680 bytes of predecessor state.
Instruction scheduling, synchronization, staging, spills and
native occupancy remain open. Test register lifetimes before
a device run. Keep both campaign prices unchanged. The
[other schedule benchmark](gfn_ring_interval.md) measures a
different change.

## Reproduction

Use the project directory on the M4. Run the following line
with each of gfn_byte_scale.py, gfn_byte_scale_transform.py,
gfn_byte_scale_boundary.py and gfn_byte_scale_cost.py as
the script argument. The two earlier byte scripts also pass.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env TMPDIR=/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_byte_scale.py
~~~

Final local CPU / elapsed seconds and peak resident bytes
were 3.15 / 3.32 and 73,678,848 for the arithmetic, 2.69 /
3.19 and 159,285,248 for the full transform, 1.81 / 2.64 and
124,436,480 for the boundary, 1.74 / 1.76 and 77,643,776 for
the prices. Earlier arithmetic, cost and transform runs used
2.50, 1.83 and 2.81 CPU seconds. The earlier byte regressions
used .60 and 1.24 seconds. Independent short, full-width
and two-plane checks used .74, 4.69 and .72 CPU seconds.
No candidate primality testing or cloud allocation for the
new representation.
