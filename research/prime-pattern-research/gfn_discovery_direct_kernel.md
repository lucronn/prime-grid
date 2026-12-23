# A matched full-loop test of the seven-word carry

## Protocol · December 21, 2026

Compare the [raw scaled arithmetic](gfn_discovery_direct_raw.md)
against the forwarded one-shared-source carry at both surviving
endpoints of the 5,300-key grid. Use the actual triple followed by
the actual pair in both arms, then the six fixed fields. Restore
the stored triple order when generating the direct matrices.
Keep the same tile-major transforms, constant table, 40 blocks of
1,024 lanes, reserved ten-run 142-epoch [shortened seam](gfn_aligned_octet_seam.md#matched-result)
and both multipliers. The old regular costs should be 628 and 630.
Compare complete dispatched paths including entry, idle, seed and
grid stub. Count the issued sites of divergent seed arms by union.
Fail on any unaccounted branch, PTX local memory or call, incorrect
load width, barrier, seed or physical dependency.

Use a 33-record reversible shared row, one four-word and one
two-word vector per transfer and a register for the last h.
Check both signs of both transfers, projection arithmetic,
eleven output words, at least four 32-lane tiles per ring, extreme
guard coefficients and draws, signed inverse representatives,
and cold versus ordinary continuations on the host under UBSan.
Use Random(20261221403). Compare directly with modular integer
arithmetic. Mutate both wrap signs and omit the low term.
No classification, candidate testing or holdout use.

Price the observed paths at zero and five matched middle
instructions, 115.020900 microseconds of traffic, full and .62
late screening. Include current proof, recovery, independent
verification and audit, and compute the residual allowance for
a scale bridge at the matched discovery scores. Compare each
endpoint. The fixed placement's free-carry bound and the
retimed break-even thresholds are independent controls.
An advantage here merits further checks of native lowering,
spill and register limits, stalls, exchange, conversion and
verification. PTX counts alone earn zero elapsed credit.
Use low-priority offline M4 work only.

## Extension before compiling field-specific scales

The first direct compile reproduced both controls and gave
515 regular instructions and 535.5 bootstrap at both endpoints.
The independent scale investigation suggests absorbing all eleven
input weights into the stored digits. Test the [square-root choice](gfn_discovery_direct_short.py)
with three v corrections and then zero. Use the same table, column
boundaries and entry accounting. Replace the last inverse sum's
conditional shift by the two-sided correction and charge the change
in the full inverse path. No new root products. The raw option must
pass a widened transform envelope and use separate validation at
export. Preserve ordinary controls. Compare these arithmetic arms
on the same coefficients and draws, allowing distinct signed words
and equivalent digits. Use full price with zero middle credit as
the conservative price panel. Include a deliberate loss of each
wrap sign and a missing low dot in the compiled replay. A successful
price panel alone cannot establish speed.

### Shift control before the scaled compiles

Also test replacing the last sum's two comparisons with
\(j=((x\gg29)+1)\gg1,\ z=x-jq\), using unsigned
32-bit subtraction and multiplication. The independent endpoint
check reported that this also meets the sum contract for all
121 fields. Check the zero-correction arm with each last sum,
including the actual compiled inverse path and physical input
representatives. Keep the tighter three-correction option as
a fallback. Use the same trial prices, with no additional
credit for products or shared memory.

## Complete carried loops

The [builder](gfn_discovery_direct_kernel.py) selected matching
triples, pairs and denominators by regenerating the original
[endpoint enumeration](gfn_aligned_octet_kernel.py). The sorted
prime order in the mathematical plans differed at both endpoints.
The builder maps the input weights, first matrix columns, output
rows and all modular constants into the original physical order.
The table has 142 active epochs in each row of 152 words. Its
5,632 distinct column actions and 4,096 group carries passed an
independent decode, including all eleven early seam halves.

Use the [two matrix products](gfn_discovery_direct_carry.cuh)
and the [reversible row exchange](gfn_discovery_direct_ring.cuh).
Unsigned partial sums implement reduction modulo \(2^{64}\)
before each signed interpretation. The signed post-shift low
term remains wide. Each regular warp transfers one vector of
four and one of two words in each direction, then uses one
indexed shuffle. The six other indexed shuffle sites run in
the bootstrap. All arms use one table load, 16 butterfly
shuffle sites and 43 global store sites across all branches.
The old arm has two warp barriers, the new arms one. Two
distinct named 512-thread block barriers protect the column
and seed phases. The upper payload is 12,736 bytes. The
compiled dispatch still reserves two 32 KiB unions.

Both endpoints gave identical Clang 22 sm_75 path counts.
I and F denote inverse and forward. B includes the regular
carry C as well as bootstrap, with the first warp charged
the union of its divergent sites. Idle carry and column cost
13 and 23 in every version. H sums maximum simultaneous role
loads over all epochs, including two entry paths.

| Arm | Entry | I | F | C | B | H |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Forwarded, a=1 | 326 | 881 | 899 | 628 | 665.375 | 208,661.375 |
| Forwarded, a=3 | 326 | 881 | 899 | 630 | 667.4375 | 208,917.4375 |
| Direct | 294 | 881 | 899 | 515 | 535.5 | 194,116.5 |
| Three corrections | 294 | 909 | 899 | 493 | 512.125 | 192,951.125 |
| Raw | 294 | 909 | 899 | 475 | 493 | 190,646 |
| Shift | 294 | 897 | 899 | 475 | 493 | 189,218 |

All four new rows apply to both a=1 and a=3. The raw and
three-correction versions use an extra two-sided center on
each final inverse sum. This changes the maximum in 126
additional epochs to the inverse. The [shift proof](gfn_discovery_direct_short.md#signed-ranges)
permits the cheaper rounded power-of-two quotient. The
native compiler gives different path lengths and found
spills in the forwarded control. See the [native audit](gfn_discovery_direct_native.md).

## Arithmetic and fault tests

The [UBSan host replay](gfn_discovery_direct_host.cpp)
uses 32 rows and four 32-lane tiles. The named barrier splits
initialization at the publish point. Materialize the vector
stores before replaying each lane's identical store and
read, then serve the scalar shuffle in lane order, checking
lane 31's previous value. The [fixture](gfn_discovery_direct_host.py)
uses seed 20261221403 for a=1 and 20261221405 for a=3.
It includes both guard extrema, zeros, both signs of one
and extreme midpoint draws. The direct input uses signed
images at the true inverse scale, including exact plus and
minus q at zero. The scaled fixtures synthesize the final
sum and oriented difference from the same exact coefficients.

Independently invert each stored scale. Successive exact
residue lifts in the first six fields give an integer e
with \(|e|\le B\), uniquely determined since their product
exceeds \(2B\). Verify each range and all eleven congruences.
For \(\Delta=512ac-e\), the identity
\(\Delta_i=Bt_i-(Jt)_i\) can be checked in linear time.
The first two positions determine the incoming value
\(u=-t_{n-1}\equiv-\Delta_0-B\Delta_1\bmod B^2\).
The largest possible \(|t_i|\) is bounded by
\(\max|\Delta_i|/(B-1)<B^2/2\). Choose the centered u,
require exact divisions of each \(\Delta_i+u\) by B,
replace u with the quotient and require the last result
to be the negative of the initial u. This verifies the
signed integer relation directly without using either
projection to predict the digits.

All 16 rings, **65,536 positions and 720,896 output words**
passed. Undoing the f sign changed 22 words in every ring.
Undoing the h sign changed eleven. Omitting the low dot
changed 714,275 words in total. The [independent tag test](gfn_discovery_direct_exchange.md#address-checks-and-costs)
covers all physical addresses and the separate [exit replay](gfn_discovery_direct_exit.md#physical-order-and-two-halos)
checks the tiled-to-natural boundary. These are serial
checks. Device interleaving and the complete eleven-field
physical trajectory require separate evidence.

## Cost at matched success probabilities

Use the [full arithmetic pricing](gfn_discovery_direct_price.md#retimed-paths)
with the original transfer rates, 115.020900 µs extra
traffic and 12 additional waits. At zero middle credit
and the original 18.599514 µs endpoint address debit the
internal gains for direct, three, raw and shift are
268.823772, 283.677064, 313.057045 and 331.257625 µs.
These values include the changed column peaks. Applying
a separate arithmetic or memory improvement would count
overlapping work. Before the changed standalone inverse
and checkpoint overhead the projected T4-years are

| Arm | Full fee nominal / .99 | .62 fee nominal / .99 |
| --- | ---: | ---: |
| Direct | 111,543.324 / 112,642.191 | 110,558.804 / 111,657.671 |
| Three | 111,298.739 / 112,395.135 | 110,314.220 / 111,410.616 |
| Raw | 110,814.949 / 111,906.457 | 109,830.429 / 110,921.938 |
| Shift | 110,515.246 / 111,603.727 | 109,530.726 / 110,619.207 |

Crediting the five separate middle instructions would reduce
each nominal and .99 cell by 76.190 and 76.959 years. Charge
the [shift exit inverse](gfn_discovery_direct_exit.md#standalone-price)
another 14.356536 µs per slice with zero carry credit. The
full-fee, zero-middle shift sensitivity becomes **110,522.648 /
111,611.204 T4-years**, 1.77937% / 1.78719% savings or
1.01812× / 1.01820×. This still assumes the original checkpoint,
plan setup and verification costs. The [timing stress](gfn_discovery_direct_stress.md)
reproduces the historical controlling rates and identifies
how much additional work defeats this estimate. The two
survivor endpoints test arithmetic and code generation.
They do not bound the compiled behavior across all candidates.

The [5,300-key census](gfn_aligned_octet_axes.md#screening-cost-and-census)
leaves 4,301,440 of 5,312,089 cells through 32 bits.
The [later model](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
gives a mean floor of 1,632,829.50 at 81.773 bits.
Use 1,600,003 / 1,616,167 primaries and 3,187,191 /
3,219,313 retry starts including delivery and shortfall
debits. Charges include both screens, setup, retries,
protected recovery, terminal work, proof, 164 independent
confirmations and audit. The conditional scores are
50.008836681% / 50.008872369%. No new labels or timing
credit. The [current projection](gfn_skip_weave.md#campaign-sensitivity)
stays at 112,524.879600 / 113,642.206628 T4-years.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_host.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_kernel.py
~~~

The final M4 UBSan run used 5.08 CPU / 5.95 elapsed
seconds, peak RSS 91,881,472 bytes. The final PTX run
used 10.93 / 11.82, peak 174,243,840. Including pilots,
order checks and compiler diagnostics gives 32.78 /
37.02, peak 174,833,664. The independent packed-table
and price replay used .98 / 1.24, peak 81,035,264.
No GPU, cloud or full prime test.
