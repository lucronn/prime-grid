# An even correction at the existing scale

## Protocol · December 21, 2026

The [successor-bit study](gfn_carry_route.md) suggests
a second way to eliminate the first parity exchange.
Keep the current scale S and include a factor two in
every first-group basis element. The recovered k is
then even at every coordinate. No successor address
or extra parity load should be needed. Pay for halving
the inverse constants at root setup and doubling the
conversion weights. Test against the [direct signed
step](gfn_skip_direct.md) on the same inputs and table.

* Prove that the current scale, start, carry, both
  exchanges, output parity, export and ordinary checkpoint
  meaning work together. Keep the complete base strip,
  signed quarter bounds and .995Q guard. Test a first
  projection shifted by 32, the original lift with just
  the present diagonal, an 18-bit short coefficient,
  final shift by 55 and identical midpoint draws. Require
  signed intermediate bounds, the original input and
  output field ranges, and final error below the existing
  guard tolerance \(2^{-19}\). Challenge retention of
  the original 19-bit short word on the enlarged range.
  Test the possible change of representatives explicitly.
* Use Random(20261221259), both guard endpoints and
  neighbors, positive and negative centered aliases,
  multipliers one and three and the two extreme draws.
  Check eight successive stages under one table for
  lengths 8, 32 and 128. Include zero, the scaled seed,
  a wrap and a dense signed row. Compare to exact integer
  division and ordinary modular powering on all rows
  and to the existing S conversion on the length-32
  trajectories. Develop on the two strip endpoints,
  then confirm on both timing bases. Count stale basis,
  parity, wrap and rounding controls. Reject a change
  that fails on composites or nonunits.
* If the arithmetic passes, generate the revised direct
  carry with the actual first-group roots, both physical
  radices and both multipliers. Check source identities,
  the five-word exchange including bootstrap and the
  ordinary exit. Compare a sample of its compiled host
  bodies to an independent exact integer oracle. Include
  damaged word bounds. Require a net reduction of at
  least 16 MiB logical shared traffic per internal step
  and no extra multiplication or parity-address work
  in the loop. Check placement and price separately.
  Retain the original candidate supply, scores, cost
  and independent proof path. A source count alone
  earns zero time credit.
* Only tiny one-thread, priority-19 local M4 runs.
  No accelerator, cloud or physical candidate powers.

### Physical address test after the arithmetic replay

The small arithmetic passed, including unchanged representatives
on the length-32 panel. Now test physical indices using a
sparse signed square with nonzero low, high, half, row, tile
and orientation boundaries. Compute arbitrary requested
inverse coordinates from the polynomial by evaluation in
each field and the wrapped recurrence, independently of
the staged carry. Test 32 positions across each of sixteen
regions including the wrap. Demand .995Q on every coefficient,
exact divisibility of every proposed lift and a distance
from each tested midpoint above the new error including
the predecessor tail. Compare every emitted field and
parity in the unweighted and weighted templates. Check
the compiled physical root banks, wrong original scales,
and signed damaged words using Clang UBSan. This is a
sampled physical-length control. Keep full integration
and device timing separate.

### Extension to the packed control

The first host replay obtained each inverse weight from
its generated bank when constructing the test input. A
wrong bank constant could then cancel. Test all sixteen
root pairs in every field against independently formed
products from the original odd bases, including both
fourth-root signs and a stale factor of two. Compile
the actual five-word save and load and check all 16
warp rows with both tile orientations, including the
two-input start. Use paired unweighted calls for exit
and direct weighted calls for internal steps. Repeat on
the [packed columns](gfn_skip_bank.md) as well as direct
for both timing inputs.

Before spending on larger builds, replay the existing
successful-poll path and all placement types for both
controls. Bracket two, four, six and eight saved visits
per carry warp, holding the startup charge fixed. Test
whether the benefit appears in the busiest pairs when
both column prices fall by 10%, 15% or 20%. Keep the
middle fixed. These are sensitivities, with no assigned
native saving.

## Result

The [integer model](gfn_carry_even.py) and [generated
host code](gfn_carry_even_host.py) passed both timing
shifts, including the packed layout. Keeping S removes
**16,783,360 logical shared bytes per internal step**
at the existing diagonal addresses. At equal issue prices
all 352 placement peaks are set by the column roles.
The benefit in elapsed time is open.

### Even basis

In the [scaled invariant](gfn_skip_scale_split.md#scaled-invariant)
take \(H=C-X,\ X^n=-1,\ C=B^4,\ n=2^{21}\), and
\(Q=ST,\ S_j=S/q_j,\ T_j=T/q_j\) on the respective
sides of the six-five split. Store a digit vector
evaluating to Sz modulo \(C^n+1\). Let c be the signed
negacyclic square before the multiplier a, either 1 or 3.
Use the following inverse words and expansion.

\[
 u_j=(2S_j)^{-1}H^{-1}c\bmod q_j,\qquad
 k=2\sum_{j<6} S_j u_j,\qquad d=(c-Hk)/S .
\]

Two is invertible in every field. As before, H is a
unit on the first six fields and S is invertible at
the target modulus. Reduction in each of the six fields
proves divisibility by S. Now k is even, so \(d_i\)
has the parity of \(c_i\), zero at odd i and the XOR of
the two square diagonals at even i. A second correction
\(e=ad-Hh\) gives \(e(C)=aSz^2\) modulo the target and
\(e_i\bmod 2=(c_i+(Xh)_i)\bmod 2\). Both wrap signs
disappear modulo two. No inverse of z is used.

Keep the two-digit start at 3S, S import and inverse-S
export, [checkpoint identity](gfn_skip_signal_scale.md#frozen-prefix)
and conventional proof and independent replay. The
program and generated constants need their own pins
and restarts. Equal values need not imply identical
representatives near a rounding threshold. A change
of aliases by \(\Delta k=St\) gives \(\Delta d=-Ht\),
so the exact continuous inverse shifts by \(-at\).
Away from rounding uncertainty the two h values differ
by this integer vector and e agrees exactly.

The [physical factors](gfn_skip_divide8_native.md#physical-factors)
change only in the six first-group last roots. Halve
their scales in the fields, including the ordinary exit.
With \(R=2^{32}\) the other five words still represent
\(Rc/(ST_j)\). Double the six weights in each row
of the first [rectangular conversion](gfn_skip_scale_split.md#two-rectangular-residue-conversions),
centering anew. Its five values p pass through the
first exchange. The same signed predecessor with a
negative wrap then produces \(v_j=d/T_j\bmod q_j\).
The final h exchange and emission coefficients are
the original ones.

### Why the short word loses one bit

Put \(x=k/S,\ y=\sum v_j/q_j,\ \lambda=d/T-y\).
The three-quarter word bounds give \(|x|\le9,\ |y|\le3.75\).
In the identity
\[
 \lambda=-y-Cx/T+c/Q+(Xx)/T
\]
the integer on the left has parity given by the current
diagonal XOR the five v parities. Use the old reciprocal
dots with weights \([2^{60}/q_j]\), nearest integers.
Floor the first dot by shifting 32 and the second by 33
to get \(x_{27},y_{27}\). This incorporates the factor
of two with the same number of products. Set
\[
 l=\left\lfloor\frac{-x_{27}[2^{22}C/T]-2^{22}y_{27}}{2^{49}}\right\rfloor .
\]
Choose l or l+1 by the known parity. Use
\[
 m=\lfloor y_{27}/512\rfloor+2^{18}\lambda,\qquad
 h=\left\lfloor\frac{m[2^{37}aT/C]+2^{39}U}{2^{55}}\right\rfloor
\]
with \(U=4j+2\) for \(0\le j<16384\).

At the upper strip endpoint take every first word at
\(\lfloor3q_j/4\rfloor\), and use the centered residue
of \((C-1)k\bmod S\) for c at a site with the same
predecessor k. Then \(d/T=-4298.642675\ldots\).
The old 19-bit scaling floors to −2,253,726,771,
outside a signed word even allowing the projection
error. This is a guarded lift example. The example
does not establish reachability in a candidate power.

For bounds \(e_x,e_y\) on the unscaled projections
use the original absolute reciprocal errors, doubling
the first group's contribution before adding \(2^{-27}\)
to both. The [rational replay](gfn_carry_even.py)
gives \(e_x<9.567\cdot10^{-9}, e_y<8.475\cdot10^{-9}\).
The error in locating the parity lift, apart from c/Q,
is bounded by
\[
 e_y+C_{\max} e_x/T+(9+e_x)2^{-23}+9/T
 <5.651\cdot10^{-6}.
\]
Adding .995 leaves the total strictly below one. This
proves the choice between the two integers. Set
\(b=.995+9(C_{\max}+1)/T,\ f=e_y+2^{-18}\).
Then \(|\lambda|\le4303\) and the error in the final
floor argument relative to \(aH^{-1}d+U/65536\)
is at most
\[
 3Tf/C_{\min}+(b+f)2^{-38}+
 3bT/[C_{\min}(C_{\min}-1)] <4.907\cdot10^{-8}.
\]
The last term bounds the entire omitted predecessor
series. Thus \(|h|\le28\). The error fits the
[original guard](gfn_skip_slope.md#interior-thresholds-and-retries)
and lies below half a bin. The emitted digit has
magnitude at most C. Retain the same clean-trajectory
argument with independent midpoint tables on starts
and retries. At ratio 5,443 the per-span limits remain
\(2.368\cdot10^{-12}\) by positive parts and
\(1.797\cdot10^{-11}\) by Bernstein.

The strict absolute ceilings for \(x_{27},y_{27},m\)
are 1,207,959,554, 503,316,482 and 1,127,124,221.
The five first projections p and the v words have
caps 933,434,177 and 655,046,118 using the actual
centered rows. All v meet the three-quarter bound.
The last row's absolute mass is at most 4,015,132,935,
below R, so the final signed reduction stays strictly
inside each field modulus in magnitude. The program
checks the signed 64-bit numerators. Dot intermediates
use unsigned wrap. For damaged signed words, the two
scalar estimates fit even using the full signed range
for their narrowed inputs. The other wide signed sum
forming v has one signed 32-bit product and two terms
of magnitude at most \(2^{31}\). Damaged arithmetic
still requires the protected restart path.

### Arithmetic and physical replay

Across four radices 384 connected steps passed, including
guard panels in 22,016 total rows and 242,176 field
checks. Wrong first cofactor, predecessor parity and
final shift caused 10,948, 5,750 and 8,421 mismatches.
Flipping the parity broke all 22,016 lifts. Stale wrap
signs broke 208 first divisibilities and 182 final
comparisons. The length-32 comparison found no different
output representatives among 4,096 connected digits.

Recounting the [shared-table ambiguity](gfn_carry_rectangle.md#verification-and-cost)
at the enlarged error leaves 48/48 confirmation pairs
and 22/24 development pairs within the two per-state
limits. At shift four and length 128, two near-midpoints
exclude positions 40 and 41 from that particular bound.
The threshold count matters even when the tested
representatives coincide.

The physical fixture squares 80 nonzero signed digits
at the full index spacing into 1,094 nonzero coefficients.
Initially the oracle added the terminal inverse at the
wrap. Its final-coordinate assertion caught the sign.
The recurrence starts with the negative terminal value
because \(C g_0+g_{n-1}=c_0\). For each shift use 512
indices and both multipliers. All exact divisions and
the required \(10^{-7}\) clearance from a tie passed.
The [C++ test](gfn_carry_even_host.cpp) checks all
176 front and back root pairs per build against products
from the literal odd bases and field lists. Every one
of the 96 original first-group denominator controls
fails. Both fourth-root signs agree. It builds and
calls the five-word save and load routines across
16 rows of 128 tiles with bootstrap markers.

Per build the weighted direct and paired unweighted
outputs passed 22,528 residue checks, 2,048 parity
checks and 2,048 damaged rows under Clang UBSan.
Weighted aliases changed k/S by a nonzero even integer
on 164 and 192 of the 1,024 probes for shifts one and
four respectively. Packed and direct repeated the same
fixtures. These checks sample the carry entry and exit.
The full joined transform, device compilation, checkpoint
faults and timing need separate trials.

### Price and next test

The internal storage removes one 32-bit entry in each
of 528 shared slots, falling from 13,584 to 11,472
bytes. The column union remains 32 KiB. The ordinary
exit removes 1,024 bytes of shared storage per block.
The internal square removes two 4-byte accesses per
coordinate and two writes and a read at each of 512
bootstrap rows. This is \(4(2n+3\cdot512)=16,783,360\)
bytes. There is no new diagonal address. The initial
six-way parity XOR and the predecessor XOR disappear.
The reciprocal and basis constants are generated
ahead of the loop. Charge the changed table setup at
each applicable start and retry in a hardware trial.

The [direct](gfn_skip_direct_critical.md) and
[packed](gfn_skip_bank_critical.md) controls have
143,396,040 and 135,885,544 warp visits per step.
Removing two through eight visits per regular carry
warp in steps of two, with setup fixed, saves
\(65,536\delta\) visits. At the original prices this
shortens the direct path by .002684–.010737% and the
packed path by .003012–.012047%. Every paired peak
is unchanged. The aggregate reductions are .091406–
.365622% and .096458–.385831%. Cutting both column
prices by 10% or 15% still leaves every paired peak
unchanged by this carry improvement. With 20% cheaper
packed columns, all 352 peaks instead include carry.
The same two through eight visits would then save
.125536–.993305% on paired peaks and .461186–1.844745%
on the independent path. Direct still gives zero
paired saving at 20%. These are assumed prices and
visit counts. Prioritize [column arithmetic](gfn_carry_center.md)
before further carry integration.

Keep the [matched budgets](gfn_skip_weave.md#campaign-sensitivity)
at 112,524.879600 / 113,642.206628 T4-years for conditional
50.008836246% / 50.008867697% discovery and proof scores,
including screening, preparation, retries, checkpoints,
proof, independent replay and audit. Credited time saving
0%, speedup 1×.

### Reproduction

Run gfn_carry_even.py and gfn_carry_even_host.py separately
with the [offline one-thread command](gfn_wave_bisect_price.md#reproduction).
Use Clang C++17 with assertions and undefined-behavior
checks as invoked by the second script. The final model
used 2.45 CPU seconds and 2.47 elapsed on M4. The improved
four-build test used 3.84 CPU, 4.73 elapsed and peak
139,198,464 bytes. The earlier arithmetic, sign failure,
direct test and two source probes used 6.49 CPU seconds.
The independent range review used .85 CPU, 1.07 elapsed
and peak 74,104,832 bytes. No GPU or cloud compute.

Source dictionary fingerprints for direct one, direct
four, packed one and packed four in that order

~~~text
7f52a9063adfc3c6ded03879b7118edc3f865ef4392c63a8472e018067707cef
9159030567407ef387b17cd3aba82f03b653528ba41018742ea46c44b259d2a1
911c9395c43f6111ec7e91bc21d46e888256bf1ce0c3fb52b8e188c9a24372b6
c32fbde3e160a6d401b9569524bc22fbbd7cedf3faf00c63e9b4cdcdf916d272
~~~
