# Fused scalar witnesses in the two generalized Fermat representations

## Protocol · December 20, 2026

Can the [direct witness](gfn_witness_choice.md) be
applied in the carry after each selected square,
keeping the existing transform count? The archived
launchers route every nonunit request to three.
Use explicit, fail-closed dispatch for 1, 3, 5 and
7. Check folded wide scaling by 1,024, ordinary
wide scaling by one and lazy reconstruction with
parity before multiplication. Test the actual split,
halo, packing and comparator expressions in disposable
host mirrors. Keep historical headers and receipts
intact. Reject an arithmetic variant after a single
exact discrepancy or unproved range.

* For odd D from 77,137,917 through 90,999,999
  derive CRT margins, signed column bounds,
  quotient, bias and output limits. Force the old
  wide bias to fail using an attainable constant
  digit vector. Change both upper bias words and
  the output correction for wide only. Test the
  partly updated high word on zero. Verify lazy
  and wide constants in one translation unit.
* At the two endpoints and an interior base-seven
  input run the archived 4,096-output GMP controls
  for every path and multiplier including signed
  edges, random lifts, wrap and block transitions.
  Verify exact dispatch of a valid and an invalid
  request and compare the generated kernel calls
  with the old launch sites. Reject a changed
  folded factor or a silent default to three.
* Use the [517-digit bridge](gfn_bridge.py) on
  both endpoint bases with widened regular bound,
  redundant equalities, carry and halo errors, parity,
  excess digits and noncanonical fields. Explicitly
  include the new limiting digits on both signs.
* Cost the alternative of generic wide multiply
  on checked correction bits only. Keep proof and
  replay reserves, supply, cost thresholds and
  conditional odds fixed. Timing credit requires
  an actual target measurement. No cloud runs.

### Additional lazy-only limit before the run

The independent arithmetic audit proposes adding
9, 11, 13 and 15 on the parity path alone. Test all
four with the same controls, and attempt to break
17 with the valid digit vector all \(-B/2\).
Use the exact six column maxima from the archived
moduli in the interval argument. Odd multipliers
beyond seven require separate wide products for
correction and replay. This test concerns range,
irrespective of the character of the multiplier.

## Arithmetic bounds

Write \(B=2^{53}D,\ L=2^{22}\). Let Q be the
product of the relevant six transform primes.
For digits bounded by K, a signed square or product
coefficient c satisfies \(|c|\le LK^2\).
Use two different representations.

| Representation | K | Quantity lifted | Maximum load relative to Q | Bound on absolute third digit |
|---|---|---|---:|---:|
| Wide | \(B+2^{25}\) | \(ac\), a through 7 | .335856 | 29,360,128 |
| Lazy square | \(B/2+2^{24}+1\) | c before a through 15 | .983814 | 15,728,640 |

For weights \(0\le t_i<q_i\), the unrounded
quotient is \(\sum t_i/q_i\in[0,6)\).
The approximation divides the top column truncated
at bit 165 by \(\lfloor Q/2^{165}\rfloor\).
Omitting lower columns below bit 133 and truncating
the numerator costs fewer than \(1+6\cdot2^{31-32}=4\)
units for wide, fewer than three for lazy. Denominator
truncation adds fewer than six numerator units.
This bounds error by \(10/1255795\) or \(9/15310\).
The load plus this error stays below half for ordinary
nearest-integer rounding, below one for nearest with
known parity. For the square, parity follows from
the two diagonal terms at even index, zero at odd
index. The lazy bound does require this input. A
general product uses the wide path.

For each column use the actual words of \(Q/q_i\),
multiply by \(q_i-1\) and sum for the upper bound.
Subtract at most six times the corresponding Q word
for the lower bound. Multiply these bounds by a on
the lazy path, add the bias word and propagate signed
carries with arithmetic shifts. The largest absolute
bounds are 1,105,352,245,412,626,432 wide and
6,858,841,580,183,224,320 lazy, both below \(2^{63}\).
The raw unsigned sums and the signed subtractions
also fit. The [driver](gfn_fused_scalar.py) checks
the final reduction bounds for each field with
two maximal low words and the largest offset high
word. The signed magnitude of a digit stays below
\(2^{80}\).

Add \((B^2+B)/2+2^eB^2\) before splitting, with
e equal to 25 wide and 24 lazy. The driver uses
the lower endpoint for \(K/B\) and upper for D.
For \(R=aL(K/B)^2+1/2+1/(2B)\), we have
\(R<2^e\) and \((R+2^e)D<2^{53}\). Thus the
biased integer is nonnegative, its prefix above
bit 158 is below D and the final quotient after
subtracting \(2^e\) has magnitude at most
\(\lfloor R\rfloor\). The next division starts
with a 26-bit word smaller than D. The reciprocal
estimate misses by less than one over the interval,
with provisional remainder below \(2D\).

For wide, the sum of the two centered digits and
one signed third digit therefore stays in range.
For lazy, recenter the first two parts before
adding the third and a unit correction. This
retains the original digit bound and parity.
The bridge comparator still has
\(2(B+2^{25})<3(B-1)\), so its incoming carry
range stays from minus two through two.

### Counterexamples and launch details

With every wide input digit B the constant
coefficient is \(-(L-2)B^2\). At five the old
biased prefix is already negative, −2,770,798
and −3,856,132 at the two D extremes. For the
wide bias, write \(P=\lfloor D^2/2\rfloor+2^{25}\).
Use \(P\bmod2^{27}\) and
\(\lfloor D^2/4\rfloor+\lfloor P/2^{27}\rfloor\)
at bits 106 and 133, since \(D^2=1\bmod8\).
Changing only P gives a third word of −16,777,216
even for zero after the new output subtraction.
Keep separate shared-header constants for lazy.
There all digits \(-B/2\) break 17 at every D,
since \(17(L-2)/4>2^{24}+1\).
Thus 15 is the largest safe odd lazy multiplier
with this division scheme.

The generated dispatchers return false on unknown
requests. Ordinary wide uses a, folded wide uses
\(1024a\) for input divided by 1,024. A generic
folded product keeps 1,024. The lazy weights undo
division by 2,048 before the scalar. A caller must
check the dispatch result, initialize the chosen
witness in every field and parity, and use that
witness in the trusted mixed stream and every
correction. The existing [short trial](gfn_product.cu)
hard-codes three in several places. A complete
device integration and timing are still open.

## Measured controls and cost

The [scratch driver](gfn_fused_scalar.py) compiled
the archived carry bodies, generated dispatch and
GMP references with the same radix declaration.
The host substitutes serial lane order and removes
the CUDA launch syntax. At D = 77,137,917, 84,000,015
and 90,999,999, all **196,704** splits and **1,179,648**
field residues matched across 48 runs. Lazy cases
included 35,672 lifts beyond half Q and 37,840
recentering corrections. All 27 unsupported dispatch
probes rejected. The bridge at both endpoints passed
1,034 converted digits, 128 comparison cases, 60
malformed controls and eight exact-limit comparisons.
The compiled host source SHA-256 was
`514ca94af941e37561426c89e770ea9d2570f76e3c4d944c38fcfd880f3e5138`.

An independent agent checked 3,560 split and
24,432 packing controls through seven, then 918
splits and 9,162 packing cases at 11, 13 and 15.
These included the final two-output block, which
the archived 4,096-output driver omits. The
agent independently recovered the limiting lazy
column bound and both counterexamples.

Using generic multiplication for every one of
[816,624 correction bits](gfn_bases.md#mixed-exponent-error-checks)
at 11.020750 ms adds at most 8,999.81 s at that
price. Added to the earlier 35,027.35 s check
schedule, this is 2.11083% of 2,085,772.633 s.
It fits the 10% allowance on that schedule before
unmeasured retries. The [newer fault schedules](gfn_stream.md)
have different operation counts. Preserve the
[pooled replay cost](gfn_witness_choice.md) and
.500087647945 conditional projection at 144,835.20
T4-years only as a sensitivity. The main reference
stays 145,261.22. No measured speedup or ranking
credit follows from the controls.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_fused_scalar.py
~~~

A full invocation and a range-only check on one
low-priority M4 thread took 4.05 CPU and 4.67 wall
seconds, peak RSS 280,100,864 bytes. No GPU or
cloud run. Next compare the small witnesses with
the agent's two signed rotations on the residual
odd-base list.
