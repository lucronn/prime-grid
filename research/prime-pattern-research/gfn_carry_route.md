# Putting the diagonal bit inside the scaled carry

## Protocol · December 21, 2026

The [two rectangular conversions](gfn_skip_scale_split.md)
keep a scaled representative Sz in the ring modulo \(C^n+1\).
They exchange five projected words and one parity word before
recovering the short quotient. Test the alternative scale 2S
on the same candidate list, phases and guarded signed arithmetic.
Absorb the next diagonal bit of the input square into the first
of six words, lift by nearest integer, and recover the output
parity from the second rectangle. Predict a five-word exchange,
at least 16 MiB fewer logical shared-memory bytes per physical
step, and no additional dot terms. Charge parity address changes
and the effect of the scale on checkpoints. Count both a simple
two-sector mapping and a one-sector alternative if available.
Do not infer a shorter critical path or a price credit without
an integrated comparison.

* Use the actual eleven fields, 14-bit interior draws, .995Q
  guard, C strip and multipliers 1 and 3. Require exact divisibility
  by 2S, the original field and output bounds except for the
  selected first input word, unique lift with the stated error,
  and the signed carry limit C. Use the [direct dots](gfn_skip_direct.md).
  Check every signed 32-bit input bound after the inverse root
  and all 64-bit numerators. Retire the route for overflow,
  a failed parity identity, or an invalid output on a guarded
  input. Require deliberate corruption of the successor bit,
  the doubled scale, and the cyclic predecessor sign to fail.
* Check both strip endpoints before the two held-out physical
  timing bases. Use deterministic Random(20261221217), the
  extreme guarded coefficients, signed field aliases,
  both signs at the wrap and draws nearest each endpoint.
  Use exact cyclic squares and verify at lengths 8, 32 and 128,
  including six-step paths under a single table. Compare each
  mathematical output with a separate ordinary modular power and
  with the [original conversion](gfn_skip_scale_split.py)
  on its own matched representative. Preserve zero and nonunits.
  Check all 2,097,152 parity addresses by a periodic argument
  with explicit wrap and seam tests. No labels, fitting,
  selection or changes to screening. One priority-19 M4 thread,
  no accelerator or cloud use.

## Result

The [integer replay](gfn_carry_route.py) passed. This removes
one of the six words in the first exchange while keeping all
eleven field transforms. The [direct layout](gfn_skip_direct.md)
would save **16,783,360 logical shared bytes** per internal
step including bootstrap. The straightforward diagonal read
costs 2 MiB of additional requested global sectors on the regular
rows before cache effects. The [placement model](gfn_skip_direct_critical.md)
has column-limited loads on all 352 supports. The price credit
is zero. The construction is most promising when a combined
change also reduces column work, or when a measured bottleneck
is the carry exchange.

### An even scale with an odd basis word

Use \(X^n=-1,\ C=B^4,\ M=C^n+1,\ H=C-X\) and
\(Q=ST\) from the [original scaled square](gfn_skip_scale_split.md#scaled-invariant).
Index the six S primes from zero. Put \(S_j=S/q_j\).
Replace S by \(D=2S\) as the scale of the stored mathematical
residue. Since M is odd and S is a unit, so is D. Choose
the six integer basis weights
\[
 A_0=S_0,\qquad A_j=2S_j\quad(1\le j\le5).
\]
For c the negacyclic square of the signed input digits,
obtain \(u_j=H^{-1}c/A_j\bmod q_j\) with the existing
terminal division and inverse weight, multiplying the old
inverse factor by \(1/2\) on the five changed S fields.
The [scaled-root bound](gfn_skip_back_map.md#address-calculation)
gives \(|u_j|\le 3q_j/4\) after a centered rounded root
product on any signed 32-bit word. At position i replace
the first word only by
\[
 b_i=c_{(i+1)\bmod n}\bmod2,\qquad
 u_{0,i}\gets u_{0,i}+q_0((u_{0,i}\mathbin{\mathrm{XOR}} b_i)
                      \mathbin{\mathrm{AND}}1).
\]
This is one possible implementation with a parity adjustment
of zero or \(+q_0\), including for negative input. The
word fits below \(2^{31}\) since \(7q_0/4<2^{31}\).
Now put \(k=\sum u_j A_j\). Modulo S it solves \(Hk=c\)
because precisely one term survives at each prime. Modulo two
only the first term survives, and \(H=X\bmod2\). The signed
wrap becomes an ordinary cyclic shift in this field. Hence
\[
 d=(c-Hk)/D\quad\hbox{is integral},\qquad
 e=ad-Hh,\quad e(C)=a(Dz)^2/D=aDz^2\bmod M.
\]
This holds for arbitrary multipliers \(a\in\{1,3\}\) and
every represented z, including zero and nonunits.

Take \(R=2^{32}\), \(T_j=T/q_j\) on the five T primes
and let \(\mathcal M\) denote the [signed reduction](gfn_skip_scale_carry.cuh).
In each of these fields use the centered constants
\[
 p_j=\mathcal M\left(\sum_i u_i [R^2 A_i/(D T_j)]_{q_j}\right),
 \quad t_j=Rc/(D T_j)\bmod q_j,\qquad
 v_j=\mathcal M(t_j+p_j[-C]_{q_j}+Xp_j).
\]
Here i runs over the six S fields and X acts on ring
positions. The first projection row changes just its
first constant, and all five T inverse constants halve
in their fields. The rectangular row lengths are unchanged.
Then \(v_j=d/T_j\bmod q_j\).

### Nearest lift, output parity and range

Let \(x=k/D=u_0/(2q_0)+\sum_{j=1}^5u_j/q_j\)
and \(y=\sum_{j\in T}v_j/q_j\). The lift is
\[
 \lambda=d/T-y=-y-(C/T)x+c/(2Q)+(Xx)/T .
\]
The last two terms have magnitude at most
\(.4975+4.625/T\). Recover λ by rounding the existing
estimate to nearest integer. In the 27-bit fixed-point
projection replace only the reciprocal for \(u_0\) by
\([2^{60}/(2q_0)]\). With signed x and y projections
denoted by \(x_{27},y_{27}\), use
\[
 \lambda=\left\lfloor
   \frac{-x_{27}[2^{22}C/T]-2^{22}y_{27}+2^{48}}{2^{49}}
 \right\rfloor .
\]
The output bit before adding the incoming h is now
\((\lambda+\sum v_j)\bmod2\), as T and every \(T_j\)
are odd. Add the incoming h bit by XOR at emission. No
parity of k needs to pass to the adjacent lane.

The [direct signed rows](gfn_skip_direct.md#selected-formula)
are needed here. A shared-pair transformation can overflow
on the larger first input. The checker bounds full direct
numerators by sums of absolute products. For a T field q,
the first sum is bounded by
\(P=(\sum_j\lfloor 3q_j/4\rfloor+q_0)\lfloor q/2\rfloor\)
over the S primes. Then
\[
 |p|\le\left\lfloor(P+Rq/2)/R\right\rfloor,\qquad
 |v|\le\left\lfloor(3q/4+|p|(\lfloor q/2\rfloor+1)+Rq/2)/R\right\rfloor .
\]
The two numerators fit signed 64 bits. The remaining
projection proof uses the [same fixed-point inequalities](gfn_skip_scale_split.md#short-projections-and-unique-lift)
with \(x_{\max}=37/8,\ y_{\max}=15/4\) and
\(d_{\max}/T=.4975+(37/8)(C_{\max}+1)/T\).

| Bound | Result |
| --- | ---: |
| First adjusted word | 1,931,345,921 |
| First and second projection dots | 5,332,261,954,285,218,946 and 4,323,455,639,145,676,800 |
| Projected p and v | 1,306,004,400 and 707,642,299 |
| x and y errors | \(8.988\cdot10^{-9}\) and \(8.475\cdot10^{-9}\) |
| Total nearest-lift uncertainty | .497504853 |
| Absolute λ and h | 2,213 and 14 |
| Last floor argument error | \(2.479\cdot10^{-8}\) |
| Final row mass using 2,214 for λ | 4,015,130,818 |

The output mass stays below R, so every emitted signed
residue has magnitude below its modulus. The last floor
argument error includes the omitted inverse series around
the entire signed cycle. It is slightly above the former
\(2.457\cdot10^{-8}\) envelope. Use the new bound in any
new oracle or ambiguity test. It is still below both
\(2^{-19}\) and the distance \(2/65536\) of an interior
draw from an endpoint. The [midpoint argument](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
gives \(|e_i|\le C\). A fixed scaled trajectory remains
independent of how its digits are represented for the
existing clean-path guard. A replacement implementation
must preserve error handling on damaged inputs. Do the
parity addition on unsigned words if the input can bypass
the signed root product, and preserve the wide wrap negation.

### Addresses and pricing

For an input digit vector z, a square has zero parity at
odd coordinates. At even coordinate \(2j\) the parity
is that of \(z_j+z_{j+n/2}\). Therefore on even i set
\(b_i=0\), on odd i read the two ordinary parity buffers'
halves at \(j=((i\mathbin{\mathrm{div}}2)+1)\bmod(n/2)\).
In particular \(i=n-1\) reads offsets zero and \(n/2\).
Bootstrap uses the **predecessor's** logical i before
this calculation. Adding 64 positions advances both j
addresses by 32 bytes except for the cyclic wrap. This
proves the repeating address pattern for the entire pitch.
The [checker](gfn_carry_route.py) verifies the two warp
classes, both halves, a row boundary and the global wrap.

On 32-byte aligned parity buffers the regular 32-lane
groups read 16 consecutive bytes on each half. At each
pair of groups the old starting offsets 0 and 16 consume
four sectors across both halves. The new offsets 1 and
17 consume six, including the wrap. This gives 4 versus
6 MiB of requested sectors. Bootstrap still has one active
parity lane per row and separated rows on each half.
The change moves those reads from the penultimate to
the last position. For the existing one-byte bijective
layout there is no simultaneous one-sector read and write
assignment for all groups. Requiring one sector per write
of 32 distinct bytes fixes the sector partition into the
original groups of 32. Each shifted 16-byte read starting
at offset 17 necessarily touches the next group. Alternative
storage or shuffling needs a separate cost.

In the [33-entry shared row](gfn_skip_scale_rows.cuh)
remove the parity array and its save and load. There are
\(2n\) ordinary 32-bit accesses and 512 initial two-write,
one-read groups saved. The internal carry storage shrinks
by 2,112 bytes per 512-thread block. The column union
still requires 32 KiB. The first six-input parity XOR and
the incoming parity XOR disappear. The adjusted word needs
an XOR, mask and conditional addition or multiply-add.
The nearest rounding bias replaces the parity selection,
and the five v words and λ supply an output XOR. Charge
also the successor addition and wrapped address mask.
No net instruction count is claimed. The raw shared traffic
falls by one sixth in this particular exchange. For scale,
two fewer visits on each of 65,536 regular carry warps
would remove only .09141% of the [direct internal step](gfn_skip_direct_critical.md)
before any offsetting cost.

Replace S by D consistently in the [protected scale equations](gfn_skip_signal_scale.md#frozen-prefix),
immutable tables, checkpoints, restart identity and terminal
unscaling. Use the two digits of \(3D\) at startup. Since
\(D\) is a unit, \(U=D^{-1}\) still satisfies \(U^2D=U\)
and the arithmetic counts in those checks carry over.
The host [bridge](gfn_skip_scale_bridge.md#exact-conversion)
would need the extra modulus-two component of the wrap
quotient, available from the low digit since C is even.
The trusted conversion, damaged-word path and actual hardware
need fresh checks. Keep the [serial comparison](gfn_skip_weave.md#campaign-sensitivity)
at 112,524.879600 / 113,642.206628 T4-years for conditional
50.008836246% / 50.008867697% odds, including generation,
screening, scale, records, retries, proof, replay and audit.
Credited saving 0%, 1×. The next decisive comparison is
the signed join and native instructions on both radices with
all column phases included.

### Reproduction

Run gfn_carry_route.py with the [one-thread offline command](gfn_wave_bisect_price.md#reproduction).
The first attempt used the original conversion's optional
32-word terminal at length eight and stopped on its length
check. The corrected run uses that terminal at length 32
and the original coefficient recurrence at lengths 8 and 128.
It also compares all three lengths with direct modular
integers. Each step carries the same fixed table throughout
its six-step path.

Across the two strip endpoints and then the two timing
bases, all 188,672 signed field checks, 17,152 parity
checks and 288 connected steps passed. The flipped successor
breaks divisibility at all 17,152 coordinates. The stale
diagonal differs 2,184 times. A wrong wrap altered the
divisibility test on 116 panels and the final h result on
91. A stale S multiplier changed 248 modular comparisons.
These are arithmetic samples and an analytic range proof.
Independent implementation and physical timing are open.

The failed setup used .92 CPU seconds, .94 elapsed, peak
75,464,704 bytes. The corrected pass used 2.61 CPU seconds,
2.62 elapsed, peak 75,333,632 bytes. One priority-19 Apple M4
thread, 3.53 CPU seconds total. No GPU or cloud computation.
