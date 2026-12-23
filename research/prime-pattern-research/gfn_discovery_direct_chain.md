# Two connected physical squares with the shifted last sum

## Protocol · December 21, 2026

Test whether the [compiled seven-word carry](gfn_discovery_direct_native.md)
accepts the actual inverse representatives and feeds the next
square at the full physical length. The endpoint is the high S
of the 5,300-key grid, including the fixed field with factor 29.
Use \(B=512S,\ n=2^{21}\) and an initially sparse signed
fixture at both sides of warp, pitch, group and physical
seams and across the half ring. Include \(\pm B\), two
different nonzero residues just before the wrap, and both
representations of zero at the variable moduli. Fix Python
seed 20261221501 and C++ midpoint seeds 20261221502 and
20261221503. Use fresh interior midpoint draws on restart.

Run all eleven shifted octet planes under Clang UBSan at
multipliers 1 then 3. Feed the actual tiled cooperative output
directly to the second transform. Exit via the standalone
two-halo kernel arithmetic to natural order. Serialize
synchronization, run one plane at a time and track every
nonzero row, with a cap of 16,384 per stage. Reject an
unexpected row or word, any out-of-bounds representative,
a guard failure, a missed nonzero physical wrap, a nonsensical
draw, or any discrepancy with exact signed sparse convolution,
six-field incremental CRT and all eleven congruences.
Require the integer carry equations, including the sign of
the final edge, at physical length. Check lift and rounding
against the actual draw wherever a carry can arise.

Check ordinary checkpoint export, import and fresh redraw
with zeros around every active neighborhood. Compare the
recovered image at the original physical indices by the
same exact carry equations. Require detection of a changed
wrap sign, an incorrect square normalization and a single
damaged checkpoint word. Use the existing conditional
supply and matched prices. This is an arithmetic experiment
with fixed inputs, no training, ranking or new labels. Use
one priority-19 M4 thread offline.

## Dense extension before the second replay

The sparse trajectory and checkpoint passed. Test a second
trajectory with a dense oracle whose cost is linear in n. Use
\(J^n=-1,\ A=\sum_{i=0}^{n-1}J^i,\ L_i=i+1-n/2\).
Take signed digits of
\(x=(B/32+1+2J)A\), including the negative wrap at zero,
and alternate the two representatives of each nonzero
residue. Since \(A^2=2L\), the first square should carry to
\(y=(32+65J)^2 L\) exactly. The second should carry to
\(1536(32+65J)^4 L^2\). Derive the exact integer rounding
margin for both assertions before running the physical case.

Compare the closed forms with quadratic multiplication at
small lengths first. Test the same HIGH plan, multipliers
1 and 3, two sets of midpoint draws and serialized path
as for the sparse input. Check all signed inverse and
output bounds and all physical congruences. Use an
incorrect coefficient of J as a negative control. Require
at least 99% nonzero output coordinates at each carry.
Keep the dense oracle in 128-bit signed integers after
reducing B modulo each field at input. No giant integer
conversion or target primality test.

## Why the dense outputs are fixed

In the signed polynomial ring put \(f=1+2J,\ D=32f,\ G=D+J\).
The initial coefficients are \(B/32-1\) at zero and \(B/32+3\)
elsewhere. Each coefficient of \(A^2\) is the number of ordinary
pairs minus the number of wrapped pairs, giving \(2L\).
Therefore with \(c=x^2,\ y=G^2L\),
\[
 512c=(B+D)^2L=y+(B-J)(B+2D+J)L.
\]
Use the [projection](gfn_discovery_direct_short.md#signed-ranges)
with \(r\equiv c\bmod S,\ m=(c-r)/S,\ d=512c-(B-J)m\).
On this endpoint the five factors k sum to nine, giving
\(|r|<9S\) coefficientwise. Expanding c shows
\(m=(B+2D)L+K\) with \(K=(2f^2L-r)/S\) integral and
\(|K|\le9\). The required first h is \(JL-K\), so
\[
   |d/B-h|\le(Y+n/2+9)/B,\qquad Y=97^2 n/2.
\]
For \(c'=y^2\) we have \(|c'|\le nY^2<S\) and again
\(|m'|\le9\). Set \(h'=-3m'\). Then
\(|3d'/B-h'|\le(1536nY^2+27)/B\). The resulting digits
are exactly \(1536c'\). The two deviations are each below
\(1/65536\). So is the projection error, using the uniform
bound \(9R/(16\cdot2^{48})+31/(2\cdot2^{24})+
3T/(B(B-1))\). The closest legal draws are four units
from either end. Both floors thus return the required h
for every draw. This also covers any inverse representatives
satisfying the signed bounds.

For \(d_0=1-n/2\) define
\[
   U(m,d)=(m+1)d(m+d)+(m+1)m(m-1)/6.
\]
Summing \((d+i)(d+m-i)\) over \(0\le i\le m\) gives U,
including zero at \(m=-1\). Reflect both indices of the
wrapped convolution across \(n-1\) to get
\[
  (L^2)_i=U(i,d_0)-U(n-2-i,-n/2).
\]
It takes five signed taps of this cubic to evaluate
\(G^4L^2\). Beyond the first two positions y is linear of
slope \(97^2\). Beyond the first four the second image is
cubic with leading coefficient \(512\cdot97^4\).
At most three and seven respective positions can vanish.
These calculations were independently derived before
the physical dense replay.

## Physical results and limits

The [sparse driver](gfn_discovery_direct_chain.py) uses the
[host replay](gfn_discovery_direct_chain.cpp) with eleven
actual \(2^{21}\)-word transforms per square. Each inverse
word reduces to \(c(n/8)\sigma_q^2/2^{32}\) modulo q.
The C++ scan sends every nonzero row to the checker along
with its own and the following midpoint. Empty rows are
zero in all eleven fields. For both steps the signed
coefficient support coincided with this inverse support.
The checker uses ordinary products and integer division
for the six raw projections, solves for the CRT lift by
exact division and independently checks the rounded h
with a single full-precision numerator.

| Multiplier | Inverse rows | Positions needing projection | Peak absolute lift | Nonzero output rows | Failed fourfold scale checks |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 54 | 68 | 15 | 76 | 534 |
| 3 | 545 | 600 | 19 | 545 | 5,995 |

Decode six fields by successive modular lifts, then check
all eleven scales. For \(\Delta=512ac-e\) verify
\(\Delta=(B-J)t,\ t=am+h\) explicitly. Independently,
\(\max |t|\le\max|\Delta|/(B-1)<B^2/2\). Thus the incoming
integer at zero must be the centered residue of
\(-\Delta_0-B\Delta_1\bmod B^2\). Divide the sum of the
difference and incoming carry exactly by B at each step.
Skip a zero gap only after the carry has vanished. Require
the final integer to be the negative of the initial one.
Both wrong wrap signs failed. The second convolution uses
the actual first output without an intervening canonicalization.

The [checkpoint adapter](gfn_discovery_scale_bridge.md) uses
the previous signed carry on export, the following low word
on import and the preceding adjustment on redraw. Each map
has radius one and preserves all-zero neighborhoods for any
legal draw. Retaining radius four around each nonzero row and
zero itself keeps the sign seam and leaves a zero at either
end of each shortened gap. The draws on retained coordinates
extend to arbitrary legal midpoints elsewhere. The compressed
replay uses its own draw sequence. With seed 20261221504 it
checked 985 positions, changed 285 digits and kept 545
nonzero digits. All 985 draws used the fast branch. Restoring
the physical indices passed the signed carry relation. Flipping
the low bit of the final fixed residue at physical position
\(n-1\) failed the independent congruence check.

The prime-researcher independently checked the two multiplier
tables and the related header bodies, then compared four
320-position rings with alternate representatives and full
redraws to their shortened forms. All 2,560 coordinates
agreed after expanding 496 retained positions. The 600
representative changes included 60 at or beyond a modulus.
The wrap corrections were nonzero in all four patterns.

The [dense driver](gfn_discovery_direct_ramp.py) first checked
the polynomial identities by quadratic convolution at lengths
8 through 128, doubling each time. The two absolute coefficient
bounds divided by ST were .186980731019 and
\(5.508021\cdot10^{-74}\), both below .495. The rounding
deviations before projection were below \(1.697\cdot10^{-38}\)
and \(5.391\cdot10^{-19}\). The independent upper bound on
the projection error was .000009507. The
[closed-form oracle](gfn_discovery_direct_ramp.cpp) checked
**92,274,688 signed words** across two inverses and two
emissions. All 2,097,152 rows were nonzero at all four stages.
Replacing 65 by 64 in the first carried polynomial disagreed
on all 23,068,672 words.

Both tests share the [host interface](gfn_discovery_direct_chain.h).
It uses natural transform columns, gathering and scattering
through the physical tile map, the serialized cooperative
carry and the standalone two-halo exit. The archived native
dispatcher also implements the tiled column phase and
concurrent barriers. Execution of that dispatcher on device,
pricing the changes and guard survival on a long search
trajectory remain open. The C++ draw seeds are reduced
modulo \(2^{32}\). The signed inputs are constructed fixtures.

## Price and reproduction

Keep the [full-fee price model](gfn_discovery_direct_stress.md)
and [supply assumptions](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds).
The conditional 110,522.648 / 111,611.204 T4-years precede
the revised setup, verification, traffic and wait charges.
The trajectory checks add no discovery enrichment or
measured savings. Keep the [bounded-retry totals](gfn_wave_grant_limit.md#result)
112,535.807783 / 113,653.136004 T4-years at the modeled
half-chance target, including proof and independent replay.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_chain.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_ramp.py
~~~

The final sparse and dense runs used 5.00 / 5.36 and
5.45 / 6.42 CPU / elapsed seconds on one low-priority M4
thread. Peak RSS was 216,465,408 bytes. The earlier sparse
run cost 4.65 / 5.14, and the source probe .70 / .71.
The independent header and checkpoint checks including an
import retry consumed 1.96 / 2.06 with peak 75,284,480
bytes. No accelerator, cloud or primality runs.
