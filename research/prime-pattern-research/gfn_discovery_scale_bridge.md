# Converting the scaled octet square to a verifiable checkpoint

## Protocol · December 21, 2026

The [scaled square](gfn_discovery_direct_gain.py) stores the
desired residue divided by 512. A standard protected replay
needs ordinary digits, and a restart needs to return to the
scaled ring. Test a reversible conversion in the same
[5,300-key grid](gfn_aligned_octet_quota.md#proof-and-survivor-checks).
Use \(B=512S\) where S is the product of the five variable
fields. Start from the existing [boundary lift](gfn_aligned_octet_boundary.md#direct-ordinary-export).
An independent reviewer proposed a rounded 32-bit reciprocal
dot. Test a smaller signed sum with reciprocals rounded at
\(2^{31}\) and terms shifted right four bits first. Require
multipliers 2, 3 or 4, and a strict output bound below B.
Check a shorter estimate with coefficients at \(2^{30}\)
as a failure control. For the reverse conversion extract
the low nine bits from the small signed coefficients and
use an inverse signed shift.

* Take both archived shallow survivor endpoints and the
  [maximum-overlap cell](gfn_aligned_octet_boundary.md#direct-ordinary-export).
  Cover both signs, ties at powers of two, all 512 low
  residues at both ordinary extremes, zero, negative unit
  and random signed positions with Random(20261221358).
  Include ordinary inputs of magnitude \(B+2^{24}\).
  Test at least one explicit off-by-one or sign mutation
  and single-word faults in every field. Verify the scaled
  and ordinary images with separate exact integer lifts.
  Require the guard on every output. A conversion need
  only preserve the modular integer, not the tuple of digits.
* Test the actual two multiplier formulas on repeated
  short squares, checkpoint after each update and restart
  from its ordinary value. Charge any extra export or
  redraw cost against the previous tariff. Match the current
  50.008836246% / 50.008867697% model scores at adjacent
  quotas and test the .62 and full late-screen prices.
  Treat all arithmetic-count ratios as sensitivities.
  Reject a timing claim without device measurements.
  No new candidate labels, target powers or GPU runs.

### Extension after the reciprocal pilot

Over all 115 fields the largest five independent rounding
errors sum to .470093 at 31 bits and .813233 at 30 bits.
An independent reviewer proposed using the actual triple
and pair limits. Test a **constant** multiplier at 30 bits
on both axes. Use five signed half shifts or three half-adds
and no products for the projection. Keep the rounded alternatives
and a coarser constant as controls.

A restart may come from the twelve ordinary replay fields
without any of the five small coefficients being present.
Try the same constant projection on the first six ordinary
fields to recover the signed lift index exactly. Verify all
twelve ordinary words and the eleven new words before release.
Preserve fresh midpoint redraws before guarded arithmetic.
Exercise disagreement on a single changed word, negative
wrap and using the wrong shift direction. No new samples
of prime candidates.

## Seven-word exchange and checkpoint scale

For each of the five-factor candidates use \(J\) for
the signed shift, with \((Jd)_0=-d_{n-1}\) and
\((Jd)_i=d_{i-1}\) elsewhere. Evaluation at B carries
J to multiplication by B modulo \(B^n+1\).
The [new carry](gfn_discovery_direct_gain.md#rotation-and-change-of-scale)
uses a six-word transfer followed by one scalar and
stores digits e with \(512e(B)=z\bmod (B^n+1)\).
The protected replay uses ordinary digits x for z.

Use the [existing lift](gfn_aligned_octet_boundary.md#direct-ordinary-export)
on the eleven signed inputs \(e_i/R^2\bmod q\), with
\(R=2^{32}\), five variable primes and six fixed primes.
Drop the coordinate subscript for scalar calculations.
It gives
\[
 e=U+kS,\qquad U=\sum_{j=1}^5 t_j S/q_j,\qquad
 |t_j|\le\lfloor q_j/2\rfloor,\quad |k|\le514 .
\]
The [first adapter](gfn_discovery_direct_gain.md#bounded-boundary-conversion)
estimated \(U/S\) with five products. For this grid the
following constant projection suffices in both directions,
using signed arithmetic shifts and \(D=2^{30}\).
\[
 b(t)=\left\lfloor\frac{2^{28}+\sum_j\lfloor t_j/2\rfloor}{2^{29}}\right\rfloor .
\]
Before the nearest-integer rounding the error relative
to \(\sum t_j/q_j\) is at most
\[
 E\le\sum_j |q_j-D|/(2D)+\#\{j\}/D.
\]
This uses the centered bound on each coefficient and
the loss of at most one from twice its half-shift.
Both running sums including bias fit signed 32 bits.
Five half shifts require no coefficient products.

The [inventory](gfn_discovery_scale_bridge.py) regenerates
the 3,350 triples and 1,950 pairs using the frozen
threshold. There are 115 distinct variable fields
between 663,224,321 and 1,205,862,401. For an upper bound
maximize the error separately over the complete triple
and pair axes, even allowing a forbidden combination.
This gives **.491455084** rounded up, below one half.
The private nearest weights at 31 bits are 2 or 3,
with conservative combined error .366700. With 30-bit
nearest weights the bound .466309 also passes once
the actual axes are used. The planned negative control
therefore passed. A constant at 29 bits loses this
certificate with an error bound of 2.367188. The
failure concerns the bound alone.

### Export to twelve ordinary planes

Take \(b=b(t)\), \(c=k+b\) and emit
\[
        x=512(U-bS)+Jc .
\]
Since \(x-512e=(J-B)c\), this preserves z. The error
bound gives \(|U/S-b|<.991456\), \(|b|\le3\).
Also \(c=e/S-(U/S-b)\) is integral with \(|e|\le512S\),
hence \(|c|\le512\). Thus \(|x|<.991456B+512<B\)
over the entire grid. Fold 512 into the existing
six-term output weights and add the preceding correction
with negative wrap. Each of the twelve dots fits signed
64 bits by the checked bound
\((5\lfloor q_{\max}/2\rfloor+3)\lfloor p_{\max}/2\rfloor+512\).
There is no need to invert S on an output plane, including
when four of the fields coincide.

### Restart from twelve ordinary planes

For \(|x|\le B+2^{24}\) recover its representation
from the first six ordinary primes \(p_j\) with product P.
Let \(P_j=P/p_j\), \(a_j=[xP_j^{-1}]_{p_j}\) centered.
Then
\[
 x=\sum a_jP_j+lP,\qquad l=-b(a).
\]
Indeed \(x/P\) has absolute value below .000000813.
The six-term projection error before rounding is at most
.355468753. Their sum is below one half, so the unique
integer correction is exact and \(|l|\le3\). All six
primes equal one modulo 512. Calculate
\(v=[l+\sum a_j]_{512}\) in \([-256,255]\), masking
each summand to nine bits to avoid signed overflow. Set
\[
             e=(x-v)/512+SJ^{-1}v .
\]
The last input receives **minus** the first v. Therefore
\(512e(B)=x(B)\), and \(|e|\le257S+32769<B\).
The inverse of \(512R^2\) is folded into the weights
of the seven CRT terms, \(-v\) and \(B J^{-1}v\)
for each of the eleven destination planes. The last
weight vanishes on the five variable fields. The checker
uses all nine terms with bounded signed 64-bit dots.
The integer lift, rounding and export equations are
deterministic.

### Validation and fault controls

A [separate verifier](gfn_discovery_scale_bridge.py) in the
driver reconstructs each digit by successive mixed-radix
lifts of six fields on that side. Check the digit limits,
all 23 word ranges and congruences and the expected ring
length. On export recover the only possible c as the
nearest integer to \((512e-x)/B\), check \(|c|\le512\)
and the full signed identity. On import use the exact
centered remainder of the reconstructed x and check
each incoming term explicitly. A modular integer check
is included on the short rings as a separate oracle.
For example e with first digit B and other digits zero
returns after both conversions as a unit in the second
position. Both evaluate to B. Comparing individual
input and output digits would reject this valid case.

The test used the two [shallow endpoints and maximum
overlap](gfn_aligned_octet_boundary.md#direct-ordinary-export).
All **3,072 extreme imports** passed with all 512 low
residues on each sign at each radix. Of 84 short ring
round trips, 40 changed the stored digits. All 72
restarted squares at length 16 passed direct modular
checks, alternating 1 and 3. The restart used the
[existing exact midpoint refresh](gfn_aligned_octet_boundary.md#exact-midpoint-refresh)
after verifying the frozen image, then drew a new
midpoint vector for the square. The host test re-encodes
the checked integer outputs with legal signed words.
Full-length transforms and durable checkpoint I/O are
still open.

An independent reviewer reproduced 128 conversions,
864 positions at lengths 1, 2, 7 and 17 with the final
six ordinary fields and direct integer division. The
reviewer found that the initial verifier accepted all-zero
images of unequal lengths on import. The verifier now
requires the expected length on both sides. The revised
test rejected **168** planted errors, covering each plane,
consistent rotations, a wrong wrap, reversed import
direction, and 18 empty or incorrectly sized pairs.
The all-zero example exercises a fault invisible to a
modular value check alone.

## Prices at matched discovery odds

Use the [fourth-moment supply and recovery calculation](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
on the same 5,312,089 candidates, with 4,301,440
measured survivors through 32 bits. The modeled mean
floor at 81.773 bits is 1,632,829.50. Match or exceed
the [current shift-four scores](gfn_skip_weave.md#campaign-sensitivity)
at the printed precision. Check the adjacent lower
count and subtract the earlier dependence allowance
below \(6\cdot10^{-37}\).

| Density | Jobs | Retry starts | Expected shortage upper | Score one below | Score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,003 | 3,187,191 | .010467 | .5000881496187 | .5000883668069 |
| .99 | 1,616,167 | 3,219,313 | .080030 | .5000885086813 | .5000887236915 |

The lower density requires one extra job and two retry
starts over the last octet comparison. At each job charge
313,882,283 mixed and 18,874,367 plain steps. The [existing
tariff](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
includes 51,811.767820 seconds of primary overhead and
4,708.239229 per retry, plus the slower phase for 1.05
spans per retry. The 119.026022 fixed T4-years include
164 independent replays at 2,895,175.813121 seconds,
41 recovery slots, terminal retries and the proof and
audit reserve. Include three more days, the 58.675-year
early screen and a fraction of the 2,590.840403-year
late screen.

Transfer the [cooperative phase rates](gfn_aligned_octet_ring.md#required-native-improvement)
6.480088699 and 6.519932732 ms per step. At the [.62
screen sensitivity](gfn_aligned_octet_screen.md#matched-carry-check-and-sensitivity)
the necessary uniform phase cuts to meet the two current
budgets are **2.226344% / 2.227605%**, increasing to
**3.120635% / 3.112951%** at full late cost. As a
sensitivity only, apply each [product-count reduction](gfn_discovery_direct_gain.md#work-and-validation)
to the entire phase charge. Keep the old export and
redraw fees, with no additional cost yet for the bridge.

| Fraction of late fee | Assumed phase cut | Nominal / .99 T4-years | Saved vs current nominal / .99 | Speedup nominal / .99 |
| ---: | ---: | ---: | ---: | ---: |
| .62 | 0 | 114,975.848 / 116,119.338 | | |
| .62 | 1.349160% | 113,490.566 / 114,619.051 | −.85820% / −.85958% | .99149× / .99148× |
| .62 | 2.547626% | 112,171.182 / 113,286.338 | .31433% / .31315% | 1.00315× / 1.00314× |
| 1 | 0 | 115,960.368 / 117,103.857 | | |
| 1 | 1.349160% | 114,475.085 / 115,603.570 | −1.73313% / −1.72591% | .98296× / .98303× |
| 1 | 2.547626% | 113,155.702 / 114,270.857 | −.56061% / −.55318% | .99443× / .99450× |

The favorable comparison permits a late factor of at
most .756518 / .757356 with zero new overhead. One added
millisecond per export costs 11.100619 / 11.212761 years,
and one per redraw costs 11.084390 / 11.196368 years.
At .62 the favorable case permits an extra **15.943 /
15.881 ms each** if equal. With one ordinary exit per
33 mixed or 32 plain updates and the reduction applied
only internally, those margins shrink to **12.105 /
12.042 ms each** and the maximum late factors to
.723650 / .724156. Include new generation, verification,
transfers, redraw, setup and any extra checkpoint traffic
in that margin. The scale bridge may be needed less
frequently than every redraw. The sensitivity charges
all 684 exports and 683 redraws per span.

An arithmetic ratio cannot establish a time ratio.
Host selection of screen parameters, phase rates on
these fields, conditional prime hazards and deep supply
remain unverified. Credited elapsed saving 0%, 1×.
Retain 112,524.879600 / 113,642.206628 T4-years at
50.008836246% / 50.008867697% conditional discovery
and proof probability. The next test is to compile the
seven-word carry with the matched transform and check
register allocation, spills, exchanges and both ordinary
exit conversions before a device comparison.

## Reproduction and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_scale_bridge.py
~~~

The final priority-19 M4 replay took 1.05 CPU / 1.10
elapsed seconds, peak 82,526,208 bytes. Including the
reciprocal pilot, first check and price extension gives
3.82 CPU / 4.24 elapsed seconds at the same peak.
The separate axis check used .19 / .23 with 44,433,408
bytes. The independent modular oracle used .66 / .74
with 72,712,192 bytes. No accelerator, cloud time, new
candidate labels or target primality test.
