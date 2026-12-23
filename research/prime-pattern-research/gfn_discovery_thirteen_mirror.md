# Sharing the binary weights across successive prime-test squares

## Protocol · December 21, 2026

The [range audit](gfn_discovery_thirteen_corrections.md#what-the-price-can-absorb)
puts the five-way centered model 491.230 T4-years above its
optimized control. Its direct tables for output dots, paired
cross corrections and the four binary exit constants take
392.85 MB per multiplier. Seek a bridge from the inverse
odd outputs to the next binary forward pass using the same
static emission tables for every quartet. Compare with the
current four-point code on one low-priority CPU thread offline.
Keep the 42-bit outcomes sealed.

* Put the phase \(\eta^i\) in each physical digit's carry
  coefficients instead of its varying weight. Include the
  sign in the phase. Bound the resulting emitted word by
  the proven mass cap 3,680,673,524. Use four products on
  even and odd sums and differences, charging zero forward
  shift folds. On inverse use the old A fold only for
  \(p>2^{30}\). Check every field for signed range and
  the three-quarter bound at the carry input. Compare both
  nearest and Montgomery fixed products with exact modular
  arithmetic. Require agreement modulo p throughout and
  bit-for-bit agreement after centering.
* Use a field scalar \(\alpha\) once per forward input, chosen
  so that ordinary forward constants are the **same** as
  inverse slots 2 and 0 at the reflected index. Account
  exactly for the successor shift in S and all exceptional
  ceiling residues. Test lengths 15 and 105, gaps 1 and 4,
  first, middle and last samples with seed 20261221991, and
  multipliers 1, 11, 31, 61. Compare to the independent
  [weighted reference](gfn_discovery_thirteen_binary.py).
  Test reversal, missing phase, omitted exceptions, squared
  normalization and an incorrect S shift as negative controls.
  Verify physical indices, paired carry dot bounds and
  constants on the same samples. Test a complete physical
  reflected tile cover including halos, wraps and exceptions.
* Compile isolated binary primitives in Clang for sm_75 PTX
  against matching input/output interfaces using the project
  runtime stub. Include the old return and forward with
  centered outputs, the new phase variant with separate
  and shared constants, and compact constant decoding.
  Require correct host replay under undefined-behavior
  checks and no virtual local loads, stores or calls. Compare
  virtual instructions and logical coefficient loads. Include
  the actual scope of sharing and additional halo traffic in
  the results. This is a component comparison. Fused carry
  scheduling and native device timing need separate evidence.
* Price the changed operation counts including the earlier
  centered correction bound. Compare sensitivity to decoding,
  separate dots, and the actual width of the surviving margin.
  Do not assign timing credit for table capacity or virtual
  counts. Retain the earlier discrete discovery budget pending
  a full matched demonstration.

### Adjustment after the first carry replay

The first run stopped at the existing coefficient guard for
r = 15, gap 4. At roughly \(635·16/15=677\) bits per digit,
squaring arbitrary centered inputs exceeds the capacity of
thirteen fields. The physical length uses about 179 bits.
Retain this failure and use a reduced **forward, square and
return only** check with arbitrary digits for this combination.
Replay all four combinations through the full carry wherever
the guard permits. Require the large case to fail the guard
and still match independent field outputs. Use all field
planes and the original seed.

The next run stopped at the emitted-digit guard on the
opposite extreme r = 105, gap 1. Those digits average only
12 bits. The incoming quotient can exceed the headroom.
Keep the exact transform check on this corner too. Confirm
the failure directly by recomputing the ordinary integer
quotient. Keep full connected replays at (15,1) and (105,4)
as in the original experiment. Add (105,3) as a second
full carry replay at that length.

### Additional compiler control

The first Clang pass used 171 / 147 / 127 virtual sites on
the small-field original, shared and compact Montgomery paths.
The compact path alone benefited from Clang lowering to
signed high products consistently. Repeat with explicit
signed high products on **all** Montgomery paths and require
the same 18 high products per quartet. Keep the matched
nearest version. Check each result for identical integer
representatives, including the inputs where a multiplication
tie occurs. Report global bytes as well as instruction counts.

### Stripe test before pricing

The first exact tie check found a one-modulus difference
between the two reductions. Reverse both the stored Montgomery
constant and the high subtraction, so the signed low product
represents the nearest algorithm's remainder, including ties.
Require exact agreement across methods. The matched host and
PTX variants passed after that change.

Use the paired intervals of residues \(j,-j\) for
\(1\le j\le(r-1)/2\), with a separate zero. Within a stripe
stream chunks of 32 pairs with two overlapping inputs per
side. Keep the last two positive and the first two negative
boundary results needed in the next chunk, including the
intermediate quotient. Compare widths 32, 64, 128, 160, 192,
256, 1024 and 4096 with a full two-row charge per side at
stripe boundaries. Require complete ownership of each output,
correct predecessor and sign through true wraps, and a local
source for both mirrored coefficient pairs on all physical
indices. Charge the duplicate inverse and carry projections
plus memory bytes, and compare at the centered five-choice
correction limit. Check all exceptional sets against the
direct ceiling remainder test. This accounting omits lane
exchange and register allocation.

### Forward centering test before closing this schedule

The stripe comparison leaves only 0.32801 sums per word
at the previous five-choice lower bound even with free halos.
The four-point code explicitly centers each output before
the odd transform. Test whether this separate pass needs at
least two five-way offset choices per quartet. Prescribe the
four product outputs independently from \(0,\pm\lfloor p/3\rfloor\)
and solve for centered inputs by the inverse of the two pair
maps. Require exact attainment and at least 25 distinct vectors
of centering offsets at each tested quartet. Include the zero
residue, both reflected neighborhoods and eight random residues
on all thirteen fields and the three original samples.
Check the separate offset price under both control dot models
and report the scope of the bound if centering is fused.

A reviewer proposed \(t=\lfloor13p/50\rfloor\) to extend the
argument to every admissible signed representative of the
same input residues. Check \(2t>p/2\) and
\(\mathrm{cap}(2B,p)<p-t\) on every field and verify the
25 traces again after selecting the largest absolute admissible
representatives. Keep the original centered test.

### Field replacement sensitivity before final price

A review suggested swapping the largest field for the next
available one and tightening the 9/16 digit cap. Give the
proposal all remaining binary folds free and allow any
thirteen admissible fields up to the existing cap. Keep the
current 3,081.321 second-moment certificate and .99 margin
but allow the digit cap to fall to 1/2. Bound the permitted
loss of log field product at maximum height. Test whether
reducing the correction bound by **four** times this loss
divided by thirteen suffices for a tie. Require a separate
proof of savings if the coefficient certificate, field cap,
arithmetic graph or domain changes.

## Decision

The reflected map passed the arithmetic checks. It cuts the
weighted four-point stage from 30 to 27 ordinary product units
on twelve fields and to 28 on one. Its isolated Montgomery
implementation reduces the mean virtual instruction count
by 15.43% with shared constants. At full-square scale the
arithmetic reduction is 0.697% before correction costs.
The centered implementation still loses at least **74.539
modeled T4-years** to the optimized control at the current
central prices. The [fused alternative](gfn_discovery_thirteen_volume.md)
also fails in this specific arithmetic model. The estimate
for the prior search plan stays at 98,766.185452 T4-years.

## Carry and reflection

Let i index a physical digit, \(j=i\bmod r\), \(k=i\bmod4\),
\(\eta^4=-1\) and \(I=\eta^2\). The original varying weight
\(w_j\) is the r-th root of
\(\prod_{\ell\mid210}\ell^{(-2^{17}e_\ell j\bmod r)}\).
At reduced lengths use the fixture gap in place of 17.
The [new carry interface](gfn_discovery_thirteen_mirror.py)
uses \(\eta^i\) in every output coefficient, including both
quotient corrections. This phase includes the sign
\((-1)^{\lfloor i/4\rfloor}\). There are eight phases and at
most sixteen radix classes since each of the four ceiling
increments has two possibilities.

Write the emitted quartet as \(x_0,\dots,x_3\) ordered by
k. Let F be the original field recovery factor, \(D=F/(4r)\).
Choose the unique cube root
\[
 \alpha^3=D/(210 I),\qquad c_j=\alpha w_j .
\]
Every prime here is 2 modulo 3. The four products are
\[
 u=c_j(x_0+x_2),\quad v=c_j(x_0-x_2),\quad
 w=c_j(x_1+x_3),\quad z=I c_j(x_1-x_3).
\]
Use \(u\pm w,v\pm z\). Relative to the original weighted
transform these are the outputs multiplied by α. The square
therefore contributes \(\alpha^2\). At inverse index h use
\[
 \sigma_h=D/(\alpha^2 w_{h+\delta}),\qquad
 \delta=\mathbf1_{\{p\in S\}} .
\]
The four inverse constants are \(\sigma_h\eta^{-k}\).
The inverse physical sign still belongs to i, including on
the S planes. Using α in both carry and forward would
misnormalize the square.

At \(h=-j-\delta\bmod r\) put
\(E_j=\prod_{\ell\mid210,\ r\mid e_\ell j}\ell\).
The ceiling remainders give \(w_j w_{-j}=210/E_j\).
Hence the second and zeroth inverse slots, numbered from zero,
are \(E_j c_j\) and \(E_j I c_j\). A sparse table replaces
those two values wherever \(E_j>1\). There are at most
\(\sum_\ell\gcd(e_\ell,r)\le\sum_\ell e_\ell<636\) exceptions
since r is odd. The full residue scan found 31, 39 and 21
exceptional indices and 14, 15 and 14 radix classes on the
three samples. An independent integer implementation checked
468 reflected rows including 78 exceptions.

## Range and arithmetic checks

With \(V=2^{32}\), the existing absolute mass bound for the
emission dot gives \(B=\lfloor p(V+3680673524)/(2V)\rfloor\).
A nearest fixed product on inputs up to X has magnitude at most
\(\lfloor p(V+X)/(2V)\rfloor\). Both pair sums are bounded
by 2B. The final forward outputs fit a signed word and have
magnitude below \(3p/2\), requiring at most one recentering.
On inverse the centered inputs give \(|A\pm C|\le2(p-1)\),
which fits for all but the largest field, 1,095,704,609.
Keep its A fold. The other pair has the original I product.
All final magnitudes are below \(3p/4\).

| Stage | Maximum bound over the fields |
| --- | ---: |
| Emission | 1,017,347,258 |
| Forward input to a product | 2,034,694,516 |
| Before forward centering | 1,614,782,870 |
| Inverse input to a product | 2,139,277,136 |
| Carry input | 801,207,032 |

The two signed implementations can give identical integer
representatives. For centered constant C let \(v=[VC/p]\)
and \(a=pv-VC\), the centered negative Montgomery constant.
The compact table stores a, with \(v=ap^{-1}\bmod V\)
in a signed word. Write \(l\) for signed low \(xv\). Then
\[
 \operatorname{hi}(lp)-\operatorname{hi}(xa)
   = (lp-xa)/V = xC-p\left\lfloor(xv+V/2)/V\right\rfloor .
\]
The low halves agree, including at a signed tie. Using
the opposite orientation in the first version rounded a tie
down. The revised [implementation](gfn_discovery_thirteen_quartet.cuh)
passed both positive and negative tie fixtures.

The reduced squares passed 53,820 field comparisons including
the two out-of-range carry corners. The 15-by-4 case at gap 4
violated the input coefficient bound on all three samples.
At 105 by 4, gap 1, four emitted digits exceeded their caps.
Their field comparisons stand separately from the 36 complete
updates at (15,1), (105,3) and (105,4). Complete updates passed
140,400 emitted words. All 195 wrong linear normalization
checks, 13,455 missing-phase checks and 3,172 missed exceptions
were detected. The shifted S control changed 8,617 rows.
Physical probes passed 40,768 phase-weighted dots using
physical radices and signed quotient endpoints. The original
binary replay also passed all 24 updates after factoring out
its common integer fixture.

## Matched component compilation

The [Clang driver](gfn_discovery_thirteen_quartet.py) compiles
the same two-input, two-output primitives at sm_75 under
the existing runtime stub. Each row includes four inverse
and four forward inputs and the same eight stores. The
separate variant loads the forward coefficients. The shared
variant takes them from the inverse slots. The compact variant
decodes the four inverse constants in registers. Each shared
comparison assumes the correct reflected pairing and excludes
sparse patches. The test feeds already-emitted words, with
carry projection, synchronization and layout work outside
the kernel. The two scalar encodings were also compiled on
the host with Clang undefined-behavior checks. All 10,608
results from 1,326 inputs matched exact signed references.

| Mode | Nearest PTX, small / large | Montgomery PTX, small / large | Global bytes read |
| --- | ---: | ---: | ---: |
| Original | 171 / 171 | 153 / 153 | 64 |
| Separate | 158 / 163 | 140 / 145 | 80 |
| Shared | 147 / 152 | 129 / 134 | 64 |
| Compact shared | 171 / 176 | 125 / 130 | 48 |

Every Montgomery path uses 18 explicit signed high products.
All 16 entries passed the virtual local memory, branch and call
checks. The compact form pays four extra low products in the
arithmetic model. These are virtual PTX sites. Native instruction
scheduling, spills, occupancy and GPU time are still unmeasured.

## Ownership, halos and memory

The [stripe replay](gfn_discovery_thirteen_bridge.py) assigns
the positive half of r excluding zero to strips, pairing each
with its reflection. Zero has a separate strip. Process 32
residues at a time per side. For each output interval [a,b)
load inverse and first projection on [a−2,b), second projection
on [a−1,b), then emit [a,b). The reflected slots needed at
−j and −j−1 are in the other side or its left halo. The
positive side keeps its last two rows and the negative side
its two earliest rows for the next chunk. Retain the relevant
second projection on each side. The two sides stream in
opposite directions. The peak set of inverse indices is 68.

The index check covered all 1,861,860 physical digits and both
predecessors, including true wrap and phase permutation, and
every output owner and reflected slot at eight stripe widths.
One strip pays for two additional inverse quartets and first
projections and one additional second projection. At the
central prices this is \(2(248+4·95)+4·43=1428\) units.
The following traffic counts read the chosen table once per
scheduled quartet and reserve 635 patches per field. Add the
static emission tables, at most \(8·16·107·4=54784\) bytes
per scalar in a literal layout. Cache behavior, patch lookup
and register exchange remain unpriced. The original unshared
direct tables totaled 392.852 MB.

| Width per side | Strips | Paired table MB | Compact MB | Extra input MB | Gap with centered exit, T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 14,547 | 205.869 | 102.934 | 6.052 | +818.373 |
| 128 | 3,639 | 196.793 | 98.397 | 1.514 | +260.622 |
| 192 | 2,427 | 195.785 | 97.892 | 1.010 | +198.646 |
| 1,024 | 457 | 194.146 | 97.073 | .190 | +97.908 |
| 4,096 | 115 | 193.861 | 96.931 | .048 | +80.419 |

The gaps charge paired constants and both centered boundaries.
Granting free forward centering would give the first positive
margin at width 168. Even then compact decoding loses at least
724.564 years before halos in the central product model.

## Separate forward centering

The changed binary stage removes \(38r=17687670\) product
units. The square price is 2,519,170,864. Optimizing the
earlier cost interpolation gives 95,500.549 T4-years with
free corrections, against 98,763.376. At the original fixed
depth it loses 860.606 years. The previous 16.71435885-bit
bound requires 7.198483 five-way corrections per field word.
This leaves only 0.328006 additional sums per field word or
142.154 modeled T4-years before separate forward centering.

Prescribe u,v,w,z independently from \(0,\pm t\). The pair
maps are invertible over p. At \(t=\lfloor p/3\rfloor\),
centered inputs force exactly those products as signed integers
because the product cap is less than p−t. At
\(t=\lfloor13p/50\rfloor\) the same argument works for **all**
admissible emitted representatives using the cap at 2B.
In both cases \(2t>p/2\). Each of the two output pairs has
at least five possible centering offsets, zero and the two
signs on either coordinate. Thus there are at least 25
distinct offset vectors. A dedicated, fixed-schedule centering
pass on generic per-field residues needs at least two five-way
choices per quartet, or half a sum per word. All 507 quartets
in each test showed every required vector on 82,134 total
inputs. This use of independent budgets is specific to the
stated separated arithmetic model.

Including that lower bound gives **98,837.914 T4-years**,
a loss of 74.539 to the optimized control before halo work.
Charging the control an extra 3.5 dot sums per word instead
leaves up to 1,305.755 years of room. The operation comparison
alone cannot establish the measured direction.

### Allowing a different field bank

Even with digit cap 1/2 the current 3,081.321 moment certificate
and .99 guard require a field product within 0.491948 bits
of the current product at maximum height. The current bank
takes the thirteen largest eligible primes, so sorted replacement
primes can only decrease. The two forward domain counts and
two inverse square-image counts lose at most four times the
log product loss in total per spatial index. The final
centered output width only gets smaller. All replacement
primes exceed half the old minimum, preserving the word
uniqueness inequalities. Granting the last inverse fold for
free and using a half-bit loss saves at most 0.104720 sums
per field word. The centered scenario still loses at least
29.155 years under the original dot price. Changing the
coefficient bound or evaluation schedule would require
new analysis.

## Reproduction

Run the linked mirror, quartet and bridge Python scripts and
the original binary script in the offline Python 3.12 project
environment. Use assertions and one thread, with Homebrew
LLVM 22 for PTX and system Clang for host checks. Final M4
CPU seconds were 4.33, 1.55, 3.12 and 1.79 respectively.
Peak RSS was 122,290,176 bytes. No GPU or Colab allocation.
