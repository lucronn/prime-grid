# Independent packed terminal arithmetic for shift four

## Protocol before running

Use source axes and output codes from [the original compiler](gfn_progression_t4.py),
without importing the [reference screen](gfn_theta_unit_screen.py). Rebuild the
cache by powering the underlying integer of each slot. Select the most frequent
remaining slot, breaking ties by its number and counting repeated references in
one row once. Check the claimed counts and identify diagonal products separately.
For the 32-bit path use only actual low diagonals, carry propagation, 29-bit
conversion, one streamed division per position and packed links. Require every
setup word, preweight, tag and confirmed pair to agree with an independent
big-integer reference. Count full and low-only products separately. Retain
the original 30% reduction threshold on terminal products including division.

Compare the six fixed q and rotations of [the original protocol](gfn_theta_unit_screen.md)
on the identical board. Also use the first prime q of the required form from
\(11\cdot2^{b-4}+1\) at b = 73, 78 and 84. Test both a uniform scale and
the fixed scale \(2^{96}\bmod q\) on all nine. Failure of the latter to stay
below 16,881 links plus true hits or one false confirmation on any position
disqualifies it for a timing pilot. This cutoff is a diagnostic, not a tail
guarantee. The full randomized algorithm keeps its own expectation bounds.
No fitting or label-dependent choice. The exponent is fixed throughout.

Stress 32-bit carries, digit boundaries, zero and maximal scales and positions
near \(2^{84}\). Force both ambiguity cases, a wrapped probe, duplicate tags,
and failed confirmation. Check the joins against direct powering. Report
differences as counts and sensitivity only, with no device credit. Run tiny
offline checks at low priority only.

## Follow-up protocol after the first two variants

Test a third choice of scale to remove rejection sampling while keeping
near-uniform bounds. Supply three low words of P directly, with \(S=qP\bmod T\)
where \(T=2^{96}\). Check the same arithmetic and packed join on the nine
already inspected moduli, plus the first prime of the same form starting at
\(13\cdot2^{b-4}+1\) for b = 74, 80 and 83. Use one common 96-bit draw and
one common 31-bit rotation from Random(202612213041), in that order. Require
21 setup products and exact agreement at every new case. Include all-ones
low quotient words and \(S=T-1\). These are validation cases, with no model
fitting or extrapolation of device time.

## Packed computation and setup

Use the same \(q<2^{84},\ T=2^{96},\ W=2^{128},\ D=2^{31}\)
as the [signed reduction](gfn_theta_unit_screen.md). In the
[C++ implementation](gfn_theta_unit_limb.cpp), split each incoming
radix-\(2^{29}\) triple into three 32-bit words. To get N words of a
product with an N-word multiplier, visit only diagonals 0 through N−1.
For each of the first N−1 columns, initialize separate low and high
accumulators from the incoming carry. Sum at most three product halves
into each, write the low word, then add the overflow of the low accumulator
to the high. With \(B=2^{32}\), the carry is below \(3B\) by induction,
since \(3(B-1)^2+3B<3B^2\). Each half accumulator stays below \(4B+3\)
and fits in 64 bits. For the final column use only low 32-bit products.
This gives 15 full plus 3 low for N = 7, or 6 full plus 3 low for N = 4.
The added one in the seven-word path propagates through all four retained
words. The final 31-bit tag drops the unused high bit.

Instead of a full modular inverse followed by multiplication, solve
\(qP=S\bmod B^N\) low word first. Write \(q=q_0+Bq_1+B^2q_2\).
The inverse of \(q_0\) modulo B is \(2-q_0\) because \(2^{24}\mid q_0-1\).
Let \(c_i\) be the incoming carry and use zero for negative subscripts.

\[
 d_i=c_i+q_1P_{i-1}+q_2P_{i-2},\qquad
 P_i=(S_i-d_i)(2-q_0)\bmod B,\qquad
 c_{i+1}=\lfloor(d_i+q_0P_i)/B\rfloor.
\]

No last carry is needed. For N = 7 this consumes 15 full and 9 low
products once per q. The [Python check](gfn_theta_unit_limb.py) compares
all words of P and v and every tag with independent big-integer arithmetic.
It powers raw integer slot products directly, including the inverse factor
16 exactly once, and separately powers each board value. Its greedy
cover recomputes the best remaining slot without a priority queue.
The C++ join uses actual 12-bit links, 20-bit tails and 2,048 heads.
An overflow of the 4,096-pair test output fails the check.

### Fixed scale

Taking \(S=T\bmod q\) gives a shorter formula. Write \(T=cq+S\).
For \(0<X<q\) we have \(0<cX<T\), so
\(m=SXq^{-1}\bmod T=T-cX\), and
\[
 u=(SX-mq)/T+q=X.
\]
Thus \(v=X(q^{-1}\bmod W)\bmod W\). Setup needs just N = 4 with
numerator one, 6 full plus 6 low products, and each selected X needs
another 6 full plus 3 low. This choice preserves the two possible
strike sums. It has no uniform-scale guarantee on accidental work.
For example, if a stream of inputs has \(X=Y=1\) on both sides, the
two tags are constant within each side. All walks in a block can be
correlated. The actual board has distinct values and needs its own
cost evidence.

### Seeded quotient

A common 96-bit uniform A can supply the first three words of P directly.
Compute the same carries for these words but skip the three low inverse
products. Solve the remaining four digits with zero targets. This sets
\(S=qA\bmod T\), uniform over \([0,T)\) for every odd q. It costs 15 full
plus 6 low once per position. Neither division to sample bounded random
integers nor a separate computation of S is needed. A and the independent
rotation can be shared across q for expectation bounds.

For this wider range of scales the signed reduction still gives
\(0<u<2q\), hence \(-q<z<2q^2/T<q/2048\). The same two probes suffice.
In the [nonhit bound](gfn_theta_unit_screen.md#randomization-and-accidental-matches)
put \(h=q/\gcd(q,(16xy)^L+1)\). A residue modulo h has at most
\(\lceil T/h\rceil\) preimages, so multiply the original bounds by at
most \(1+h/T\). Expected false confirmations are below .352 per position,
or .008052 for prime \(q>2^{72}\). For \(h\le2^{72}\), multiply the
original walk bound by at most \(1+2^{-24}\), giving below 16,880.537
walks on 5,760,000 nonhits. Above that cutoff use
\[
 {5{,}760{,}000\over1024}
 \left(2+1/1024+{127+2^{31}\over 2^{72}}\right)(1+2^{-12})
 <11{,}258.242.
\]
These are per-pair bounds scaled to the entire board, so a mixture also
stays below 16,881 expected walks plus true hits. They give no independent
tail guarantee across positions sharing a seed.

## Results and limitations

The final run checked 144,000 board tags, 45,144 boundary products and
eight forced joins. All matched the reference. The 41- and 46-bit controls
gave 42 and one true hits respectively for each method, all other boards
gave zero. Every reported physical pair passed direct powering. The
forced joins exercised both ambiguity cases with wrap, duplicate tags and
one rejected false confirmation each. The natural cases had no bucket
crossings. The seeded controls reused a single draw for all twelve q.

| Scale | Positions | Walks, min–max | Full products | Low products | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original Montgomery plus index | — | — | 100,812 | 14,400 | 115,212 |
| Uniform modulo q | 9 | 2,713–2,907 | 36,375 | 15,921 | 52,296 |
| Fixed | 9 | 2,765–2,855 | 31,830 | 15,918 | 47,748 |
| Seeded | 12 | 2,717–2,890 | 36,375 | 15,918 | 52,293 |

The first six uniform counts exactly reproduce the earlier walks.
The three extra common q are 6493253913946097713153,
207784125246266016792577 and 13298184015760921156648961.
The final three seeded-only q are 15347691069326581825537,
982252228436886506438657 and 7858017827495090105352193.
The fixed choice passed the pilot cutoff. These few fixed positions
support an arithmetic comparison, with no estimate of a runtime interval.

The independent cover gives 242 and 262 chosen slots with 158 and 71
reused. The 907 and 778 ordinary triples lead to 32,548 and 31,320 bytes
as previously counted. Two residual left pairs repeat an operand, but
the existing assembly path calls ordinary multiplication for each. The
packed CPU check consumes prepared arrays. An in-place shared-memory
map and device synchronization are still needed.

The table includes one logical setup per q for each variant. The old
[Index](gfn_progression.cuh) constructor uses twelve products for its
four coefficients, in addition to 115,200 terminal products. The
source instantiates it in each lane. Device duplication, broadcasts and
compiler optimizations are unmeasured. Even ignoring the old setup,
reductions against 115,200 are 54.604%, 58.552% and 54.607% respectively.
Including setup once on both sides, the counted subset of the full
wave is 312,393 originally. Fixed and seeded reduce this by 21.596%
and 20.141%. Substituting these fractions for the *complete* variable
screen saving with no extra overhead would save 308.64 and 287.85
T4-years, respectively, or 0.274% and 0.255% nominally. This is a
sensitivity calculation only. Keep 112,729.032848 / 113,852.375993
T4-years including proof and independent replay at the existing
[modeled odds](gfn_wave_quantile.md). No changes to candidate yield,
training or ranking enter this arithmetic comparison.

The next test is a matched complete screen with the live slot map,
including preparation, carries, barriers, head construction, link
traversal, confirmation, randomness and any fallback costs. The
seeded version retains a proved expectation bound while costing
4,545 more logical products than the fixed version.

Both local M4 runs included compilation with undefined-behavior traps.
The initial two-scale run took 1.29 user + .16 system CPU seconds,
1.70 elapsed and 76,120,064 bytes peak RSS. The final three-scale run
took 1.24 + .14 CPU seconds, 1.62 elapsed and 75,825,152 bytes peak.
Total 2.83 CPU seconds and 3.32 elapsed. No GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_unit_limb.py
~~~

## Follow-up protocol for the high-only 27-bit fraction

Independently replay the [real-fraction screen](gfn_theta_fraction.md)
using a literal unsigned C++ stream and packed probes. Use the first 87-bit
and 27-bit draws from Random(202612215282) as common seed and rotation.
Require exact quotient digits against a modular inverse, truncated weights
against a single integer product minus the omitted columns, and every raw
result inside the strictly positive 16-unit error interval. Require exact
confirmed hits for the same six q and exercise complementary products,
wrap and unsigned narrowing at the radix and upper bounds. Count one
setup, all selected weights and every terminal product. One offline replay.

### Fraction result

Set \(b=2^{29}\). For the three supplied low digits of P, add \(b-1\)
to each column before taking its carry. Together these add \(b^3-1\)
and give the ceiling of the corresponding product divided by \(b^3\).
Cancel the remaining columns using the inverse \(2-q_0\bmod b\).
The last column works modulo \(2^{32}\) before taking its low 29 bits.
The independent oracle instead calculates \(r=-qA\bmod b^3\) and
\(P=-r q^{-1}\bmod b^7\), then checks \(qP+r=Sb^7\).

For each X, remove \(x_0p_0+b(x_0p_1+x_1p_0)\) from the exact XP
before dividing by \(b^3\), adding two and taking the result modulo
\(b^4\). This matched the four streamed weight digits throughout.
For the terminal high products, shift both operands by three bits
in unsigned 32-bit words and extract only the upper word of their
64-bit product. The remaining three low products and both final
additions wrap in unsigned 32 bits. All raw values matched an integer
oracle using \(\lfloor8xy/b\rfloor\) for each high term. Each also
satisfied \(0<(\mathrm{raw}\,q-2^{32}SXY)\bmod(2^{32}q)<16q\).

Across 28,800 board outputs, the six positions gave 42, 1, 0, 0, 0
and 0 true hits with 2,856, 2,759, 2,755, 2,796, 2,816 and 2,920
walks. Direct powering rejected one natural false proposal at
12089258196146291830947841. The other positions had none. The
1,752 complementary boundary pairs gave 1,643 sums of zero and
109 sums of minus one modulo \(2^{27}\). Both forced wrap tests passed.

Setup uses 15 full and 6 low products. Each of 504 selected operands
uses 12 full and 3 low, and each of 4,800 terminals uses 3 high and
3 low. That is **6,063 full + 14,400 high + 15,918 low = 36,381**
products, down 68.423% from 115,212. The 25.235% reduction on the
312,393-product subset would correspond to 360.64 T4-years (0.320%
nominal) if it extended to the entire variable screen. Actual savings
depend on device timings, including the false confirmation workload.

The additional run with compilation and all controls took 1.26 user +
.12 system CPU seconds, 1.57 elapsed and 76,644,352 bytes peak RSS.
All three runs used 4.21 CPU seconds and 4.89 elapsed. The command
above now reproduces the complete set of checks.
