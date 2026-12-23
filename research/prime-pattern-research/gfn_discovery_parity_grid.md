# A five-field carry with one extra parity bit

## Protocol before the first candidate screen · December 21, 2026

Combine the [division-free rotation](gfn_discovery_direct_gain.md)
with the [alternating skipped layers](gfn_skip_layers.md).
The shorter [21-field layout](gfn_discovery_wide_grid.md)
doubled the number of screening positions. Here keep the
original length 2^21 and eleven fields. Parity can double the
permitted lift interval if its exact value is available before
the two small matrix products finish. An independent pilot
checked the signed bounds and parity in reduced rings.

Geometry pilots used only the digit, distinctness and lift
conditions. The best simple 5,300-key designs fell below
5.8 million cells. Use 5,350 keys, with 2,675 on each axis.
From the 64 primes between 810,024,961 and 1,103,626,241
congruent to one modulo 2^19, fix the six largest for T.
Allow all 58 others in the pair axis. For triples, exclude
the largest four of the 58 and take descending product ranks
1,801 through 4,475. For each pair and even multiplier d
coprime to three, test all triple cells in the old radix strip
with five distinct fields and ST ≥ 5450 C² for C = dS.

Choose scaled pair keys by the number of new distinct bases.
Use a lazy priority queue ordered by decreasing count, then
increasing pair product and d. When refreshing the top row,
accept it if its actual gain is at least the next cached gain.
The independent geometry pilot counted 5,801,814 bases in
6,324,871 admissible positions. Require agreement before
screening. Compare the entire live mask with an independent
implementation after the 32-bit cut. Cross-check direct
modular powers, zero residues, repeated presentations, digit
endpoints, the exponent decomposition and all proof sides.

Test the same 1,620,000-job diagnostic under the earlier
0.90 × 32 / 81.773 retention. Account for shared five-sets
at different d, since the private-prime argument for two
distinct five-sets no longer suffices. Recompute the phase
ceilings, terminal tree, boundary costs, retry quota and
independent replay allowance. Test whether 5% off the complete
phase time could beat the bounded recovery prices at both
densities. Reuse the 5,300-key fee scaled by 5350/5300 with
an adverse sensitivity. No credit from timings on earlier
kernels, surrogate prime odds, or geometry alone. Keep
hardware tests of the original 141/142 schedules separate.

### Checks added after the independent shallow count

Before the harmonic sample, fix the [existing sign test](gfn_aligned_octet_axes.md#conditional-means-and-uncertainty)
at j = 82 with 2^20 proposals, seed 20261221933 and Chernoff
exponent 27. Use the whole odd part of each scaled row.
Check the lower mean against .90 × 32 / 81.773. A separate
observer uses seed 20261221333 and exponent 25. Keep the
original diagnostic for pricing if both checks pass. Report
any failure. Verify the number of distinct presentations by
ranking all five-sets from scratch at each d and use the sum
of squared surviving multiplicities in the variance bound.
Price a 25% increase over the scaled screen, and also test
one extra millisecond per draw and per export plus 160.2131 ms
per span start for a checked import.

### Full-length transform control before compilation

Use the smallest surviving radix with d = 602 and all eleven
of its fields. Add the smallest allowed field from the d = 448
range fixture. Reuse the physical geometric series with three
perturbations, force both extreme signed inputs ±(q−1), apply
the actual stored scales and compare every output to the direct
coefficient with its inverse cofactor. Run under undefined
behavior sanitization with a corrupted root and wrong-scale
controls on every field. Require the signed output ceiling
from the parity oracle. This checks the transform separately
from the inter-coordinate carry.

### Restart control before testing

The [earlier import](gfn_discovery_shift_checkpoint.h) recovers
the residue modulo 512 by adding lift terms. That relies on
all six ordinary primes being one modulo 512. For the first
admissible row of each d, form one residue modulo 2d with
the actual cofactor weights. Require agreement with direct
integer division, the signed wrap, the reconstructed digit
parity, all scaled words, the export and an exact midpoint
redraw. Include both extremes of the digit interval, the
half-modulus tie, draw discontinuities and random inputs at
seed 20261221934. Require failures from the inherited low
bits on changed d, from dropping the quotient parity bit and
from the wrong wrap. Use reduced-length rings at physical
field size. Charge the same checkpoint sensitivity pending
an integrated implementation.

## Census and candidate supply

The [grid replay](gfn_discovery_parity_grid.py) rebuilt 6,324,871 eligible
presentations, removed 523,057 duplicates and retained 4,701,323 of
5,801,814 distinct bases after the 96 progression primes through 32 bits.
The bases range from 482742300438604755457103995239914241366712910426
to 594974170972042513183806299452084350341764612634. Directed logarithms
give 100,000,000 to 100,190,385 digits for \(C^{2^{21}}+1\). The minimum
\(Q/C^2\) is 5450.00031058. Direct exponentiation checked one eligible
position in each row, including 477 removals. The modular join skipped
1,169 zero column keys and 492 zero row keys. Another implementation
inverted the opposite axis and reproduced both complete mask hashes.
Rows use greedy order with 335 bytes each, little endian, largest
triple at bit zero. The hashes below cover distinct and live masks.

~~~text
6d96e8aa86aaa09a809f5c2561418043e312e4e28098d7b7fc324ebcef2d503f
01951c72c65dd630f4901a1462c95ba81b7b9d22f7fa45d90dc4578d4ad49312
~~~

An independent combinatorial rank \(\sum_{i=1}^5 {a_i\choose i}\)
for increasing zero-based field indices verified the first owner of
every admissible cell within each d. The live population contains
848,547 distinct five-sets A, each appearing at \(m_A\le30\)
multipliers. The second and fourth power sums of the multiplicities
are \(B=42,207,125\) and \(D_4=8,699,330,681\).

At \(82+\log_2(5/4)\) the first sample yielded 38,601 probable-prime
passes and 19,138 compatible signs, giving upper count 20,173.
The independent sample had 38,550 passes and 19,161 compatible signs,
giving 20,157. Both used 51 bands. The lower model means are
1,760,719.94 and 1,762,092.00 under the [sign assumptions](gfn_aligned_octet_supply.md#conditional-deep-supply),
with combined sampling risk bounded by \(e^{-27}+e^{-25}<10^{-10}\).
The odd part of d enters the Jacobi symbol with multiplicity.
The power of two has positive sign. The independent implementation
also used the full even radix for direct Euler checks.

At 234,858,361,249 windows the effective depth is 81.77300000000408.
For pricing retain the lower diagnostic mean
\(\mu_0=.90\cdot32\cdot4,701,323/b=1,655,780.05454\).
Actual deep survival and the subsequent chance of primality are unknown.

### Dependence on repeated five-sets

Condition on the translations from d at each progression prime through
the screening depth. Each A has a uniform higher coordinate modulo k
under the model. All its compatible cells have hit probability \(1/k\),
so the conditional mean is invariant under these translations.
The [incidence argument](gfn_aligned_octet_moment.md#which-repeated-residues-matter)
gives pairwise and triple independence across distinct five-sets.
Within A its count lies in \([0,m_A]\), giving total variance at
most \(B/4\). The variance-only quotas are 1,600,072 and 1,616,264.

For a sharper calculation use the centered group counts. Each fourth
moment is bounded by \(m_A^4/4\) by multiplying its variance by
\(m_A^2\). Double pairs contribute at most \(3(B^2-D_4)/16\).
For four distinct groups expand over all choices of d. The only
exceptional four-sets have empty symmetric difference, and each
choice has joint error at most \(1/(2\cdot1023^2)\). In the
[pair count](gfn_aligned_octet_moment.md#counting-exceptions-without-enumerating-the-grid)
replace \(a_R\) by \(\sum_{A\supseteq R}m_A^2\). Each split now
contributes \(\sum_I m_{R\cup I}m_{T\cup I}\le\sqrt{a_R a_T}\).
The sum over R of size t becomes \({5\choose t}B\). Thus

\[
M_4\le D_4/4+3(B^2-D_4)/16+4652B^2/(2\cdot1023^2).
\]

Use \(27M_4/[256(\mu_0-J)^3]\) for expected shortage at quota J.
After the cutoff assume fresh independent higher coordinates for all
odd primes, including those dividing d. Two distinct jobs with the
same A have distinct odd parts since the multiplier ratio is below two.
Subtracting the two strike equations leaves the difference of their
odd valuations. Its gcd is 1, 2 or 3 for respectively 1,825, 4 or 1
of the 1,830 multiplier pairs. A unit coordinate in A then bounds any
two simultaneous strikes by \(3/k^2\). Different A give \(1/k^2\).
Apply the [late-gate replacement](gfn_aligned_octet_moment.md#a-separate-check-on-the-prime-dependence-assumption)
to a remaining set of at least two jobs. Summing from the first
unscreened k gives a debit below \(3.046\cdot10^{-18}\). The
conditional prime calibration and independent terminal thinning are
still assumptions.

| Density | Jobs | Retry starts | Expected shortage cap | Score one below | Score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,004 | 3,187,193 | .205434 | .50008830550511 | .50008852269006 |
| .99 | 1,616,168 | 3,219,315 | .573500 | .50008857009081 | .50008878509187 |

These quotas match the two historical score targets in
[the direct price comparison](gfn_discovery_direct_price.py).
An independent prefix calculation reproduced both adjacent scores.

## Arithmetic and restart checks

Write \(n=2^{21}, C=dS, Q=ST\). Let J shift one digit forward
with negation on wrap. Given a square coefficient c, reconstruct
\(r=\sum_i u_i k_i S/q_i,\ b=(c-r)/S,\ D=dr+Jb\), where every
cofactor and multiplier \(k_i\) is odd. Off-diagonal terms pair up.
The parity of c is zero at odd positions and the XOR of the two
opposite input digit parities at even positions. Thus the parity of b
is the parity of c XOR the low bits of the five u words. Move the
first transfer word by one field modulus toward zero on a parity
mismatch, subtracting at zero. Its magnitude is at most the larger
of its previous magnitude and the modulus.
The incoming bit gives the parity of D because d is even.

For the raw six-word projection let z be the floor of the estimated
quotient. The two possible lift levels are \(-z\) and \(-z-1\).
Select the one whose parity XOR the six v bits gives the incoming
bit. For output \(aD-Ch+Jh\), with a odd, the new bit is the
incoming bit XOR the previous h bit. Keep input and output bit maps
separate during a square. The [integer checks](gfn_discovery_parity_check.py)
bound the lift including estimation error by .995087204 and the final
error by .000007683. The independent 13-bit midpoint span-risk bound
is below \(7.462\cdot10^{-12}\) at 5450. All 60 reduced-ring squares
passed, including 1,112 retags. Ordinary nearest rounding missed
158 lifts and changing parity missed all 2,240 tested positions.

The [full-length CPU replay](gfn_discovery_parity_transform.py)
used the shifted last fold with quotient \(((x\mathbin{>>}29)+1)
\mathbin{>>}1\) and the real scaled octet coefficients. All
25,165,824 outputs agreed within the signed bounds under Clang
undefined-behavior sanitization. An erroneous scale changed all
positions and an altered root changed 1,835,008 per field.

On restart the [variable multiplier oracle](gfn_discovery_parity_bridge.py)
computes one residue \(z=x\bmod 2d\) from the six ordinary terms
and their actual cofactor weights. Put \(v=[z]_d\) centered.
The restored digit is \(e=(x-v)/d+S J^{-1}v\). Its bit is
the parity of \((z-v)/d\) XOR the low bit of \(J^{-1}v\).
Using the old nine-bit mask missed 1,819 of 2,196 imports.
Omitting the quotient bit missed 1,063. The corrected imports
passed across all 61 multipliers and 122 incorrect wraps failed.
For the five-term half-shift projection AM-GM gives mean field
above 945,000,000. The absolute projection error is below .353462.
For midpoint r at threshold t, compare the sign of
\(16384 U + [16384(k-dt)+d(r/4)]S\) for \(e=U+kS\).
The 3,904 redraws included 1,464 exact fallbacks, changing 766
estimates on deliberately near-boundary inputs.

## Proof and elapsed-time threshold

Let \(d=2^su\) with u odd and \(M=C^n\). Keep each of the five
large \(q^2\) sides and the least power \(w_r\ge2^{37}\) for
each distinct odd prime dividing u. The total side count is
five, six or seven for 1, 38 or 22 multipliers. With
\(W=S^2\prod w_r\), test \(H=3^{M/(2W)}\) for the full sign
\(H^W=-1\) and every complement \(H^{W/w}\ne-1\bmod(M+1)\).
The index bound \(S\prod(w_r/r)<2^{224}\) suffices for the
[order proof](gfn_order_remainders.md#a-deterministic-order-bound).
The uniform nonsquare miss ceiling is \(1.381\cdot10^{-11}\).
The fixed witness three retains the earlier assumed allowance.

The [pricing driver](gfn_discovery_parity_price.py) checks each d
at both surviving extrema. The mixed phase has
\(\lfloor\log_2(u^nS^{n-2}/\prod w_r)\rfloor\) steps followed
by \(sn-1\) plain steps. Total length ranges from 332,192,429
to 332,824,911. At most 330,727,760 mixed steps fit inside
316 full spans, even when the plain suffix has only 2,097,151
steps. At the inherited phase rates the maximum charge occurs
at d = 544 with 322,309,350 mixed and 10,485,759 plain steps.
All terminal branches matched direct powers. The maximum joint
terminal fee is 23.362664 seconds per copy. Independent replay
uses twelve ordinary fields and at most 27,564,743 window products.
Charge 2,915,382.957011 seconds per replay, 164 replays, 41
recoveries, 12,000 terminal retries and 100 T4-years for audit.

| Modeled cost or threshold | Nominal | .99 density |
| --- | ---: | ---: |
| Earlier conditional budget, T4-years | 112,535.808 | 113,653.136 |
| New grid at transferred phase prices | 115,983.717 | 117,127.188 |
| Uniform phase reduction to tie | 3.132039% | 3.124224% |
| At hypothetical 5% phase reduction | 110,479.460 | 111,567.325 |
| Total reduction at 5% | 1.827283% | 1.835243% |
| Adverse uniform reduction to tie | 3.761926% | 3.748038% |
| Adverse total at 5%, T4-years | 111,172.873 | 112,260.988 |
| Adverse total reduction at 5% | 1.211112% | 1.224909% |

The scaled screen costs 2,674.510831 T4-years. The adverse case
adds 25% to this plus 1,527.2131 ms per primary span and premium
retry. An independent scalar replay reproduced the tables. The
5% assumption requires a complete phase measurement covering the
transforms, carry, parity traffic, synchronization and exits.
The integrated GPU test and independent replay remain open.
Credited elapsed saving is 0%. No qualifying prime was found.

## Reproduction

Run each of the following with the same low-priority prefix in
[the octet census](gfn_aligned_octet_axes.md#reproduction).
The price run includes the grid and harmonic test. The transform
run uses Clang and a temporary build directory.

~~~text
gfn_discovery_parity_check.py
gfn_discovery_parity_price.py
gfn_discovery_parity_transform.py
gfn_discovery_parity_bridge.py
gfn_aligned_octet_moment.py
~~~

These five runs used 21.35 CPU seconds and 79.72 summed wall
seconds with peak 183,173,120 bytes on the M4. The separate grid
run and initial bridge pilot used 9.82 CPU seconds and 33.14 summed
wall seconds. Independent census, sign and price replays used
additional time. The read-only Colab meter showed zero assignments
and zero CU/hour. No device allocation for this study.
