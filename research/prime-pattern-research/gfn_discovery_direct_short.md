# Absorbing the seven-word carry weights in the last inverse join

## Protocol · December 21, 2026

The [raw two-way carry](gfn_discovery_direct_raw.md) charges
eleven explicit recovery products at three one-word multiplies
each. Test two signed nearest products in each final butterfly
instead of the existing centered sum and one rounded product.
Use the [shifted octet](gfn_aligned_octet_shift.md) orientation
and the five variable and six fixed factors of the 5,300-key grid.
The weights in the two groups differ by one power of \(2^{32}\)
as well as their cofactor. The control uses the same grid, sieve,
radix, guard, multipliers, draws and stored scale. No label fits
or extra candidate selection enter this arithmetic test.

* Bound both orientations over all 115 variable primes and six
  fixed primes. Test the uniform maximum first. If too wide,
  bound the first conversion separately on the full triple and
  pair axes using the exact fixed-field coefficients. Reject
  any signed-word overflow, unreachable proof of the lift,
  projection error at least \(4/65536\) or unbounded final
  signed dot. Check the six-word first exchange, including
  opposite halves at seams, and keep the low projection wide.
* Use Random(20261221360), the two archived endpoint radices
  and the maximum-overlap example. Exercise guard extrema,
  both orientations, arbitrary signed representatives from
  the inverse envelope and signed wraps. Test lengths 8 and
  32 over eight updates alternating 1 and 3 on half-radix,
  negative-unit and randomized starts. Compare the modular
  integer with the original raw carry and direct modular
  powering. Damage the upper sign and the extra fixed-field
  scale. Reject on any mismatch or ineffective fault control.
* Price the additional final roots and removed recoveries at
  the [matched campaign](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
  rates with both wide-product prices. Retain all prior
  proof, retry and audit charges. Require a separate physical
  review and timing before attributing any elapsed gain.
  Use one priority-19 local thread, no accelerator or cloud.

### Extension after the first range pilot

The two-root transfer bound passed even with the uniform
maximum. A stronger hypothesis is that every stored field
can absorb its weight into the **square of the input scale**.
If the needed coefficient is a nonsquare, multiply its CRT
cofactor by the least positive quadratic nonresidue and divide
the word by the same factor. Fold those factors into the matrix
and projection constants, changing the representative of the
integer lift. Test the finite prime inventory for the largest
needed factors, signed bounds and source cost. Use a single
center correction on the final sum, retain the original
difference product and charge any renewed centering on the
six intermediate words. For this extension include a missing
cofactor and a missing stored scale among the fault controls.
Require reversible ordinary checkpoint conversion with no new
per-coordinate products and price the plan preparation separately.

### Extension before physical replay

The absolute output bound with all six v words raw is slightly
above a modulus on the five variable planes. Test a relaxed
\(17q/16\) input envelope. The first two cheap folds should
give \(21q/16\) and \(25q/16\) before a full fold restores
the previous induction. Normalize oversized variable words
before checking the boundary. Test both extreme signs in each
of the five fields at each radix. The short random panel
produced no oversized word. Feed deliberate extremes to the
actual shifted transform at physical length under UBSan on a
weak variable prime and the fixed prime with least nonresidue
29. Require a direct integer check at every output and detection
of a changed terminal root and a fourfold scale error.

## Two ways to remove the recoveries

Use the [two-way identities](gfn_discovery_direct_gain.md#rotation-and-change-of-scale)
with \(C=512S,\ S=\prod s_i,\ T=\prod t_j,\ R=2^{32}\),
\(S_i=S/s_i,\ T_j=T/t_j,\ m=2^{21}/8\). The signed shift J
wraps with a minus sign. A stored digit e represents the
desired scalar divided by 512. Each field stores \(\sigma_q e\).
The octet square, including the unnormalized inverse, gives
\(m\sigma_q^2 c/R\) on convolution coefficient c.

**Two final roots.** Keep \(\sigma_q=R^{-2}\). The lower
shifted sum and the oriented difference use nearest products
with weights \(w,\psi w\) for the existing fourth root \(\psi\).
Choose \(w=R^5/(m S_i)\) on the five variable fields and
\(w=R^6/(m S T_j)\) on the six fixed fields. Both halves
give exactly the desired congruences. The second root costs
an extra 16.5 one-word products per coordinate over the eleven
fields and removes 33 from the carry.

**One final root.** Adapt the [byte-panel scale](gfn_byte_scale.md#a-different-input-scale-removes-eleven-recoveries)
to the two distinct CRT denominators. For every variable and
fixed prime respectively choose

\[
 \sigma_{s_i}^2=\frac{R}{m k_i S_i},\qquad
 \sigma_{t_j}^2=\frac{R^2}{m l_j S T_j}.
\]

Use \(k_i,l_j=1\) when the unadjusted target is a square.
Otherwise choose the least positive nonsquare in that field.
Dividing a nonsquare by a nonsquare gives a square. Choose the
smaller root deterministically. The 121 primes have least
nonsquares 3, 5, 7, 11, 13, 17 and 29 with respective counts
60, 28, 17, 10, 4, 1 and 1. The six fixed primes have
limits 3, 3, 3, 7, 3 and 29. For example the largest sampled
S requires 29 on the last prime. Setting every factor to one
would leave this field without a valid square root.

Keep the oriented rounded difference product. Apply one
conditional correction by \(\pm q\) to the shifted sum when
it lies outside \([-q/2,q/2]\). Write \(U_i=k_i S_i\) and
\(D_j=l_j T_j\). The join directly gives \(u_i=c/U_i\)
and \(w_j=Rc/(S D_j)\) in their fields. With M the field
Montgomery reduction and brackets for centered constants,

\[
\begin{aligned}
r&=\sum_i u_i U_i,& b&=(c-r)/S,& d&=512r+Jb,\\
p_j&=M(\sum_i u_i[R^2 U_i/(S D_j)]_{t_j}),&
v_j&=M(p_j[C]_{t_j}+J(w_j-p_j)).
\end{aligned}
\]

Each \(s_i\) divides \(c-r\) since every other \(U\) vanishes
there. Thus b is integral. The first matrix gives
\(p_j=Rr/(S D_j)\), so \(v_j=d/D_j\bmod t_j\).
Consequently \(d=\sum v_j D_j+\lambda T\) with integer
\(\lambda\). Apply the [two-word projection](gfn_discovery_direct_gain.md#a-two-word-projection)
with \(D_j\) replacing \(T_j\) in its six rounded coefficients,
keeping \(\mu=aT/C\). The two transfers are six words
\(w_j-p_j\) and one scalar h. In every emission row multiply
the usual integer coefficients by \(R\sigma_q\) before
centering the constants. Use \(a D_j\) wherever \(aT_j\)
appeared. M then emits \(\sigma_q e\) for
\(e=ad-Ch+Jh\). Since \(d-512c=(J-C)b\), evaluating at C
preserves the required scalar law at both multipliers.

## Signed ranges

The [last inverse pairing](gfn_aligned_octet_shift.md#reachable-range-proof)
gives an absolute input limit \(X_q=\lfloor3q/2\rfloor\)
when \(5q\ge R\), \(\lfloor15q/8\rfloor\) otherwise.
Use unsigned addition and subtraction before interpreting
the shifted sum as signed. With centered weight w and
\(W=[Rw/q]\) rounded to nearest, the returned integer
\(xw-q[xW/R]\) has magnitude at most
\(q/2+X_q q/(2R)\). One correction on the lower sum
has magnitude at most \(\max(q/2,X_q-q)\). Thus either
method permits

\[
 A_q=\max\{X_q-q,\lfloor(qR+X_q q)/(2R)\rfloor\}.
\]

The maximum is 856,851,200 on variable primes and
875,759,024 on fixed primes. A proposed alternate lower
fold uses \(j=((x\gg29)+1)\gg1,\ z=x-jq\) with arithmetic
shifts. For each q test \(\pm X_q\) and both neighbors
of every jump \(k2^{30}+2^{29}\) in the interval.
The absolute value of an affine function on each piece is
maximal at an endpoint. All **882** endpoints passed.
The peak is 842,006,530 at q=1,226,309,633 and
x=1,610,612,736. At q=850,395,137 and x=1,594,490,881
the magnitude 744,095,744 attains the bound. Compute
the multiply and subtraction in unsigned words since
\(2q\) can exceed INT_MAX.

Put \(A=\max_i A_{s_i}\). For each \(t=t_j\) the successive
bounds are

\[
 P_t=\left\lfloor t/2+5A\lfloor t/2\rfloor/R\right\rfloor,
\quad Z_t=P_t+A_t,\quad
 V_t=\left\lfloor t/2+(P_t\lfloor t/2\rfloor+Z_t)/R\right\rfloor .
\]

They peak at 1,224,780,474 for p, **2,100,539,498** for
either sign of the first transfer and 788,005,984 for raw v.
These estimates allow opposite orientations across the seam.
Maximize \(\sum k_i A_{s_i}/s_i\) separately over all 3,350
triples and 1,950 pairs using each prime's least nonsquare.
Adding both maxima bounds \(|r/S|\) by 49.334778 even
when the pair and triple cannot be combined. Consequently
\[
 |d/T|<.495+49.334778(1+512S)/T<.495008798 .
\]
The upper bound on \(|h|\) becomes 10,034,966.

With raw v let \(Y=\sum l_j V_{t_j}/t_j,\ D=\sum V_{t_j}\).
Then \(Y<30.774684\) and \(|\lambda|\le31\). With
\(L=2^{24},\ P=1+D/(2L)+D/(2L^2)\), the error in locating
the lift is bounded by \(P/\mu+(\mu Y+P)/(2L^2)\), below
.000026201. Together with the bound on \(|d/T|\) this gives
the unique nearest integer. The floor argument error is at
most \(D/(2L^2)+31/(2L)+\mu/(C-1)<.000009252<4/65536\).
The [interior-draw proof](gfn_midpoint_guard.md#interior-draws-close-the-signed-exit)
then gives \(|e|\le C\). The [checker](gfn_discovery_direct_short.py)
uses rational bounds on paired operands, high and low dots,
the full reciprocal product, shift and correction. Preserve
the wide low contribution until combined with the high dot.

For the final variable dot use the conservative absolute
mass \(D+|\lambda|+2\max|h|\), multiplied by \(\lfloor q/2\rfloor\).
Centering just the first three v gives mass 4,186,380,240
below R. The first two alone give 4,358,995,960 above R,
so this argument cannot certify that option. Keeping all
six raw gives **4,708,250,057**, below \(9R/8\). The
Montgomery result then has magnitude below \(17q/16\).
The three-term fixed-field dots still give magnitude below q.

For \(1\le d\le25/16\), adding q to a negative word of
magnitude at most \(dq\) puts the result in
\([(1-d)q,dq]\). The biased product of any signed input
is in \((-q/4,5q/4)\). Starting with \(d=17/16\), the
two initial cheap splits therefore give absolute limits
\(21q/16,25q/16\), still signed. The latter is inside
the input domain of the next full fold on every prime.
The original induction then applies. This argument requires
the two initial cheap splits of the specified shift kernel.

## Boundary and tests

Before export or redraw validate the physical interval and
correct each oversized variable word by one signed q, including
exact \(\pm q\). This needs at most five corrections on a
boundary. For the [scale bridge](gfn_discovery_scale_bridge.md#seven-word-exchange-and-checkpoint-scale)
replace \(R^2/S_i\) and \(R^2/S\) by \(1/(\sigma_{s_i}S_i)\)
and \(1/(\sigma_{t_1}S)\). Use \(\sigma_q/512\) for import
and \(\sigma_q\) in the redraw offsets. Each substitution
fits the old centered constants. An independent checker can
regenerate the deterministic scales and fold their inverses
into the existing verification coefficients. The driver
converts to the older verifier's convention explicitly in
the test oracle. The production bridge still needs pricing.

The two-root arm and the three-correction and raw one-root
arms each passed **3,072 coordinates, 33,792 inverse words,
144 linked updates and 36 export/import/redraw continuations**.
The reference used the original raw carry with the same
integer coefficients and draws. The two one-root arms
reached lift magnitudes 18 and 17. Each distinguished 11,192
missing cofactor, 12,996 missing fixed-scale, 11,547 reversed
upper and 23,586 wrong output-scale congruences. No oversized
emitted word arose naturally. Thirty synthetic extremes
passed the boundary, and three out-of-range inputs were rejected.

The physical 18-level replay exercised the actual one-root
centered-sum transform at length \(2^{21}\) under Clang UBSan.
The independent oracle uses a geometric sequence plus three
perturbations, two chosen to hit \(\pm\lfloor17q/16\rfloor\)
at input. The fixed field received the same deliberately
widened stress as the variable field.

| q | Inputs of magnitude at least q | Peak shifted sum | Peak difference | Peak output | Sums above INT_MAX |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 842,530,817 | 262,392 | 844,179,062 | 851,086,442 | 464,943,715 | 0 |
| 1,211,105,281 | 262,401 | 1,367,722,086 | 1,358,724,161 | 641,221,126 | 28,215 |

All **4,194,304** outputs passed. A fourfold scale error
failed on every word. Changing one terminal root altered
3,670,016 words. The physical check covers individual
transforms. A complete eleven-plane physical trajectory
remains open.

An independent reviewer checked all 33 scale identities at
the three radices and used direct integer floors with
Random(20261221461). Of 810 redraw floors, 496 differed from
the fast estimate and were resolved by exact fallback.
All 2,430 refreshes, 532 oversized or exact-modulus words,
three 16-word exports and 96 import coordinates passed.
Old verification weights disagreed on all 804 nonzero cases.

## Source-price sensitivity

The [forwarded tariff](gfn_discovery_direct_gain.md#work-and-validation)
is 963.5625 or 1,099.0625 per coordinate at wide price 1 or 2.
The seven-word carry already saves 13 or 28. The two-root
version removes another 16.5. The single-root version removes
33, bringing the totals to **917.5625 or 1,038.0625** and the
cuts to **4.7739508% or 5.5501848%**. This counts products.
It omits the change from one signed correction to a two-sided
comparison on 5.5 sums per coordinate, three optional v
corrections, memory effects and scheduling. The alternate
shifted sum adds 5.5 products at this tariff.

Keep the [matched screen, retries, proof and independent verification](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds).
There are 4,301,440 measured 32-bit survivors of 5,312,089,
with 1,632,829.50 modeled survivors at 81.773 bits as a mean
floor. The 1,600,003 / 1,616,167 primaries and 3,187,191 /
3,219,313 retry starts give conditional scores .5000883668069
and .5000887236915. Allow one extra second per primary for
the 11 field scale selections, roots and reweighted constants
as a sensitivity. Transfer the cuts only to 32/33 mixed
and 31/32 plain updates, keeping ordinary exits at full cost.
No new label, training or inference cost arises.

| Late fee | Wide price | Nominal / .99 T4-years | Saved vs current nominal / .99 | Speedup nominal / .99 |
| ---: | ---: | ---: | ---: | ---: |
| .62 | 1 | 109,879.861 / 110,971.869 | 2.35061% / 2.34978% | 1.02407× / 1.02406× |
| .62 | 2 | 109,051.257 / 110,134.894 | 3.08698% / 3.08628% | 1.03185× / 1.03185× |
| 1 | 1 | 110,864.381 / 111,956.389 | 1.47567% / 1.48344% | 1.01498× / 1.01506× |
| 1 | 2 | 110,035.776 / 111,119.413 | 2.21205% / 2.21994% | 1.02262× / 1.02270× |

At full screen fee the omitted internal work could consume
14.989 / 15.065 units at price 1 or 25.628 / 25.715 at
price 2 before reaching the current budget. The independent
price calculation reproduced these figures. These optimistic
ratios assume the whole internal step follows product count.
Use the [matched compiled loop](gfn_discovery_direct_kernel.md)
to evaluate dispatch and correction costs separately. Adding
the two estimates would count the same arithmetic twice.
Native allocation, scheduling, bridge verification, deep
survival and discovery rates remain unmeasured. Credit 0%
elapsed gain, 1×. Retain 112,524.879600 / 113,642.206628
T4-years at 50.008836246% / 50.008867697% modeled odds.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_short.py
~~~

Final priority-19 M4 replay used 3.88 CPU / 4.31 elapsed
seconds and 163,528,704 bytes peak RSS. Including the range
pilots and initial replays gives 13.99 CPU / 15.70 elapsed
seconds, peak 163,594,240 bytes. The independent bridge and
price checks used 1.82 CPU / 2.28 elapsed seconds, peak
79,282,176 bytes. No accelerator or cloud work.
