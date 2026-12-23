# Two probes using only six terminal word products

## Protocol before testing · December 21, 2026

Try estimating a real fraction in the
[shift-four terminal join](gfn_theta_unit_screen.md)
instead of completing the residue. The three 29-bit digits
of the existing inputs permit dropping two entire diagonals.
Use \(b=2^{29}\), \(q<2^{84}=b^3/8\), \(X,Y<q\)
and a common uniform scale S modulo q. Precompute
\(P=\lfloor b^7 S/q\rfloor\), then approximate
\(b^4 SX/q\) by the top four relevant digits of XP
after dropping diagonals zero and one and adding two
after the shift. At the final multiplication keep only
diagonals two and three. Try two versions.

* Use three full products and three low products, with
  bias three and a 26-bit tag. Require all true hits to
  match one of just two probes. Bound false confirmations
  for prime and composite q and walked links separately.
* Keep only the high part of each product in diagonal
  two via three-bit preshifts. Try bias six and a 25-bit
  tag. Charge the resulting increase in false matches
  against three high and three low products. Check the
  possibility of using 26-bit tags with compensation or
  shifting the split between the terminal digits.
* Check both direct fractions and a division-free setup
  using a 203-bit modular inverse. Test every q in the
  [previous six panels](gfn_theta_unit_screen.md#offline-checks-and-cost),
  including the composite, with new common scales. Compare
  every hit against exact keys and all signed errors against
  rational bounds. Include zero, unit, maximum and randomly
  chosen scales, carry boundaries, and planted hits of each
  ambiguity sign. Reject the implementation on a lost hit.
  Test that a single probe or dropping the error correction
  can fail. Replay both the previous and new terminal counts
  on the same cache graph. No throughput extrapolation.
  Limit the initial runs to three local CPU seconds and
  exclude GPU and cloud use.

### Before the first run, higher precision with high-only products

Preshift **both** operands by three for each high product
in diagonal two. Each now returns the integer part in
eighths of one output unit. Keep just the first preshift
on the low products. At 26 bits try a constant bias of
24 eighths. At 27 bits use the sum of the four lowest
digits of v and Y divided by \(2^{27}\), floored, plus
six in eighths. For any two digit fractions a and c the
difference \((a+c)/2-ac\) is between zero and one half.
Require the higher precision without an extra product,
a carried addition or a third probe. Include direct
failures for naïvely applying the same rule above
27 bits. Compare against the exact cached join and an
independent [packed product derivation](gfn_theta_fraction_audit.md).

### Extension after the first scaled checks

The first six joins passed. Run the same panels again
with one shared uniform 87-bit seed, using that seed as
the **three low digits of P**. The parallel
[limb implementation](gfn_theta_unit_limb.md) suggested
this change for the modular estimator. Here solve
\(Pq+r=S b^7\) with \(0\le r<b^3\), allowing r above q.
Predict all four two-probe guarantees still hold with
the same biases, including the 27-bit high-only variant.
Require proof of the small endpoint slack. Implement
the seven-digit stream via the ceiling of the seed
product divided by \(b^3\), using \(2-q\) as the
single-digit inverse. Compare the stream to exact
division and inverse setup at zero, maximum and random
seeds. Check failures of replacing the ceiling by a
floor and of dropping the final carry in the stream.
Reprice false positives and link walks for the new
bounded grid distribution. Keep the first-scale run
reproducible independently.

## A 27-bit tag with three high and three low products

In this section \(L=2^{23}\) and the shift is four.
The [original cache](gfn_theta_unit_screen.md#rule-and-proof)
supplies two terminal operands X and Y per axis output,
both below \(q=1+2^{24}k<2^{84}\). The products on the
two axes are congruent modulo q to \(R^2x^L\) and
\(R^2(16y)^{-L}\) with \(R=b^3,\ b=2^{29}\).
The unit check precedes this join. A genuine strike gives
\(X_\ell Y_\ell+X_rY_r=0\bmod q\). It suffices to locate
those pairs for exact confirmation. The algorithm needs
only the three existing input digits per operand.

Choose one common P with seven base-b digits and
\[
       Pq+r=S b^7,\qquad 0\le r<R .
\]
For a uniform S modulo q take the ordinary floor quotient
with \(r<q\). The cheaper streamed alternative below
permits the larger remainder. For each chosen X, denote
digits by lower-case letters with index zero at the
low end and set
\[
 F=\sum_{2\le i+j\le6}x_i p_j b^{i+j-3},\qquad
 v=(\lfloor F\rfloor+2)\bmod b^4.
\]
Use three products in each of five diagonals, placing
\(2b\) in the initial accumulator. Each sum fits in
64 bits. Only low words matter in the last diagonal.
Each selected X shares v over its terminal products.

For each output compute the following **unsigned**
32-bit quantities, allowing wrap in the additions.
Here \(\operatorname{hi},\operatorname{lo}\) return the
upper and lower 32 bits of an unsigned word product.
\[
 \begin{aligned}
 H&=\sum_{i+j=2}\operatorname{hi}(8v_i,8y_j),\\
 J&=\sum_{i+j=3}\operatorname{lo}(8v_i,y_j),\\
 K&=\lfloor(v_0+v_1+y_0+y_1)/2^{27}\rfloor+6,\\
 t&=((H+J+K)\bmod2^{32})\ \mathrm{div}\ 32 .
 \end{aligned}
\]
Every preshift fits, as does the four-digit sum in K.
The top 11 tag bits after a common rotation select
a bucket. Store the remaining 16 bits with a 12-bit
link. Query both \(-t_r\) and \(-t_r-1\) modulo
\(D=2^{27}\), using the same rotation, and visit
a common bucket just once. A matching tag schedules
the original exact modular check.

### Proof with the larger remainder

All congruences between reals below denote exact integer
multiples of the modulus. For any two digit lists write
\[
 e(x,p)=(x_0p_1+x_1p_0)/b^2+x_0p_0/b^3
       \le (1-1/b)^2(2+1/b)<2.
\]
Removing the higher multiples of \(b^4\) gives
\[
 b^4 SX/q\equiv v+\alpha\bmod b^4,\qquad
 \alpha=\{F\}+e(x,p)+rX/(qb^3)-2\in[-2,2).
\]
The final term in the error is small since \(r<R\)
and \(X<q\). Thus \(|\alpha Y/b^3|<1/4\).
The high products retain the integer part in eighths,
as \(64/2^{32}=8/b\). For some \(0\le\lambda<3/8\),
\[
 b SXY/q\equiv (H+J)/8+\lambda+e(v,y)+\alpha Y/b^3
       \pmod b .
\]

Let \(A=(v_0+v_1+y_0+y_1)/(2b)\). Then
\(0\le A-e(v,y)\le1\). Indeed for two digit fractions
a and c in \([0,1-1/b]\), the difference
\((a+c)/2-ac\) is at most \(1/2\) and at least
\((a+c)/(2b)\). Sum this on the two crossed pairs.
The lower bound covers even the extra \(v_0y_0/b^3\),
using \(2ac\le a+c\) on the two low fractions.
This endpoint matters when r can exceed q.

Write \(K/8=A-\xi+3/4,\ 0\le\xi<1/8\).
The biased estimate \((H+J+K)/8\) therefore exceeds
the ideal value modulo b by
\[
 0<3/4-\xi+A-e(v,y)-\lambda-\alpha Y/b^3<2 .
\]
After dividing by four, each ideal value has a positive
error less than one half. For a true hit the two ideal
values sum to a multiple of D. Flooring separately
therefore gives only the residues zero and minus one.
This includes composite q, a common scale of zero and
all boundary carries. Correctness is deterministic.

The 26-bit high-only version replaces K by 24 and
shifts by six. Its phase error before the final
division lies in \((3-2-3/8-1/4,3+1/4)\subset(0,4)\).
Retaining the full diagonal two removes \(\lambda\)
and gives another 26-bit control. The 25-bit version
uses three individual high products in whole units,
so the lost fraction is below three. A bias of six
then gives error between zero and eight. The
[independent full diagonal audit](gfn_theta_fraction_audit.md)
gives alternative 27- and 28-bit formulas, including
a two-XOR correction, and a seven-product 29-bit rule.
Its tighter bounds use \(r<q\).

## No division in setup

Choose one uniform 87-bit A as the three low digits
of P, independently of a uniform rotation. Here A
denotes the seed. Put \(r=(-qA)\bmod R\), uniform
on the same range because q is odd. Accumulate the
three low diagonals of qA with \(b-1\) added in
each column. This supplies the carry from adding
\(R-1\), equivalent to rounding up at the third
digit. For each subsequent column i from three
through six, choose
\[
 p_i=-(\mathrm{carry}+q_1p_{i-1}+q_2p_{i-2})(2-q_0)
                       \bmod b .
\]
Since \(2^{24}\mid q-1\), \(2-q_0\) is the inverse
of \(q_0\) modulo b. Add \(q_0p_i\) and propagate
the carry except on the last column. Thus \(Pq+r\)
is an exact multiple of \(b^7\), even for A zero.
The low three columns cost six full products. The next
three cost nine full and three low products, the last
three low. In total this is 21 products **once per q**
if the setup is shared. Repeating setup in every
lane would change the count. This adapts the
[streamed modular construction](gfn_theta_unit_limb.md).

### Accidental matches

With \(g=\gcd(q,X_\ell Y_\ell+X_rY_r),\ h=q/g>1\),
we have \(h\ge2^{24}+1\) from the order of \(16xy\)
at every prime dividing g and the progression of q.
The ideal sum in tag units modulo D is distributed on
a grid with h points. Uniform S gives uniform points.
With the low-digit seed, \(S=r(b^7)^{-1}\bmod h\),
so each point has probability at most \(1/h+1/R\).
A false confirmation requires this grid value within
two of zero. The [rotation integral](gfn_theta_fraction_audit.md#bounds-for-the-two-probe-walk)
also bounds visits to nonhit links. For a given q the
two expected counts are bounded respectively by
\[
  5760000(1+h/R)(1/h+4/D),\qquad
  5760000(1+h/R)(1/h+4/D+1/2048),
\]
using the maximum over relevant nonhit h for each.
Drop the \(1+h/R\) factor for truly uniform S. At
27 bits and uniform S this gives fewer than .515
false confirmations and 2,813.016 nonhit link visits.
For the seeded version, \(h/R<1/8\) gives fewer
than .580 and 3,164.644 respectively. For prime
q above \(2^{72}\), the respective false bounds
are .172 and .194. There are 2,400/65,536 expected
extra bucket probes at 27 bits. Seed reuse across q
allows these expectations to be summed. It gives
no independence or bound on an individual run.

## Checks and cost

The [integer replay](gfn_theta_fraction.py) rebuilt the
left and right operands by powering the signed base
products before the final split. It checked each against
the direct modular key. The 24 full joins per setup used
the original six q, all four tag rules and 2,400 by
2,400 possible pairs per join. Each match set agreed
with exact keys. The 42 and one real hits at the two
lowest widths were recovered by every rule. The other
four positions had no real hits. The 25-bit uniform
version scheduled two false confirmations. Every
other replay scheduled zero false confirmations.

| Width | Uniform S, 27-bit links | Shared seed, 27-bit links |
| ---: | ---: | ---: |
| 41 | 2,899 | 2,867 |
| 46 | 2,788 | 2,851 |
| 73 | 2,904 | 2,858 |
| 79 | 2,862 | 2,773 |
| 84 prime | 2,864 | 2,847 |
| 84 composite | 2,869 | 2,816 |

The common low seed was 136272719236873195021465287.
All 2,394 additional boundary products passed at 266
stream setups. Rounding down at the third digit or
dropping the last carry would have changed 259 setups
each. On 3,025 planted complementary pairs the 27-bit
rule gave 2,102 zero and 923 minus-one sums. Removing
the entire correction lost 516 pairs. Raising the
same rule to 28 bits lost 311. This test concerns
arithmetic only. The q panels reuse the earlier
fixtures, with no independence claim about prime
density or transfer from smaller candidates.

At the established 242 plus 262 chosen cache slots,
the count is \(504\cdot15+4800\cdot6=36,360\) word
products before setup. The previous truncated join
uses 52,272 and the ordinary path 115,200. Counting
one setup on each side, the change is 115,212 to
**36,381**, down **68.4226%**. Against the entire
312,393-product counted subset of the passing wave
it saves 78,831, or **25.2346%**. This counts one
digit pair regardless of full, high or low output.
It excludes shifts, adds, cache layout, synchronization,
occupancy, walks, exact confirmations and the other
steps of the screen. The 32,548 / 31,320 byte packed
footprints still need a real slot schedule.

Under the [extended screen projection](gfn_wave_extend.md#matched-discovery-and-proof-budgets)
the variable high-screen charge is
\(1429.158890+428.915212=1858.074102\) T4-years.
If the entire variable charge fell in proportion to
that counted subset, with no new overhead, the gain
would be 468.88 T4-years, .4161% or 1.00418× nominally.
A measured reduction over 6.126% on the whole variable
charge would save .1% of the total at both densities
assuming zero extra setup. **Credit zero** until a
complete paired implementation is timed. A free high
screen alone would still leave more than 110,000
T4-years of the conditional discovery and proof budget.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_fraction.py
~~~

The initial and extended M4 replays used .95 and 1.09
CPU seconds, 2.10 elapsed combined, peak 75,612,160
bytes. No GPU or cloud. No target primality labels,
learned features, model training or missed candidates
in the arithmetic checks. The full campaign still
requires the conditional prime calibration, supply,
timings, deterministic proof and independent replay.

### Independent word replay

An [unsigned C++ implementation](gfn_theta_unit_limb.md#fraction-result)
using a fresh common seed reproduced all 28,800 output
words against an independent integer oracle, checked
1,752 further complementary pairs and forced both
bucket wraps. It kept the 43 genuine hits. One natural
false proposal at q equal to 12089258196146291830947841
was rejected by direct powering. This illustrates why
the confirmation step remains in the price. The
independent totals are 6,063 full, 14,400 high and
15,918 low products. Its 360.64 T4-year sensitivity
uses the original high-screen interval. The 468.88
calculation above includes the new interval as well.
