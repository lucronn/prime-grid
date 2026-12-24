# A five-field exit for a ternary prime test

## Protocol before the connected test · December 23, 2026

In the [17-field cube](gfn_discovery_trit_narrow.md) put the five
smallest primes in T and the other twelve in S. Here $B/T$ is
between 66,629 and 82,121. That previously left too many possible
output digits per residue. Test whether we can predict the missing
multiple of T from the **input** carry, and choose its residue
class modulo the trit multiplier $a=1,3,9$. This could remove a
whole set of output reductions and a second predecessor transfer.

* Keep both archived inputs 484 and 538, all 17 original primes,
  the height cap, the $7.5nB^3$ raw cube envelope, and the independent
  13-bit midpoint contract. Use the same proof powers and block
  correction with the new S. Establish signed word, accumulator,
  range, inverse error and lift bounds over the whole specified grid.
  Use $2^{56}$ for one input projection. Approximate the five
  fractions by two grouped sums with coefficients 2 and 37/32
  in units of $2^{-29}$. Check whether one high product suffices
  to predict the correction. Include either sign of every wrap.
* Use seed 20261223211. Check all 27 three-trit words for lengths
  2, 8, 16 and 32. Compare with independent exact integer arithmetic
  and modular powers. Include the two outer draws, manufactured
  near-envelope coefficients of either sign, signed endpoint
  inputs and deliberate changes to wrap, multiplier class, scale
  and reset. Compare with unconstrained nearest rounding and an
  independent reconstruction. Replay the altered field roles in
  the cubic terminals. Charge the new prefix division.
* Price at wide costs 1 and 2 and all relevant crossover points,
  with add fee 0.5. Compare against the earlier 11/6 mixed price
  and matched 15-bit binary allowance. Include the residual
  arithmetic and high multiply. Also charge for the extra shifts
  in a sensitivity check, and give the allowance for any unpriced
  implementation work. Price the block corrections on both archived
  proof lengths. A narrow favorable static count alone earns no
  campaign speed credit. Require matched device and verification
  costs before updating delivery.
* One low-priority CPU thread, public arithmetic fixtures, no new
  candidate outcomes, GPU work or paid compute.

### Extension after the centered test

The first 648 steps passed. The centered lift error bound was
0.455398. Spend part of that margin to remove centering of all
12 inputs and five exit words. Admit $|u_i|\le s_i$ and raw
$|t_j|\le q_j$ at the last inverse join. Use $2^{55}$ for the
one-dot projection to preserve paired operand widths and $2^{21}$
for the grouped coefficients to allow $|r|\le540$. Test both
signs of noncanonical representatives. Recheck the output bound
and the complete multiplier-class lift before pricing.

Charge a second final root on all five rotation fields in a
conservative comparison. Test direct interpolation on short
rings and signs of the physical terminal root, including all
three incoming scales. Check the full price interval for both
public inputs and add a worst-width comparison across the
radix bank. Separate the cost of applying reset products from
the price of conversion into a different arithmetic format.

### Robustness check after the price comparison

Charging all eight scalar shifts at half price and five extra
final roots gave just 0.000615 units of margin per trit at
wide price 12/11. Charging the resets then cost 0.0232% on
one whole power. Test a sufficient condition for dropping a
second root in a rotation field. For $q=2\bmod 3$ every
nonzero scale has a unique cube root. Absorb it in that
field's output matrix. Validate all such primes and available
terminal widths. Count the guarantees on the original public
5,801,814 distinct bases before deeper screening. Use the least
favorable possible composition of 1,582,313 distinct jobs and
cross-check the histogram separately. Test a **mixed phase
only** conversion so the fast binary suffix keeps its actual
step count. Bound the size of the remaining allowance for all
unpriced work, with a reset product charged at two binary steps.
This is an operation model on an assumed quota. Do not infer
the yield or the existence of that many deep survivors.

### Host timing protocol

A geometric census gave at least 1.015 guaranteed cube-root
scales per job at quota, enough to reverse the small model loss.
Measure the carry arithmetic separately on one M4 thread. Compare
straight signed 32-by-32 dots for both versions, the same 8,192
raw coefficients per fixture drawn uniformly inside the proved
envelope with seed 20261223213, the same draws, field-specific
input scales and all 17 outputs. Grant centered inverse inputs
to both. Check every output against integer reconstruction.
Test both archived radices and all three multipliers.

Use Apple Clang with optimization and a separate undefined-behavior
trap build. After warming each case, use 11 paired rounds of
four calls per arm, reversing order on alternating rounds. Take
the median paired CPU time ratio and count winning rounds. Repeat
the timing in a second process. Require a median improvement in
every case in both runs to claim a host carry win. Exclude input
preparation, transforms, conversion and reset work from this
microbenchmark. It cannot validate a GPU or campaign saving.

## Result

The new carry used **37.1–37.4% less CPU time** than the earlier
ternary carry in the paired M4 tests below. It removes six separate
output reductions, skips recentering and sends the carry with
the five transferred words. The 17 transforms still dominate
the proposed proof.

Against the binary arithmetic model, the new ternary schedule
has 0.485–1.143% room per equivalent step on the two archived
inputs before additional scales, shifts and resets. At the least
favorable price after the charges and grid guarantees below,
the mixed phase has **3.716 binary steps of room per 8,192
trits** on average. Format changes, memory traffic or a few
extra instructions could overspend this. The trial earns zero
T4-years of campaign credit pending a complete timed proof path.

## Why the short exit works

Use $P=B^n+1$, $n=2^{21}$, $J^n=-I$, $H=BI-J$, and $c=x^3$
in the negacyclic coefficient ring. The five variable primes
dividing B, the six largest fixed primes and 576,716,801 form
S by multiplication. T is the product of 270,532,609, 274,726,913,
447,741,953, 463,470,593 and 469,762,049. Then $T=1\bmod 9$.
Use $Q=ST$, $S_i=S/s_i$, $T_j=T/q_j$ for primes in S and T.

The trade is that $B/T$ ranges from 66,629.51 to 82,120.11.
Reconstructing the small output from T alone is ambiguous.
But the large S gives a different way to compute the carry.
Take $u_i=H^{-1}c/S_i\bmod s_i$ with $|u_i|\le s_i$.
The existing shallow screen ensures every needed inverse, since
$\det H=P$ and the added fields lie below the screen. Define

$$
k=\sum_i S_i u_i,\quad m=k/S,\quad
d=(c-Hk)/S,\quad e=ad-Hh.
$$

Here d is integral, $a=1,3,9$, and evaluation at B gives
$S e(B)=a x(B)^3\bmod P$. The exact inverse target for h is

$$
aH^{-1}d=-am+aH^{-1}c/S.
$$

Use a signed dot $A=\sum u_i\operatorname{round}(-a2^b/s_i)$,
$b=55$, and let $h=\lfloor A/2^b+U\rfloor$ with 13-bit
independent midpoint draw U. The omitted term is small because
the raw coefficient divided by S is at most $0.410943 T$.
The [envelope proof](gfn_discovery_trit_envelope.md) applies
under its frozen trajectory, valid initial encoding and
independence assumptions. In particular the 13-bit error
criterion applies to the new S-scaled trajectory before first
loss, even when rounding errors depend on the draws.

In T, emit $w_j=e/(aT_j)\bmod q_j$ directly. This works because
a is a unit in every field. For $R=2^{32}$, let $\mathcal M_q$
denote signed Montgomery reduction by R and brackets denote
centered constants modulo the row prime. For each row compute

$$
\begin{aligned}
p_j&=\mathcal M_{q_j}\left(
\sum_i u_i[R^2/(s_iT_j)]+h[R^2/(aT_j)]\right),\\
t_j&=Rc/(S T_j)\bmod q_j,\\
w_j&=\mathcal M_{q_j}\left(t_j-[B]p_j+Jp_j\right).
\end{aligned}
$$

Indeed $p_j$ represents $R(m+h/a)/T_j$. The predecessor
exchange consists of the five p words and h, all available
at the same stage. The previous carry used six words and
a subsequent dependent exchange of h.

Since $e=a\sum_j w_j T_j+\ell T$ for an integer $\ell$,
we need only that one extra integer in each S output dot.
The condition $e=-Hh\bmod a$ fixes
$\ell=r\bmod a$ with $r=Jh-\operatorname{center}_9(B)h$.
Here the choice $T=1\bmod9$ eliminates a modular inverse.
The true integer $z=(\ell-r)/a$ satisfies

$$
z=\frac cQ + \frac{J(m+h/a)}T
-\frac{B}{aT}(am+h)-\sum_j\frac{w_j}{q_j}-\frac ra .
$$

Omit the first two terms and round the rest to nearest.
This gives a spacing of a in the corrected level $\ell=r+az$.
Rounding an unrestricted level would multiply the leading
uncertainty by a. This is why even exact fractional inputs
to the unrestricted decoder can fail.

## Fixed-point implementation

For the raw-word version put $f=21$ and

$$
\begin{aligned}
L&=\lfloor A/2^{b-30}\rfloor-2^{30}h,\\
g&=\left\lfloor L\operatorname{round}(2^{14}B/(aT))/2^{32}\right\rfloor,\\
C&=\lfloor(w_1+w_2)/2^{28-f}\rfloor+
37\lfloor(w_3+w_4+w_5)/2^{34-f}\rfloor+r\operatorname{round}(2^f/a),\\
z&=\left\lfloor(g-\lfloor C/2^{f-12}\rfloor+2048)/4096\right\rfloor.
\end{aligned}
$$

Only the low 32 bits of L are needed, interpreted as signed.
The bound $|L|\le2^{30}$ follows from the midpoint rule.
The alternate centered trial uses $(b,f)=(56,22)$ with centered
u and w. The S output numerator has the five centered weights
$[RaT_j]$ on w and $[RT]$ on $\ell$, then one Montgomery
reduction. Further field input scales multiply these weights
before centering.

For $B\le U_B=\lceil2^{332825253/n}\rceil$ the grid requires
$Q\ge5450 B^2\prod_{\rm small} q$ over the six added primes.
Set $\rho=7.5nU_B/(5450\prod_{\rm small}q)$ and
$\epsilon=\sum\max|u_i|/2^{b+1}$. The inverse error is at most
$\epsilon+9\rho T/(B_{\min}-1)<2^{-14}$. Also
$(2^{-14}-\epsilon)B_{\min}>9\rho T+1$, so
$|e|\le B$ follows directly from $e=ac/S-H(am+h)$.

| Absolute bound, rounded up | Centered | Raw |
| --- | ---: | ---: |
| $|c|/Q$ | 0.410943 | 0.410943 |
| Dot quantization | 0.000000044 | 0.000000174 |
| Total inverse error | 0.000055552 | 0.000055682 |
| Two-group reciprocal error | 0.040253 | 0.047291 |
| Residual and slope error | 0.003673 | 0.014370 |
| Remaining floors and class coefficient | 0.000530 | 0.000636 |
| Total error in z before rounding | 0.455398 | 0.473239 |

The two-group bound sums
$\max|w_j|\cdot|v_j/2^{34}-1/q_j|$ with $v=(64,64,37,37,37)$.
The residual and slope contribute at most
$(U_B/T)(\epsilon+2^{-30})+2^{-15}$. The remaining allowance is
$(38+\max|r|/2)/2^f+2/4096$ plus $12/T$ for the shifted term.
Both total errors are strictly below one half.

For raw inputs the mass is at most 12,514,754,572 and $|h|\le108$,
$|r|\le540$. For each reduction of a numerator bounded in
absolute value by D, the output is bounded by
$\lfloor(D+2^{31}q)/R\rfloor$. Applying this twice gives an
overall p bound of 919,281,671 and maximum w magnitudes
151,939,546, 154,557,706, 269,541,542, 280,670,926 and 285,154,241.
Thus $|\ell|<82150$. The [integer check](gfn_discovery_trit_coset.py)
bounds the signed operands before each dot, its final signed
64-bit range, the direct projected sum, grouped terms and exit.
Paired partial sums use wrap modulo $2^{64}$ with the same
final signed result as the direct sums.

## Arithmetic checks

Each version passed all 648 connected cubings at lengths
2, 8, 16 and 32 on both 484 and 538, including every three-trit
word. All 9,396 digits and 112,752 S output congruences passed.
There were 3,240 rejected wrap faults, 6,264 class perturbations
and 216 damaged resets. Unrestricted nearest rounding passed the
connected sample but missed 256 of 384 manufactured coefficients
near the raw envelope on each schedule. A separate integer replay
covered 11,220 centered coefficients including 48 additional
extremes. An independent raw-word test at a different projection
precision passed 7,500 synthetic coefficients and 90,000 S outputs.

For a terminal of width D with $X^D=\beta$, preweight the seven
nonrotation S inputs by $B^i$, cube at $\beta/B^D$ and apply
the [prefix division](gfn_skip_divide8.md). Undo $B^{i+1}$ in
the final inverse scales. On T the last multiplier $a_0$ leaves
scale $1/(a_0T_j)$ in the input, so multiply the final weights
by $(a_0T_j)^3$. With two Montgomery finishes the unnormalized
inverse contributes $(n/D)/R^2$. The [terminal replay](gfn_discovery_trit_coset_price.py)
checked 254 physical root cases and 127 interpolations over
four roots with 2,664 output coefficients, including changes of
root sign and previous scale. This checks the congruences.
A complete kernel must also satisfy the signed ranges and the
orientation of each physical transform layer.

## Measured host carry

The [Clang loops](gfn_discovery_trit_coset_host.cpp) use direct
signed dots and the same row layout for 17 inputs, a draw
and all 17 outputs. Both receive centered transformed inputs.
The [driver](gfn_discovery_trit_coset_host.py) uses identical
bounded raw coefficient vectors and draws, converting them
independently for the two choices of S. The vectors exercise the
carry contract without assuming that they occur in an actual
primality test. All 1,671,168 output words per build matched
integer reconstruction modulo their fields. The first comparison
exposed an error in the old arm's reference code. It used the
intermediate multiplier $-32768$ where the emitted words use $-8$.
Correcting that reference resolved all six T columns before timing.

| Radix multiplier | a | Median paired new/old, run 1 | Run 2 |
| ---: | ---: | ---: | ---: |
| 484 | 1 | 0.627697 | 0.627972 |
| 484 | 3 | 0.627095 | 0.626397 |
| 484 | 9 | 0.627793 | 0.627095 |
| 538 | 1 | 0.626045 | 0.627095 |
| 538 | 3 | 0.626397 | 0.629190 |
| 538 | 9 | 0.625523 | 0.627095 |

Every one of 132 paired rounds favored the five-field exit.
Median CPU time per coefficient was 43.67–43.77 ns on the old
arm and 27.37–27.50 ns on the new arm, a speedup of about 1.59×
at this stage on one Apple M4 core. The comparison used
Apple Clang 21 at optimization level 3 and a separate build
with traps for undefined behavior. This result applies only
to the carry portion of the two ternary routines. Both still
require all 17 transforms.

## Arithmetic allowance against binary

Use the [narrow-field prices](gfn_discovery_trit_narrow.md)
with $w$ the wide price, half an ordinary product for a scalar
addition and $g_j=\min(2jw,(j+1)w+j)$. The new carry costs

$$
54+11w+6g_6+3g_{12}.
$$

The input projection shares the twelve u operands with five p
rows. Twelve S outputs use six operands each. Outside these
groups charge 44 ordinary products for 22 reductions, five
wide products on h, five on B, the high product, and four
ordinary multiply-adds for the class, grouped sum, class
coefficient and final level. Charge twelve additions for the
draw and residual, three group additions, two rounding additions
and five combines of the incoming p with t. This gives 209 and
310 units against 228 and 340 on the earlier carry. The host
timings and these prices measure different things.

Charge the mixed width policy on the same fields, seven prefix
divisions with a fold per word, and the twelve nonrotation
second roots. The allowance column equals $\log_2(3)$ times
the shorter binary price. The last column adds another nine
units to the new schedule, covering eight half-price scalar
shifts and all five rotation second roots.

| w | Binary allowance | Old cube | New cube | New with extra charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1833.901 | 1839.250 | 1822.563 | 1831.563 |
| 12/11 | 1855.586 | 1864.091 | 1846.585 | 1855.585 |
| 6/5 | 1881.608 | 1890.413 | 1870.275 | 1879.275 |
| 5/4 | 1891.157 | 1900.188 | 1879.500 | 1888.500 |
| 2 | 2029.644 | 2034.750 | 2006.438 | 2015.438 |

The two whole-exponent tests have 25,608 and 25,625 blocks.
At $w=12/11$ the high-charge allowance is just 0.000615 per
trit. Preparing the scale correction with 12,983 squares and
6,458 products and using one product per full block then loses
up to 0.0232% when each product costs two binary steps. This
motivated checking which second roots the grid can dispense with.

## What the grid guarantees

In the five fields dividing B, division by $B-X$ is a signed
rotation. Choose a stored input scale $\sigma$ satisfying

$$
(n/D) S_i \sigma^3=R^2\bmod s_i .
$$

It can be absorbed into all six constants of the corresponding
S exit row. The unnormalized inverse then produces the required
cofactor scale directly. For $s_i=2\bmod3$ the cube map is
bijective. Count only these guaranteed cases. The
[grid replay](gfn_discovery_trit_coset_pool.py) checked 100
scale choices on 27 primes and re-created the original geometry.
A mask count by prime index and a separate count using integer
axis products and greatest common divisors agreed.

| Guaranteed rotations | Distinct bases |
| ---: | ---: |
| 0 | 222,760 |
| 1 | 1,112,913 |
| 2 | 2,038,265 |
| 3 | 1,700,531 |
| 4 | 640,862 |
| 5 | 86,483 |

Even taking the lowest counts first, a subset of 1,582,313
distinct jobs has at least 1,606,193 guaranteed rotations.
This is a bound conditional on obtaining the quota in the
[original grid](gfn_discovery_parity_grid.md). The count uses
no new information about primality.

Apply ternary powering only to the mixed phase of that grid's
existing proof. Leave the plain binary suffix and all side
powers in the comparison at their original cost. With the
published step range and at most $9n-1$ plain steps, the
mixed phase requires 24,131 to 25,471 full ternary blocks.
Using a binary prefix before the full blocks costs less than
three extra binary steps in the length comparison, since the
leading incomplete word has at most one additional trit.
Reserve $3+12983+2(6458+25471)=76844$ binary steps per job
including reset preparation and products.

For each price let $b_0$ be the binary step price and $G$
the allowance less the high-charge cube at the most expensive
rotation widths, before using the guaranteed scales. The
remaining **average** allowance in binary steps per job is at
least

$$
24131\cdot8192\,(G+1606193/1582313)/b_0-76844.
$$

All gaps G are positive. Each field's prices are minima of
affine functions. The most expensive rotation uses only width
eight, since every field permits that width and at least five
permit no other. Check every line crossing and paired-dot
switch. Between them the allowance is a ratio of affine
functions with positive denominator, hence monotone or constant.

| Wide price | Remaining steps per job | Share of mixed cost | Steps per block |
| ---: | ---: | ---: | ---: |
| 1 | 496,053 | 0.14999% | 19.475 |
| 12/11 | 94,659 | 0.02862% | 3.716 |
| 2 | 1,404,517 | 0.42467% | 55.142 |

These are lower bounds on an operation allowance inside this
model, with the percentage denominator set to the maximum
330,727,760 mixed steps. A transposed transform, register spills, trit conversion,
the actual cost of multiplying by a reset, time spent staging
the five changed T scales, checkpoint export and independent
verification all need accounting. In particular the narrowest
case can afford less than four binary-step equivalents per
block for everything still missing. The next decisive check
is a matched native implementation of the 17-field transform
and carry with explicit block conversion and register counts.
The [campaign estimate](gfn_discovery_five_exchange_work.md)
stays at 93,490.705158 conditional T4-years.

## Reproduction

In the project's Python 3.12 environment with python-flint 0.9.0,
gmpy2 2.3.2 and NumPy 2.5.5, run one thread at low priority.
The last command also needs Clang with C++20 support.

~~~sh
python -B gfn_discovery_trit_coset.py
python -B gfn_discovery_trit_coset_price.py
python -B gfn_discovery_trit_coset_pool.py
python -B gfn_discovery_trit_coset_host.py
~~~

The final carry, price and grid replays took 3.53, 0.89 and
0.97 CPU seconds. The two host runs including compilation took
2.15 and 2.11 CPU seconds. Peak resident size stayed under
99 MB per reported run. Pilots and separate checks were extra.
No GPU allocation, Colab charge or new candidate label.
