# Can the six output multipliers simplify the carry?

**One setting in 47,045,881** reduces the output from 30 wide
multiplications to 24 with disjoint input groups. Try changing A from
19 to 18. The product count jumps to 26. With A at 19, a different
rounding order lets the weights fit a signed word. These are counts
for one operation inside a primality test. Total speedup is unmeasured.
[Explore the crossing](https://lucronn.github.io/prime-grid/pell/#savings-19)

## Protocol before the overlapping-form census · December 24, 2026

Keep the previous 20-product bridge floor as a pricing assumption
with arbitrary destination scales. Allow each of the six subsequent
centered digits to be divided in its own field by a small positive
integer. Absorb signs. Use all multipliers from one through 17, the
necessary envelope for the original 52-bit coefficient representation
on the signed candidates. Include all six rebasing choices. Check
level range, reconstruction, 32-bit and 64-bit arithmetic, projection
error and exact rounding. Consider separately a projection rounded
after changing coordinates, since that may change the envelope.

First measure the best disjoint emission schedule. Preliminary
pair checks suggest four of 30 terms can be saved at a common
pivot and five if pivots vary. Check the simultaneous assignment
of the multipliers. Then allow arbitrary overlapping signed forms
safe on the whole input box. Permit differing head forms and
field coefficients. Can any shared multiplier vector reduce the
five rows enough to meet the same 11.952% CPU and 12.414% elapsed
carry thresholds after charging for the prepared forms? Use
necessary projected relations to avoid a full search over all
spans, and independent modular arithmetic for any extreme. Account
for reuse of the level, extra pivots and different exit costs.
Use exact small cases and negative controls. Keep scalar and
signed prices distinct. Only promote to larger tests on a
plausible full cost saving after all charges. One low-priority
host thread, no GPU or cloud, no new primality labels.

## The crossing

The [first map](https://lucronn.github.io/prime-grid/pell/#savings)
lets six positive integers range independently from 1 through 17.
Ten settings save five products. Every one fixes C at 9 and F at
11. The upper limit came from storing the old rounded coefficients
as signed 32-bit integers. After deriving the direct rounding below,
we expanded the grid through 19. This is an exploratory extension.

| Maximum multiplier | Settings | Best disjoint product count | Settings attaining it | Groupings on rows with savings |
| ---: | ---: | ---: | ---: | ---: |
| 17 | 24,137,569 | 25 | 10 | 12 |
| 18 | 34,012,224 | 25 | 60 | 74 |
| 19 | 47,045,881 | 24 | 1 | 1 |

These boxes are nested. The [C++ census](gfn_family_four_sign_pell24_output.cpp)
visits every assignment. A separate [Python check](gfn_family_four_sign_pell24_output_price.py)
forms the original large integer coefficients, groups equal residues
and joins compatible assignments across rows. Both recover **(19, 16,
9, 2, 1, 1)**. Write a through f for the scaled digits. Each displayed
group costs one product. All other coordinates have their own weight.

| Row | Pivot | Combined inputs | Products |
| ---: | :---: | --- | ---: |
| 2070 | A | $b+d+e$ | 4 |
| 2067 | B | $a-c-f$ | 4 |
| 2049 | A | $2c+f$ | 5 |
| 2015 | A or B | All separate | 6 |
| 2010 | B | $2a-d$ | 5 |

Row 2015 can use any pivot. A and B are already available. With the
other four settings fixed, the entire 19 by 19 picture has a simple
rule. Start at three savings, add two if A is 19, and add one if B is
16. Its 361 entries consist of 324 threes, 18 fours, 18 fives and a
single six. Over the full six-dimensional grid the histogram is

| Products saved | Through 17 | Through 18 | Through 19 |
| ---: | ---: | ---: | ---: |
| 0 | 11,797,275 | 16,954,294 | 24,380,269 |
| 1 | 10,000,826 | 13,612,711 | 18,208,865 |
| 2 | 2,075,075 | 2,996,092 | 3,889,520 |
| 3 | 261,206 | 441,813 | 554,753 |
| 4 | 3,177 | 7,254 | 12,136 |
| 5 | 10 | 60 | 337 |
| 6 | 0 | 0 | 1 |

## Exact coordinates

Use $M=2^{18}$, $p=1+2MP$ and $q_i=1+2Mt_i$ for the following rows and columns.

~~~text
P = 2070 2067 2049 2015 2010
t = 2105 2102 2097 2090 2084 2081
~~~

Put $V=\prod_i q_i$, $C_i=V/q_i$. For an integer $D$ with parity
$\beta$ form the centered residues $v_i=-MD/(\lambda_i C_i)\bmod q_i$.
Recover the signed 19-bit value
$\ell=\operatorname{center}_{2M}(M\beta+\sum_i\lambda_i v_i)$.
Indeed $MD+\sum_i\lambda_i C_i v_i$ is divisible by $V$ and the
quotient is congruent to $\ell$ modulo $2M$. The level guard below
places that quotient in range. Choose one pivot $h$ per row. Then

$$
L_h=(q_h\ell-\sum_i\lambda_i v_i)/M,\qquad
D=C_hL_h+\sum_{i\ne h}\lambda_i(C_h-C_i)v_i/M.
$$

Both divisions by $M$ are exact. After removing the common factor
$C_h/M$ modulo $p$, the weights on the six coordinates are

$$
M,\qquad b_i=\lambda_i(t_i-t_h)/(t_i-P),\quad i\ne h.
$$

For example the B, D, E weights in row 2070 are
$16(-3)/32=2(-15)/20=(-21)/14=-3/2$. In row 2067 the A, C, F
weights are $19(3)/38=3/2$, $9(-5)/30=-3/2$ and $-21/14=-3/2$.
Each row has its own common field factor.

Each prepared integer form must fit a signed 32-bit word throughout
the full centered input box. Four unit tails exceed the limit, and
three fit. The level can appear only once and with at most one tail.
No normalized tail weight is zero or $\pm M$. Thus disjoint groups
are pairs with magnitude ratio 1, 2 or 1/2, or triples with equal
magnitudes. Clearing denominators costs at most $4\cdot19\cdot24\cdot95$
in absolute cross difference, strictly less than any $p$. The browser
can use ordinary exact small integer comparisons. It recomputes
all five row minima at all six pivots for every square. With one
common pivot the best saving is four at each of the three caps.

## Rounding order and integer range

Let $S$ be the sum of absolute input multipliers, $T=\sum\lambda_i$,
$R=2(1087000)^8$ and $e_0=2140758220993$. Use the existing input
bound $|D|/V<.995+S(R+e_0)/V$. A sufficient level guard is

$$
M(.995+S(R+e_0)/V)+T/2<M.
$$

The maximum integer $S$ is 2235, 2230 and 2153 for $T=6,12,102$.
The earlier input example uses $S=286$. The unique six-saving
setting has $T=48$. All tested best settings obey $T\le102$.
One can obtain $L_h$ using the low and high 19-bit parts separately.
Put $r=\sum\lambda_i(v_i\bmod 2M)$ and $s=\sum\lambda_i\lfloor v_i/(2M)\rfloor$.
Then $L_h=2t_h\ell+(\ell-r)/M-2s$. This keeps the intermediate
words in range. The census counts algebraic grouping opportunities.
The arithmetic checks target specific assignments and geometries.

For the two signed channels use $F=2^{52}fu/(a^2-2b^2)$ with $u=a,-b$
for the radix $a+b\sqrt2$ and bit factor $f=1,3$. The scalar channel
has $b=0$. Here $a,b$ denote radix coefficients. In the old coordinates
round $A=FV/M$ and $E_i=-F\lambda_i C_i/M$ to integers. At $f=3$ even
the lower bound $3\cdot2^{52}C_i/(M\cdot905348082328^4)$ per unit
scale rules out 18 for the signed family. For old weights that fit,
preserve the original numerator exactly by multiplying by $\lambda_h$.

$$
\lambda_h(A\ell+\sum_i E_i v_i)=
(\lambda_h A+q_h E_h)\ell+
\sum_{i\ne h}(\lambda_h E_i-\lambda_i E_h)v_i-M E_h L_h.
$$

Combine channels before shifting and divide the final result by
$\lambda_h$ with floor rounding. Omitting that division changed 51,912
checks. Alternatively, **change coordinates first**, round $FC_h$ once
and split it into a high word times $M$ and a centered low part.
Round $F\lambda_i(C_h-C_i)/M$ directly. The pivot scale disappears.
The additional projection error for the direct rounding is bounded
by $3(L_{\max}+\sum_{i\ne h}\lfloor q_i/2\rfloor)/2^{53}$ with
$L_{\max}=\max q_i+\lceil102\max\lfloor q_i/2\rfloor/M\rceil$.
Including the reciprocal remainder
$3Ve_0z^2/(1-e_0z)$ for $z=R/833544587590^8$ keeps it below $2^{-19}$.

The [standalone checker](gfn_family_four_sign_pell24_output_edges.py)
uses three signed geometries, three scalar controls and one synthetic
maximum-height control. Of the original ten settings, 4, 0 and 0 fit
the old signed coefficients and 4, 3 and 3 fit the scalar ones.
Direct rounding admits all ten in each case. Including controls,
61,056 old and 114,048 direct evaluations gave 570,240 output checks.
The ordinary draws agreed. Deliberately picking the nearest boundary
gave 143 different carries in 20,352 comparisons. For example,
Pell 0, $(5,4,9,10,5,11)$, pivot A, factor 1, row 88, draw 45,277
gives 894,925 versus 894,926. This requires a separate end-to-end
replay before adopting the new rounding.

For the unique setting through 19 the original first coefficient
overflowed signed 32 bits for factor 3 in all seven cases. Direct
rounding passed **8,064** evaluations at six pivots, two factors and
96 lanes, plus 40,320 modular output checks. The separate grouping
check charges each combined input's full radius against its centered
weight. A loose carry bound of $2^{27}$ failed to certify some of the
earlier ten settings. Using $|D|\le V(1+102/(2M))$ on the box gives
$|h_{\rm carry}|\le\lceil3V(1+102/(2M))z+2\rceil=87671865$.
All 720 checks for the original ten and 36 for the new A/B grouping
passed. The largest corrected bounds for the latter were .866087,
.922825 and .824951 of the allowed range, rounded upward, for scalar,
ordinary signed and split signed emission.

## Could overlapping groups save seven?

Allow arbitrary signed forms safe on the box, one pivot per row.
A leading form is $(1,s)$ with $s=0$ or a signed coordinate unit.
Subtract it from any other leading form. All remaining forms can be
taken from the 105 primitive tails of absolute sum at most three,
up to sign. The remaining target is $b-Ms$.

Four total products would leave at most three tail words. On every
four-position projection they must admit a common linear relation,
with the same lead choice across projections. Extend any deficient
basis by coordinate units and take signed minors. On supports of
size 2, 3 and 4 the possible unsigned primitive normal counts are
3, 19 and 255, with maximum entry 8. The C++ program matches
two partial sums of the scaled normal entries modulo each field.
For three products the same test applies on every triple, and
no assignment passes. At cap 17 there are 11,391 preliminary
four-product cases among $30\cdot17^5$ pivot, field and tail
assignments. Of these 2,584 pass the exact test. At cap 19 the
counts become 18,200 and 4,034.

For the exact test, choose three independent columns of a rank-three
basis. Each of the two other columns gives a different annihilator
supported on at most four positions. Conversely, two independent
normals orthogonal to the projected target suffice if their common
kernel contains three independent allowed words. All these small
minors are strictly below the moduli in magnitude. The 11,020
signed normals up to overall sign cover the possibilities.
A separate [line and rank check](gfn_family_four_sign_pell24_output_lines.py)
uses the original cofactors and rejects all four apparent seven-saving
vectors from the initial projection at cap 17.

Through 19 the exact four-product checks leave two possible seven-saving
vectors, $(19,16,9,2,1,1)$ and $(19,16,9,2,17,11)$. Both need a
five-product representation at row 2015. A rank-four tail basis
has a normal of Euclidean norm at most $(\sqrt5)^4=25$ by the bound
on its minors. Lower ranks extend by units. Enumerating the normals
at all six pivots and eleven lead choices yields five and six distinct
normals, respectively. Neither has a kernel containing more than three
independent allowed words. **The minimum is 24 products even with
overlap**, within this six-coordinate model. Uniqueness was established
for the disjoint case.

If at most three non-singleton forms are available, a five-product
expression needs at least two singleton coordinates. At least one
is a tail unit. Dropping it after eliminating a leading form requires
a short relation on the four remaining positions. At cap 17 this
rules out six savings. At cap 19 only the disjoint winner survives
with required cuts $(2,2,1,0,1)$. For each cut use an independent
normal as above. Each nonzero position of a normal excludes its
singleton, so a prepared form must cover that position in the common
kernel. The normal's head coefficient is zero in every viable case.
Row 2070 forces $b+d+e$, row 2010 forces $2a-d$, and row 2049 then
allows only $2c+f$ or $a+c-f$ as the third form. Neither covers row
2067. Thus six savings require at least four preparations.

## Operation count and limits

The 24-product formula removes six of the 30 wide products in one
output calculation, a **20% reduction in that count**. On $2^{21}$
internal digit positions this is 12,582,912 fewer wide products in
one interior update. The equality with the length of a previous
decimal comparison window is incidental. Preparing the four sums
takes eight narrow additions or subtractions with explicit doubling.
A second pivot and the weighted level also need work.

For pricing, take the previous input conversion floor of 20 wide
products as a separate assumption. Give each row arbitrary legal
weights. In a binary addition graph producing the two shortest input
rows with $r,s$ products, let $g$ be its number of joins. Five inputs
give fan-out surplus $g+r+s-5$. Every input must fork to reach both
rows. Two inputs sharing a first fork would force identical pair
ratios at both destinations. The 30 possibilities per pair are
distinct in the input conversion. Hence $g\ge10-r-s$.

For five output savings at least two prepared forms are needed.
One form touches at most three tails and can save at most once
per pair across rows, since the 20 pivot and field ratios for
each pair are distinct. A single leading form with a tail cannot
save a product on its own. Even allowing the covered pair to change
between rows, one shared form accounts for at most three savings.

Let $B$ be input products, $E$ output savings and $k$ output
preparations. Price a narrow operation at half a wide one, charging
preparations separately from level arithmetic. With seven earlier
pivot cuts granted and a conventional exit on update 16, the
optimistic signed saving per digit is

$$
16(30-B)+15(7+E)-8g-7.5k\le293.
$$

That is **11.834%** of 2,475.990955 wide product equivalents in the
prior model. The earlier measured CPU and elapsed gaps require
11.952% and 12.414% reductions in carry time if transforms stay
fixed. This pricing model gives away the extra pivot and level cost.
It does not measure time or cover fusion between phases. For example,
one direct level schedule uses six wide weighted terms and a seventh
for $q_h\ell-\sum\lambda_i v_i$. Even before narrowing, those seven
wide operations cost five more narrow units than the nine narrow
operations in the old level-only calculation. The scalar variant has
one projection channel and six pivot cuts on all 16 steps. A matched
runtime comparison would have to allow that variant to benefit too.
No change to discovery odds or measured campaign speed follows here.

## Reproduction

Use C++17 and Python 3.12 with assertions enabled. All three Python
programs use only the standard library.

~~~sh
nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra gfn_family_four_sign_pell24_output.cpp -o /tmp/pell-output
nice -n 19 /tmp/pell-output
nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra -DSCALE_LIMIT=19 gfn_family_four_sign_pell24_output.cpp -o /tmp/pell-output19
nice -n 19 /tmp/pell-output19
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_price.py
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_edges.py
nice -n 19 python3 -B gfn_family_four_sign_pell24_output_lines.py
~~~

Both builds gave identical results to their respective reruns with
-O2 -fsanitize=undefined -fno-sanitize-recover=all. The final suite
including all four compilations took 28.57 CPU seconds and 30.13
elapsed seconds on one low-priority M4 thread. Peak RSS was
159,121,408 bytes. Earlier exploratory runs and browser checks are
additional. No GPU or Colab time. No primality classifications.
