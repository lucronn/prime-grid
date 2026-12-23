# Averaging the priority loss over translated windows

## Frozen check · 2026-12-18

Use the [signed arithmetic progression](quadratic_line_radius_strip.md)
with \(n=65536\) columns per row. First take independent
uniform nonzero outer weights in the field of \(2^{32}\)
elements, keeping the inner order-65,537 tags and pair
decoder. Check the full 64+63 leaves and seek half odds
at 53+52 in seven questions. Cover the full density
interval. Compare the unshifted triple debit, an
averaged bound from three distances, and the refinement
using their exact sum. Check if any shorter schedule
passes the resulting bound. Charge all raw positions,
the prime core cutoff, composite marks, and sampling.
Use exact rational calculations on the finite bounds.

* For miniature row counts and widths \((2,5),(3,4)\)
  use the norm-one tags of order five over
  \(\mathbb F_{16}\) and all 15 nonzero outer weights.
  Exhaust every flag sequence of length \(mn+n-1\)
  and all \(n\) translations. Give the independent
  second array value \(1/2\). Treat a nonzero first
  answer with any oversized row as a loss. Compare
  the conditional rewards with the pair debits before
  averaging over any distribution of flags. Require
  counterexamples to dropping the boundary payment
  or the interior term. Reject on any violation.
* Use one low-priority local thread and less than one
  projected CPU second. No target powers or prediction
  labels. State which changes are needed for a fixed
  geometric tag across both dimensions.

### Additional check on the hidden second total

With the single fixed geometric tag, count every disjoint
left child on the all-right path in the second tree.
Try to protect a nonempty block of one to four flags
by the norm-one identity. Bound the loss from blocks of
at least five using only pair probabilities. Check
64+63 and 53+52 at both ends of the high-density interval
and the additional cut at twice its lower endpoint.
Exhaust the 4,096 masks on three rows of four tags in
the field of 16, including repeated tags and a zero
total with successful descent.

## Marginal bounds and whole-array controls

Use the strip notation \(X=2^{2k+1}\), \(k=83048208\),
\(A=X-1\), \(L\) the 755,450-bit split wheel, \(Y=A/(L\sqrt X)\).
Each flag is one for a genuine prime \(A^2-XL^2y^2\)
in \(|y|<(1-2^{-27})Y\). Include every sampled position,
even if another one has the same label. Let \(x\) be its
marginal probability, \(W=2^{23}\) and \(\epsilon=2^{-100}\).
The [strip construction](quadratic_line_radius_strip.md)
and its **assumed** prime fraction on positive odd core
arguments give
\[
 p=(1-2^{-27})\frac{.87}{W}-\epsilon\le x\le u=8.67\cdot10^{-7}.
\]
The signed period is the first \(Q>Y\) in the class one
modulo a product of primes of log base two below
\(2^{23}+23\). Indeed the product on each interval
\((2^{j-1},2^j]\) divides the central binomial coefficient
of order \(2^j\), and the extra prime costs 23 bits.
Since \(Y>2^{82292758}\), the gap and rounding lose
less than \(\epsilon\) in the relative core mass.
All shifted arrays have the same marginal and pair law.
The two independent arrays may have different lengths.

### Charges per sampled position

* On either side, the number of odd arguments in the
  edge between the core and \(Y\) exceeds \(2^{82292729}\).
  Every positive label is \(1+Xh\) for a positive odd
  integer \(h\), and hence exceeds the sieve level even
  there. The [single-slope estimate](quadratic_line_radius_euler_minor.md)
  applies to a translated step-two progression. With
  \(z=2^{41146000}\), the endpoint
  \(z^2(1+\log z)^2/2^{82292729}\) is below \(2^{-600}\).
  Using \(\log 2>.693147\), the ceiling
  \(7.696031554/(.31161166(41146000-20)\log 2)+2^{-600}\)
  is less than \(u\). This gives both the upper bound
  on \(x\) and an edge-prime cost
  \((2^{-27}+\epsilon)u<2^{-47}\). Charge \(2^{-45}\).
* For the [composite debit](quadratic_line_radius.md)
  use multiplier one and the **positive** odd progression
  up to \(Y\), then reflect. This preserves the uniqueness
  of the positive coordinate in the reduced-square count.
  The signed probability is no larger, since the two
  signs fit inside \(Q\). With \(g\le2^{256}\), the
  progression after division by \(g\) has length
  \(V=Y/(2g)+O(1)\) with absolute error below one,
  \(V>2^{82292500}\), \(X_g/(2^k L V)<4\) and
  \(V<2^{82292759}\). For a reduced square root
  \(m\le2^{100}\), the prime cofactor exceeds
  \(2^{166096417-2(256+100)}>2^{36000000}\).
  These bounds retain the
  [small-square and content estimates](quadratic_line_proth_fold.md).
  For the [large-square calculation](quadratic_line_radius_short_word.md)
  the first box bound now uses \(M<2^{91292759}\).
  The replay checks the translated Cauchy and interval
  bounds with this endpoint. The reduced main term
  decreases with the smaller ratio bound, and the last
  two errors use only the fixed wheel and modulus.
  With \(B=2^{25}\) and \(b=.00003714 B/(B-1)+1/(2^{20}-1)\),
  the total probability per position is bounded by
  \[
    2^{-110}+2^{-256}
    +.00000124(1+\epsilon)\frac b{1-b}
    +2\left(\frac{20}{19}2^{-95}+2^{-272}+2^{-400}\right)
    <\frac{.0004}{W}.
  \]

Deduct \((l+r)n(.0004/W+2^{-45})+\epsilon\) from
each final bound, including all planned slots and
one sampling-failure allowance. Until that deduction,
work only with core prime flags.

### Decoding and root loss

Let \(K\) be the number of flags among \(T=mn\) positions.
Write
\[
 B_m(x)=Tx-\binom T2 x^2,\quad
 c_m=1-\frac{m-1}{2^{32}-1},\quad
 \gamma_m(x)=m\binom n2 x^2/3 .
\]
The flags are pairwise independent. Consequently
\(B_m(x)=\mathbb E[K-\binom K2]\). A row with at least
three flags contributes at least three within-row pairs,
so its occurrence anywhere costs at most \(\gamma_m(x)\).

Tag column \(i\) by \(\alpha^i\) for the order-65,537
[norm-one generator](quadratic_line_radius_code.md).
The nonzero row answers of weight one or two have unique
decodings. If there is at least one flag but no oversized
row, the polynomial whose coefficients are these row
answers is nonzero of degree at most \(m-1\). Evaluating
at a uniform nonzero \(\beta\) loses probability at most
\(1-c_m\). The [padded descent](quadratic_line_radius_pool.md)
recovers a nonzero row from a nonzero total even in the
second array, where the empty final leaf replaces a total
query. Every retained row includes its factor \(\beta^v\)
until terminal unscaling. The two arrays use independent
weights and independent affine parameters.

In particular the success probability of the second
array alone is at least \(c_r B_r(x)\). Indeed, for
one or two flags success has probability at least \(c_r\).
For \(K\ge3\), \(K-\binom K2\le0\), already paying
for every oversized case. On \(p\le x\le s=2^{-22}\)
use the constant fallback \(H=c_r B_r(p)<1/2\),
since \(rn s\le1\). This also holds above \(s\) by
the high-density control below.

## Translating the first array

Let \(T=ln,\ c=c_l\). Let \(R\) denote the conditional
probability of a correctly decoded mark, averaging over
the first weight and the independent fallback. The
baseline at a specified flag configuration is
\[
          J(K)=H+(1-H)c\left(K-\binom K2\right).
\]
At \(K=0\) the second array is reached. At \(K=1,2\)
a nonzero total succeeds and a zero total reaches
the second array. Thus \(R-J(K)\ge0\) in these cases.
At \(K=3\) in one row allow **zero** reward for any
nonzero answer, including every wrong pair decode.
The deficit is at most \(H\). At three flags spread
over rows \(R-J(K)\ge c-H\). At \(K\ge4\) even zero
reward gives a surplus of at least
\(2c(1-H)-H\ge c-H\). Thus a configuration with
additional flags can pay for a different translation
where three flags happen to lie in a single row.

Consider the same affine progression for indices
\(0,\ldots,T+n-2\). For analysis alone choose a uniform
shift \(j=0,\ldots,n-1\) and use \([j,j+T)\).
This is the original array law, because the intercept
changes from \(a\) to \(a+jb\bmod Q\), still uniform
conditionally on the stride. The extra positions
require no queries. We use pair probabilities only
within actual windows or the common interior
\([n,T)\), all at distances below \(2^{22}\).

If this interior contains fewer than three flags,
a triple occupying just one row must be in the first
or last row. Bill \(H/3\) per pair in those rows.
If it contains more than three, no deficit is possible.
If it contains exactly three, let \(d\) be their span.
All windows contain them, and a row boundary separates
them for exactly \(\min(d,n)\) shifts. Extra flags
only improve the worst-case comparison above.
The average deficit is thus at most
\([H-cd/n]_+\).

Each of the three pairwise gaps is at most \(d\),
so the average of \([H-c\,\mathrm{gap}/n]_+\) over
the three pairs suffices. A sharper estimate uses the
fact that their sum is \(2d\). By convexity,
\[
 [H-cd/n]_+
 \ \le\ \frac13\sum_{\rm three\ pairs}
                [H-3c\,\mathrm{gap}/(2n)]_+ .
\]
Now drop the restriction on the number of interior
flags when charging the nonnegative pair costs.
At each positive distance there are at most \(T-n\)
possible pairs. Each costs its weight times \(x^2\).
The sum of the decreasing triangular weights on positive
integers is bounded by its integral from zero, namely
\(nH^2/(3c)\). Together these give the floor before
the slot and sampling deductions
\[
 \boxed{H+(1-H)c B_l(x)
     -\frac{x^2}{3}\left(2H\binom n2
               +\frac{(l-1)n^2H^2}{3c}\right).}
\]
The diameter-only comparison uses \(2c\) in the last
denominator. Without translation the priority debit
is \(H\gamma_l(x)\). Each version is concave as a
function of \(x\), so the smaller endpoint on
\([p,s]\) suffices.

### High density and fixed twist

For \(s\le x\le u\), Cauchy–Schwarz on \(K\) gives
\(\Pr(K>0)\ge Tx/(1+(T-1)x)\). With \(T=mn\) put
\[
 g_m=c_m\left(\frac{Ts}{1+(T-1)s}-\gamma_m(u)\right).
\]
This guarantees a nonzero total without an oversized
row. The replay checks \(g_r\ge H\). A nonzero unsafe
first total can mask the fallback with probability at
most \(\gamma_l(u)\). Thus use
\(g_l+(1-g_l-\gamma_l(u))H\).

For the [single geometric mask](quadratic_line_radius_strip.md)
with \(\beta=\alpha^n\), take \(c=1\) in the translation
argument and account separately for repeated tags in
each array. Three tags from the norm-one group cannot
sum to zero. Dividing by the last would give a pair
with sum and product one by conjugation, requiring an
element of order three. A vanishing sum of four must
repeat a tag by uniqueness of the pair decoder. In
particular only \(K=2\) needs a new low-density debit.
A collision then gives a zero first answer and still
earns \(H\), so it costs at most \(1-H\). For a second
array the cost is at most one. In an \(m\)-row array the
number of position pairs at equal tags is
\(\sum_{j=1}^{m-1}(mn-j(n+1))=(n-1)\binom m2\).
Thus replace each \(B_m(x)\) by
\(B_m(x)-(n-1)\binom m2 x^2\) in the two low-density
expressions. Each shift has this same expected pair
cost, so the translation proof still applies after
charging it. For high densities a fixed twist needs
its own noncancellation estimate.

### Fixed twist with the second total hidden

Put \(D_m=(n-1)\binom m2\) and \(T_m=mn\). The first
array needs its total to be nonzero. At most four
flags with distinct tags guarantee that whenever the
support is nonempty. For integer \(K\ge0\),
\(\mathbf1_{1\le K\le4}\ge K(5-K)/6\). Taking its
expectation and deducting repeated tags and oversized
rows gives a lower bound on safe first success
\[
  G_l(x)=\frac{4T_l x-T_l(T_l-1)x^2}{6}
             -D_l x^2-\gamma_l(x).
\]

In the second tree, while no nonzero answer has been
seen, every query is the left child on the all-right
path. These blocks are disjoint and cover every real
position, since the final all-right leaf is empty.
For 63 rows the successive block lengths in rows are
\((32,16,8,4,2,1)\). For 52 rows they are
\((32,16,4,0,0,0)\) after clipping. Empty blocks
need no measurement. A nonzero answer anywhere on
this path suffices if all rows have at most two flags.
Indeed, an earlier nonzero answer would have already
started a known-nonzero descent.

If the second array is nonempty and there are no
repeated marked tags, any occupied block with at most
four flags has a nonzero answer. Thus we may charge
every block of at least five flags, including cases
where a different block would still succeed. It
contains at least ten marked pairs. For the above
block lengths \(b\), the second success floor is
\[
  F_r(x)=\frac{T_r x}{1+(T_r-1)x}
       -D_r x^2-\gamma_r(x)
       -\frac{x^2}{10}\sum_b\binom{bn}2.
\]
Only pairwise independence was used. There is no
need for independence between blocks or a nonzero
whole second total.

Both functions are concave. On an interval \([a,b]\)
of densities, let \(g,h\) be the respective lesser
endpoint values of \(G_l,F_r\). A first array that
has nonzero total but cannot be safely decoded must
have an oversized row. Distinct tags within a row
ensure this even when two tags from separate rows
coincide. Hence a lower bound before the usual
deductions is \(g+(1-g-\gamma_l(b))h\).
The following high-density columns use this formula
on the unsplit interval and on its two indicated
parts. The low-density columns include the fixed
collision charge in the three-gap slide. All entries
include the same slot and sampling deductions.

| Rows | Low at \(p\) | Low at \(s\) | High \(s\) to \(u\) | High \(s\) to \(2s\) | High \(2s\) to \(u\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64+63 | .561922307325 | .667638465799 | .557215649020 | .731684554143 | .596573895514 |
| 53+52 | .500031232741 | .634541151226 | .665893660770 | .674453722535 | .724181001997 |

With the extra split the fixed-twist floors over
the full range are **.561922307325** and
**.500031232741** respectively.

## Replay, scope and price

For independent random outer weights, all entries
below include both per-position debits and the
sampling deduction. The first three columns of floors
use \(p\), with the \(s\) endpoint checked separately.

| Rows | Unshifted | Diameter | Three gaps | Three gaps at \(s\) | High-density control |
| --- | ---: | ---: | ---: | ---: | ---: |
| 64+63 | .561800128496 | .561905840129 | .561924151428 | .667644127914 | .633428423626 |
| 53+52 | .499940915246 | .500021275160 | .500032574970 | .634545265276 | .583313084248 |
| 52+53 | .499941405395 | .500020853266 | .500032271268 | .634815593532 | .582919565684 |

At 104 rows even the best value of
\(1-(1-B_l(p))(1-B_r(p))\), ignoring every debit
and twist loss, is .497288489030 at 52+52.
This optimistic expression increases in each length
through the caps 64 and 63. Thus 105 is the first
total certified by **this bound**. The result assumes
the core prime density. It gives no measured rate
for acquiring the seven answers.

The 53+52 schedule uses 6,881,280 planned positions.
With 75 days reserved, 1 ms per position and the
[proof and independent replay allowances](quadratic_line_radius_moments.md),
the seven questions have an average allowance of
2,626,012–2,943,490 seconds each. At 64+63 it is
2,625,806–2,943,284 seconds. The translation analysis
adds no sampling, predictor training or inference.

The [exact replay](quadratic_line_radius_strip_slide.py)
uses half as the fallback in both miniature controls.
It evaluates the degree-zero to degree-two polynomials
at every nonzero element of \(\mathbb F_{16}\) with
modulus \(z^4+z^3+z^2+z+1\). A zero total receives the
fallback reward. Every unsafe nonzero total receives
zero. It checks the conditional averaged inequality
before charging the unconditional pair expectations.
All 49,152 sequences and 212,992 translated windows
passed. Omitting the boundary case failed on 155 and
38 sequences respectively, and omitting the interior
case on three and six. The calculation reuses established
sieve and square-tail constants. It is an independent
check of the window argument on supplied flags.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_slide.py
~~~

For the fixed twist the additional control exhausts
4,096 masks of three rows with four tags per row.
The fourth padded row is empty. It follows the
unknown-total descent using global exponents modulo
five. There are 1,324 recoveries with every row safe,
including 76 when the entire total is zero. Every
nonempty safe mask with distinct tags and fewer than
five flags in each path block led to a nonzero row.

The first M4 pass took .11 CPU seconds and .14 wall
seconds with 17,203,200 bytes peak RSS. The replay
with price and interval checks took .04 CPU seconds
and .06 wall seconds with 17,170,432 bytes peak RSS.
The full version with the fixed-twist control took
.11 user and .02 system seconds, .22 wall seconds
and 17,432,576 bytes peak RSS. The three passes used
.28 CPU seconds in total.
