# Pooling exact signed starts before one binary coefficient

## Protocol · 2026-12-19

The [108-call schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
works with a single physical strip per start. Give
every term its full address from the outset. Test
whether pooling across independent starts can
cut the worst-case number of returned **bits**
to 24 on the old wheel, or to 23 with an extended
wheel. Charge every row in every query separately
as well. The number of coefficient requests and
the cost of one request can move in opposite
directions.

Use only centered positions of qualifying
size, clipped inside the one signed interval.
Try the ordinary positive pairs
\(r^2+6z^2=h^2-2t^2\) and \(4r^2+3z^2=h^2-2t^2\),
charging square cofactors by the
[ordinary majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
Compare to the exact four-coordinate
product with its smaller debit. For the latter
try one shifted constant term in two variables.
For the ordinary queries seek one common
two-factor unary product and one quadratic
progression per strip. Use independent draws
with replacement and fresh strips at each
unsuccessful stage. Use only the proved
one-strip bounds on the physical distribution,
including the Selberg pair penalty and explicit
supply under Dirichlet GRH.

Compare binary widths \(n=2^s,\ 10\le s\le17\).
Take the existing split wheel and all its
extensions through \(2^w,\ w=16,\ldots,23\),
retaining the 89 inert primes. Fix the table
at 4,096 slices and 16-bit endpoints. Reprice
the global pair level at each wheel. Use the
full failure path of groups of decreasing
powers of two. Also cap the number of strips
in each group by a common integer and use
at most one unqueried final strip. Minimize
the number of parity bits, then the maximum
number of independent strips, then the local
wheel size. Report the best unchanged-wheel
tradeoff and the smallest wheel reaching 23.
Check 22 with the pair and reader charges
relaxed. Verify the principal results with an
independent probability computation and a
separate sieve. Retain .002 reader risk,
the 75-day reserve and the full proof and
replay cost. Do not assume a specific runtime
for a pooled query.

### Exact controls before execution

* Check each signed slot and the preimage counts
  on the miniature \(a=b=1,n=2,M=1\) tilted grids
  through \(d=4,5,6\), with a wheel case \(M=5\)
  at \(d=4\). Compare the direct four squares,
  [joint bins](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyjoint.md),
  [constructive pairing](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyangle.md),
  two positive forms and ordinary half-divisor
  parity. Include examples with nonsquare and
  square common content. Deliberately omit the
  sign, the content or the cubic multiplier.
* Implement a direct joint lift of the two
  normalized input squares. Apply the full
  target height and signed address at every
  lift, intersecting the permitted integral
  coordinate progressions with the real energy
  bounds. Count tested and surviving prefixes,
  rejections, exact outputs and missed outputs
  when a carry is dropped. Compare with the
  two-coordinate conic lift at the same targets.
  To bound the replay price, use the first and
  last 12 positive-norm slots per height branch
  per grid for these two traversals. Check the
  next-block congruence, slopes and private
  columns through \(s=9\). Test collinearity
  and the cross-product congruence for supplied
  low classes on toy boxes. Include a failure
  at a deliberately coarse precision.
* Check pooled masks and decoding by direct
  miniature products including repeated rows
  and both signs. Exhaust binary row patterns
  through a 16-slot tree, including an unqueried
  last group. Compare miss probabilities by
  independent convolution and the closed
  product formula, and test the effect of
  reusing a row across putatively independent
  groups. Reject any exact identity on a single
  discrepancy. Only low-priority local runs.
  No training, large candidate powers or
  production sieving.

### Second price test after the fixed-width scan

The uniform-width optimum with 23 answers needs
231 starts, and the 24-answer old-wheel comparison
needs 109. Permit different row lengths at different
stages. A query with \(j\) further bits available
holds \(m\) independent equal-length strips with
\(mn\le2^j\). Let \(n\) be the shorter of the
per-strip probability optimum and the greatest
whole width fitting that group. Allow the last
untested strip its entire residual capacity.
Charge the ordinary false debit for **all**
\(2^q\) slots whether present or not. Use a
finite dynamic program under this conservative
charge. Try \(q=23,24\), all the previous
wheels, 1 to 256 starts total, each width
between 1 and 262,144. Compare the fewest
starts and a conservative upper on row-mask
visits counting repeated subintervals.
Recheck selected probability floors by a
separate arithmetic path. Pad with zeros only
for decision-tree accounting. Count the
physical slots and sampler data actually used.
No extrapolation of per-bit timings.

## Result

The variable-width plan at \(w=23\) reaches a
**.50015543849** conditional floor in **23 binary
answers**. It uses 172 independent starts, 8,388,518
slots and up to 193 appearances of a row interval in
a query. This last number exceeds the 108 single-row
requests of the earlier plan. Pooling helps a reader
that shares expensive work within one coefficient.
The cost of computing such a coefficient remains open.
The first moment and composite bound assume Dirichlet
GRH. All query generation, evaluation and validation
must meet the stated time and error budgets.

### Centered signed sampling

Use \(K=166490646,\ d=111490646,\ D=2^d,\ T=2^K\).
Let \(M\) be the product of the split primes
\(p=\pm1\bmod8\) through \(2^w\), \(16\le w\le23\),
and the 89 inert primes from five through 1,024.
Write
\[
 \delta_s=\prod_{p\mid M,\ {\rm split}}(1-1/p)^2,\qquad
 \delta=\delta_s\prod_{p\mid M,\ {\rm inert}}(1-p^{-2}).
\]
Use the **actual** bit length \(\ell\) of \(M\) for
sampling. For error bounds only, use the upper \(E\)
of 47,693 plus the sum of the bit lengths of the added
primes. For \(1\le n\le2^{18}\) let
\[
 s=\lceil\log_2(3n)\rceil,\qquad
 T'=3nM2^{K-\ell-s},\qquad X_0=T'^2/2 .
\]
Thus \(T/4<T'<T\). A change of width may also change
the upper norm. For each start independently sample the
[tilted rectangles](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md) at
\(a=12,b=16\) using the [cumulative slice widths](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md).
The coordinates are \(h/T'\) and \(2t/T'\). In
slice \(i\) of height \(1/4096\), use either sign of
the interval with endpoints \(L_i,H_i\) in units of
\(2^{-16}\), with width \(v_i=H_i-L_i\). Use
\[
 h=\pm1\bmod8,\quad t_0=1\bmod4,\quad
 t_j=t_0+jS_i,\quad S_i=3Mv_i2^{K-\ell-s-17},
       \quad 0\le j<n .
\]
Sample \(t_0\) in the first strip of length \(S_i\)
in increasing signed order, even for negative \(t\).
The conditions shared by all the slots are
\[
 N=h^2-2t_j^2=D-1\bmod 2D,\qquad
 N=1\bmod3,\qquad (N,M)=1 .
\]
The oriented square root for \(t_0\) is unique
modulo \(D/2\) for each allowed \(h\). Exactly one
of \(h,t_0\) vanishes modulo three. Take a uniform
accepted pair at each wheel prime, one of the four
pairs at three, a sign, a height branch, a slice
weighted by \(v_i\), and the height and address lifts
by \(24M\) and \(3MD/2\), respectively. The endpoints
are divisible by these steps. Equivalently decode one
uniform mixed-radix rank. With signed area
\(C=2\sum v_i/2^{28}=20928507/33554432\), the number
of starts is exactly
\[
                       H=\delta T'^2 C/(9Dn).
\]
A rank source of \(2K-d+128\) bits per draw suffices.
Reject its incomplete terminal multiple of \(H\) and
charge a rejection as a loss of probability at most
\(2^{-128}\). For the probability analysis one can
couple this with a fresh ideal draw on rejection.

Set a slot to zero unless
\[
       |2t_j|<h,\qquad 2^{-128}X_0\le N<X_0 .                 \tag{1}
\]
Each block lies on one side of zero, so the retained
indices form a single interval, possibly empty.
Intersect it with every requested subinterval. A
binary search for the endpoints needs the long norm
comparisons charged to the reader. Keeping the
original indices makes all visits below upper bounds
even when these clips are empty.

A prime in (1) in the reduced class modulo \(6D\)
has exactly one centered, signed generator by the
[unit argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md). Its height
satisfies \(\sqrt N\le h<\sqrt{2N}<T'\), so the
rectangles cover it. Euclidean division by the strip
width gives exactly one index and start. The lower
endpoint exceeds \(2^{2K-133}\), above the qualifying
digit threshold. Already on \([X_0/8,X_0)\) the
[explicit GRH estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md) gives
\[
   (1-2^{-256})\,7X_0/(16D\log X_0)>2^{221490612}
\]
distinct primes, using \(X_0>2^{2K-5}\) and
\((1-2^{-256})\,7\cdot2^{29}/16>2K\cdot.694\).
This is a supply bound for each width. The intervals
can overlap across widths. Each draw is fresh, with
replacement. No extra discovery credit is needed
for duplicate outputs. If a finite list of previous
discoveries appears, debit their occurrences explicitly
before using the floor for a new discovery.

### Price of one strip

Let \(Z\) count the primes on a draw after (1). The
two-sided progression estimate gives
\[
 A_n=\frac{9n(1-2^{-128})(1-2^{-256})}
                 {4C\delta(2K+1)\cdot.693147181}
 \le {\bf E}Z \le
 U_n=\frac{9n}{4C\delta(2K-453)\cdot.693147180}<1/30 .          \tag{2}
\]
Divide the prime count by \(H\) with
\(\varphi(6D)=2D\). The prime logarithm alone exceeds
\((2K-133)\log2\), leaving room in the upper for the
two GRH endpoint errors below \(2^{-256}\) relatively.
For square cofactors through \(2^{160}\), the prime
logarithm still exceeds \((2K-453)\log2\).

For the [ordered pair estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md) use
\[
 \begin{aligned}
 J&=82820000-(E-47693),\qquad \gamma=.6232\cdot.6931/2,\\
 B_n&=2\left(\frac{1.197660572(65537/65536)}
              {\delta_s\gamma(J-40)}\right)^2 n(n-1)+2^{-256}.
 \end{aligned}                                                \tag{3}
\]
The expanded wheel removes the corresponding split
Euler factors from the two ideal sums. Every split
prime of \(S_i\) is in the wheel, since \(v_i\le65536\).
A nonzero gap below \(2^{18}\) has at most one other
split prime above 65,536. It can affect both sign
lines, as allowed in (3). For the upper, discard the
clip for local counting after imposing that primes
in the clip exceed the entire sieve level.

For completeness, condition on sign, slice and the
classes modulo \(3M\) with both height branches live.
In units of \(3M\) the lengths are
\(n2^{K-\ell-s-12}\) and \(v_i2^{K-\ell-s-17}\).
They are at least \(2^{K-E-37}\), with aspect ratio
at most \(2^{37}\) using the same actual \(\ell\)
on both sides. In the [global discrepancy proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
use \(\sqrt{32/Q}\) for the tilted dyadic graph.
The boundary exponent is at most \(9+37+648-1200=-506\).
The interior exponents are bounded by
\[
 \begin{aligned}
 18+54+1200+1+621+J+d/2-(K-E-37)&<-27000000,\\
 18+54+2400+621+2J+3d/2-2(K-E-37)&<-6700 .
 \end{aligned}
\]
The shift in \(J\) cancels the loss in lengths.
The same normalization error and fewer than \(2^{36}\)
ordered pairs fit \(2^{-256}\) after averaging.
Consequently \({\bf E}Z(Z-1)\le B_n\), with no
assumption of independent labels within a row.

The [ordinary mark](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md) at an active
position is the parity of the number of positive odd
pairs with \(r^2+6z^2=N\), equally \(4r^2+3z^2=N\).
Both equal \(\tau(N)/2\bmod2\) for \(N=7\bmod24\).
A false mark requires \(N=P u^2\) with \(P\) prime,
\(u>1\). At fixed \(P,u\), centering and conjugation
give at most \(a_{u^2}\le d_3(u)\) occurrences, even
with shared content or \(P\mid u\). The old Euler
majorant .00006745555 still applies because the
extensions only remove factors. The [ideal mark](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
instead uses \(a_u\) and .00000354. In either case
there is just one centered window. With \(c_*\) the
corresponding majorant, use
\[
                       f_n=U_n c_*+2^{-80}.                   \tag{4}
\]
Indeed the total small-cofactor endpoint error is
at most \(2(2^{160})^3\sqrt{X_0}\log X_0/H<2^{-256}\).
The large-cofactor tail after division is at most
\[
 \frac{9n}{2C\delta}\left(2^{-145}/6+
        \frac D{\sqrt{X_0}}(1+\log\sqrt{X_0})^2\right)<2^{-100}.
\]
Here the bounds use \(\delta>.1\) and \(n\le2^{18}\).
For a prime the [trace-four proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
can lose to its preliminary distance test at most
\((X_0/D^2+1)(4X_0/D^2+1)/H<2^{-220}\) per draw.
These errors and the rank rejection fit (4).

### What one answer asks for

Let \(\mathcal R\) be the requested list of row
intervals after clipping, retaining duplicates. Set
\(A(x)=\sum_{r>0\ {\rm odd}}x^{r^2}\). Over the binary
field the ordinary query is
\[
 [x^{T^2}]\,A(x)A(x^6)
      \sum_{(h,t_0,S,I)\in\mathcal R}
            x^{T^2-h^2}\sum_{j\in I}x^{2(t_0+jS)^2}.           \tag{5}
\]
One may use \(A(x^4)A(x^3)\) instead. The ideal
alternative uses the [common product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
\(C(U,V)C(U^3,V^3)\), multiplied by
\[
        \sum_{(h,t_0,S,I)\in\mathcal R}
          U^{2T-2h}V^{-t_0}\sum_{j\in I}V^{-jS}
\]
at \([U^{2T}V^0]\). Use Laurent exponents or period
\(2T\) in \(V\), since the represented and requested
addresses differ by less than \(T/\sqrt2+T/2\).
Both formulas charge the entire sum and its preparation.
An interval across row boundaries has at most two
partially queried endpoint rows and the intervening
whole rows, all with their individual clips.

### Decoding and probability

Put \(p_n=A_n-B_n\) for the widths used. The
inequality \([Z\ {\rm odd}]\ge Z-Z(Z-1)\) puts
true odd probability between \(p_n\) and \(U_n\).
A group of \(m\) independent fresh rows with the same
width has even probability at most
\[
                e(m,n)=\frac{1+(1-2p_n)^m}{2}.
\]
This follows by multiplying the expectations of
\((-1)^Z\), using (2) to keep every bias positive.
For an odd group, concatenate its slots and query
the first floor-half of the surviving interval.
Keep that half if odd and the other half otherwise.
Repeat until one slot remains. A group of size
\(mn\le2^j\) needs at most \(j\) more answers.
If every group tests even, descend one last
**untested** row of width \(n_b\) as if it were odd.
Only its odd case receives credit. With a joint
reader loss allowance .002, a lower for successful
discovery and proof within the budgets is
\[
 1-(1-p_{n_b})\prod_g e(m_g,n_g)
      -.002-f_{n_b}-\sum_g m_g f_{n_g}.                       \tag{6}
\]
Couple to preassigned independent uniform ranks
and charge every false mark even on paths never used.
On the good event the returned slot is prime and
passes the proof preconditions. The last row may
return an arbitrary position if even. Every output
still requires the actual proof. Reusing a random
row in two groups invalidates the miss product.

With \(q\) answers the all-even path can cover
at most \(2^q\) slots by summing the decreasing
capacities and the last untested capacity. For
\(q=22\) write \(U_n=cn\) with the largest
coefficient among the listed wheels. Independence
and concavity of \(\log(1-cn)\) bound the
probability of no prime below by
\((1-cL)^{2^{22}/L}\), where \(L\) is the row
cap. The relaxed success upper is .405342 for
\(L=2^{17}\) and .407888 for \(L=2^{18}\).
Even \(cL<1/24\) suffices since \((23/24)^{16}>1/2\).
These restrictions apply to the preassigned,
independent, capacity-limited strategy above.

## Pricing replay

The [fixed-width scan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.py)
uses integer bounds at scale \(2^{96}\). Round
densities down at each local multiplication and
allow one unit per factor plus two in the upper.
Round the probability gain down, the charges and
failure products up. At \(n=2^s\) here \(s\)
denotes the binary width exponent only. Reserve
one fallback row. The tested capacities in rows are
\(2^{q-s-1},\ldots,2,1\). For a fixed total, balance
the counts subject to the caps because
\(\log((1+b^m)/2)\) is convex in \(m\) for \(0<b<1\).
For a positive gain \(p\), adding one row reduces
the failure term by at least
\(p(1-2p)^{L/2}(1-p)^L\), with \(L=2^{q-s}\),
before rebalancing. The program checks this against
the debit, searches for the crossing and checks
both sides directly. Every listed comparison is
for the ordinary parity.

| Wheel exponent | Answers | Width | Starts | Floor at one fewer | Floor | Max row visits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 24 | 131,072 | 109 | .4975667609 | .5000445739 | 125 |
| 19 | 24 | 131,072 | 103 | .4980502485 | .5007559258 | 119 |
| 18 | 23 | 1,024 | 8,164 | .4999901202 | .5000204606 | 8,173 |
| 23 | 23 | 32,768 | 231 | .4995701968 | .5007000983 | 245 |

The smallest split extension giving 23 answers
on this menu is \(w=18\). The ideal variant reaches
it in 8,162 starts. At \(w=23\) the best fixed
width still needs 231 starts with the ideal debit,
giving .5007595679.

The [variable calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyvary.py)
uses \(p_n\) rounded conservatively to
\(n\alpha-n(n-1)\beta-2^{-96}\), rounding
\(\alpha\) down and \(\beta\) up from (2) and (3).
Charge all \(2^q\) positions at the ordinary
per-slot rate and a further \(256\cdot2^{-80}\).
For fixed \(m\), the best admissible \(n\) for
this score is the minimum of \(2^{18}\),
\(\lfloor2^j/m\rfloor\) and
\(1+\lfloor\alpha/(2\beta)\rfloor\), by the
first difference of the quadratic. At an exact
tie either adjacent maximizer works.

Let \(F(q,b)\) denote the minimum directed failure
bound before charges with at most \(b\) starts
and \(q\) answers. At zero answers use one untested
singleton. At \(q>0\) take the smaller of the
one-row fallback failure with capacity \(2^q\)
and
\[
       \min_{0\le m<b} e(m,n)F(q-1,b-m)
\]
with \(j=q-1\), including a skipped stage for
\(m=0\). A larger count giving at least as much
failure can be discarded since it leaves less
budget. The actual minima are for this directed
recursion, its menu and its conservative charges.
Dropping the last \(2^{-96}\) debit per row or
changing the search class can change the optimum.

| Wheel exponent | Answers | Starts | Previous floor | Floor | Slots | Row visits | Slot visits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 24 | 104 | .4981604500 | .5005438762 | 16,777,156 | 132 | 16,777,155 |
| 19 | 24 | 102 | .4978550875 | .5005377342 | 14,568,451 | 129 | 14,568,450 |
| 21 | 23 | 208 | .4997770359 | .5000289513 | 8,388,514 | 236 | 8,388,537 |
| 23 | 23 | 172 | .4996516202 | .5001554384 | 8,388,518 | 193 | 8,388,535 |

Here \(w=21\) is the first wheel meeting 23 within
the 256-start cap. At \(w=23\) there are 281,977
wheel primes, \(E=6169758,\ J=76697935\) and
\(\delta=.12715188082853607\ldots\). The
successive tested groups \((m,n)\) are
\[
 (79,53092),(44,47662),(24,43690),(12,43690),
 (6,43690),(3,43690),(2,32768),(1,32768)
\]
followed by an untested row of width 32,768.
Charging the actual slots instead gives
.50015543924. The bounds for the sampler are
38,096,413,128 random bits and 48,500,044
wheel digits. The old-wheel 24-answer case uses
23,035,040,496 bits and 348,608 digits.

The [separate replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck.py) uses
segmented prime enumeration, direct 64-digit
decimal products, an independent area calculation,
fixed copies of the four selected plans and two
probability states updated one row at a time. All
four variable floors agree within \(10^{-15}\).
This checks the plans without using the optimizer.
The fixed crossings also agree. The initial scan
used the preceding width's logarithm offset 452
and side loss 36. The final runs use 453 and 37
uniformly for arbitrary widths. The selected
plans were identical after this correction.

For the visit counts, charge the tested prefix
up to and including the first odd group, or all
tested groups on fallback. On descent from length
\(l>1\) and start offset \(a\) within a row of
width \(n\), the queried half of size \(u=\lfloor
l/2\rfloor\) touches \(1+\lfloor(a+u-1)/n\rfloor\)
rows. Add the larger remaining cost at \((a,u)\)
or \(((a+u)\bmod n,l-u)\). Within one row the
answer is \(\lceil\log_2 l\rceil\). The maximum
additional number of visited slots is \(l-1\)
by induction. The table gives exact maxima over
formal paths for each metric separately, before
(1). This sharpens the simpler 205-row upper
for the 172-start plan.

### Resources and interpretation

After 75 reserve days, two hours for setup and
decoding and 86.06894–109.21294 modeled T4-days
for deterministic proof and independent replay,
the acquisition allowance is 15,612,801–17,612,443
T4 seconds. For 23 answers that gives an average
of 678,817–765,758 seconds per pooled query.
At the worst formal path lengths it gives
80,895–91,256 seconds per row visit or about
1.86–2.10 seconds per slot visit. These are
alternative divisions of the same total. It must
cover random data, wheel generation and decoding,
CRT and root arithmetic, clipping, both series and
all masks, extraction, checking and retries. The
reader has no measured production throughput.
The [direct projection](quadratic_line_radius_strip_singular_grid_shortscan.md)
remains 202,324–232,570 single-T4 years for 50%.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlyvary.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycheck.py
~~~

On the M4 with Python 3.14.6 the two scans and
one independent check in the final version took
.21, .44 and 1.02 CPU seconds respectively.
Including the first versions gives 3.31 CPU
seconds, 3.46 summed wall seconds and 46,989,312
bytes peak RSS. The check also exercises the
[exact small-grid identities](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlylift.md).
No fitted parameters, production candidates or
accelerators were used.
