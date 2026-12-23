# A quotient row per raw position including recovery

## Protocol · December 20, 2026

The [high-bit construction](prime_norm_window_wheel_highrows.md)
makes the initial quotient exactly 524,288. The [EFF rules](https://www.eff.org/awards/coop/rules)
allow a few more decimal digits. Try \(C=2^{173058884+39}\)
as the deterministic addition to the odd slope on the
[two-offset line](prime_norm_window_wheel_twooffsets.md),
with the original intercept and no strikes past the wheel.
Compare the 50-bit mantissa formula at \(k=2r+1\).
Check \(X<N_0<J\), all \(N_i<2^{22}X\) and the original
rate, supply, false parity, guard, digit, proof and replay
bounds with any necessary extra costs. Check the modular
arithmetic prices both flat and with quadratic scaling.
Allow one extra second for the two powers, 17 seconds of
extra setup, then vary the additional cost per reply.

* Partition \(H\) ranks into complete residue classes
  modulo \(m\), longest first. Every query including
  recovery must be the whole intersection of one class
  with the panel. Split an odd class by doubling its
  modulus and asking the smaller half. Split the final
  class on the final panel in advance by peeling smaller
  halves, down to one. Test a ceiling of \(16H\) combined
  row iterations and \(16m+\lceil\log_2\lceil H/m\rceil\rceil\)
  replies, including all blanks, overfill and rereads.
  Contrast a sequential interval with a positive initial
  quotient, and test an arbitrary suffix of the new line.
* Apply the same odd-block probability minorant to all
  initial classes. For each \(1\le m\le2048\) minimize
  the sufficient \(H\) over 315,000 through 360,000,
  check its predecessor and price the resulting worst
  path at .01, 1, 10 and 100 seconds per reply, allowing
  1 µs each for raw and row handling plus a byte per
  visit and reply. Use the [unsieved budget](prime_norm_window_wheel_orderedblocks.md)
  with its full tape, proof, reserve and execution losses.
  Maximize allowed seconds per combined row at each price.
  Compare at matched \(H,m\) with the original high-bit
  law using the same dissection. Charge a sharp blank
  lower bound there as well as an implementable ceiling.
  Reject a time saving without a priced inner algorithm.
* Exhaust small supports including multiple hits and
  arbitrary non-power-of-two moduli. Force a path loss
  from omitting the last split and from asking a larger
  half. Check the entire quotient sweep with literal
  positive counts at two disjoint ranges, unequal classes
  and interior recovery. Verify an example invalidating
  the use of length alone for a later consecutive block.
  Check the arithmetic endpoints on scaled wheel words.
  Use exact arithmetic or high precision at thresholds.
  Budget two CPU seconds on a single low-priority M4
  thread, with no fitting, production integers or cloud.

## Result

The extended line gives **one combined quotient iteration
per rank addressed, including all recovery**. The best
tested plan at one second per reply uses \(H=325221\)
and \(m=163\), at most 5,203,536 iterations and 2,619
replies. The conditional floor moves from .499999063542
to .500000130209. The modeled allowance is **3.827571732
seconds per iteration**. Physical residue vectors are
larger on this line, and an explicit sweep becomes slower.

### The first step can exceed the initial label

Use the same symbols as the [high-bit calculation](prime_norm_window_wheel_highrows.md),
with \(A=0,\ C=2^{s+39},\ s=\log_2 V=173058884\).
Keep \(a=110730965,\ D=2^a,\ r=166096404,\ X=2^{2r}\).
For all actual or reference offsets,
\[
 X<N_0<(1+2^{-35})X,\qquad
 9X/8<J=18DP(C+1+2t')<(9/2+2^{-100})X.
\]
Thus \(N_i=N_0+iJ<2^{22}X\) throughout the \(2^{19}\)
ranks. The 50-bit construction with \(k=2r+1\) gives
\(2X(1-2^{-44})<J<2X\), hence \(N_i<2^{20}X\).
Use the wider enclosure in both cases. The maximum digit
counts are 100,000,007 and 100,000,006 respectively.
The fixed wheel and residue conditions are preserved.
There are no exclusions after the wheel through \(2^{25}\).

Write \(h_0=2r+1,\ h=2r+22\). In the
[GRH endpoint bound](quadratic_line_radius_strip_grh.md)
moduli still have fewer than 160 million bits. For endpoint
arguments of size up to \(2^h/f^2\), \(1\le f\le2^{60}\),
and at least \((X-1)/f^2\), charge \(2^{r+44}/f\)
for the two endpoints together. Indeed the bracket in
(39) is below \(2^{30}\) using \(2^{27}<\log y<2^{28}\)
and \(\log m<160000000\log 2\). The slack absorbs unit
rounding. The lift intervals have at least \(2^{r+127}\)
samples. With \(P_0,P_1\) the old wheel constants, the
prime rates obey
\[
 p_- < P_0h_0/h-2^{-83}
 \le p_{\rm actual}\le P_1h_0/(2r)+2^{-83}<p_+ .
\]
The common-interior argument and the pair step of twice
the index gap still apply on the translated rectangles.
The wide intercept supplies over \(2^{173058861}\) prime
lifts per fixed rank and slope under Dirichlet GRH. Credit
no independence between ranks.

For \(N=p'f^2\) with \(f>Y=2^{25}\), repeat the
[short-square split](prime_norm_window_wheel_conditional.md)
at \(2^{60}\). The per-rank upper bound
\[
 \frac{P_1h_0}{(2r-120)Y}
 +43\frac{2^{r+44}}V+2^{-60}+\frac{2^{r+11}}V
 <4.01\cdot10^{-15}<2^{-23}P_1
\]
fits the full raw allocation. For the
[deterministic proof](prime_norm_window_quartets.md)
increase the skip threshold on \(((N-1)/D)\bmod D\)
to \(2^{h-2a}\). The remainder is uniform on odd
residues over the wide intercept. Charge an additional
\(2^{23+h-3a}=2^{-42}\) for the whole draw. The skip
can lose primes. An Euler pass at either base forces
every prime divisor to be one modulo \(D\). A composite
would give \(N=(1+Dx)(1+Dy)\) with
\(x+y\le xy+1\le2^{h-2a}<D\), forcing a skip.

For the Euler exponent \(DW+D/2\) use
\(W=2^{2r-a-1}+1+9(c+Py)\) at lift \(y\). It is below
\(2^{h-a-1}=2^{s+d_*+62}\), \(d_*=48402918\).
Bounding \(W\) itself accounts for all leading carries.
The two \(s\)-bit windows retain their previous mass
bounds. Use excess 179,943, giving a union tail below
\(2^{-268.25}\). Allow \(110730901+179943+62+1\)
small multiplications and \(h-2\) squares per power.
The product cap remains 110,910,907. The two powers
together cost another .280976741 s at fixed prices
or .913044045 s scaling every arithmetic action by
\((h/h_0)^2\). For the narrower choice these become
.254217051 s and .826087465 s. Charge one second in
either case. The operand-length sensitivity presumes
the same arithmetic implementation is available across
this small increase.

### Complete classes remove the empty prefix

A query consists of **all** ranks \(u+dv<H\) with
\(0\le u<d,\ v\ge0\). On this subsequence the starting
quotient in the [row sweep](prime_norm_window_wheel_highrows.md)
is
\[
 Q(u,d)=\left\lfloor\frac{N_0-17+uJ}{dJ}\right\rfloor=0 .
\]
Every class of size \(b\) now needs exactly \(b\)
iterations, with the clip at its actual last member.
The two residue cases, insertion of a triangular row
and inner product are included. With this zero initial
quotient there is no row removal. A plain consecutive
window beginning at 17 of length three instead needs
20 rows.

Partition by \(m\) and visit classes in decreasing size.
On odd, split the class into \(u\) and \(u+d\) modulo
\(2d\), query the smaller half and keep it on odd or
the other on even. The new class again satisfies the
same condition on its first member. An odd parent
always has an odd child. Recovery from size \(b\)
uses at most \(b-1\) more visits and
\(\lceil\log_2 b\rceil\) more replies by induction.

Let \(e=\lfloor H/m\rfloor\). All ordinary classes
except the final one have at least \(e\) later visits
available, enough even at size \(e+1\). For the last
class, peel the smaller half and query it before
continuing with the larger half. Recurse to a final
singleton. A win while peeling always fits the remaining
visits. On a blank path these leaves partition the
whole class. Every odd original class therefore still
yields a nomination. The blank path uses exactly
\[
         16H,\qquad 16m+\lceil\log_2 e\rceil
\]
visits and replies. Both are upper bounds on all paths,
since \(16m-1+\lceil\log_2(e+1)\rceil\) is no larger
than this reply cap. This sharpens the registered bound.

For the matched high-bit line put \(Q_*=\ell=524288\).
Now \(Q(u,d)=\lfloor(Q_*+u)/d\rfloor\) counts exactly
the negative indices in \([-Q_*,0)\) belonging to the
same class. Therefore the blank row total is exactly
\(16(H+Q_*)\) on any such complete dissection. It is
also achievable as an upper bound. Order classes by
decreasing total row count, breaking ties by decreasing
raw length. Split by asking the smaller total row count,
breaking ties by shorter raw length. Both lengths split
within one, as they count consecutive integer intervals.
The two orderings are compatible since the two negative
counts also differ by at most one. The preceding recovery
argument applies to both budgets.

### Prices and falsification

With \(j=H-em\), subtract pair mass
\[
 (1+2^{-59})p_+^2
 \left(\binom H2+m\binom e2+je\right)
\]
from \((p_- -2^{-60})H\). Apply the 16-panel centered
transfer, [original debits](prime_norm_window_wheel_orderedblocks.md)
and extra guard cost to this panel score. For fixed
\(m\) the marginal pair count grows by at most \(2H\),
so bisection is valid. The unmasked calendar leaves
19,919,554.706349 seconds after all stock charges, including
the raw setup, tape, 75 days reserve, base-3 proof, base-6
independent replay and handoffs. Deduct 17 s extra setup
and the new proof allowance, one microsecond each per
raw visit and row, one byte per row and reply at 320 GB/s,
and all replies. The matched line needs only the 17 s.

| s/reply | H | m | Replies | Rows | s/row | Matched s/row |
|---:|---:|---:|---:|---:|---:|---:|
| .01 | 325180 | 1614 | 25832 | 5202880 | 3.828508 | 1.465569 |
| 1 | 325221 | 163 | 2619 | 5203536 | 3.827572 | 1.465324 |
| 10 | 325313 | 54 | 877 | 5205008 | 3.825308 | 1.464713 |
| 100 | 325613 | 17 | 287 | 5209808 | 3.817958 | 1.462731 |

A single initial class at one second per reply needs
332,948 ranks, 35 replies and 5,327,168 iterations,
allowing 3.739227119 s each. At the primary matched
price the change in outer iterations frees 12,292,039
seconds or 38.95% of the year (1.63803×) **if a row
costs the same**. The break-even ratio is 2.61210.
These are service thresholds only.

The equal-cost premise fails for literal enumeration.
The matched line has \(N_i<2X\) while the new last
member in every primary class exceeds \(325000X\).
A coordinate sweep through the upper clip thus grows
by a factor exceeding 400, even before recovery.
For the undissected step \(L=J/72>X/64\), each full
row contains more than \(2^{r-15}-1\) triangular entries
since \(j+1<2^{r+9}\) throughout the clip. Increasing
the step for a class only widens a full row. The
[opposite-parity factor bound](prime_norm_window_wheel_highrows.md)
removes fewer than \(2^{r-a+33}\) indices globally
per query. Over \(2^{r-16}\) private entries per full
row remain. An implicit inner product would need to avoid
both the explicit list and the coordinate-length cost.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_dissect.py
~~~

The [replay](prime_norm_window_wheel_dissect.py) passed
16,388 support paths with prefixes zero and 17, including
90 tight blanks. Dropping the last split overran on six
ranks and two classes. Asking the larger half of three
can cost three extra visits against two available.
For \(f=1,1471\), strides \(f+1,2f+5\) and 23 ranks,
all 808 nodes agreed with literal counts, including
every descendant for \(m=1,3,5,8,11\). One M4 run
used .24 CPU and .26 wall seconds, peak RSS 22,577,152
bytes. A separate implementation exhausted 18,434
last-panel supports up to ten ranks, including 2,971
with an odd class containing at least three hits and
1,594 wins from refining even classes. All 55 blanks
were tight. It used .06 CPU and .08 wall seconds,
peak RSS 15,122,432 bytes. Independent review confirmed
the enlarged GRH, guard, proof and price bounds. No GPU,
cloud, production labels or fitting.
