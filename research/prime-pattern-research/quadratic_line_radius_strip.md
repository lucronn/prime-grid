# A single geometric progression across the whole prime population

## Protocol · 2026-12-18

Use the [additive strip](quadratic_line_radius_pool_geometry.md)
with \(X=2^{166096417},A=X-1,Y=A/(L\sqrt X)\)
and core \(Y_c=(1-2^{-27})Y\). Take one fixed
\(Q>Y\), congruent to one modulo every prime
through \(2^{22}\) and 6,700,417. Map **all** slots
in one array by \(j=a+bk\bmod Q,\ y=1+2j\) on
the signed interval \([-Q,Q)\). The two arrays
are independent. Test exact pairwise independence
of all slots with no assumptions on the locations
of primes. Keep every repeated seed, step and
label. Charge sampling failures, both signs, the
upper edge outside the prize core and all possible
composite marks.

* Use the fresh one-sided assumption that at least
  \(.87/2^{23}\) of the positive odd core arguments
  give primes. Derive a finite upper bound from the
  one-slope sieve. Check all success bounds over
  the **whole** resulting probability interval.
  Do not assume independent flags beyond pairs.
* For seven calls use 65,536 positions per leaf,
  one order-65,537 weight across the complete array,
  the established pair decoder, and no independent
  outer twist. Try 53 and 52 leaves with the
  [sliding refinement](quadratic_line_radius_strip_slide.md).
  Check the high-density end using the norm-one
  obstruction to cancellations of at most four
  distinct tags. Test a full 64 and 63 as a control.
* For four calls take 524,288 positions per leaf,
  an independently randomized norm-one element in
  the 64-bit field for each array, and 8 and 7 or
  7 and 7 leaves. Prove the charge for singular and
  repeated weights. Ask one total then three child
  questions, each a single geometric mask. Test the
  common density bracket by concavity using a split
  at \(2^{-22}\). Check whether two independent
  whole-array pair decodes suffice with the extra
  two-sided model \(x\le1.05/2^{23}\), keeping the
  failure of that calculation at the unconditional
  upper end. Compare the original 19- and eight-call
  schedules on total work, bits and distinct inputs.
* Verify the sampled field, order and conjugation
  identities, geometric mask and actual pair recovery
  including both endpoints of the maximum array.
  Use bounded-size controls for affine sampling,
  oversize leaves, cancellation, repeated tags,
  collisions of opposite signs and a deliberately
  bad modulus. Use independent positive-point counts
  or the separate [cyclic mask checks](quadratic_line_radius_strip_mask.md)
  for the common tape. Price setup, calls, terminal
  lookup and the dense inverse before any speedup.
  Use exponent arithmetic, one low-priority thread,
  no full-scale prime tests, training or accelerators.

## Direct sampling of every slot

Let \(W=2^{23}\), \(\epsilon=2^{-100}\), and \(L\)
be the product of the 41,003 odd primes splitting two
through \(2^{20}\). The [additive labels](quadratic_line_radius_pool_geometry.md)
are
\[
 N_y=A^2-XL^2 y^2=1+X(X-2-L^2 y^2).
\]
There are more than \(2^{82292757}\) distinct labels
for positive odd \(y<Y_c\), each exceeding
\(2^{332192807}>10^{99999999}\). No further
sieve is assumed. For \(|y|<Y\), let \(f_y\) be
the coefficient of \(q^{N_y}\) in either \(\Delta^9\)
or \(\Delta^{17}\) over the binary field, zero outside.
The [point-count proof](quadratic_line_radius_euler_sources.md)
shows that every prime contributes one. Both signs
give the same bit, including on imprimitive inputs.

Use \(D=6700417\prod_{p\le2^{22}}p\) over primes,
and take the first \(Q>Y\) with \(Q=1\bmod D\).
For \(1\le j\le22\), the primes in \((2^{j-1},2^j]\)
divide the central binomial coefficient of order \(2^j\).
Thus \(\log_2D<8388629\) and \(0<Q-Y\le D\).
The wheel has 755,450 bits, so
\(2^{82292758}<Y<2^{82292760}\). One can use
\(\lfloor Y\rfloor=\operatorname{isqrt}(\lfloor
 (X-2)/L^2\rfloor)\) since \(A^2/X=X-2+1/X\).
Only the size bounds are needed in the replay.

For each array sample independent uniform \(a,b\bmod Q\).
Use positions \(k=i+nv\), \(0\le i<n,\ 0\le v<m\),
\(T=mn\le2^{22}\). Represent \(y=1+2(a+bk)\bmod 2Q\)
in \([-Q,Q)\), with \(-Q\) empty. For distinct positions
the map \((a,b)\mapsto(a+bk,a+bk')\) has determinant
\(k'-k\), a unit modulo \(Q\). Thus the **positions**
are pairwise independent uniform draws from the entire
signed set. Every core label has two representatives.
This includes zero and nonunit strides. Among at most
\(W\) positions the probability of any repeated absolute
argument is at most \(2\binom W2/Q\), already accounted
for by the pair law. Larger subsets may be dependent.
Different arrays use entirely independent draws.

Let \(x\) be the fraction of signed slots giving core
primes. The fresh density assumption and the exact
number \(\lfloor(Y_c+1)/2\rfloor\) of positive odd core
arguments give the lower endpoint
\[
  p=(1-2^{-27})\, .87/W-\epsilon
  \ \le x\le u=8.67\cdot10^{-7}.
\]
The rounding and relative period excess together
cost less than \(\epsilon\). The upper endpoint uses
the [one-slope sieve](quadratic_line_radius_moments.md)
on a step-two interval of positive arguments. The
two roots at each split prime above the wheel outside
the divisors of \(A\) give the bound
\[
  \frac{7.696031554}{.31161166(41146000-20)\log2}
       +2^{-600}<8.66\cdot10^{-7}.
\]
This works even for the exterior \(Y_c\le y<Y\),
which has more than \(2^{82292729}\) odd arguments.
The endpoint numerator is below \(2^{82292000+50}\).
Here \(X-2-L^2y^2\) is positive and five modulo eight,
so every positive label exceeds the sieve level.

The [full tail calculation](quadratic_line_radius_strip_slide.md)
uses the positive odd interval first, then reflects it.
The reduced-square count requires a unique positive
coordinate. Its small-square prime cofactor remains
above \(2^{36000000}\) even at the exterior. The
chance of a composite mark per slot is below \(.0004/W\).
Exterior primes cost at most \((2^{-27}+\epsilon)u<2^{-47}\).
In all bounds on \(l+r\) leaves deduct
\[
 E=(l+r)n(.0004/W+2^{-45})+\epsilon.
\]
For each of four affine parameters allow 128 attempts
of \(\lceil\log_2 Q\rceil\) bits. A round of four
uses at most 41,146,380 bytes. Coupling to unlimited
draws costs at most \(4\cdot2^{-128}+2\cdot2^{-132}
<\epsilon\), including the two field samples below.

## One geometric weight per array

Write \(C(z)=\sum_{j\bmod Q} f_{1+2j}z^j\), using
signed representatives and \(z^Q=1\). The answer on
\([k,k+t)\) is
\[
 \alpha^k[z^{a+bk}]C(z)G_t(\alpha z^{-b}),\qquad
 G_t(w)=\sum_{i=0}^{t-1}w^i .
\]
For dyadic \(t\) this mask has \(\log_2t\) binomial
factors. The [cyclic calculation](quadratic_line_radius_strip_mask.md)
uses \(\beta=\alpha^n\), making every interior leaf
boundary cancel. For \(S c(a)=c(a+b)\), \(c(a)=[z^a]C\),
the answer is
\(\alpha^k(R(a+bk)+\alpha^tR(a+b(k+t)))\)
with \(R=(1+\alpha S)^{-1}c\).
Here \(Q\) is coprime to the tag orders in both fields.
Except with probability below \(2^{-758}\) per array
the orbit contains more than \(2^{41146000}\) sites.
A local backward recurrence with any terminal value
works for the differences but reads every input.

Ask for the first total. On a nonzero word enter its
tree. Otherwise enter the second tree without its
total. For depth \(d\) allow \(l\le2^d,\ r<2^d\)
leaves, padding on the right by zeros. Query the left
child at each depth. A nonzero reply selects that
child. A zero selects the right child with the previous
word if known. A nonzero hidden total must leave the
all-right path before the empty last leaf. Thus a
nonzero total gives a nonzero leaf. At leaf \(v\)
remove \(\alpha^{nv}\) and decode. Clip each question
to the actual interval, allowing empty queries.
A leaf with three or more flags is charged as unsafe.

In the 32-bit field use the [order-65,537 element](quadratic_line_radius_code.md)
with \(n=65536\). Within a leaf all tags are distinct.
Across \(m\) leaves there are
\(J_m=\sum_{j=1}^{m-1}(mn-j(n+1))=(n-1)\binom m2\)
pairs at equal tags. In the 64-bit field use
\(Z^{64}+Z^4+Z^3+Z+1\), checked by the degree-64
irreducibility criterion. From a uniform field word
\(z\ne0\), \(\alpha=z^{2^{32}-1}\) is uniform in the
norm-one group of order \(R_*=2^{32}+1=641\cdot6700417\).
Reject zero and \(\alpha^{641}=1\), less than
\(2^{-22}\) per attempt, with six attempts per array.
The \(R_*-641\) retained elements have order at least
6,700,417, so \(J_m=0\) at all planned widths.

In both fields conjugation acts by inversion on the tags.
For a distinct pair with sum \(s\), the product is
\(s/\bar s\). A singleton has norm one and a pair
cannot have norm one, since that would require a
nontrivial cube root of unity in the group. Recover
a pair by solving \(t^2+t=1/(s\bar s)\) with the
existing binary linear basis and taking \(st,st+s\).
Check membership against enumerated powers in the
leaf. Reject a missing solution or lookup. An array
with larger support can imitate a valid leaf, so
charge it where needed. The decoder table fits in
8 MiB at 16 bytes per entry for \(2^{19}\) positions,
or 64 MiB for \(2^{22}\), before indexing overhead.
A failed report earns zero. A surviving candidate
must pass the [quarter-power proof](quadratic_line_proth_fold.md)
\(2^{(N_y-1)/4}=-1\bmod N_y\) and independent replay.

## Probability with the one-sided mean

Work with core prime flags until the final deduction.
For an array of \(m\) leaves let \(K\) count the flags.
Set
\[
 B_m(x)=Tx-\binom T2x^2,\qquad d_m(x)=m\binom n2x^2/3.
\]
The first is the expectation of \(K-\binom K2\).
The second bounds the probability of any oversized
leaf by charging its three within-leaf pairs. Write
\(h_m\) for the probability of a nonzero total and
no oversized leaf. For \(x\in[p,c]\), \(c=2^{-22}\),
\[
 h_m\ge B_m(x)-J_m x^2.
\]
Indeed a singleton always works, a pair works unless
it has equal tags, and the pointwise bound is
nonpositive for \(K\ge3\). The quadratic is concave
and the replay checks both endpoints. On any range
with uniform lower bounds \(H_l,H_r\) and upper
bound \(d\) on \(d_l\), first-array priority gives
\[
 H_l+(1-H_l-d)H_r-E .
\]
A nonzero unsafe first answer can mask the independent
second success. A zero first answer cannot.

**Seven calls.** For the fixed 32-bit weight at low
density set \(H=B_r(p)-J_rp^2\). The sharper
[sliding bound](quadratic_line_radius_strip_slide.md)
gives
\[
 H+(1-H)(B_l(x)-J_lx^2)
 -\frac{x^2}{3}\left(Hn(n-1)+(l-1)n^2H^2/3\right)-E .
\]
Translating the intercept by \(bs\) for uniform
\(0\le s<n\) preserves the exact array law. Three
flags cannot cancel even with repeats. A triple
contained in a row can cost the fallback \(H\).
A split triple recovers a word, and at four or
more flags the negative pair term covers the loss.
The boundary rows are paid in full. On the common
interior the three gaps sum to twice the span, giving
the displayed term by convexity. The extra equal-tag
charge covers a pair erasing the first answer and
thereby earning just \(H\).

On \([c,u]\), four distinct tags cannot sum to zero
by uniqueness of unordered pairs. Since
\([1\le K\le4]\ge K(5-K)/6\), a simple bound is
\[
 h_m\ge (4Tx-T(T-1)x^2)/6-J_mx^2-d_m(x).
\]
This concave expression becomes weak for full arrays.
The [second-tree refinement](quadratic_line_radius_strip_slide.md)
can also count successes where the hidden total is zero.

**Four calls.** With 64-bit tags and \(n=2^{19}\),
conditional on any nonempty support the total is a
nonzero polynomial in the independent weight of degree
at most \(T-1\). Cauchy–Schwarz gives
\(\Pr(K>0)\ge Tx/(1+(T-1)x)\). Hence on \([c,u]\)
\[
 h_m\ge \left(1-\frac{T-1}{R_*-641}\right)
       \left(\frac{Tx}{1+(T-1)x}-d_m(x)\right).
\]
This too is concave, so the smaller endpoint suffices.

## Prices and controls

The high column uses only the simple total bound in
each field. The two seven-call rows use the sliding
bound in the low column. All entries include \(E\).

| Calls × bits | Leaves | Slots | Low floor | High floor | Seconds per answer at three doubling prices |
| --- | --- | ---: | ---: | ---: | ---: |
| 7 × 32 | 53+52 | 6,881,280 | .50003123 | .66545695 | 2,943,490 / 2,896,033 / 2,626,012 |
| 7 × 32 | 64+63 | 8,323,072 | .56192230 | .35444877 | 2,943,284 / 2,895,827 / 2,625,806 |
| 4 × 64 | 8+7 | 7,864,320 | .53687594 | .58845751 | 5,150,861 / 5,067,813 / 4,595,275 |
| 4 × 64 | 7+7 | 7,340,032 | .51542702 | .58699814 | 5,150,992 / 5,067,944 / 4,595,406 |
| 4 × 64 | 7+6 | 6,815,744 | .49177097 | .57601457 | 5,151,123 / 5,068,075 / 4,595,537 |

**Two calls with an extra ceiling.** For two whole
\(2^{22}\)-slot arrays use one word each and take the
first nonzero. The same low calculation with \(d_l\)
at the assumed upper bound gives .54887459 at
\(x\le1.05/W\) and .50777989 at \(x\le2^{-22}\).
At \(u\), \(B_1(u)<0\) and this argument fails.
The allowances are 10,301,461 / 10,135,365 / 9,190,289
seconds per answer. A separate [direct decoder](quadratic_line_radius_strip_direct.md)
uses unequal lengths and sharpens the ceiling analysis.

The [T4 projection](quadratic_line_radius_moments.md)
reserves 75 days including wheel and period setup,
sampling, recovery, validation and retries, charges
1 ms per nominal position, and allows 25.722–38.582
days each for proof and independent replay. The
three doubling prices are zero, 1 ms and one modular
square. All shared coefficient work belongs inside
the quoted allowance. The older [19- and eight-call
plans](quadratic_line_radius_pool.md) at their smaller
crossings used 304 and 256 answer bits, with 7,847,936
and 13,697,024 nominal inputs. Seven and four calls
here use 224 and 256 bits. The full four-call path
still has \(22+21+20+19=82\) binomial factors and
\(2^{22}+2^{21}+2^{20}+2^{19}=7864320\) expanded
taps including repeats. Its average budget is
2.34–2.62 seconds per tap. Neither the density
assumption nor the acquisition speed is established.

The [replay](quadratic_line_radius_strip.py) used
.43 user and .04 system seconds, .52 wall seconds,
and 59,408,384 bytes peak RSS on the M4. There
were 86 affine pair checks, with loss of independence
at two nonunit differences. The 116 wide decoder
tests including both endpoints took .024411 CPU
seconds. Among 44,551 small supports, 9,072 had a
repeated tag, 158 had zero total and 7,475 had an
oversized leaf. The [separate mask replay](quadratic_line_radius_strip_mask.md)
checks actual point counts through descent. An
independent prime-researcher checked the tag orders,
sampling failures, lower and upper inequalities and
concavity by hand. No prime-density data were fit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip.py
~~~
