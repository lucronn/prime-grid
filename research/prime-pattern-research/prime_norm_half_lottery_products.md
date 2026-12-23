# Product valuations and a normalized matrix for the guarded hit count

## Protocol · 2026-12-20

Try to answer the [translated interval test](prime_norm_half_lottery_intervals.md)
directly. A prime-researcher suggested two evaluations of an
integer product for the count and a Cauchy matrix with shifted
nodes for tags. Combine every row *before* evaluating the
product, and try an identity-block matrix with a single
off-diagonal Cauchy block and its transpose. Require the full
binary parity and geometric field tag on repeated hits. Verify
the precision and generator costs even on empty boxes. Compare
to the same [packet and annual budget](prime_norm_half_lottery_euler.md).
Use small algebraic grids, with no fitted rates or target labels.

* For a row step \(\Delta\) of valuation \(b\), \(R=2^a\),
  put \(\Phi(D)=\prod_{0\le r<R}(D-r\Delta)\).
  Predict that the threshold \(m+(R-1)b+\nu_2((R-1)!)\)
  on its valuation detects the union modulo \(2^m\).
  Compare all signed differences through two periods on either
  side for \(m=5,7,9\), \(b=0,1,2\), odd factors 1 and 3,
  and \(R=1,2,4,8\) with \(b+a<m\). Include the origin,
  negative multiples, omitted factorial correction, and
  three rows instead of four. Check raw count as a difference
  of product valuations at successive thresholds and parity
  at a half-integral shift. Test omission of the middle term
  in the degree-two count factor.
* On two signed quadratic lists through \(3F\) for
  \(F=32,64,128\) take origins \(F,F+7,F+13\), steps
  2 and 6, two and four rows. Include signed prefixes,
  full rectangles, repeated right keys and out-of-core turns.
  Compare direct triples with the combined count and parity,
  a mixed coefficient in a product normalized at the constant
  term and a determinant coefficient over a degree-four field.
  Include the binary component. Use exact determinants on
  smaller subrectangles or independent evaluation at multiple
  field points. Check zero and nonzero tags, a spurious
  constant normalization, and cancellations on repeated keys.
  On the protected one-turn grids from the previous test
  compare the true field address and parity with direct hits.
* For \(s=1,2,3\), \(m=s+1,s+3,s+5\), test two branches,
  two starts and shifted signed intervals of length \(2^s\).
  Predict the complete list of Smith exponents of the
  single-row shifted Cauchy matrix from its low matching.
  Compare to rational valuations of Cauchy minors and
  elimination or an explicit diagonal normalization. Check
  the difference between displacement rank and actual rank.
  Test the failure of a tied integral shift at the threshold,
  and a negative control breaking the low permutation.
  Use the uniform affine count to price high-precision
  separation at the physical scale. Reject any identity
  on an exact discrepancy. Preserve any route that operates
  directly at the final residue without expanding either side.

### Refinement after the first grids

On the first period the three-row control gave no error.
The possible middle hit there was an exact zero of the
product. In the next period \(D=262,\ \Delta=6,\ F=256\)
loses the middle hit. The amended script checks both
periods. All registered power-of-two tests passed.

Test a much smaller precision loss. At 192 uniformizer
digits, each surviving entry must match through
\(q=F/2^{96}\). Use all \(R\) physical rows and
\((n-1)2^{96}\) possible columns of stride \(q\).
Keep only columns coprime to the label step. Try to
force rank above \(2^{80}\) with probability above .95
under Dirichlet GRH. Use the previous one-row sieve
and condition on the first anchor across rows. Bound
per-class guard counts by truncated inclusion-exclusion.
Repeat with 83 omitted binary places and threshold
\(2^{67}\). Test each progression bound by enumerating
the unit positions with toy guards 5, 11 and 17 at
lengths 29, 83, 197 and 1031. Check arbitrary translations
through 12 and coprime moduli 1, 7, 13, 21. Test a
common guard divisor as a failure control. Keep the
exact tag calculation separate from this sufficient
precision condition for a matrix approximation.

### Stronger shared-column test before the last pass

The 83 and 96 bit tests passed. A prime-researcher
suggests counting all rows at once and dividing by
two instead of 1024. Use the first coordinate
\(z=3v\) or \(-3v-1\) so that \(3f=2z^2-z\).
Check both branches, both determinant valuations,
the magnitude condition, no more than two surviving
positions per column and the resulting rank price
with 74 omitted bits as well. Use odd multipliers
1 and 3, \(b=2,3,4\), modulus \(2^{3b+3}\),
rows 0 through 3 and signed \(z\) from \(-2^b\)
through \(2^b\). Require the independent valuation
checks even when a signed bound fails.

## Result

The whole packet admits an exact count via two integer
product valuations and an exact 26-bit word via a mixed
coefficient of a normalized product. Alternatively one
determinant with displacement rank two gives each
component. Neither dimension nor evaluation cost is
bounded by displacement rank. For example, approximating
its Cauchy block to 74 binary digits already requires
width greater than \(2^{67}\) in a sum of separable
terms with probability above .96 under Dirichlet GRH.
The final answer needs only the first residue. A direct
way to aggregate at that precision remains open.

### One polynomial detects all rows

Use \(m=H-59=332192781,\ F=2^m,\ b=110730997\),
\(\Delta=2^bG\lambda,\ R=1024=2^a,\ n=32767\)
and exactly the earlier common rectangle and guards.
For any pair of unary degrees let
\[
 D=f(u)+g(t)-E,\qquad
 \Phi(D)=\prod_{r=0}^{R-1}(D-r\Delta),\qquad
 h=m+(R-1)b+\nu_2((R-1)!)=113610003725 .
\]
Then \(\nu_2\Phi(D)\ge h\) if and only if the pair
contributes on a physical row. Use infinite valuation
at zero. If \(\nu_2D<b\), all factors have that same
valuation, too small. Otherwise \(x=D/\Delta\) is
2-adically integral. Set \(r_*=x\bmod R\). Every
other \(r\) has \(\nu_2(x-r)=\nu_2(r_*-r)\). The
latter sum to \(\nu_2((R-1)!)\), since
\(\binom{R-1}{r_*}\) is odd. This leaves
\[
 \nu_2\Phi(D)=(R-1)b+\nu_2((R-1)!)+\nu_2(D-r_*\Delta).
\]
The row is unique since \(m>b+a\). The inert guards
force the recovered turn to be core. This also
works on any subrectangle, including translated
threshold queries restricted to the legal clip.
For arbitrary row lengths the factorial correction can
depend on the row. At length three, \(\Delta=6\),
\(D=262\), \(F=256\), row one contributes and the
uncorrected common threshold rejects it.

For a selected rectangle put \(A=\Phi(D)\) on each pair,
\[
 V_j=\prod(A^2+2^jA+2^{2j}),\qquad
 W=\prod(A^2+2^{2h-1}).
\]
The exact number of hits is
\((\nu_2V_h-\nu_2V_{h-1})/2\), and its parity is
\(\nu_2 W\bmod2\). Indeed each first factor has
valuation \(2\min(\nu_2 A,j)\), including ties because
\(z^2+z+1\) has no binary root. The second factor has
valuation \(\min(2\nu_2 A,2h-1)\), odd just on a hit.
These products are resultants. For instance use the
monic polynomial with roots \(f(u)\) and evaluate the
product of the second factors over \(t\) at those roots.
Repeated roots are counted with multiplicity.

**Precision cost.** On a subrectangle of side
\(N=2^{166096396}\) for one branch, exactly half the
values \(D\) are even. All \(R\) factors of \(\Phi\)
are then even. Hence \(\nu_2 V_{h-1}\ge RN^2
=2^{332192802}\), with the same lower bound on
\(V_h,W\). Reading ordinary low bits of the raw
resultants until their first nonzero bit cannot work
at this scale. This bound leaves normalized products
or valuations computed symbolically available.

### A unit product for the field tag

Set \(X=2^{2h-1}\). For a pair let
\(c=X/(A^2+X)\). Every such fraction is integral
at two, reducing to the exact hit bit. Use
\(\xi=\beta^{F^{-1}\bmod (2^{25}-1)}\) as in the
[guarded packet](prime_norm_half_lottery_euler.md).
Take \(d_u=\xi^{f(u)-E},\ e_t=\xi^{g(t)}\) for the
field component or both weights one for parity.
On a hit the product is \(\beta^{nr+i}\).
Reduce the fractions individually and form
\[
 Q(z,w)=\prod_{u,t}\left(1+c(z d_u+w e_t)\right),
                  \qquad z^2=w^2=0 .
\]
Writing \(Q=1+zU+wV+zwL\), the answer is
\(L+UV\). All cross terms from different pairs
cancel. The equal-pair terms left are \(c^2d_u e_t\)
and \(c^2=c\) in the residue field. Equivalently the
unreduced product would divide out its constant
term before the mixed logarithmic derivative.
The unit form avoids storing that enormous constant.
It still has one implicit factor per pair.
An independent check uses the matrix below.

### One rank-two displacement for the entire packet

Take a uniformizer \(\pi^2=2\), working over the
ramified quadratic ring at two, with the unramified
degree-25 extension for the field component.
Thus \(\nu_\pi(2)=2\). Write
\[
 x_{ru}=f(u)-E-r\Delta,\quad y_t=-g(t),\qquad
 \alpha=\pi^{2m-1},\qquad C_{ru,t}=\frac{\alpha}{x_{ru}-y_t+\alpha}.
\]
The denominator cannot vanish. Its terms have
opposite valuation parity. The entry reduces modulo
\(\pi\) to one exactly at a hit and to zero elsewhere.
An integral shift \(2^m\) instead can give a nonintegral
fraction when the difference has valuation exactly \(m\).

Use arbitrary integral lifts of the weights,
\(D_d=\operatorname{diag}(d_u)_{ru}\) and
\(D_e=\operatorname{diag}(e_t)\). Consider the square
matrix with rectangular off-diagonal blocks
\[
 \mathcal L(z)=
 \begin{pmatrix} I & zD_d C\\ D_e C^{\mathsf T} & I\end{pmatrix},
 \qquad A_0=\operatorname{diag}(x_{ru},\,y_t-\alpha).
\]
The displacement \(A_0\mathcal L-\mathcal L A_0\)
has zero diagonal blocks and off-diagonal blocks
\(z\alpha d{\bf1}^{\mathsf T},-\alpha e{\bf1}^{\mathsf T}\),
so its rank is at most two. The Schur complement gives
\[
 [z]\det\mathcal L(z)\bmod\pi
   =\sum_{r,u,t} d_u e_t\, \overline C_{ru,t}^{\,2}.
\]
This is the required word. In fact the reduced
determinant is
\(\prod_t(1+z e_t\sum_{r,u:\,\overline C_{ru,t}=1}d_u)\)
because each \((r,u)\) matches at most one \(t\).
Its degree may undercount hits on a shared column.
The linear coefficient needs no such restriction.
The construction incorporates the prime-researcher's
half-integral shift. Using identity diagonal blocks
and the transpose removes the need for a padded
low-precision permutation or disjoint row labels.

### Exact cost of separating the matrix at higher precision

First fix a row and branch, and take consecutive
intervals in \(v,t\) of length \(2^s\) with \(s\le m\).
Each quadratic permutes the residues modulo \(2^s\).
Permute the columns to match those residues. The
Smith exponents, in sorted order, are exactly
\[
          d_i=\max(0,2(m-\nu_2(x_i-y_i))-1).                 \tag{1}
\]
Use zero at an exact difference of zero. Indeed every
off-diagonal entry has strictly larger valuation than
the corresponding diagonal entry in that row. Divide
each row by its diagonal entry. The normalized matrix
reduces to the identity and is therefore invertible.
This proves (1), including the minus one pointed out
in independent review. It also proves the corresponding
lower bound on any matching submatrix for which the
same strict separation holds.

Modulo \(\pi^L\) the number of surviving exponents
\(d_i<L\) is the minimal number of generators for
the image. In particular it bounds below the width
of any factorization into two integral matrices
through a free module of that width. Indeed the
intermediate image is a submodule of a free module
over a principal ideal ring, hence generated by at
most its width, and a quotient cannot require more.
At \(L=2j\) surviving entries are precisely matches
modulo \(q=2^{m-j}\). On the previous \(s=k-24\)
square the [uniform count](prime_norm_half_uniform.md)
therefore gives \(2^{110730794}\) surviving exponents
up to relative error \(2^{-864750}\) already at
\(L=221461566,\ q=16B^2\), on every draw.
The next argument needs far less precision.

### As few as 74 binary digits

Fix \(j=74,83\) or 96 and use the unconditioned
packet law. Assume Dirichlet GRH for this part.
Put \(q=F/2^j,\ T=(n-1)2^j\). Consider the auxiliary
labels
\[
  N_{ri}=96(E+r\Delta+iq)+31,\qquad 0\le i<T .
\]
All fit the common clip and physical size bounds.
Their only purpose is to count matrix entries at
a specified precision. For fixed \(r\) they are
distinct. Each prime label has a positive norm
representation in the clip by the [signed norm
identity](prime_norm_half_lottery_pull.md). Its pair
provides a matrix entry nonzero modulo \(\pi^{2j}\).
Distinct columns \(i\) of the same row give different
pairs. No claim of primality is made about a specific
auxiliary label.

**Guard density.** Let \(g_0=835582\) be the number of
inert guards, \(S=\sum_p1/p\le g_0/2^{24}\),
\(V=\prod_p(1-1/p)^{-1}\), and \(M=96BG\) the
physical label step in the anchor. The allowed
columns, those coprime in label value to \(M\), are
the same for all rows and both random words. Each
guard removes one residue class and the conditions
at two and three are automatic. Thus the allowed
fraction \(\rho\) is at least \(1-S-g_0/T\).
In any one class modulo \(l<2^{35}\) coprime to the
guards, the count is at most
\[
 \frac{T}{l}(1-S+S^2/2)+1+g_0+\binom{g_0}2
              <\frac{T}{l}\rho(1+.00135).
\]
Use the upper inclusion-exclusion truncation through
pairs, invert the step at each guard and charge
one endpoint per term. This is valid even when the
selected class is especially favorable.

**Prime count.** Let \(Z\) count all prime labels on
these rows and columns. Use the [packet marginal
and pair estimates](prime_norm_half_lottery_euler.md)
with the same anchor length \(2^{178011516}\), slope
length \(2^{178011480}\), and
\(p_-=1.30288\cdot10^{-8},\ p_+=1.30289\cdot10^{-8}\).
The marginal mean is at least
\(\mu=RT\rho Vp_-\). Every allowed column has the
same progression step, lower and upper logarithm
bounds and endpoint margin as the original labels.

For one row use the [two-root sieve](prime_norm_prefix_message.md)
on a pair of allowed columns. The only odd primes
above three in the difference beyond the step
come from \(i-i'\), since \(q\) is dyadic. Extend
the nonnegative gap majorant to **all** distinct
ordered positions in the interval of length \(T\).
The average multiplier stays below 1.12 by balanced
occupancy modulo every squarefree divisor of the
gap. Keep the same factor \(V^2\) as in the original
guarded pair bound. With \(Z_0=2^{89005648}\),
the within-row off-diagonal cost relative to
\(\mu^2\), summed over all rows, is at most
\[
 \frac1R\frac{18(1+2^{-190})\,1.12}
                       {(\log Z_0\,p_-\,\rho)^2}<34.57/R .
\]
Nonunit positions have zero actual prime counts
and require no nonunit sieve bound.

For \(r<s\) freeze the anchor plus \(\lambda r\).
The allowed slope words form an interval. The
second label runs with step \(2P M(s-r)\),
\(P=2^{25}-1\). Its extra prime support above three
is \(l=\operatorname{rad}_{>3}(P(s-r))<2^{35}\),
disjoint from the guards. The column step \(96q\)
is a unit there. At most \(\varphi(l)\) classes
survive. The preceding per-class upper bound
cancels \(l/\varphi(l)\) in the second prime main
term up to \(1+.00135\). Regroup the first main
sum by slope and use its marginal upper on exactly
the allowed columns. The original normalized
endpoint error below \(2^{-200}\) per pair still
applies, as both word lengths and the row range
are the same. After summing and dividing by
\(\mu^2\) it costs less than \(2^{-128}\).
Keeping \(V\) common on both sides gives
\[
 \frac{\operatorname{Var}Z}{(\mathbb EZ)^2}
 \le \frac{1}{\mu}+\frac{34.57}R+
 (p_+/p_-)^2(1+.00135)+2^{-128}-1<.0352 .
\]
Here the first term charges the diagonal. We dropped
the saving \(1-1/R\) across different rows.
Chebyshev gives \(Z>\mu/20\) except on probability
below \(.0352/.95^2<.04\). No independence of
primality within this panel is assumed.

**From witnesses to width.** Each stacked row
\((r,u)\) of \(C\) has at most one \(t\) surviving
modulo \(q\), by injectivity on the cut.
A prime-researcher supplied the converse bound for
the columns. For \(u=2v+e\) write \(z=3v\) if \(e=0\)
and \(z=-3v-1\) otherwise. This is injective and
\(3f(u)=2z^2-z\). With \(t\) fixed, invert
\(2z^2-z=3(E+r\Delta-g(t))\bmod q\).
The row expansion has linear coefficient
\(3\Delta/(4z_0-1)\) and quadratic coefficient
\(-2(3\Delta)^2/(4z_0-1)^3\) since \(q\mid B^3\).
Three points in the \((r,z)\) plane have determinant
of valuation at most \(2b+1+27<\log_2 q\), hence
nonzero, and divisible by \(2^{2b+2}\). But its
magnitude is below \(3R2^k<2^{2b+2}\) from the
coordinate ranges. Thus at most two rows can survive
on any right key. Take one surviving entry per
occupied right key. The resulting submatrix is
diagonal after reduction modulo \(\pi^{2j}\), with
all selected entries nonzero. Its image requires
at least \(Z/2>\mu/40\) generators on the above event.

| Binary digits \(j\) | Precision \(L\) in \(\pi\) | Width greater than | Failure upper |
|---:|---:|---:|---:|
| 74 | 148 | \(2^{67}\) | .03889 |
| 83 | 166 | \(2^{76}\) | .03886 |
| 96 | 192 | \(2^{89}\) | .03886 |

The numerical rows use the unrounded bounds in the
script. One draw at 74 digits suffices for all larger
precisions to inherit its width floor. The individual
larger thresholds use their respective panels.
One bit per explicitly processed component at 320
decimal GB/s gives less than \(2^{67}\) per year.
The statement concerns a separation of the full
integral matrix to a given precision. It allows
algebra on the two displacement generators, a direct
residue calculation, or a scalar identity avoiding
the large intermediate representation.

### Replay and cost

Run [the product checks](prime_norm_half_lottery_products.py)
in the same M4 environment:

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_products.py
~~~

* All 64,326 row-union checks passed. Dropping the
  factorial correction changed 5,024 tests. The
  middle-term omission changed 1,524 valuation
  differences. There were 508 ties exposing the
  wrong integral shift.
* All 216 products covering 29,760 pairs agreed
  with direct triple counts and the 3,240 field
  determinants. Remove inactive rows and columns
  after reduction, then sum the determinant divided
  by the field point over all 15 nonzero points.
  Each degree is below 15, so this extracts the
  linear term. There were 122 cases of repeated
  keys and 54 nonempty zero words. The uncorrected
  mixed coefficient failed 132 times. The three
  protected checks used 13 hits, with the field
  generator adjusted to the one-column step.
* The 36 Cauchy matrices passed 1,008 displacement
  checks, 155,316 minors via the Cauchy formula,
  168 determinantal orders and 216 precision tests.
  The erroneously even exponent changed 958 entries.
  Breaking the low permutation was detected on
  all 36 grids. All 2,184 guard-class bounds,
  236 branch identities and 472 shared-column
  determinants passed. The shared-prime control
  broke the density bound 13 times.
* Four timed one-thread runs including the failed
  negative control used 2.82 CPU seconds, 2.89
  summed wall seconds and 64,618,496 bytes peak
  RSS. Inline estimates excluded. No production
  labels, accelerator, cloud or fitted frequencies.

Retain the [full packet economics](prime_norm_half_lottery_euler.md)
and [direct projection](prime_near_precision.md).
At fixed slope each original slot has over
\(2^{178011489}\) eligible prime anchors under
Dirichlet GRH assuming no prior exclusions. No extra
primes are credited to the precision panels. Keep
.002002 execution loss and the \(2^{-60}\) distance
debit, setup, input and position fees, 75 days reserve,
one trace-four proof and independently implemented
signed replay. Each path costs 553,654,609 squares
at .0066899224 seconds and 996,578,221 linear steps
at zero to .001 seconds on the pilot model.
The four-word .50888450 floor requires guard setup,
CRT, labels, extraction, checks, decoding and retries
in 15,375,460–17,368,890 seconds. The eight-packet
reporting version leaves 11,106,690–13,100,394 seconds
with a .51685424 floor after the earlier overflow
debit and 800 million reports at .005 seconds each.
No method here has a demonstrated price in either
range. The direct estimate stays at 139,017–159,354
years for 50% on one M4 thread and one T4 under
independent final survivors.




