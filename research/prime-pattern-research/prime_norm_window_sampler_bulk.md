# Sampling from comparisons of pooled scores

## Protocol · 2026-12-20

Build on the [Selberg panel experiment](prime_norm_window_sampler.md).
Test three possible reductions in the number and precision of
the measurements. The objective is a proved candidate under
the existing calendar, so charge the work of constructing the
measurements before assigning a search speedup.

1. Use one uniform dyadic fraction per panel. At each subdivision
   compare the cumulative squared score to that fraction times
   the total. Allow worst-case errors of \(1/64\) in units of
   one prime. Require a bound even for nonmonotone answers,
   duplicate positions and large outliers. Retest the four
   small cyclic panels, adversarial ties and complete tiny
   weight arrays. Price the classical light-wheel version.
2. On a new unwrapped line use a harmonic weight with a
   completely multiplicative sign. Try stochastic coefficient
   rounding to make every pooled squared prefix a single
   64-bit residue. Test an integer rank decoder reading
   only a few of those bits. Include the change in the
   second moment, conditioned gaps, clipping, random seeds,
   arithmetic precision and proof cost. Use \(2^{20}\)
   for the wheel limit, \(2^{219000000}\) starts and slopes,
   \(2^{109499900}\) for the level. Compare widths
   \(2^{24},2^{25},2^{26}\). Examine sparse and dense
   constructions of the whole prefix, counting the nonzero
   terms after equal progressions combine. Test exact scores
   and every prefix against a separate site calculation at
   small sizes, including prime ties, zero totals, nonunits
   of the slope, aliased high bits and wrong signs.
3. As an alternative to squared sums use Walsh measurements
   of the original linear screen at \(2^{23}\) slots, then
   recheck a short list. Bound the chance of missing a
   prime and overflowing the list, including the effect of
   measurement errors. Check the transform against direct
   evaluation on small panels.

All numerical controls are synthetic or exhaustive miniature
calculations. Use only low-priority offline M4 work, one
thread per test. Keep physical candidates, predictive
holdouts, GPU and cloud resources out of the experiments.

### Additional test after the Walsh experiment

Can the quadratic weight be sampled by **linear** sums using
a short random phase polynomial? Generate independent phase
masks on the address bits, choose one in proportion to its
squared root amplitude, and descend using one child amplitude
per cut. Test the first and second tilted moments exactly,
including an instance where the mixed quadratic terms are
essential. Price the number of pooled measurements for
two draws, allowing arbitrary errors on panels beyond the
energy cap. Compare the remaining explicit coefficient support
of the linear and squared methods.

## Decision

A finite sampler can use **52 five-bit prefix replies** for
two draws, or **90 signed 38-bit sums** for three draws.
Their modeled net discovery floors are .507011 and .501903.
The latter uses only linear sums and works on disjoint
blocks. Both use Dirichlet GRH for the supply of primes.
These are sufficient query specifications. Generating even
one reply by the explicit coefficient table exceeds the
calendar. The alternative with the smallest tested level
still has over \(2^{56999965}\) nonzero linear coefficients.
The [direct projection](prime_norm_window_reciprocal.md)
therefore stays at about 138,222 calendar years for 50%
on one T4 and a concurrent M4 thread.

## Comparisons on a cyclic panel

Start with the light-wheel population of the
[sampler calculation](prime_norm_window_sampler.md).
Keep \(m=56D,\ K=2^{221461850},\ z=2^{110730880}\).
Choose \(N=2^{28}\) cyclic positions from independent
uniform \(x,y\bmod K\). Set \(a_i=f(n_i)/G\),
\(S_j=\sum_{i<j}a_i^2,\ T=S_N\). The conditional coset
has length at least \(K/2^{27}\). The Gram error is
below \(2^{-35}\). At every slot \(i\),
\[
  \mathbb E[T\mid n_i\text{ prime}]\le A
   =1+\frac{(N-1)(1+\epsilon)}{(2/7)\log z}<13.241
\]
using the actual \(\epsilon=2^{27}z^2(1+2\log z)/K\).

Draw one uniform multiple \(U\) of \(2^{-16}\) in \([0,1)\).
Bisect the panel by comparing \(S_j-UT\) to zero at each
cut. Go left on positive, right on negative. Allow either
answer for absolute difference at most \(\eta=1/64\),
and arbitrary answers for \(T>27\). For a prime at \(i\)
every cut leads correctly whenever
\[
           S_i+\eta<UT<S_i+1-\eta.
\]
The intervals are disjoint. Only their endpoints cost
probability, even if different answers are inconsistent.
For \(0<T\le27\) each prime therefore contributes at
least \((1-2\eta)/T-2^{-16}\). Substitute
\(1/T\ge(2A-T)/A^2\). This affine bound is nonpositive
above 27, so the same estimate after substitution holds
there. On a zero-energy panel there is no prime. Averaging
over each conditional law gives
\(N\rho((1-2\eta)/A-2^{-16})>.29846642\).
Two independent draws clear .50584864 after execution loss.
The calendar allows 11,332,982 whole seconds for 56 comparisons,
or 202,374 seconds each. Packed input is 110,730,929 bytes.

## A different score on a straight line

Keep \(H=332192840,\ D=3^{69863450},\ Y=8\cdot3^{209590327}\).
Write
\[
  w=2^{20},\quad m=8D\prod_{5\le p\le w}p,\quad
  V=\varphi(m)/m,\quad K=2^{219000000},\quad
  z=2^l,\quad l=109499900\ \text{or}\ 57000000.
\]
Here \(p\) denotes a prime. Use the least \(o\ge Y\)
with residues \(5\bmod8,\ 2\bmod7,\ 1\bmod(m/56)\).
Take independent uniform integer \(0\le x,y<K\) and set
\[
                n_i=o+m(x+iy),\quad 0\le i<N\le2^{26}.
\]
There is no wrap or prior exclusion. The dyadic binomial
bound on products of primes gives
\(\log_2\prod_{5\le p\le w}p<2^{21}\). Thus \(mNK<2^{H-30}<Y\).
All labels are above \(10^{99999999}\) and below \(2Y<2^H<D^3\).
The [product bounds](quadratic_line_radius_strip_square_budget.md)
give \(.04<V<.041\). At every fixed slope the
[conditional progression estimate](quadratic_line_radius_strip_grh.md)
gives prime probability at least
\[
 \rho(V)=1/(VH\log 2)-2^{-180}>2^{-24}.
\]
The absolute count error is below \(2^{H/2+30}\). There are
over \(2^{218999976}\) prime starts per slot and slope.

Write \(H_t=\sum_{j=1}^{\lfloor t\rfloor}1/j\) locally and
\(\lambda(d)=(-1)^{\Omega(d)}\), where \(\Omega(d)\) counts
prime factors with multiplicity. Define the ideal signed score
\[
             a(n)=\sum_{d\mid n,\ d\le z}
                         \lambda(d) H_{z/d}/H_z .
\]
Every prime label has score one. This choice permits a
short second-moment proof using the identity
\(\sum_{r\mid t}\lambda(r)=[t\text{ is square}]\).

### Conditional energy at a second position

Freeze \(x+iy\) at a value giving a prime. For \(j\ne i\),
let \(M=m|j-i|\), \(V'=\varphi(M)/M\). Every \(n_j\)
on that line is coprime to \(M\) since \(n_i\) is prime,
coprime to \(m\), and exceeds the gap. Its step as a
function of \(y\) is \(\pm M\). The set of slopes is
a consecutive interval, possibly short. At most one
prime above \(w\) divides the gap, so \(V/V'\le1+1/w\).

In the expansion of \([d\mid n]\) in additive characters,
each primitive frequency with denominator \(b\mid d\)
has coefficient \(1/d\). Thus for \(b\le z,\ (b,M)=1\)
the resulting coefficient of each primitive frequency is
\[
 \frac{\lambda(b)}{bH_z}C_M(z/b),\qquad
 C_M(u)=\sum_{\substack{t\le u\\ t_{\rm off}\ {\rm square}}}1/t ,
\]
where \(t_{\rm off}\) is the part supported away from \(M\).
Indeed write \(d=br\), expand \(H_{z/(br)}\) and sum
\(\lambda(r)\) over \(r\mid t,\ (r,M)=1\).
Put \(E_M=\prod_{p\nmid M}(1-p^{-2})^{-1}\le1+1/(w-1)\).
Then \(C_M(u)\le E_M/V'\) and
\[
  \sum_{\substack{b\le z\\ (b,M)=1}}\frac{C_M(z/b)}b
   =\sum_{\substack{g\le\sqrt z\\ (g,M)=1}}\frac{H_{z/g^2}}{g^2}
   \le E_M H_z .
\]
For the equality write \(t=h g^2\), with \(h\) supported
on \(M\). Each integer \(bh\) has one such split. Using
\(\varphi(b)\le b\), the squared norm of the full frequency
coefficient vector is at most \(E_M^2/(V'H_z)\).

The separated-frequency bound in the
[earlier panel note](prime_norm_window_sampler.md)
gives a sum of squared scores on a line of length \(J\)
at most \((J+z^2(1+2\log z))E_M^2/(V'H_z)\).
Sum over at most \(NK\) frozen lines, retaining exact
lengths on the prime lines. There are at least
\(\rho(V)K^2\) prime-site draws. The relative endpoint
penalty is bounded by \(Nz^2(1+2\log z)/(\rho(V)K)<2^{-122}\).
In particular, with
\[
 F=(1+1/(w-1))^2(1+1/w)(1+2^{-122}),
 \qquad
 V\,\mathbb E[a(n_j)^2\mid n_i\text{ prime}]\le F/\log z .
\]
This is an average conditional on primality at \(i\).
The proof allows the shortest clipped lines and zero slope.

### One common randomized coefficient table per draw

Put \(R=2^{24}\). Leave the coefficient at \(d=1\)
equal to \(R\). For each other \(d\le z,\ (d,m)=1\)
round \(R\lambda(d)H_{z/d}/H_z\) to an integer \(u_d\).
Use adjacent integers with probability of rounding up equal
to the fractional part to within \(2^{-90}\). It suffices
to enclose the scaled value to width \(2^{-96}\) and round
a point in that interval on the \(2^{-96}\) grid first.
An interval touching an integer can be snapped to it.
For example \(H_q=\psi(q+1)+\gamma\) with \(\psi\)
the digamma function, so the individual weights admit
interval evaluation. The miniature implementation uses
exact rationals followed by grid flooring.

Take independent uniform \(\alpha,\beta\bmod 2^{l+96}\)
and use the high 96 bits of \(d\alpha+\beta\bmod 2^{l+96}\).
For distinct indices the two grid words are independent.
The first whole residue is uniform independent of \(\alpha\).
Conditionally the second is uniform on a coset with stride
at most \(2^{l-1}\), so every high word occurs equally
often. Coefficient errors have variance at most \(1/4\).
Seeds are fresh across panels. Define
\(a_j=R^{-1}\sum_{d\mid n_j,d\le z}u_d\) and \(T=\sum a_j^2\).

The number of active divisors at \(j\) has conditional
second moment at most \(2(1+\log z)^3\). Expand the square
and sum \(1/[d,e]\) by gcd, then allow the endpoint error
\(Nz^2/(\rho K)\) as above. The bias in normalized score
has conditional RMS below \(2^{-74}\). For the variance
term the mean number of divisors is at most
\(V(\log z+251)\). Indeed inclusion-exclusion gives
\[
 \sum_{\substack{d\le z\\ (d,M)=1}}1/d=
 V'\left(\log z+\gamma+\sum_{p\mid M}\frac{\log p}{p-1}\right)
 +O_*(2^{\omega(M)+1}/z).
\]
The radical of \(M\) is below \(z\). The sum in parentheses
after \(\log z\) is below 250 by summing through \(w\)
using \(\log w\) and adding the possible large prime.
There are at most \(2^{19}+2\) distinct primes in \(M\).
The additional line endpoint error \(Nz/(\rho K)\)
fits within the unit margin. Combining variance and
squared conditional mean, use
\[
 \boxed{V\mathbb E[a_j^2\mid n_i\text{ prime}]\le
 u=\left(\sqrt{F/\log z}+\sqrt{.041}\,2^{-74}\right)^2
 +\frac{.041^2(\log z+251)}{4R^2}.}
\]
At the first level \(u<1.328867\cdot10^{-8}\).
At primes the rounded score remains exactly one.

## Integer prefix replies

Let \(P_j=\sum_{i<j}(Ra_i)^2\). Define the ticket count
through slot \(j-1\) as \(\lfloor P_j/R^2\rfloor\).
Every prime raises the count by exactly one, even when
a boundary is integral. Read the count for the full panel,
select a uniform rank from one through the count and bisect
to the first prefix reaching that rank. A zero count loses.
Use a 128-bit random integer reduced modulo the count.

For \(N=2^b,\ b=24,25,26\) take \(c=b-20\). Each query
only needs bits 48 through \(47+c\) of \(P_j\), obtained
from a residue modulo \(2^{48+c}\). If \(T<2^c\) the
full count and every prefix are exact. Otherwise the answers
can be arbitrary. Put \(A=1+(N-1)u/V\). We have
\(2A<2^c\). An exact prime ticket has probability at least
\(1/T\), so the same tangent argument as above gives
\[
               p\ge \frac{NV\rho(V)}{V+(N-1)u}.
\]
The right side decreases in \(V\), so use .041. Subtract
\(2\cdot2^{c-128}\) for the two rank draws. At level
\(l=109499900\), the probability and timing projections are

| Width | Bits returned | Calls for two draws | Net floor | Seconds per call left |
|---:|---:|---:|---:|---:|
| \(2^{24}\) | 4 | 50 | .473894 | 236,725 |
| \(2^{25}\) | 5 | 52 | .507011 | 226,975 |
| \(2^{26}\) | 6 | 54 | .525273 | 217,326 |

Packed random inputs use 164,250,030 bytes per two draws.
One explicit evaluator forms
\(v_k=\sum_{[d,e]=k}u_d u_e\bmod 2^{48+c}\) once. For
\(n_i=A_0+iS,\ g=(S,k)\), the progression is empty if
\(g\nmid A_0\). Otherwise its starts are
\(r=-(A_0/g)(S/g)^{-1}\bmod(k/g)\), with \(r=0\)
for modulus one. Each prefix counts this progression by
one floor. Combine identical start and period pairs.
The table size is addressed below.

## A signed linear alternative

The initial test used random binary Walsh rows on the
original larger cyclic wheel with \(N=2^{23}\). Let
\(s_{ri}=(-1)^{\langle r,i\rangle}\) in binary digits,
\(a_i=f(n_i)/G\) and \(y_r=\sum_i s_{ri}a_i\).
Take \(M_0\) uniform independent rows with replacement,
allowing average absolute error .01. Repeated addresses
count separately. Use
\[
 \psi_0(t)=\operatorname{sgn}(t)\log(1+|t|+t^2/2).
\]
Retain \(i\) if \(\sum_r\psi_0(.036(s_{ri}y_r-.71))\ge0\).
Each row contributes a constant and a coefficient of
\(s_{ri}\), obtainable from its two possible signs.
Thus one integer Walsh transform suffices after rounding
the two values within \(2^{-24}\). Abort on replies above
10,000 in absolute value or more than 128 retained sites.
Recheck each survivor to .01 absolute accuracy in \(a_i\).
Choose a uniform site among rechecks at least .99,
losing on an empty list.

Conditional on any score array, \(X=s_{ri}y_r\) has mean
\(a_i\) and second moment \(T=\sum a_i^2\).
The function is 1-Lipschitz and
\(\exp(\pm\psi_0(t))\le1\pm t+t^2/2\).
At \(T\le T_0=10.604\) the reply bound follows from
\(\sqrt{NT_0}+.01M_0<10000\). For \(c=.71,\ h=.036\),
the false-pass and prime-miss upper bounds at value \(a\)
use respectively the plus and minus signs in
\[
 L_\pm(a)=\left[e^{.01h+2^{-24}}
 \left(1\pm h(a-c)+\tfrac12 h^2(T_0+c^2-2ca)\right)\right]^{M_0}.
\]
Apply exponential Markov to the exact draws and subtract
the entire deterministic error allowance in the cutoff.
For \(M_0=896\), the prime miss bound is .032896.
There are at most 86 sites of magnitude at least .35.
The expected remaining count is bounded by
\(NL_+(.002)+T_0\max_{a\in\{.002,.35\}}L_+(a)/a^2\),
since the ratio has no interior maximum on that interval.
Divide by 43 for an overflow bound below .029374.

A surviving prime sees \(J\le1+(T-1)/.98^2\) rechecks
marked. For positive integer \(J\),
\(1/J\ge(11-J)/30\). After substituting the upper bound
on \(J\) the right side is nonpositive above \(T_0\).
Average the affine bound using
\(\mathbb E[T\mid n_i\text{ prime}]\le5.363435\)
from the cyclic calculation. Including the miss and
overflow allowances gives a per-draw floor .19136236.
Four panels give .570419 net with 172,010,368 input bytes
and 758.24 seconds per query for 4,096 possible calls.
At 800 and 1,024 rows the corresponding floors are .51757
and .58520. This calculation motivated a direct sampling
method with fewer linear queries.

## Drawing a leaf by random phases

Partition the straight line into \(b\) disjoint blocks
of \(2^p\) consecutive slots. Use the rounded harmonic
scores. Within each block independently choose a phase
for each local binary index \(i\) by
\[
 s_i=\mathrm i^{\sum_j r_j i_j+2\sum_{j<k}c_{jk}i_ji_k}.
\]
The \(c_{jk}\) are independent fair bits. The \(r_j\)
are independent uniform residues modulo four for the
complex version, or uniform in \(\{0,2\}\) for the real
version. This takes only \(p(p-1)/2+2p\) bits per complex
block or \(p(p+1)/2\) per real block. For any binary tree node
\(v\) write
\[
       Z_v=\sum_{i\in v}s_i a_i,\qquad B_v=|Z_v|^2 .
\]
Measure every block root and select a block proportional
to its \(B\). A zero total loses. At each subsequent cut
measure only the left child. Subtract it from the parent
to get the right child. Choose between them in proportion
to their \(B\)'s and recurse, keeping all original signs.
A selected nonzero parent always has a nonzero child.
There are \(b+p\) calls per draw. Complex calls return
two signed components.

### Why this distribution gives weight to primes

For a fixed score array and target leaf \(i\) let \(h_v\)
be its conditional path probability starting within \(v\).
Set it to zero if a required choice has zero total.
At a leaf \(h=1\). At a split take the child containing
\(i\) first, with squared amplitude \(x\), path probability
\(h\), and sibling squared amplitude \(y\). The parent
path probability is \(xh/(x+y)\), with zero for a zero
denominator. Average the independent relative phase of
the two children. The first two moments of the parent
mass are \(x+y\) and \((x+y)^2+\kappa xy\), with
\(\kappa=2\) complex or 4 real. In the real case all
amplitudes are real. Consequently
\[
 \mathbb E[B_v h_v\mid\text{children}]=xh,\qquad
 \mathbb E[B_v^2 h_v\mid\text{children}]
          =xh\left(x+y+\kappa\,\frac{xy}{x+y}\right).
\]
Here each child amplitude omits its irrelevant overall
phase. At every level \(\mathbb E[B_vh_v]=a_i^2\).
A sub-block with fixed high bits still has the same
random law up to overall phase.

For the cross term condition on all lower quadratic
coefficients and the target child's linear coefficients.
The sibling's linear coefficients differ by independent
shifts of zero or two from the mixed terms involving
the split bit. These shifts remain uniform even if the
target child is the shifted one, since the original
linear coefficients were uniform. Averaging the sibling
therefore kills every off-diagonal pair and gives
\(\mathbb E[xhy]=a_i^2\sum_{\rm sibling}a_j^2\).
This is where the mixed terms enter.

For example, in a single block of energy \(T\) in the
complex case, \(xy/(x+y)\le y\) implies
\(\mathbb E[B^2 h]\le a_i^2(3T-2a_i^2)\).
One can draw \(m_0\) independent masks over that same
block and choose a root proportional to mass. Cauchy
gives leaf probability at least
\(a_i^2/[T+2(T-a_i^2)/m_0]\) for \(a_i\ne0\), by
expanding the product of one tilted mass and the sum
of root masses. The disjoint design avoids reading
the same full block for all the initial probes.

### Bound for the disjoint design

Condition on slot \(i\) being prime. The tilt \(xh\)
has mean one. The function \(xy/(x+y)\) is concave
on the nonnegative quadrant with its continuous value
at zero. Its Hessian is negative semidefinite by the
square \(-2(y\,dx-x\,dy)^2/(x+y)^3\). Apply Jensen
under the tilt jointly over all random signs, rounding
and line draws in this conditional law. The upper bound
on \(V\mathbb E[B_v^2 h_v]\) can be iterated from a leaf by
\[
 C_0=.041,\qquad D_j=2^j u,\qquad
 C_{j+1}=C_j+D_j+\kappa\,C_jD_j/(C_j+D_j).
\]
Indeed \(V\mathbb E[xh\,y]\le D_j\) by the conditional
second-moment bound for the sibling slots. Both variables
enter the update monotonically.

For a fixed array with \(a_i=1\), let \(g\) denote
its block, \(Q=\sum_{\rm roots}B\), and
\(d(a)=\mathbb E_s[B_g h_g Q]\). Independence of other
blocks yields
\[
     V\mathbb E[d(a)\mid n_i\text{ prime}]
        \le L=C_p+(N-2^p)u.
\]
Moreover \(d(a)\ge T\) since the update before Jensen
adds at least the sibling energy at each step, then the
remaining roots contribute the rest. Cauchy gives
\(\mathbb E_s[B_g h_g/Q]\ge1/d(a)\), taking zero when
\(Q=0\). The affine lower bound
\(2V/L-V^2d(a)/L^2\) is nonpositive for \(T>2L/.04\).
Thus any output on such arrays is harmless to the bound.
Elsewhere, each real or imaginary component of \(RZ_v\)
is at most \(R\sqrt{2^p\,2L/.04}\) in magnitude by Cauchy.
Centered residues of the widths below recover them exactly,
including subtraction. After averaging, the single-draw
floor is \(N\cdot.041\rho(.041)/L\).

Each categorical choice uses a fresh uniform multiple of
\(2^{-128}\) for cumulative sampling. Charge at most
\((b-1+p)2^{-128}\) per draw by coupling at the exact
cutpoints. The following alternatives were explored
analytically, with no label-based tuning. All use
\(l=109499900\) except the final row at \(57000000\).

| Draws | Components | Blocks | Depth | Bits per component | Total calls | Net floor | Seconds per call left |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 32 | 21 | 39 | 106 | .503333 | 110,713 |
| 3 | 2 | 6 | 21 | 38 | 81 | .508633 | 92,183 |
| 3 | 1 | 9 | 21 | 38 | 90 | .501903 | 82,755 |
| 4 | 2 | 5 | 20 | 37 | 100 | .516073 | 31,183 |
| 4 | 1 | 7 | 20 | 37 | 108 | .516712 | 28,795 |
| 4 | 2 | 64 | 20 | 39 | 336 | .506567 | 8,544 |

Packed input bytes in order are 164,252,718, 246,376,620,
246,376,833, 328,501,915, 328,502,075 and 276,008,800.
These include fresh starts, slopes, rounding seeds, all
mask randomness and 128-bit choices. The upper time per
call here is the average available over the full sequence.
Root and late-child queries need different amounts of work.

## The cost that remains

All schedules charge the [seventh-root proof and independent replay](prime_norm_window_turns.md)
with the centered discriminant check. The CRT and size
conditions above satisfy its hypotheses. As in the
[earlier calendar](prime_norm_window_sampler.md), charge
652,514,127 square equivalents per primary and 664,385,680
for one replay at .0066899224 seconds each, with 365 days,
75 days reserve, three hours for setup, 120 input seconds,
.001 second per slot and \(.002002+2^{-60}\) execution
loss. The available time must cover all coefficient work,
measurement, selection, additional arithmetic, retries
and unfused operations. Count up to four primary attempts
and stop at the first proof. The prime counts require
Dirichlet GRH. The proof of a selected number is deterministic.
The calendar excludes competition for priority and publication.

A linear reply on the straight line can use a signed
sum over one clipped arithmetic progression for each
\(d\) with \(u_d\ne0\). A block can be masked in linear
time by extending its phase list one bit at a time.
The quadratic prefix code uses progression counts for
the merged pairs. Neither explicit table is feasible.
In detail take \(z/2^{39}<p\le z/128\). By the elementary
binomial count \(\pi(t)\ge.69t/\log t\) at these sizes,
there are more than \(z/2^{35}\) such primes. Each has
\[
     R H_{128}/(1+\log z)>1,\qquad
     1\le |u_p|\le 16
\]
even after rounding at either level. For different such
primes \(p,q\), their product exceeds \(z\), so the only
ordered pairs with lcm \(pq\) are \((p,q),(q,p)\).
The coefficient \(2u_pu_q\) survives residue reduction.
This gives over \(z^2/2^{72}\) nonzero lcm entries after
equal denominators merge, and over \(z/2^{35}\) terms
for the linear version. These estimates concern explicit
preparation before clipping to the progression. Many
terms have no occurrence in a particular short block.

One can bound the expected number of actual contributions
at a slot by \(V(\log z+251)\) with the same reciprocal
count at fixed slope and uniform start. At the shorter
level this is below 1.63 million. Summing over the
initial blocks across four draws gives an upper bound
of \(4.38\cdot10^{14}\) on the expected number of
contributions. Generating that stream is open. Any method
that evaluated all the individual scores first could
use the simpler direct prefix table for selection.

The next computational target is a **signed sum over
one dyadic interval**. Seek a recurrence that aggregates
the harmonic coefficients against a quadratic phase
without building a denominator table. Compare the work
to just accumulating the scores when available. Require
the recurrence to include the clip to the finite line,
all carries of the 37–39 returned bits and the cost of
forming its input. A count of returned bits alone gives
no speed credit.

## Reproduction and observations

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rank.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_bulk.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_walsh.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_tree.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_blocks.py
~~~

* The [comparison replay](prime_norm_window_sampler_rank.py)
  checked every legal sign vector in 3,750 small arrays.
  Of 401,988 vectors, 232,784 were nonmonotone. There
  were 5,048 touching comparisons, 2,582 exact ties and
  1,290 overflowing arrays. Across the four earlier
  populations the 37,888 panels represent 2,483,027,968
  panel and dyadic rank pairs via exact interval counts.
  Independent counts from runs of prime positions agreed.
  Worst-case selection probabilities were .230166, .289009,
  .318939 and .304111 against analytical miniature bounds
  .216603, .274679, .304045 and .283003. Both ladders and
  trial primality agreed on all 352 values.
* The [harmonic implementation](prime_norm_window_sampler_bulk.py)
  matched 355 frequency coefficients and 24 Gram identities,
  including 16 nonsquarefree frequencies, and verified all
  28 seed pairs in an eight-index control. Across 800 line
  and modulus cases, 27,680 pooled prefixes matched the
  direct calculation. There were 4,424 prime tickets and
  7,609 exact rank selections under the cap. Lowering the
  cap generated 387 overflows across the tests, with
  264 changes in the reachable rank list. Twelve lines
  had no ticket. Dropping repeated prime powers changed
  44 scores and omitting signs changed 595 squares.
  Both ladders matched trial labels at 1,068 sites.
* The [Walsh replay](prime_norm_window_sampler_walsh.py)
  checked 144,402 exponential inequalities, 21,216 row
  moments and 31,824 decisions against direct summation.
  Concentrated and aligned errors changed 32 signs. Omitting
  repeats changed 809 and dropping the constant changed
  2,903. The 2,366 prime boundary ties all passed.
  The 2,300 labels rechecked included 702 primes and
  1,598 rejections. The largest 32 sampled panels averaged
  .270908 selected prime mass against .145096 for uniform
  sites in the associated population. These samples are
  implementation checks.
* The [tree replay](prime_norm_window_sampler_tree.py)
  checked the larger full mod-four quadratic ensemble with
  33,856 phase paths, 380 leaf moment checks and
  117,772,288 ordered pairs grouped by root mass. A separate
  loop checked 331,776 ungrouped pairs. The eight-site
  miniature gave .332332 prime mass with two roots, versus
  .309184 with exact squared sampling. Removing all quadratic
  terms on the all-ones vector at depth three gave second
  moment 27 versus the allowed 22. At depth five even the
  combined success probability fell to \(438615/1048576\)
  below \(32/63\), since both linear roots can vanish.
* The [block implementation](prime_norm_window_sampler_blocks.py)
  separately checked all phase pairs on two four-site
  block pairs under each priced seed law. All 22 leaf
  bounds passed. It compared 6,926 signed pooled calls
  and 3,854 child subtractions against direct arithmetic
  using centered residues. There were 2,243 incorrect
  root values with deliberately narrow seven-bit residues.
  Across 928 draws it returned 923 labels and five zero
  panels. At depth seven in the toy proof parameter, the
  complex version selected a prime in 32 of 144 draws and
  the real version in 36, against a mean fraction .138943
  across all slots. The draws use overlapping populations.
  These small rates carry no target-size inference.

For the exact harmonic prefix tests the miniature coefficient
scale was 32. With one fixed rounding seed per population the
full small draws gave the following rates, including empty
draws. The period counts are after lcm merging.

| Proof depth | Starts | Panel | Level | Linear terms | Merged terms | Uniform | Integer tickets |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 16 | 4 | 7 | .109375 | .157440 |
| 5 | 8 | 16 | 32 | 10 | 45 | .249023 | .363214 |
| 6 | 16 | 32 | 64 | 18 | 149 | .176270 | .282060 |
| 7 | 8 | 64 | 128 | 37 | 617 | .121826 | .222960 |

The final synthetic 4,096-position linear read used integer
scale \(2^{24}\). Exact rational preparation includes the sign
recursion, all harmonic numbers and rounding. Reading includes
generating the phases, setting up the progression and summing
its visits. These are single-run measurements on small inputs.

| Level | Coefficients | Phase visits | Setup ms | Read ms |
|---:|---:|---:|---:|---:|
| 32 | 14 | 8,918 | .094 | .871 |
| 128 | 55 | 11,169 | .350 | 1.087 |
| 512 | 219 | 13,540 | 4.259 | 1.379 |
| 2,048 | 878 | 15,923 | 14.025 | 1.936 |

Independent reviews checked the conditional gap norm,
rounding, comparison clipping, moment recurrence, block
extension and budgets. Timed low-priority M4 work including
repeats used the following resources.

| Replay | Runs | CPU s | Summed wall s | Peak RSS bytes |
|---|---:|---:|---:|---:|
| Comparisons | 2 | 2.34 | 2.50 | 71,925,760 |
| Harmonic prefix | 2 | 2.19 | 2.38 | 71,499,776 |
| Walsh | 1 | .61 | .65 | 86,147,072 |
| Phase tree | 2 | 2.26 | 2.41 | 72,450,048 |
| Disjoint blocks | 2 | 3.21 | 3.27 | 73,498,624 |

Zero GPU, Colab, production labels or predictive holdouts.
