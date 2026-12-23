# Pricing all selected intersections on the common hidden word

## Protocol · 2026-12-20

Use the [same 56 quartets](prime_norm_window_bundles.md)
and charge **one nomination** after 22 arbitrary
binary answers. Give away the wheels and all 55
relative middle differences, independent coins and
training, and initially the low and high edge
columns of fixed widths \(j,\ell\). This includes
the case of separate groups by disclosing additional
relative differences. Start at \(j=\ell=0\).
Can the probability of *any* selected prime be kept
below .50 on this draw, despite tailoring every
nomination to all the differences? The previous
bound ended at 40 quartets per group.

Test the following argument before any physical
search or predictive experiment.

* Trim each true prime set to \(p=.017569/131072\)
  as in the previous calculation. Keep exact
  hit patterns with at most \(r\) slots per quartet,
  initially \(r=4,5,6,7,8\), and charge sites
  with more hits using the unconditioned prime-first
  ordered pair bound. Keep the mass already spent
  when a list selects a discarded site. No such
  site is removed from a real prime search.
* On the middle-word cycle project the indicator
  of each arbitrary selected union onto one common
  finite set of frequencies. Use the orthogonal
  basis of disjoint hit patterns. Bound the expected
  norm of the remaining pair matrices by Parseval
  on independent shifts, **before** selecting a
  list. Include all 1,540 pairs and let the
  projection depend on the public edge words.
* Bound the projected energy by a sparse Fourier
  test of the full quartet. Presieve through
  \(2^a\) at a cost chosen from the dimension,
  then use a Selberg square rough above this
  cutoff. Use finite inclusion-exclusion to test
  the small-prime count on the cycle and factorial
  moments within each translate. A nonzero rough
  frequency must retain a prime above the cutoff
  in its denominator. Check its leakage into
  the test without assuming an integer period.
  Target energy at most \(5.3s\) times the
  selected mass, with \(s=.017569\).
* Apply positivity to the projected sum across
  all 56 quartets. Test two, three and four
  as the breakpoint converting pair counts to
  a missed mass. Compare with the complete
  binomial tail of occupied quartets, allowing
  arbitrary dependence inside each quartet.
  Reject a width when the rounded upper estimate
  reaches .50. If successful, try positive edge
  widths with the same test. Check the original
  61,979,578-unit budget as a control.

Use exact rationals or outwards numerical enclosures
for physical constants. Replay toy signed phases,
fractional periods, primes crossing the small/large
cutoff, duplicate and nested hits, omitted patterns,
adaptive subsets and wrong shifts. Require exact
rational identities or Fourier agreement within
\(10^{-9}\), plus failures from ignoring a tail,
counting repeated hits as different quartets or
suppressing a wrap. Use one low-priority offline
M4 thread. No production draws, holdouts, GPU or
cloud work. A ceiling for this disclosure is
distinct from a method of acquiring even one
answer or a proof of a prize prime.

### Constants before the first replay

The initial floating design calculation favored
\(r=6\), with a projection of at most \(2^{234}\)
frequencies. For all five cutoffs let \(b\) be
the ceiling log of the number of nonempty small
patterns. Use \(2^{2b+48}\) modes, \(a=2b+70\),
and thresholds 5,170, 4,640, 4,260, 3,960 and
3,710 out of 32,768 for presieving. Use the
1,160th falling moment, Bonferroni orders 256
and 20,000, and a rough sieve exponent leaving
\(256a+10000\) bits of slack in the denominator
estimate. Test edge costs 0, 10 million and the
earlier maximum. Try the Cauchy saving on the
sum of all pair errors. Compute the largest
certified common edge cost for this choice of
constants by monotone binary search. A separate
researcher proposed combining the four translate
counts after removing the primes above \(2^{64}\)
that identify two ranks. Check that refinement
separately if the first calculations pass.

### Pooling after the first replay

The first pass certified all 56 through an edge
cost of 12,537,689. For the six-hit cutoff pool
all four translates. Put the primes up to \(2^{45}\)
and **every** larger small prime dividing an
inter-translate gap into the first pool. Use
Hölder there and then the distinct-label bound
on the rest. At factorial order 2,100, generating
parameter .16 and threshold 15,200, test a
\(2^{-256}\) upper bound in the ideal CRT
experiment. Keep the order-20,000 finite transfer.
Price 15,205 survivors in the sparse energy
bound. Test all moment inequalities in a miniature
with deliberately colliding ranks. Treat the
initial individual-translate calculation as a
control and recompute the edge boundary.

## Result under Dirichlet GRH

The [selected-site refinement](#the-full-56-quartet-bound)
below improves the upper probability to **.494187258608**
through fixed edge cost 61,979,578. It reaches
**.494180582888** through adaptive cost 61,979,500.
Both allow all 55 relative differences, 22 arbitrary
binary answers and one nomination on this draw.

### First bound using all occupied sites

On this one draw, after all 55 relative shifts
are revealed, **22 arbitrary binary answers and
one nominated position succeed with probability
below .496891** when the edge widths are zero.
Even with 25 million extra low bits of **every**
start the ceiling is .499411. The formula stays
below .50 for fixed widths \(j,\ell\) with
\(j+\ell\le29836807\). It gives .505223 as an
upper estimate at \(j=61979578,\ell=0\), which
leaves that larger disclosure open. The proof
grants the selector the correct prime indicators
when assessing the best achievable coverage of a
list. The list itself must depend only on the public
variables and independent randomness.

This settles the one-bit gap to the
[23-answer plan](prime_norm_window_zero.md) for
the stated observation model at the smaller
widths. That plan has a conditional .500027405556
net floor and still needs a way to obtain its
answers on time. The upper bound below even
credits a true prime without requiring a proof.

### The draw, the list and the shared unknown

Use the [linear sampler](prime_norm_window_strips.md)
with wheel \(W\) from five through \(2^{25}\),
7,284 repeated guards with product \(J\), and
no prior exclusions. Put
\[
 X=2^{332192808},\quad A=2^{110730963},\quad
 K=AWJ,\quad C=W/J,\quad L=221229713-\operatorname{bits}(C).
\]
Each of 56 independent quartets has a uniform
passing wheel word \(y<C\), independent uniform
\(L\)-bit word \(w\), and fixed guard residue \(c_*\).
Its labels, at \(0\le i<32768,\ 0\le d<4\), are
\[
 X+1+4A(3+18(c_*+J^2(y+Cw)))+72(iK+dX/2^{18}).
\]
A hit means an actual prime. Each label is in
\([X,2X)\). Disclose all wheel words and the
lowest \(j\) and highest \(\ell\) bits of each
\(w\), then all differences between its middle
word and the first middle word modulo
\(H=2^{L-j-\ell}\). Write \(h=172942849-j-\ell\),
so \(H\ge2^h\). All widths used below satisfy
\(j+2\ell\le61979578\). The stated successful
range on \(j+\ell\) implies this requirement.

Freeze independent coins and training. At most
\(2^{22}\) distinct positions can appear over all
leaves of the answer tree. A success requires a
prime somewhere on this public list. Conversely
an oracle knowing the hidden word can name a
hit on the list with 22 bits. Conditioning on
the disclosed edges and wheels, the prime sets
are fixed subsets of the cycle of length \(H\).
After relative disclosure the list can depend
on all offsets. Its covered probability is the
union measure in the common unknown middle word.
Averaging over the offsets is equivalent to
shifting each quartet by an independent uniform
rotation \(u_i\), because a common rotation
preserves every union measure and the public
differences. Hereafter \(i\) indexes a quartet.
All norms and cycle measures are normalized.

Use the [smoothed class estimate](prime_norm_window_bundles.md)
to trim each slot's prime set to measure at most
\(p=s/131072,\ s=.017569\). This costs at most
\(2^{-17}+2^{-100}\) in expected union measure
over **all** slots. The proof uses this trim
only in the upper estimate. Set \(t=2^{22}p=32s\).

### Disjoint patterns and the discarded cost

At each point of quartet \(i\)'s cycle write the
exact set of trimmed slots hit there. For each
nonempty such pattern of size at most \(r\),
use its indicator as one atom. These atoms are
disjoint, even for slots with identical or
overlapping prime sets. For the list chosen after
seeing the rotations, let \(g_i\) be the union
indicator of the atoms meeting that list. Write
\(x_i=\int g_i,\ x=\sum_i x_i\). Let \(d_i\)
be the measure of sites meeting the list with
**more** than \(r\) trimmed hits, and \(d=\sum_i d_i\).
The union bound gives \(x+d\le t,\ x_i+d_i\le s\).
Charging all discarded sites to the list here
would invalidate the first inequality.

For a bound on the **expectation** we may use all
sites with more than \(r\) hits, including all
positions omitted by the list. Such a site has
at least \(r(r+1)\) ordered pairs of true hits.
The [prime-first bound](prime_norm_window_strips.md)
gives an unconditioned mean at most \(12.052s^2\)
per quartet since its nominal \(\mu\le s\).
This step averages the wheel and edges too. Thus
\[
             \mathbb E d\le d_*=\frac{56\cdot12.052s^2}{r(r+1)}.
                                                               \tag{1}
\]

### One projection before the selector chooses

Write \(D=\sum_{j'=1}^r\binom{131072}{j'}<2^b\)
and \(m=2b+48,\ a=m+22\). For \(r=6\) use
\(b=93,\ m=234,\ a=256\). In each quartet
divide every nonempty atom indicator by the square
root of its measure, forming an orthonormal family
\(v_{i,c}\). Write
\[
 U_i(k)=\sum_c |\widehat v_{i,c}(k)|^2,
 \qquad \sum_k U_i(k)\le D .
\]
Take \(\Lambda\) to contain zero and every frequency
where some \(U_i(k)>2^{-b-42}\). Its size is below
\(1+56D2^{b+42}<2^m\). These modes are determined
by the fixed sets **before** the rotations. They
need never be constructed. Let \(\Pi\) be their
orthogonal projection.

For \(i<j'\) the inner product of the omitted
parts of two shifted atom combinations is given
by a matrix \(B_{ij'}\) in these bases. Its
entries are sums over \(k\notin\Lambda\) of
\(\overline{\widehat v_{i,c}(k)}
 \widehat v_{j',c'}(k)e^{2\pi i k(u_{j'}-u_i)/H}\).
By orthogonality of the uniform relative shift,
\[
 \mathbb E_u\|B_{ij'}\|_F^2
    =\sum_{k\notin\Lambda}U_i(k)U_{j'}(k)\le 2^{-42}.
\]
This controls *all* lists. The coefficient norm
of the selected union is \(\sqrt{x_i}\). Even
after observing every rotation, the total pair
error is bounded by
\[
 B=\sum_{i<j'}\sqrt{x_i x_{j'}}\|B_{ij'}\|_F,\qquad
 \mathbb E B\le
 \sqrt{\frac{55t^2}{112}\binom{56}{2}2^{-42}}
 =880s\,2^{-21}.
                                                               \tag{2}
\]
We used \(\sum_{i<j'} x_i x_{j'}\le55t^2/112\)
pointwise, then Cauchy and Jensen.

### From sparse test functions to overlaps

We prove below that for every quartet, every
unit \(L^2\) trigonometric polynomial \(P\)
with at most \(2^m\) cyclic frequencies satisfies
\[
    \int |P|^2\sum_{\text{slots in quartet}}
                   1_{\text{prime}}\le\kappa s .            \tag{3}
\]
The bound is uniform over all fixed wheels and edges.
Applying Cauchy on the selected support and taking
the supremum over unit vectors on \(\Lambda\) gives
\(\|\Pi g_i\|_2^2\le\kappa s x_i\). Translations
preserve this estimate. Let \(k\) be the number of
quartets meeting the selected, retained patterns at
a point after shifting. The constant coefficient of
the sum of the projections is \(x\), so
\[
 \int\binom{k}{2}\ge
 \frac{\|\sum_i \Pi g_i(\cdot+u_i)\|_2^2
                  -\sum_i\|\Pi g_i\|_2^2}{2}-B
 \ge\frac{x^2-\kappa s x}{2}-B .
                                                               \tag{4}
\]
The diagonal uses the full quartet in (3), with
no regularity assumption on the selected slots.

For any integer \(c\ge2\) let \(N\) count **all**
quartets with a trimmed hit at the point. For
\(0\le k\le N\),
\[
 1_{k>0}\le k-\frac{k(k-1)}c+
                   (N-1)(N/c-1)_+ .
\]
For \(1\le k\le c\) the first two terms suffice.
For \(k>c\) the correction at \(k\) gives equality
and increases up to \(N\). A fixed point before
selection sees independent rotations, each with
full hit probability at most \(s\). The last term
therefore has expectation at most
\(T_c=\mathbb E[(N_*-1)(N_*/c-1)_+]\) for
\(N_*\sim\operatorname{Binomial}(56,s)\).

Add the cost \(d\). For \(c=2,3,4\) the function
\(x+(\kappa s x-x^2)/c\) increases on \([0,t]\).
Set \(x=t-d\) for an upper bound and apply Jensen
in \(d\). The resulting expression increases up to
\(d=t-\kappa s/2>d_*\). With \(z=t-d_*\), the
upper bound for one nomination is
\[
 t-\frac{z^2-\kappa s z-1760s\,2^{-21}}{c}
        +T_c+2^{-17}+2^{-100}.                              \tag{5}
\]
For \(c=3\), \(T_c<.023270735826\). The first
and last terms account for all nominations and
the excess trimmed primes respectively.

## The sparse test bound

At a fixed slot the label is \(n(x)=n_0+Mx\)
on \(0\le x<H\), where \(M=72K2^j\) has
precisely the primes through \(2^{25}\).
Write \(V=\varphi(M)/M\), with
\(.03240017066179<V<.03240017180909\).
Presieve by all primes \(2^{25}<p'\le2^a\),
calling their product density \(\rho=\prod(1-1/p')\).
By the [product bounds](quadratic_line_radius_strip_square_budget.md),
\(24.986/a<\rho<25.01/a\) for each displayed
\(a\). In particular \(\rho>1/16\).

Set \(z_0=\lfloor(h-256a-10000)/2\rfloor\),
\(Z=2^{z_0}\). Use the [Ramanujan square](prime_norm_window_bundles.md)
restricted to squarefree \(d'\le Z\) having
all prime factors above \(2^a\), including one.
With \(c_{d'}\) the Ramanujan sum put
\[
 G=\sum_{d'}1/\varphi(d'),\qquad
 \nu(n)=\left(\frac1G\sum_{d'}
                \frac{\mu(d')c_{d'}(n)}{\varphi(d')}\right)^2 .
\]
Its full-period mean is \(1/G\) by orthogonality.
Every prime label exceeds \(Z\), so \(\nu=1\)
at a prime. Grouping the harmonic sum through
\(Z\) by the radical after removing primes through
\(2^a\) gives \(G\ge V\rho\log Z\). These are
formal estimates on finite sums.

### Keeping the presieve in the weighted mean

Let \(D_s(n)\) count presieve primes dividing
\(n\), and put
\[
 I(n)=1_{D_s(n)=0},\qquad
 B_0(n)=\sum_{j'=0}^{256}(-1)^{j'}\binom{D_s(n)}{j'}.
\]
Then \(0\le B_0-I\le\binom{D_s}{256}\).
Its mean excess over \(0\le x<H\) is below
\(2^{-1000}\). Indeed the independent uniform
residue estimate is at most \(3^{256}/256!\)
since \(\sum 1/p'\le-\log\rho<3\).
Each prime tuple contributes at most \(1/H\)
additional rounding error as it fixes one CRT
class. The products are distinct integers up
to \(2^{256a}\). Also \(\|P\|_\infty^2\le2^m\).

For \(E=B_0(\nu-1/G)\) we claim
\[
                 \max_k|\widehat{E(n(\cdot))}(k)|
                              <2^{6-a}/G .                 \tag{6}
\]
Here the hat is on the finite cycle of \(H\)
terms, including frequency zero. First expand
over the complete rational periods. The coefficient
of \(B_0\) at reduced denominator \(q_s\) has
magnitude at most
\(\prod_{p'}(1+1/p')/q_s<16/q_s\), since every
contributing product must contain \(q_s\). In
\(\nu-1/G\) the reduced denominator \(q_r\)
exceeds \(2^a\), with coefficient bounded by
\(3^{\omega(q_r)}/(G\varphi(q_r))\). This uses
the [three local choices](prime_norm_window_bundles.md)
in the square. The two denominators are coprime,
so a reduced frequency with denominator \(q=q_s q_r\)
has a unique decomposition. Affine substitution
permutes numerators and introduces unit phases.
We have \(2^a<q\le2^{2z_0+256a}\le H2^{-10000}\).
In particular the product has no constant term
over its complete period.

At grid point \(k/H\) each rational frequency
\(\theta\) has weight at most
\(\min(1,1/(2H\|\theta-k/H\|))\), interpreting
an exact match as one. For \(q<2^{1280}\),
keep the nearest frequency **once**. Its
coefficient is at most \(48/(G(2^a-1))\),
since \(3/(p'-1)<1\) at the rough primes.
The other small-denominator frequencies have
spacing at least \(2^{-2560}\), giving a total
below \(2^{-1000}/G\) even after summing the
harmonic tail.

For \(Q=2^u,\ 1280\le u\le2z_0+256a\) on
\(Q\le q<2Q\), the magnitude is at most
\(32\cdot3^{\omega(q)}/(GQ)\), since
\(q_r/\varphi(q_r)<2\). Split the factors
into three ordered groups and drop the largest.
As in the previous spacing argument,
\(3^{\omega(q)}\le3\sum_{d'\mid q,\ d'\le q^{2/3}}\tau(d')\).
Fractions with denominators divisible by \(d'\)
have circular separation at least \(d'/(4Q^2)\).
The contribution on this range, with
\(D'=(2Q)^{2/3}\), is at most
\[
 \frac{96}{GQ}\sum_{d'\le D'}\tau(d')
       \left(1+\frac{8Q^2(1+\log(4Q^2))}{Hd'}\right)
 \le\frac{96}G(2^{30-u/3}+2^{90+u-h}).
\]
Use \(\sum_{d'\le D'}\tau(d')\le D'(1+\log D')\)
and \(\sum_{d'\le D'}\tau(d')/d'\le(1+\log D')^2\).
There are fewer than \(2^{28}\) ranges, giving
a sum below \(2^{-350}/G\). This proves (6)
even at \(a=312\).

The Fourier coefficients of \(|P|^2\) have
absolute sum at most \(2^m\) by Cauchy applied
to the coefficients of \(P\). Combining (6)
with \(1_{\rm prime}\le B_0\nu\) yields
\[
 \int |P|^2 1_{\rm prime}
 \le G^{-1}\left(\int |P|^2 I+2^{m-1000}+2^{-16}\right)
                                                               \tag{7}
\]
per slot. The cutoff \(a=m+22\) controls the
last error without assuming that a rational
period divides the middle-word range.

### Counting many simultaneous survivors

Within one translate the 32,768 labels have
distinct forbidden residues at each presieve
prime since their rank spacing \(72K\) is a
unit and the primes exceed the rank count.
For any \(l\) distinct ranks the ideal independent
CRT probability that all survive is
\(\prod_{p'}(1-l/p')\le\rho^l\).

The following finite transfer also works for a
tuple across translates, with repeated forbidden
residues counted once **at each prime**. Apply
Bonferroni at order 20,000 to the events that
a presieve prime hits the tuple. For \(l=1160\)
the sum of the ideal hit rates is below \(3l\),
so the difference of the ideal upper polynomial
from the true ideal probability is at most
\((2.72\cdot3l/20000)^{20000}<2^{-20000}\).
Each product of at most 20,000 primes specifies
at most \(l^{20000}\) residue classes. There
are at most \(2^{20000a}\) distinct products,
so the additional finite discrepancy is at most
\(2^{7000000}/H\). No tuple independence is
assumed on the actual finite interval.

If \(S_0\) is the number of surviving ranks in
one translate, summing over the ordered tuples
and using the falling factorial gives
\[
 \Pr(S_0\ge T)
 \le\frac{(32768)_{1160}}{(T)_{1160}}
   \left(\rho^{1160}+2^{-20000}+2^{7000000}/H\right)
 < 2^{-m-20}.
\]
The exact replay verifies the main term with
\(25.01/a\) in place of \(\rho\) against
\(2^{-m-21}\). The factorial ratio is below
\(16^{1160}\) at all five thresholds. Outside
the exception there are at most \(T-1\) survivors.
By the sup norm bound the exceptional contribution
to \(\int S_0 |P|^2\) is at most \(32768/2^{20}\).
Equation (7) adds at most .5 plus \(2^{-600}\)
in units of \(1/G\) per translate. Thus (3)
holds with the conservative factor
\[
       \kappa=\frac{T+1}{32768 p V_-(24.986/a)z_0\log 2},
           \qquad V_-=.03240017066179 .
\]

| \(r\) | \(b\) | \(m\) | \(a\) | \(T\) | Bound at zero edges | Last passing \(j+\ell\) |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 64 | 176 | 198 | 5,170 | .499529633323 | 5,082,343 |
| 5 | 79 | 206 | 228 | 4,640 | .498870185708 | 11,302,121 |
| 6 | 93 | 234 | 256 | 4,260 | .498693257555 | 12,537,689 |
| 7 | 107 | 262 | 284 | 3,960 | .498793645644 | 11,285,159 |
| 8 | 121 | 290 | 312 | 3,710 | .499017939672 | 9,035,937 |

These estimates use \(c=3\) in (5). At \(r=6\)
and zero edges, \(c=2,4\) give .552905013350
and .500964784473. The last passing width in
each row concerns these constants and this test.

### Pooling the four translates

For the sharper six-hit estimate take \(a=256\).
In the ideal CRT experiment, put into the first
pool all presieve primes through \(2^{45}\) and
every larger presieve prime dividing any nonzero
inter-translate gap. There are at most
\(3\cdot65535\) positive choices of translate
difference and signed rank difference together.
Each gap is below \(2^{332192809}\). The sum of
reciprocals of the extra primes is at most
\[
 R_*=\frac{3\cdot65535\cdot332192809}{45\cdot2^{45}} .
\]
Thus with \(u=45\log 2\) the first pool's
survivor density is
\[
 \beta\ge \frac{1-R_*}{1.782 V_+(u+.5/u)}>.53,
       \qquad V_+=.03240017180909 .
\]
The remaining pool has distinct residues across
**all** slots, and density \(\gamma=\rho/\beta\).
The product estimate at 256 gives \(\rho<.09767\).

Write \(S_1=\sum_{d'=0}^3 S_{1,d'}\) for the
first-pool count and \(S_2\) for the complete
presieve count. Conditional on the first pool,
any specified \(l\) survivors have probability
at most \(\gamma^l\) of all surviving the rest.
For \(v=.16\), coefficientwise positivity, then
Hölder across the four translates, give
\[
 \begin{aligned}
 v^l\mathbb E\binom{S_2}l
 &\le\mathbb E(1+v\gamma)^{S_1}\\
 &\le\prod_{d'=0}^3
       [\mathbb E(1+v\gamma)^{4 S_{1,d'}}]^{1/4}\\
 &\le[1+\beta((1+v\rho/\beta)^4-1)]^{32768}
      <1.06533^{32768}.
 \end{aligned}
\]
For the third step expand in binomial moments
of each separate translate. The joint survival
of \(k\) specified ranks there is at most
\(\beta^k\). The last base decreases with
\(\beta\) by expansion. Counting colliding ranks
as independent at a first-pool prime could give
a smaller, invalid probability.

With \(l=2100\) divide by
\(v^l\binom{15200}{l}\). The replay rounds
each of 15 squarings upward and verifies a
bound below \(2^{-256}\) in the ideal experiment.
To pass to the finite interval transfer only this
one binomial moment. Here \(\rho>.0976\) so the
sum of the hit rates is at most
\(-2100\log\rho<4893\). The order-20,000 error
per tuple is below \((2/3)^{20000}+2^{7000000}/H\).
The ratio of binomial coefficients in the error
is below \(11^{2100}\). Hence the finite tail
at 15,200 is below \(2^{-255}\). The sup norm
charge is at most \(2^{234+17-255}\) in the
weighted count. Summing (7) adds another two
plus a negligible error. Use the conservative
value
\[
 \kappa=\frac{15205}{s V_-(24.986/256)z_0\log 2}.
\]

| \(j+\ell\) | Upper \(\kappa\) | Upper probability by (5) |
|---:|---:|---:|
| 0 | 4.56800920 | .496890254390 |
| 10,000,000 | 4.84848348 | .497805562385 |
| 25,000,000 | 5.34032478 | .499410651743 |
| 29,836,807 | | .49999999983041 |
| 29,836,808 | | .50000000008235 |
| 61,979,578 | 7.12125176 | .505222581105 |

The last row uses only low bits. The boundary
in consecutive rows is the crossing of this
specific estimate. It does not predict a sudden
change in the actual discovery probability.

## Reproduction, scope and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_collision_price.py
~~~

The [replay](prime_norm_window_collision_price.py)
checked 14,910 rational frequencies, 34 partial
period coefficients and 15 factorial moments.
All 34 failed if the cycle was treated as a
complete period. The Bonferroni inequality was
strict in 257 tests. There were 6,144 shifted pair
comparisons, 12 matrix energy checks, 16,128 lists
in 128 adaptive optima and 4,959 occupancy cases.
Losing the tail or the wrap changed 960 or 524
comparisons. Counting duplicate hits separately
changed 23,296 point counts. Omitting the charge
for large patterns broke 6,998 list bounds.
Pooling was checked on 31,200 CRT points and 26
moments, with 38 colliding pairs violating the
independent estimate at a single prime. Two
one-thread M4 runs took 1.12 CPU seconds and
1.15 summed wall seconds, peak RSS 20,086,784
bytes. One independent researcher reviewed
(1), (2), (4) and (5) and suggested the pair
Cauchy saving. Another checked the denominator
argument, the unpooled constants and proposed
the pooled refinement. The physical calculation
is analytic and conditional on Dirichlet GRH.

The [23-answer plan](prime_norm_window_zero.md)
uses 7,340,032 positions and at most 1,548,608,600
input bytes. The common wheel and guard setup
has over \(2^{221229661}\) prime starts per slot
under the same hypothesis. The conditional net
floor includes the seed, guard, digit, false-mark
and .002002 execution debits. After 75 reserve
days, one CPU second, 4,700 seconds per translated
start, .0010003 per slot, 2,444,125.94 projected
T4 seconds for a base-3 deterministic proof and
2,555,016.36 for independent base-6 replay,
19,018,314.47 seconds remain for the whole reader,
preparation, transfer, decoding, records and
overruns. There is no reader at this price yet.
The formal spectrum and square are proof devices.
Building either at the displayed size would
exceed the annual \(2^{67}\)-bit transfer estimate.
The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 calendar years for .50 on
a T4 with one concurrent M4 thread, assuming
local density, independent survivors and sustained
throughput. No production draws, fitted models,
holdouts, GPU or cloud computation were used.

A next test is to retain the full oracle list
but charge high-multiplicity sites more exactly.
One possibility is to use weighted atom norms
for rare patterns and a sharper simultaneous
bound on the three- and four-quartet collisions
after selection. Also test whether one can save
a proof or a branching decision by pricing the
same disclosures on a two-nomination calendar.

## Charging the correction to the selected sites · protocol

After the pooled replay, try to close the 22-answer
case at **every** original edge width. The loss in
(5) comes partly from giving away every fourfold
or higher overlap. Split the correction among the
selected quartets that actually generate it. When
one selected quartet hits, charge
\(w(n)=n(n-2)_+/(3(n+1))\) for \(n\) other
padded full covers. Expand in centered cover
indicators. Complete the square together with
the pair penalty, including the constant
frequency. Treat all terms involving the selected
quartet separately. For the linear term use
the actual unpadded support in (3). For higher
terms try centering the selected union by half
that support.

Use six-hit atoms. Test \(\kappa=7.13\) at
\(2^{234}\) modes and \(7.15\) at eleven times
as many, including the zero frequency. For
products of two independently shifted centered
covers, bound their projected energy by taking
the largest ten times as many squared Fourier
coefficients of one factor. Use total energy
for later factors. Try fixed edges up to
61,979,600 and adaptive columns up to 61,979,575,
charging the exact class error with the number
of terminal widths. Report the last passing
values. Require the original fixed budget
61,979,578 and adaptive budget 61,979,500 to
cross below .50 before retiring 22 answers there.
Also test the simpler unpooled sieve as an
independent control with constants 8 and 8.1.

Check the padding with exact Bernoulli expansion,
all leave-one-out coefficients, nonzero means of
the joint products at fixed shifts, the square
completion, the norm of the omitted projection
and both convolution estimates on small full
cycles. Use independently enumerated shifts
and every nomination subset at a fixed cutoff.
Check failure when ignoring a selected correction,
the product's zero mode or the selected quartet's
own terms. Require agreement within \(10^{-9}\)
for Fourier checks and exact inequalities for
the probability calculations. The earlier
tables are controls on the coarser estimate.

## The full 56-quartet bound

Use \(r=6,\ N=2^{234}\) modes and the pooled
sieve. In the following proof an observation
budget \(B\) means \(j+2\ell\le B\). For the
adaptive version the next low or high column
across all 56 words can be chosen from the
already disclosed edges, wheel words and
independent randomness. Disclose all relative
middle differences **after** stopping. The middle
words at a terminal observation are still independent
uniform on their common cycle before this disclosure.
In particular (1) remains valid by averaging the
unconditional pair count over all terminal observations.
The proof does not give away the absolute wrap flags.

### A sparse bound on centered products

Here and below \(B\le61979600\). Use
\(h=172942849-61979600\) as a uniform lower
bound on the log cycle length. All finite sieve
errors above allow this change. In (3) take
\(\kappa=7.13\) for at most \(N\) modes and
\(\kappa'=7.15\) for at most \(11N\).
Indeed the latter test multiplies the leakage
in (7) and the exceptional weighted mass by
eleven. It suffices to replace 15,205 by 15,224
since \(15199+11(2+1/16)+.01<15224\).
For a separate control use the unpooled values
8 and 8.1 with 4,261 and 4,266 per translate.

Let \(T_i\) denote the union of **all** trimmed
prime sets in quartet \(i\), including the high
multiplicities, and use the same letter for
its indicator. Put \(t_i=\int T_i\le s\) and
\[
 f_i=T_i+\frac{s-t_i}{1-t_i}(1-T_i),\qquad
 h_i=f_i-s=\beta_i(T_i-t_i),\quad
 \beta_i=\frac{1-s}{1-t_i}.
\]
The symbol \(h_i\) now denotes a centered function.
These functions will be shifted by \(u_i\).
Set \(v=s(1-s)\), \(C=(\kappa-1)s^2\) and
\(C'=(\kappa'-1)s^2\). Write
\(\mu_i(k)=|\widehat h_i(k)|^2\).
The sum of \(\mu_i\) is at most \(v\).
For any frequency set of size below \(N\),
append zero and use (3) on \(T_i\), removing
the squared constant term. Its \(\mu_i\)-mass
is at most
\[
             \beta_i^2(\kappa s t_i-t_i^2)\le C .
\]
The inequality follows from \(\beta_i\le1\)
and monotonicity in \(0\le t_i\le s\) for
\(\kappa\ge2\). Likewise at most \(10N\)
frequencies carry mass at most \(C'\).

For a subset \(S\) of \(l\) different quartets,
define \(H_S=\prod_{i\in S}h_i(\cdot+u_i)\).
Independent shifts kill cross terms between
different frequency tuples. Thus
\(\mathbb E_u\|\Pi H_S\|_2^2\) is the mass on
\(\Lambda\) of the convolution of the measures
\(\mu_i\) in this subset. The zero mode is included.
For \(l\ge2\), fix the frequencies of all but
two factors. Given first frequency \(k\), the
permitted mass \(b_k\) of the second is at most
\(C\), with \(\sum_k b_k\le Nv\). Since
\(v<10C\), the dot product with the first measure
is at most \(C\) times its mass on the largest
\(10N\) entries. This follows by moving weight
to the largest entries until they reach the cap.
Consequently
\[
 \mathbb E_u\|\Pi H_S\|_2^2\le
 \begin{cases}
 C,&l=1,\\
 CC'v^{l-2},&l\ge2 .
 \end{cases}                                                \tag{8}
\]
Different subsets are orthogonal in expectation
after projection. Average over a shift that occurs
in just one of them, using that its factor is
centered. No such orthogonality is needed at a
particular observation.

### Charging only the selected hits

Use independent Bernoulli covers of probabilities
\(f_i\) at the cycle point, conditional on the
rotated sets. Every selected \(g_i=1\) forces
its own cover. With \(k=\sum_i g_i\) let \(n_i\)
count other covers. Since \(w(n)=n(n-2)_+/(3(n+1))\)
is increasing, when \(k\ge1\),
\[
 \sum_i g_i w(n_i)\ge k w(k-1)=(k-1)(k/3-1)_+ .
\]
Hence
\[
       1_{k>0}\le k-\tfrac13 k(k-1)+\sum_i g_i W_{-i},
                                                               \tag{9}
\]
where \(W_{-i}\) is the conditional mean of
\(w(n_i)\). The inequality holds at zero too.

Let \(\Delta w(n)=w(n+1)-w(n)\) and
\[
 c_l=\mathbb E\Delta^l w(\operatorname{Binomial}(55-l,s)),
 \quad 0\le l\le55,\qquad c_{56}=0 .
\]
Taking the difference in a Bernoulli parameter
replaces a function by its forward difference.
Multilinearity at the common parameter \(s\)
therefore gives
\[
 \begin{aligned}
 H' &=\sum_{\varnothing\ne S\subseteq[56]} c_{|S|}H_S,\\
 D_i&=\sum_{S\ni i,\ |S|\ge2}c_{|S|}H_S,\\
 W_{-i}&=c_0+H'-c_1 h_i(\cdot+u_i)-D_i .
 \end{aligned}                                             \tag{10}
\]
The selected quartet's own terms have to be
removed. In particular \(W_{-i}\) is independent
of \(u_i\), conditional on the other rotations
and public edges. The values of \(c_0,c_1\)
are about .023652390803 and .063895531632.

Replace \(\langle g_i,W_{-i}\rangle\) by the
inner product of their projections. For an atom
basis element the omitted pairing has expected
square over \(u_i\) equal to
\(\sum_{k\notin\Lambda}|\widehat v_{i,c}(k)|^2
|\widehat W_{-i}(k)|^2\).
Summing over the basis gives at most
\(2^{-135}\|W_{-i}\|_2^2\) by the definition of
\(\Lambda\). The selected coefficient norm is
\(\sqrt{x_i}\). Cauchy over all quartets, with
\(0\le W_{-i}\le55\), gives total expected error
at most \(\sqrt{56t\,2^{-135}\cdot55^2}<2^{-58}\).
Thus the same projection handles both the pair
term and the correction after adaptive selection.

### Combining the overlaps

Suppress the translations in the notation. Put
\(G_*=\sum_i\Pi g_i\), \(\bar x=\mathbb E x\).
Use expectations over public data, shifts and
the common cycle point, taking inner products
within the appropriate cycle. Combine (9) with
(2) and (10). The off-diagonal part involving
the sum of all projected selections is bounded by
\[
 \mathbb E\left[-\tfrac13\|G_*\|_2^2+
                   \langle G_*,\Pi H'\rangle\right]
 \le -\bar x^2/3+\tfrac34\mathbb E\|\Pi H'\|_2^2.
\]
Complete the square on \(G_*-\bar x\).
The expected integral of \(H'\) vanishes by
independence. Its integral at a **fixed** set of
rotations may be nonzero. Dropping the constant
mode for each observation could bias the result.

For the diagonal write \(a_1=3c_1/2\). Subtract
the constant in \(h_i\) explicitly. Applying (3)
to functions supported on \(T_i\) by duality gives
\[
 \begin{aligned}
 &\|\Pi g_i\|_2^2-2a_1\langle\Pi g_i,\Pi h_i\rangle\\
 &=\|\Pi(g_i-a_1\beta_i T_i)\|_2^2
    -a_1^2\beta_i^2\|\Pi T_i\|_2^2+2a_1\beta_i t_i x_i\\
 &\le \kappa s x_i-2a_1\beta_i(\kappa s-t_i)x_i+
                       a_1^2\beta_i^2 t_i(\kappa s-t_i)\\
 &\le s[\kappa-2a_1(\kappa-1)]x_i+a_1^2 C .
 \end{aligned}
\]
Indeed \(\|\Pi T_i\|_2^2\ge t_i^2\) and
\(\beta_i(\kappa s-t_i)\ge(\kappa-1)s\)
since \(\kappa s<1\). All applications of (3)
are on the actual supports, including in the
next step.

Define
\[
 A_l=\binom{56}l c_l^2 CC'v^{l-2}\quad(2\le l\le55),
 \qquad E=56c_1^2 C+\sum_l A_l,\qquad D_*=\sum_l l A_l .
\]
By (8) and subset orthogonality,
\(\mathbb E\|\Pi H'\|_2^2\le E\) and
\(\mathbb E\sum_i\|\Pi D_i\|_2^2\le D_*\).
Each term in \(D_i\) contains a centered factor
from some other quartet. Thus
\(\mathbb E\langle\Pi T_i,\Pi D_i\rangle=0\).
Replace \(g_i\) by \(g_i-T_i/2\) inside the
expected pairing with \(D_i\). Its squared norm
is \(t_i/4\), and (3) bounds the squared norm
of its projection by \(\kappa s t_i/4\). The
total expected cost of these own terms is at
most \(\sqrt{14\kappa s^2 D_*}\).

Set \(b_1=c_0+s[\kappa-2a_1(\kappa-1)]/3\).
The dependence on the selected low and high
masses is now
\((1+b_1)\bar x-\bar x^2/3+\mathbb E d\).
It increases in \(\bar x\) up to \(t\).
Substitute \(\bar x=t-\mathbb E d\). The result
increases in \(\mathbb E d\) up to \(d_*\)
since \(b_1<2(t-d_*)/3\). With \(z=t-d_*\)
we obtain, **before trimming costs**,
\[
 U=t+b_1z-z^2/3+\frac{56a_1^2 C}{3}
   +\frac34 E+\sqrt{14\kappa s^2 D_*}
   +\frac{1760s}{3\cdot2^{21}}+2^{-58}.                       \tag{11}
\]
For the pooled estimate \(E<.000496707875\),
\(D_*<.000152161455\) and the square-root debit
is below .002165250519. The result is
\(U<.494180582888\). With each translate
estimated separately, \(U<.497051094581\).

### Fixed and adaptive disclosures

For \(B\le61979600\) the
[class second moment](prime_norm_window_bundles.md)
is at most \(2^{B-61979658}\) per slot at
fixed widths. This uses the bound before
substituting the old maximum \(B\), with the
same prime cap \(p\). The smoothing proof uses
\(65+\ell<2^{25}\), also true here. For
adaptive columns sum the nonnegative errors over
terminal widths, using
\(\sum_{j+2\ell\le B}2^{j+2\ell}\le (B+2)2^B\).
After Cauchy and the union bound, add to (11)
\[
        7340032\sqrt{q_B\,2^{B-61979658}}+2^{-100},
 \quad q_B=1\ \text{at fixed widths},\quad
 q_B=B+2\ \text{for adaptive columns}.
\]
The extra constant covers all rounding of
trimmed counts. The maximum at fixed widths
is a bound uniform over choices made before
seeing the draw. The adaptive result covers
choosing a width as bits are revealed.

| Selection of edge columns | Cost \(B\) | Pooled upper | Separate upper |
|---|---:|---:|---:|
| Fixed | 61,979,578 | .494187258608 | .497057770302 |
| Fixed | 61,979,597 | .499014320650 | |
| Fixed | 61,979,598 | .501016520388 | |
| Adaptive | 61,979,500 | .494180582888 | .497051094581 |
| Adaptive | 61,979,571 | .498825922093 | |
| Adaptive | 61,979,572 | .500750084646 | |

These are outward bounds. The first width above
each crossing fails to exclude success. In the
separate calculation the last passing costs
are 61,979,595 and 61,979,569 respectively.
The refined estimate covers every earlier passing
width, including no edges, where the trimming
charge is below \(2^{-99}\).

**Independent review and exact checks.** One
researcher checked the centering, constant
frequency and adaptive diagonal argument. A
second checked the convolution estimate and
suggested the top-mass rearrangement. Neither
calculation measured prime labels at full size.
The first refined replay reached the reported
physical bounds but a miniature had a full
union, violating the proposed \(7/8\) cap and
causing a zero padding denominator. Replaced
that fixture and added an explicit mass check.
The [complete replay](prime_norm_window_collision_price.py)
passed 27 Bernoulli expansions, three convolution
bounds, 17,920 square completions and 71,680
pointwise charge comparisons. The joint products
had nonzero means in 768 cases. Ignoring the
own terms changed 4,096 expressions. Omitting the
selected correction broke 1,024 inequalities.
Including both initial and both refined runs,
the study used 2.56 CPU seconds, 2.62 summed wall
seconds and 22,806,528 bytes peak RSS.

The sharpened result is still an upper bound on
a single nomination with free replies on one draw.
For a positive next test allow two primary proofs.
A 21-bit leaf with two names is covered by the
same \(2^{22}\)-slot argument, but 22 bits with
two names exceed it. Test whether one fewer
address bit can be dropped while keeping the
.50 floor and enough calendar time to justify
the extra primary. A search improvement requires
a priced implementation of the remaining replies.
