# Predictors using odd and even modular information about the anchor

## Protocol · 2026-12-19

Extend the [endpoint and affine bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md)
to any modulus, including prime powers meeting
the wheel and primes used in the upper sieve.
A prediction can be an arbitrary function of
two inputs, the top \(s\) bits and a residue of the
whole anchor modulo \(Q=2^t l\), \(l\) odd. Allow
a different affine function of the remaining
integer quotient in each cell. Test for a bound
uniform in the modulus, without multiplying the
hit probability by the number of cells.

Use the same shell within a slab of high bits.
For each sieve index first sum the counts of
odd residue pairs over the advice classes. Check
whether the square of the sieve sum permits the
dyadic mass to be replaced by one common upper
bound even for different slopes. Reject if this
requires nonnegative individual sieve coefficients.
Account for all Fourier errors, including every
possible pair and every slab.

Independently enumerate miniature CRT counts with
wheel 15, odd moduli meeting 3, 5, 7, 11 and their
powers, and the squarefree sieve supports of 7 and
11. Compare the signed main term with the common
quadratic majorant and challenge dropping a shared
prime. For small dyadic precisions compare the
translated conic with directly reading the quotient
for all classes and odd and even slopes. Check
the physical exponents and constants using small
integers only. No predictor will be trained or
run on production labels.

## Extension after the fixed-modulus checks

Allow adaptive queries. For each slab split first
by a remainder modulo six and then by one of 5,
7, 11 selected by that remainder. On the full
common period verify that each resulting class is
visited exactly once, and test the predicted
weighted density identity with both sieve primes
and unequal affine masses. Include a branch that
asks for extra powers of two and a redundant
modulus. Require the number of leaves to play
no role beyond the modulus cap. Check the
probability arithmetic for the whole cube.

## A uniform bound including adaptive modular queries

Fix the [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), a slot, and all
coins independent of its uniform anchor \(a<K\).
Use \(N=A+ma\), where \(A\) includes the slot shift,
\(D=2^{k-2047}\), \(m=2DW\), \(K=2^{k+449}\).
The wheel \(W\) contains the odd primes through
1,129. Allow the following operations for free.

* Read the top \(s\) bits. Within the corresponding
  slab, successively query the remainder of the
  anchor modulo any chosen positive integer. Each
  modulus may depend on all previous responses.
* At each leaf let \(Q=2^t l\), \(l\) odd, be the
  least common multiple of the moduli queried on
  that path. Require only
  \(s+\lceil\log_2 Q\rceil\le32,000,000\).
  With slab start \(a_s\), the path fixes
  \(a-a_s=r\bmod Q\), \(0\le r<Q\), by the
  generalized Chinese remainder theorem.
* Guess \(x=uz+v\bmod2^b\) with
  \(z=(a-a_s-r)/Q\). Choose any integers \(u,v\)
  separately at every leaf. This gives access to
  an affine function of the entire remaining quotient.

For the unique positive representation of a prime
slot, under Dirichlet GRH the conditional hit
probability averaged over anchors is less than
\[
 \begin{cases}
 70\cdot2^{1-b}, & b=100,\\
 76\cdot2^{1-b}, &100\le b\le10^6,\\
 1271\cdot2^{1-\min(b,12000000)},& b>10^6 .
 \end{cases}                                                \tag{1}
\]
At the [lookup precision](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md), even assigning
one such predictor to each slot needs more than
\(2^{11999987}\) guesses per slot on average to
achieve a half chance across the cube. At \(b=100\)
it needs more than \(2^{91}\). Here the average
uses the sum of fixed list caps divided by \(2^{24}\).
Indeed the sum of the marginal prime upper bounds
is below .918. Apply a union bound to the hit events
of the individual predictors. A common list guessed
for all slots pays the same lower bound on its length.
Additional information about the anchor outside
this model would change the argument.

## Joint odd densities and the signed sieve

Use the [affine conic calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md),
including its notation for the wheel density \(G\),
local forbidden fraction \(f\) and the upper sieve.
For \(b>12000000\) truncate the prediction to that
many bits. Put \(g=\min(b,\nu_2(u))\),
\(g'=\max(1,g)\), \(\lambda=b-g\). Require odd
\(x=v\bmod2^g\). For a consistent class let
\[
  A'=A+m(a_s+r),\quad L_1=D2^{t+\lambda},\quad
  c=mQ\,w/2^g,\qquad
  w=(u/2^g)^{-1}\bmod2^\lambda
\]
with \(w=0\) when \(\lambda=0\). Direct substitution
shows the required congruences for \(N_0=4x^2+3y^2\)
are
\[
 \begin{split}
       N_0&= A'\bmod Wl,\\
       4(x-c/8)^2+3y^2&=A'-cv+c^2/16\bmod 2L_1 .
 \end{split}                                                \tag{2}
\]
The high-bit slab imposes the shell
\([A+ma_s,A+m(a_s+K/2^s))\) for every leaf.
No equal leaf lengths are assumed.

For squarefree \(d_0\) coprime to \(2W\), set
\(L=\operatorname{lcm}(Wl,d_0)\). Write
\(\rho_r(d_0)\) for the fraction of odd-modulus
coordinate pairs modulo \(L\) satisfying the first
line of (2) and \(d_0\mid N_0\). The index \(r\)
here identifies a leaf with its own \(Q\). For a
single common \(Q\) one has exactly
\[
           \sum_{r=0}^{Q-1}\rho_r(d_0)
                       =2^t(G/W) f(d_0).                     \tag{3}
\]
Indeed, on the wheel \(N_0=A\bmod W\) the first
line determines \(r\bmod l\) since \(m/W=2D\)
is a unit there. This includes powers of primes
already dividing \(W\). For \(p\mid l\) a condition
\(p\mid N_0\) may be fixed by a leaf. Multiplying
the leaf density by \(f(p)\) independently would
give the wrong answer.

For a tree take uniform coordinates modulo a common
odd multiple of all relevant moduli, together with
a uniform independent dyadic variable of sufficient
precision. Given the wheel, feed the tree the odd
residues of
\[
           ((N_0-A-ma_s)/W)(2D)^{-1}
\]
and the low bits of the independent variable. These
define compatible answers by CRT. Each path is a
single congruence class for the input. The events
partition this auxiliary space since the queries
depend only on previous answers, and every compatible
class of the allowed size fits in the slab. Thus
\[
              \sum_{\rm leaves} 2^{-t}\rho_r(d_0)
                                      =(G/W)f(d_0).           \tag{4}
\]

For each rectangle of area \(\mathcal A_0\) the
main count for a consistent leaf and \(d_0\) by
the [progression estimate, equation (7)](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md) is
\[
       \frac{2\mathcal A_0}{D}\,
                 2^{-t}2^{-\lambda-g'}\rho_r(d_0).
\]
The odd step in both coordinates is now \(L\),
still at least \(W\). Inconsistent leaves have
zero main count. Fix one set of Selberg weights
\(\eta_i\) for every leaf. Before bounding the
dyadic factor, sum **within** the leaf:
\[
      \sum_{i,j}\eta_i\eta_j\,\rho_r([i,j])\ge0.
\]
This is the expectation of the indicator of the
odd leaf condition times
\((\sum_{i\mid N_0}\eta_i)^2\). Hence replacing
\(2^{-\lambda-g'}\) by \(2^{-b}\) is valid after
the sum, also for inconsistent leaves. Apply (4).
The resulting main term on the full outer cover
is the blind main term divided by the same sieve
sum \(J_*\). No extremization of a signed individual
sieve coefficient is needed.

## Error and constants

Tile by squares of side \(2^{k-100-s}\) and keep
a common outer cover per slab. The edge count as
in the [endpoint argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md) costs
relative error below \(2^{-80}\). A tile meets at
most two slab shells since its norm variation is
at most \(14\cdot2^{2k-100-s}<mK/2^s\), so there
are at most \(2^{201+2s}\) tile incidences in total.

For one tile, leaf and \(d_0\) the absolute error
is bounded by \(2^{500}\sqrt{D2^{t+b}}L^2\rho_r(d_0)\).
Use \(L\le Wl d_0\) and sum by (4), observing that
\[
     2^{t/2}l^2\rho_r(d_0)
       \le 2^{2(32000000-s)}2^{-t}\rho_r(d_0).
\]
This charges the largest allowed *path* jointly
instead of maximizing its even and odd parts
separately. With \(G<8.4,\ W<2^{1590}\) and
\(d_0 f(d_0)\le2^{\omega(d_0)}\) the error for
one \(d_0\) over the full draw is below
\[
    2^{2300+64000000}\sqrt{D2^b}\ d_0\,2^{\omega(d_0)} .
\]
Set the sieve limit to \(2^h\) with
\[
      h=\left\lfloor
           \frac{k-3b-4\cdot32000000-4096}{8}\right\rfloor .
\]
The absolute sum over the two sieve indices
costs at most \(2^{4h+56}\) by the divisor bound.
After division by \(K\) this is below
\(2^{-b-1100}\). The same sieve lower bound and
the marginal prime lower bound from the full
progression, with relative error below \(2^{-100}\)
by the [two-endpoint calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md),
give an upper bound
\[
       (1+2^{-70})\,\frac{2k}{h-3}\,2^{1-b}.
\]
The limiting exponents \(h\) at 100, one million
and twelve million bits are 4,761,501, 4,386,538
and 261,538, giving (1). A second researcher
reviewed the different slopes, common cover and
odd densities and proposed the adaptive extension.

## Reproducible checks

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclemoduli.py
~~~

The [finite control](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclemoduli.py) counted 919,728 wheel
points at 12 odd moduli and checked 96 density
identities over 1,820 advice cells. All 24 unequal
mass sums lay below the common bound. Imposing
independence inside each leaf changed 11 sums.
For 322 norm pairs, the translated conic matched
direct quotient prediction in all 389,942 tests,
including 1,600 hits and 998 with odd slope.
The adaptive check partitioned a period of 4,620
into 69 paths, including redundant and overlapping
queries. The weighted-to-upper ratio was
\(3931239/6289480\). These are exact miniature
identities and controls. The projection (1) uses
the stated analytic estimates. The check gives no
measured prime enrichment and supplies no residue
of the sought label.
