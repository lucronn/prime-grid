# Contracting the requested low digits before expansion

## Protocol · 2026-12-20

On the [same normalized product](prime_norm_cyclic_rank.md),
fix the required low \(D\) binary digits and
contract all complementary low Hasse terms at once.
Test how much of the *remaining* high product must
be nonzero, even after arbitrary odd dilation and
translation. Treat a raw residue section, the top
low Hasse index and a single chosen high coefficient
separately. Only the first two are expected to be
equivalent. Include the cost of generating the
selected residue if it does not come for free.

* Adapt the lattice proof with an extra factor
  \(2^D\) in the physical displacement. First
  require rank above \(2^{1000}\) through
  \(D=139780000\), retaining every guard square.
  Then test the prime-researcher's proposal of
  using only one copy of each original large
  guard prime in the displacement and common
  progression, paying for missing lifts by
  coloring the columns. Target \(D=149750000\),
  additional cut \(b=8770000\), auxiliary exponent
  600000 and rank above \(2^{26859}\).
  Check all count margins using the actual summed
  integer upper costs. Require a proof on every
  residue without exceptional slope or anchor.
* On short binary products with lengths through
  128 test all low sections, arbitrary shifts
  and odd changes of variable. Use complementary
  Hasse coefficients computed two ways. Include
  a lower Hasse order as a negative control.
  On the two early five-witness panels test a
  forced common low residue and an arbitrary
  extra displacement compatible with that residue.
  Verify individual forbidden lifts, including
  the identically safe case, one and two forbidden
  targets, overlapping controls, and one missing
  prime. Enumerate all colorings on small graphs.
  Reject the separation claim on one discrepancy.
* Investigate extending the argument on random
  physical anchor low words via mean squares over
  residue classes. State the precise additional
  theorem or condition needed and debit exceptions.
  Keep any such extension separate from the
  deterministic depth. No credit for a lower
  bound on a full section as a cost for a single
  requested bit.

Keep the same TF25 population, cost and uncertainty
assumptions. Use tiny offline mathematical checks
on one M4 thread.

### Random-depth extension before measurement

Use the smoothed character argument on the actual
physical low residue at every depth up through
187,700,000, with the cheaper guard modulus and
the 600,000 exponent. Set the smooth weight to
\((u-1)^2(2-u)^2\) on \([1,2]\). Require an
explicit bound for both upper and lower exceptions,
including all bad lifts. Average the bad fraction
over candidate auxiliary primes, then intersect
the usable primes with the lattice supply. Demand
failure probability below \(2^{-60}\) after
union over both anchors, all depths and all
possible first live ages and requested lags. Test
the finite variance calculation, lower-to-upper
lift ratio and the uniform low-word transfer on
a small progression. Include an example where
one cannot regard conditioned low digits as
uniform over the entire ring.

### Sharper range before the local replay

The prime-researcher suggested including an
arbitrary starting low row and requiring only
seven eighths of the further lifts to be good.
Test \(D=196000000\) using this second bound.
Combine the parent and forbidden-lift errors
in Euclidean norm before counting exceptions.
Reduce the lattice box radius to \(1/(4T)\)
for this version and count the missing rows.
For each two-offset prime also test red
probability one third in place of one half.
Verify the improvement with rational powers,
including the cost of missing a quarter of
the rows.

### Small interval adjustment

The first small replay passed the numerical bounds,
Pascal, coloring and transfer checks. Its first
five-witness panel exhausted one of the short
CRT progressions before finding a prime in
\([g/4,g/2)\). Enlarge both miniature panels
to \([g/128,127g/128)\), which retains more than
the required margin for mixed displacements.
Check the omitted-prime control against the
complete two-prime assignment. Use the logarithmic
prime weights in the Parseval replay.

## Result

Under Dirichlet GRH, even fixing **196,000,000
requested low bits** first leaves a high section
with more than \(2^{31404}\) nonzero Hasse
coefficients. The exceptional draw probability is
below \(2^{-475131}\) including both rows, all
depths through that cut and all the specified
queries. The statement is simultaneous over odd
dilations, translations and nonzero weights on
the original age grid. Through **149,750,000 bits**
every low residue works, with rank above
\(2^{31405}\). These are lower bounds for an
intermediate calculation. They leave open obtaining
just the requested high coefficient.

### What fixing the low digits does

Use the [fully multiplied product](prime_norm_cyclic_rank.md)
of length \(R=2^{H-25}\) with \(H=332192840\),
\(k=H/2,\ X=2^H,\ n=2^{22}-1,\ g=s/96\).
For \(P=2^D\), write
\[
  W(y)=\sum_{r<P} y^r W_r(y^P).
\]
The coefficients of \(W(1+z)\) at \(P-1+Pj\)
are precisely the coefficients of \(W_{P-1}(1+Z)\)
at \(j\). Only \(r=P-1\) contributes. This is
the [complementary low contraction](prime_norm_half_lottery_low.md)
when performed inside the product. To take residue
\(r\), rotate the output by \(P-1-r\) first.
There is no carry for the selected class. A lower
Hasse order generally mixes several classes.

For any odd dilation and translation the chosen
raw section maps to one physical low residue of
the undilated product. The high variable then
undergoes an odd dilation and translation of
its own, including the fixed low carry. After
moving the first nonzero mask age to zero,
let \(r_0\) be the physical low residue required
in this chart. To prescribe the low \(b\) bits
of the **high** coordinate impose a single CRT
condition modulo \(2^{D+b}\) on the diagonal
index \(t_i\). All such indices have the same
\(D\) low bits. This remains true when the unit
and shift depend on the draw.

### Rank with a fixed residue

Use the [early diagonal construction](prime_norm_cyclic_rank.md)
at \(w=X/2^{40}\). In the lattice use modulus
\(R/P\), horizontal length \(2^b\), vertical
length \(R/(P2^{24}M)\) and normalized volume
\(V_0=2^b/(2^{24}M)\). The actual mixed-index
displacement is \(PMz(i-j)\). Thus it preserves
the low residue and is still smaller than
\(w/4\) in magnitude. Choose the auxiliary prime
\(p=-1\bmod96,\ T<p<2T,\ T=2^\tau\).
The previous proof works with normalized sup
norm at most \(1/(4T)\), leaving half the low
rows free for a translation. Indeed if
\(V_0>32T^3\), a shortest vector has length
below \(1/(4T)\). For length at least
\(16T^2/V_0\), the adjusted second basis vector
has length at most \(1/(8T)+1/(8T)\). Below
that threshold the same primitive-ray count
applies with radius \(16T^2/V_0\).

For all original squares \(M<2^{13154438}\).
At \(D=139780000,\ b=13158430,\ \tau=1100\),
\(\log_2 V_0>3968\). Fewer than \(2^{463}\)
auxiliary primes fail, and the GRH main term
exponent exceeds the error exponent by 2,352.
This gives rank above \(2^{1100}\) on every
section through that depth.

### Charging the omitted lifts

The prime-researcher suggested retaining squares
only for the 21,711 small guards below \(2^{19}\)
and the two new guards. The small integer bit
sum is 387,667. Keep one copy of the 18,945
pair primes and 258,153 singleton primes in the
common modulus \(M\), which now satisfies
\[
                \log_2 M<6577169+387667+100=6964936.
\]
At a large guard \(\ell\) the diagonal congruence
modulo \(\ell\) persists. Its square divides the
physical slope. Thus one lift modulo \(\ell^2\)
per assigned turn is forbidden on **all** ages
at once. The full progression for the prime
\(q_i\) in \(96t_i+31=p^2q_i\) has modulus
\(m_*=96\cdot2^{D+b}M\). A forbidden lift is one
unit class modulo \(m_*\ell\) over its parent,
and \(\varphi(m_*\ell)=\ell\varphi(m_*)\).
Consequently the excluded fraction of the
common logarithmic integral main term is at most
\[
 \eta=37890/2^{19}+258153/2^{20}
       =.31846332550048828125<1/3 .
\]
At \(D=149750000,\ b=8770000,\ \tau=600000\)
the main and error exponents are 165,507,833
and 165,496,449. Even summing all 296,044
endpoint error pairs leaves a positive lower
count for every diagonal. The normalized volume
exponent exceeds 1,805,040 and fewer than
\(2^{594982}\) primes fail the lattice condition,
from a supply over \(2^{599968}\). These margins
also hold at smaller \(D\).

The absence of aliases on the diagonals still
needs to be transferred to mixed entries.
For a fixed column \(j\), increasing \(i\)
changes the label by \(96PMz(i-j)\). At a large
guard this either preserves the full lift or,
after division by \(\ell\), varies with unit
slope. At most one row residue per singleton
prime and two per pair prime are bad. None is
\(j\bmod\ell\).

Independently color each residue at each large
guard. Keep column \(j\) and its matching row
if its own residue is red and all its forbidden
residues are blue, simultaneously at all guards.
Every crossing of retained rows and columns is
then protected. Fair colors cost at most
\(2\cdot258153+3\cdot18945=573141\) bits of
cardinality in expectation. With probability
one third red at each pair guard, the retention
there is at least \(4/27\) instead of \(1/8\).
Since \(32^{25}>2^6 27^{25}\), this recovers
at least 4,546 bits. Some coloring retains
more than \(2^{31405}\) diagonal entries.
No independence of primality events is needed.

### Going beyond the uniform prime-count range

Fix any physical slope. For the same \(b,\tau,M\)
take \(149750000<D\le196000000\). We need many
good diagonal extensions of the actual low word
and can discard some starting positions. Set
\(Y=96w/p^2>2^{H-36-2\tau}\). A prime \(q_i\)
strictly between \(Y\) and \(2Y\) in the required
class gives \(w\le t_i<2w\), sufficient for the
displacement proof. For each reduced class
\(c\bmod m\) use
\[
 S_m(c)=\sum_{q\ {\rm prime},\ q=c\bmod m}
  \log(q)f(q/Y),\qquad f(u)=(u-1)^2(2-u)^2
                \ \text{on }[1,2],
\]
with zero weight outside. Its integral is \(1/30\).

For clarity, the [smoothed GRH character argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.md)
gives, for \(m=m_*\) or \(m_*\ell\),
\[
 \left|\sum_c\chi(c)S_m(c)
       -[\,\chi=1\,]Y/30\right|<2^{41}\sqrt Y.
\]
In the Mellin contour replace the earlier kernel
by \(K(s)=\int_1^2 f''(u)u^{s+1}du/(s(s+1))\).
Both endpoint values and first derivatives vanish.
Since \(|f''|\le2\), on the critical line
\(|K(1/2+it)|\le48/(9/4+t^2)\), and on the
left line \(|K(-1/2+it)|\le64/(1+t^2)\).
The cited completed logarithmic derivative bound
charges \(3200\sqrt Y\log(6m)\) for zeros, a
possible trivial zero at zero costs at most one,
and the left integral costs less than
\(10^4Y^{-1/2}\log(6m)\) by integration of
\(100\log(2m(3+|t|))|K|/(2\pi)\).
Induction costs at most
\(\log_2(m)\log(2Y)\) over prime powers, and
removing higher powers costs at most
\(\sqrt{2Y}\log(2Y)\). Here \(2^{128}<Y<X/2\)
and \(\log(6m)<2^{28}\). This proves the stated
constant with room.

Orthogonality bounds the Euclidean norm of the
class-error vector by \(2^{41}\sqrt Y\).
From each parent weight subtract the weights of
all its forbidden lifts. Each map from a parent
to one forbidden lift is injective by reduction
back to the parent modulus. It suffices to work
on the subset of parents with the required odd
residues. The triangle inequality bounds the
combined error norm by \(2^{60}\sqrt Y\).
The combined main term is at least
\((1-\eta)Y/(30\varphi(m_*))>Y/(45\varphi(m_*))\).
Thus fewer than
\[
                       2^{132}m_*^2/Y
\]
parent classes can lack a prime avoiding every
forbidden lift. A positive difference suffices
even with overlapping excluded sets.

### Transfer to both sampled rows

The physical target after removing the first live
age has form \((A_j-31)/96+i g\) for a fixed
integer \(i\). Given the slope, its low \(D\)
bits are uniform on one class of size
\(2^{D-v}\), \(v=d-4\). Indeed the anchor step
has exact valuation \(v\), and the uniform word
has \(k+400\) bits. The [base primorial](quadratic_line_radius_strip_grh.md)
has more than 48 million bits in logarithm.
Subtracting one bit per added prime from the
6,577,169 upper sum gives \(v\le111817598\).
The [distance calculation](prime_norm_cyclic_guards.md)
gives \(v\ge110944625\), so \(D-v<k+400\).
Uniformity on the full ring would be incorrect.

For fixed \(p\), distinct physical extensions
modulo \(2^{D+b}\) give distinct parent classes
by CRT. Declare a prefix bad if more than an
eighth of its \(2^b\) extensions fail. Divide
the exceptional parent count by \(2^{b-3}\)
and then \(2^{D-v}\). Average this bound over
the common pool of auxiliary primes. By Markov,
charging a factor of two, outside an event of
probability at most
\[
 2^{132+2(D+b+6964936+7)-(H-36-2\tau)
                    -(b-3)-(D-v)+1}
       \le 2^{-475184},
\]
at least half the primes work for the prefix.
For **every** high dilation this intersects the
lattice supply, since fewer than half fail
that test. There is no union over dilations.
An earlier calculation asking every extension
to work simply drops the \(b-3\) gain, still
giving \(2^{-5187}\) at depth 187,700,000.

Finally choose the start of the low row index
uniformly in \([0,2^{b-1})\). The \(i\)-th row
index is now that start plus \(ix\), still below
\(2^b\). For each \(i\) this is injective in the
start, even after pulling back the affine change.
At most \(2^{b-3}\) choices are bad, hence some
start retains at least three quarters of the
diagonals. Apply the coloring on just those
indices to get rank above **\(2^{31404}\)**.
There are fewer than \(2^{28}\) depths and
\(2^{25}\) distinct requested positions over
both rows, all 44 lags and every possible first
live age, since only the sum of lag and age
matters. This gives the claimed total exception.

### Checks and price

The [replay](prime_norm_cyclic_prefix.py) matched
21,520 low contractions. Using the next lower
order broke 14,168. The 4,096 colorings gave
exact expected retained fractions \(1/32,1/27\)
on the toy graph, with 42 failures when one
prime was omitted. Two character groups passed
Parseval, three low-word examples had the
prescribed restricted uniformity and 512 offset
tests passed. Two panels with two frozen bits
matched all 250 mixed age counts. The first
short progression ran out before producing a
prime. The enlarged interval preserved the
required separation and both panels passed.
A regression replay of the [rank controls](prime_norm_cyclic_rank.py)
also passed after adding the spacing parameter.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_cyclic_prefix.py
~~~

Including the first run and regression, three
low-priority M4 runs took 2.47 CPU seconds,
2.61 summed wall seconds and 57,753,600 bytes
peak RSS. No new target labels, GPU, cloud
or holdout use. The same two TF25 rows, zero
previous exclusions and Dirichlet GRH apply.
Allow [16,082,413–17,631,792 seconds](prime_norm_cyclic_guards.md)
for acquisition after both proof paths. At
320 GB/s even one bit per retained entry
takes more than \(2^{31337}\) years. This
already grants the entire low contraction
for free. A single terminal coefficient could
avoid forming the remaining section.
