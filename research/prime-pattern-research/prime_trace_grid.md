# Ranking both first-reduction signs on all 16,777,216 labels

## Protocol · 2026-12-19

Test the actual ordering learned on the [small
panel](prime_trace_panel.md) at the 100-million-digit
target. Give both signs, including zeros, on **every**
slot of one random [rounded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and allow the same number of extra ordinary sieve
primes as in the panel. Process the four unit sign
cells by decreasing frozen score, breaking ties by
one order of the tags chosen independently of the
draw. Zero-symbol and sieve rejects are last. Compare
six positions with a longer list. Reject this ranking
as a one-year method if the analytic upper bound is
below half even with free scoring. Include arbitrary
independent training, all prefix cuts, and joint
dependence in the grid. Try to allow any local
ordering whose two preferred sign cells correspond
to one product sign. Do not assume random primality
or independent signs.

* The two preferred cells agree on the product
  \((V_{2i+1}/N)\). Prove that this has a nontrivial
  character outside the wheel for almost every
  prefix. For the largest prime \(q\mid 2i+1\) try
  reciprocity of odd Lucas indices to force a nonsquare
  in \(V_q\). For \(q\le630\), remove the known primes
  through 1259 and test the remaining integer for a
  square. Count the exceptional indices by enumerating
  products of just the exceptional prime bases when
  few remain. Use the actual short intervals of the
  prefix function. Try stronger local conditions if
  needed. Exhaust small odd index reciprocity and
  inheritance, including a case that fails without
  the largest-prime condition.
* On prime labels, use Dirichlet GRH in the cyclotomic
  field extended by the square roots of these
  numerators. Count the expected number of primes
  in the two preferred cells. On all integers use a
  short character sum for just **one** nontrivial
  marginal per prefix. Among the three leading cells
  there is always a full favorable row or column.
  Test whether enough such slots occur early in the
  tie order by a second moment over the actual rounded
  shifts. Charge sieve exclusions, nonunits, grid
  exceptions and ties. Compare one-coordinate
  replacement with exact enumeration on reduced
  grids and challenge naive independence.
* Check all probability and full-test costs with
  rational bounds. Validate the new moving-window
  identities, the zero-frequency screen, the complete
  moment estimates and the finite first-reduction
  character constants independently. No further
  fitted model or production-size run.

## Refinement before checking both individual coordinates

For prime indices through 630, the odd bases 3, 5, 7,
11, 17 were the only exceptions after removing the
known primes. They were identical for the product
and both individual factors. The corresponding
smooth support has 102 odd indices in the physical
range. Attempt to certify *both* factors separately
for every larger prime index by modular nonsquare
witnesses. First filter units modulo \(2\cdot27720\)
with all odd primes \(p\le27721,\ p>3\), for which
\(p-(3/p)\mid27720\), so that the sequence is
periodic. If needed intersect a different smooth
period, refine residue classes by additional small
prime witnesses, or enumerate the sparse survivors
through 469,762,049. For independently checked
small factors use integer recurrences, direct
period verification and quadratic-residue tables.
A nonsquare witness excludes an integer square
even if the index later proves composite. Count
any uncovered cases conservatively. If this works,
test arbitrary orderings of the four sign classes,
including deterministic local changes with the
index and tag.

The period screens left at most two classes per
coordinate. All larger indices in them failed to be
squares by the second pass through 167. For the
remaining 102 smooth indices, test increasing powers
of the five exceptional bases. For each base find
an exponent with both nonsquare residuals outside
the wheel. Verify whether the product of the five
largest powers below these cutoffs can reach the
first physical index. If so test the 102 smooth
indices directly via their small divisors. Verify
the inheritance of both factors by the addition
formulas and challenge removal of the multiplier
coprimality condition.

## Fifth-moment test before pricing the full list

The five power thresholds are 27, 125, 49, 121 and
289, whose predecessor powers have product 294,525.
Thus both coordinates should be active at every
physical index. Test whether even **all three**
preferred unit cells on all tags contain a prime
with probability below half. Use the lattice boxes
at side \(2^{k+316}\), with at most one prefix
cut in each coordinate interval. Include the full
residue product of the extra sixteen primes. Apply
the degree-five inclusion–exclusion upper bound with
the actual dependent quadruple and quintuple counts.
Transfer the no-preferred-prime event on the whole
rounded draw by one replacement per shift.

Check whether enough eligible labels appear in the
three preferred classes to force a list of at least
four million positions before reaching half odds.
Use a short-sum second moment on one marginal,
bound the excess number of nonunits by a separate
factorial moment and include the sieve before
ranking. For a six-choice bound use the analogous
two-preferred-cell estimate and charge all primes
among a small initial segment of the tie order.
Vary segment lengths and thresholds analytically.
Check both screens on the same physical labels,
including a public, locally varying ordering.
Test all small cube subsets through dimension four
by the inclusion–exclusion polynomial or its
univariate identity, and validate the constants
with rational bounds.

The first analytic price clears half at 5,000,000
positions, with most of the error spent on a
two-point estimate for zero symbols. Before fixing
the final list length, recompute the odd-rank sum
for the small primes 1130 through 65536 exactly
or with upward rounding, and bound the rest by
the same log-mass integral started at 65536.
Find the least odd index of zero for each of
those public small primes by testing admissible
index divisors in increasing order. Validate the
modular recurrence against independent integer
powers on a smaller range. Try a 7,500,000-position
ceiling, checking each term and the actual one-slot
six-choice list price.

## Whole-grid result

Under Dirichlet GRH, the probability of a prime in the
first six positions is **below .369052**. Even the first
**7,500,000** positions have probability **below .499590**.
The latter is a necessary-list result for this ranking
on one draw. It gives no guarantee that a longer list
would succeed.

Use the [dyadic law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), including
the random rounded offsets and a uniform anchor. Write
\(k=166096404,\ X=2^{2k},\ K=2^{k+449},\)
\(m=2^{166094358}\prod_{3\le p\le1129}p\) over odd primes,
\(Y=\lfloor X/(256m)\rfloor,\ n=2^{24}\). At tag \(e\)
the label is
\[
     N_e=A_0+m(a+\textstyle\sum_j e_j\Delta_j),
     \quad i_e=\lfloor2^{28}(N_e+1)/X\rfloor .
\]
Take the Jacobi symbols of
\(A_i=U_{i+1}-U_i,\ B_i=(U_{i+1}+U_i)/3\),
where \((2+\sqrt3)^i=U_i+\sqrt3 V_i\).
Use \(P=1\) or the product of the sixteen primes
1151 through 1259. Move every sieve failure
\((N_e,P)>1\) and every zero symbol to the end.

Before the draw fix a strict order of the four unit
cells at each tag, allowing this local table to depend
on \(e,i_e,N_e\bmod P\). Independent training and coins
may choose the tables. Rank the eligible labels by
their local ordinal number from one to four, then
break ties by a tag order fixed independently of the
draw. The [learned rule](prime_trace_panel.md) has
four distinct scores and satisfies these conditions.
All observations, sorting, testing and proof are free
for the probability bound. The result applies to this
specified order, including stopping after a successful
proof. Cross-tag score changes based on the other
labels, or selecting among redraws, need a new bound.

## Both factors have nontrivial quadratic characters

For odd \(t=2i+1\) write \(F_t=A_i,\ G_t=B_i\).
The [prime-index proof](prime_trace_rank.md) shows
that neither \(F_q\) nor \(G_q\) is a square for any
prime \(q>3\). There is an independent finite proof
below. The factors are odd and coprime since
\(F_t^2-3G_t^2=-2\). We need an odd valuation beyond
1259 in **each** factor for every physical prefix.

Let \(q\) be the largest prime divisor of \(t\). If
\(q>630\), every prime in \(F_qG_q\) is at least
\(2q-1>1259\) by the order calculation in the prime-index
proof. For odd \(r,h\) with \(t=rh\), the factors
at \(r\) divide the corresponding factors at \(t\).
At each prime in the first factor the quotient for
\(F\) is \(h\) modulo the prime, and for \(G\) it is
\((-1)^{(h-1)/2}h\) at a prime of \(G_r\).
An odd valuation at a prime greater than every prime
of \(h\) therefore persists. Use \(r=q\) here.

For \(3\le q\le630\) prime, direct recurrence and
removal of the primes through 1259 leaves a nonsquare
in both factors except at
\[
                         q=3,5,7,11,17 .
\]
If the largest prime is one of these, first apply
the same argument to **any** nonexceptional prime
factor of \(t\) below it. Every prime of \(h\) is
still below 1259. In the remaining case every prime
of \(t\) is exceptional. Both residuals are nonsquare
at the respective prime powers
\(27,125,49,121,289\). If none divides \(t\), then
\[
                t\le9\cdot25\cdot7\cdot11\cdot17=294525.
\]
This is below the physical range. This argument
also covers the slightly enlarged box endpoints
used below, where \(402653183\le t\le469762049\).

The [finite certificate](prime_trace_grid.py) independently
checks the large primes without enumerating 470 million
indices. In variable \(j=(q-1)/2\) the sequences start
with \(1,5\) and \(1,3\) and obey \(x_{j+2}=4x_{j+1}-x_j\).
For small odd \(p>3\) check return of the first two
values after \(p-(3/p)\) steps, then eliminate indices
giving nonsquares modulo \(p\). Start with all
\(q\bmod55440\) coprime to 27720 and moduli with
\(p-(3/p)\mid27720\). The \(F\) test through 421
leaves only \(1,41581\bmod55440\). The \(G\) test
through 3079 leaves \(1,55439\bmod55440\). For each
sequence there are 16,946 integers in its remaining
classes with \(630<q\le469762049\). Testing further
small moduli through 127 and 167 respectively eliminates
every one, including the composite indices in those
classes. The same checker exercises the four cases
in the independent three-adic proof and the inheritance
formula. Without the condition on \(h\), \(F_3=5\)
but \(25\mid F_{15}\).

## How often can any preferred prime occur?

Let \(\eta=1/2\) or \(3/4\). Mark a slot when it is
prime and its cell belongs to the first \(4\eta\)
local ranks. Every prime passes the sieve and has
two nonzero symbols by the [order proof](prime_trace_zero.md).
The two active square classes give four equally sized
Frobenius classes over each admissible progression,
including after conditioning on the extra sieve residues.
The [abelian-field calculation](prime_trace_prime_cells.md)
bounds the error per endpoint by \(2^{28}\sqrt X\)
under Dirichlet GRH. This counts actual primes even
though the product of the two raw trace numerators
can be much larger than the label itself.

First draw the 24 shifts as independent uniform integers
in \([0,Y)\). For each set of \(r\le5\) affinely
independent cube vertices apply the [lattice boxes](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md)
with side \(H=2^{k+316}\). The determinant
\(1\le\delta\le3\) of the chosen minor has its prime
divisors in the wheel. On each of \(\delta^{r-1}\)
image-lattice cosets the coordinate conditions separate
with step \(m\delta\). All expanded endpoints are
in \((X/2,X)\), since \(mH/X<2^{-140}\); moving one
box width changes the prefix by less than one. For
each coordinate box use at most two prefix pieces.

For each piece choose a class modulo \(P\), taking
the unit classes only. Since \((P,m\delta)=1\)
there are \(\varphi(P)\) choices, each with modulus
\(m\delta P\) of totient \(\delta\varphi(m)\varphi(P)\).
The [prime-cell argument](prime_trace_prime_cells.md)
still applies. The outside odd valuations found above
survive the extra determinant. The larger compositum
has log root discriminant below \(2^{30}\), since
\(4\mid m\) and
\[
 \log_2\operatorname{lcm}(m\delta P,4A_i B_i)
      \le166096113+2+1.9\cdot469762049 <2^{30}.
\]
For a coordinate the total absolute error is at most
\(2\cdot4\cdot2^{165}2^{29}\sqrt X\). Put
\(p=m/(\varphi(m)\log X)\). Relative to the nominal
count \(H\eta p/\delta\) the error is below \(2^{-89}\)
since \(\eta p>2^{-27}\). Each integral contributes
a factor between one and \(2k/(2k-1)<1+2^{-28}\).
The inner and outer box volume errors are below
\(151\cdot2^{-132}\). Multiplying and canceling
the determinant as in the box proof gives
\[
      \Pr(\text{all }r\text{ marked})
         =(1\pm2^{-25})(\eta p)^r                         \tag{1}
\]
where the notation denotes upper and lower bounds.
The order must be local for this multiplication.

Let \(Z\) count the marks. For \(Z>0\),
\(\sum_{r=1}^5(-1)^{r-1}\binom Zr=1+\binom{Z-1}5\).
Use the [dependent counts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubemoment.md)
\(D_4=592227298548121600\) and
\(D_5=9935922939929128284979200+784692030546598952960\).
All triples are independent. Omit the negative terms
of the dependent quadruples. Each dependent quintuple
contains four independent vertices. Writing \(x=\eta p\),
\(\epsilon=2^{-25}\), an upper bound on \(\Pr(Z>0)\) is
\[
 (1+\epsilon)\left[nx+\binom n3 x^3+
    \left(\binom n5-D_5\right)x^5+D_5x^4\right]
 -(1-\epsilon)\left[\binom n2x^2+
               \left(\binom n4-D_4\right)x^4\right].
\]
For the rounded draw transfer the **no-mark event**
directly. At a split by one bit its indicator is a
product of two bounded functions, one of the anchor
and the other of the anchor plus that shift. Only
the latter half uses the shift. The [rounding bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and Parseval on \(2K\) give a change at most
\(\sqrt2\,2^{-42}\) per replacement. All 24 plus
the distinct-denominator coupling cost below \(2^{-36}\).
Using the exact wheel product and
\(.69314<\log2<.69315\) gives

| Preferred ranks | Upper bound for any preferred prime |
| --- | ---: |
| 1 and 2 | .368058527 |
| 1, 2 and 3 | .497784806 |

The three-rank ceiling includes all preferred labels,
even if their entire set could be checked for free.

## Accounting for how far the list reaches

Take the first \(L\) tags of the tie order. We need
enough of them to appear in the first three ranks.
At each label let the favorable first sign be the
opposite of the first coordinate of the fourth cell.
Then either second sign gives an eligible rank if
the ordinary sieve passes and both symbols are units.

Define \(c_i\) to be the product of primes outside
\(mP\) occurring to odd exponent in \(A_i\). It is
greater than one by the certificate above. On units
the first sign is \(\chi_{c_i}(N_e)\) times a known
sign depending only on \(i,N_e\bmod P\) and the
original wheel. Include the favorable sign in that
correction \(\sigma_e\), and put
\[
   f_e={\bf1}_{(N_e,P)=1}
             (1+\sigma_e\chi_{c_i}(N_e))/2,\qquad
   b_e={\bf1}_{(N_e,A_iB_i)>1}.
\]
Always \(0\le f_e\le1\). The eligible count in
the first three ranks is at least
\(\sum_{e\le L}(f_e-b_e)\), using the first \(L\)
tags in tie order throughout. No division by a
zero character occurs.

**Single-coordinate mean.** Average over the anchor
of length \(K\), or one differing uniform shift of
length \(Y\ge K/2\) with the anchor frozen. The mean
of \(f_e\) is within \(2^{-100}\) of
\(\mu=\varphi(P)/(2P)>.493\). For the ordinary
indicator this is interval counting. For the character
term split into at most \(2^{28}\) prefix pieces
and at most \(2^{165}\) residue classes. On each the
character argument is affine with invertible slope
modulo \(c_i\). For \(2^{300000000}<c_i<2^{447000000}\)
the [finite eighth moment](prime_trace_short.md)
bounds the sum by \(K2^{-1337094}\). For smaller
\(c_i>1\), the untwisted [completion](prime_trace_characters.md)
has zero constant coefficient by nonprincipality.
Summing all other geometric series costs at most
\(\sqrt{c_i}(2+\log c_i)\), also below that bound.
The estimate allows intervals of any length up to
\(K\), normalized by the original \(K\).

**Nonunit charge.** For the same two averages the
mean of \(b_e\) is below \(\beta=.001253594\).
Use the [odd-rank calculation](prime_trace_zero.md)
with a prefix span at least \(2^{19}\) even for
a single shift. For each \(1129<p\le65536\),
the first odd zero index \(r_p\), if present,
divides \((p-(3/p))/2\). Test the odd divisors
in increasing order by modular powers of the unit.
There are 4,210 such primes and the least rank is
13. Rounding up the reciprocal sum in units of
\(10^{-16}\) gives below .000539028. For the
remaining tail use \(\theta(65536)\ge94026\log2
>65000\) by the exact primorial. Substituting
\(\sqrt{3\cdot65000}>441\) in the same integral gives
\[
   \sum_{\substack{p>65536\\r_p\ {\rm odd}}}
              \frac1{p r_p}
      \le\frac{1.017\pi}{441\cdot16\log2}.
\]
The endpoint and rounding charges are at most
\(32/2^{19}+2^{-100}\). The checker uses the
unrounded sum and upper constants. This improves
the .008 comparison to the sixteen-prime sieve, whose
expected fraction removed exceeds .0126. The separate
deep-sieve calculation gives fewer than .93 additional
expected zero rejections per grid beyond \(2^{45}\).

**Pair averages.** For any two distinct tags choose
a differing bit, orienting the two so that the second
uses that bit. Freeze all other offsets. With uniform
integer shift, condition first on the anchor. The
mean estimates give an absolute centered cross moment
below \(2^{-100}\) for \(f-\mu\) and a joint nonunit
probability at most \(\beta^2\) for \(b\). Replace
this one shift by its rounded law using the same
two-function Parseval estimate as before. For the
diagonal use \(f^2\le f\). Averaging gives
\[
 \mathbb E\left(\frac1L\sum_{e\le L}f_e-\mu\right)^2
       \le1/(4L)+2^{-40},\qquad
 \mathbb E\, b_e b_{e'}\le \beta^2+2^{-40}\quad(e\ne e').
\]
The distinct-prime coupling fits these errors. These
are second moments of the original draw. Independence
of the local ranks is unnecessary.

For \(s\) list positions choose \(v>1/L\) with
\(g=.493-s/L-v>0\). The probability of fewer than
\(s\) eligible tags among the first \(L\) is at most
\[
        \frac{1/(4L)+2^{-40}}{g^2}
         +\frac{\beta^2+2^{-40}}{v(v-1/L)} .              \tag{2}
\]
Indeed otherwise either the average of \(f\) is too
low or \(B=\sum b_e\) exceeds \(Lv\). Use the centered
square on the first event and \(B(B-1)\) on the second.

* For \(s=6,\ L=8192,\ v=.25\), if there are enough
  eligible tags in this segment, every proposed label
  is in the first two ranks or among the initial 8,192
  tags. Even if a promoted prime falls in the latter
  set, the extra charge is below \(8192\cdot5.471\,10^{-8}\)
  by the [marginal prime estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md).
  The two terms in (2) are below .000520 and .0000252.
  With the first two ranks and unrounded terms the
  total is below **.369052**.
* For \(s=7500000,\ L=n,\ v=.030\) the marginal
  extra is unnecessary. The first three ranks suffice
  outside (2). Its terms are below .00005847 and
  .00174612. The total is below **.499590**.

## Costs, independent checks and limitations

For half odds a list with this order on one draw
therefore needs at least 7,500,001 positions.
At the [full primary rates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
one alternate replay, 75 reserve days and two hours
of setup give a budget for such a complete list of
**792,249–989,624 single-T4 years**, rounded outward.
The formula uses 7,500,002 paths, each with
498,291,255 squares at .0066899224 seconds and
830,488,157 linear operations at zero to .001
seconds. This is a necessary budget if all positions
are covered with full tests. It is not an estimate
of the expected stopping time or evidence that
7,500,001 would suffice. The [shared sweep](prime_trace_panel.md)
saves repeated early arithmetic but adds no discovery
credit to this probability bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_trace_grid.py
~~~

The [integer and rational controls](prime_trace_grid.py)
also reconstructed 3,900 moving-window comparisons,
checking the [46-symbol identities](prime_trace_pair_rules.md).
At conductor 143 the eighth moment was 138,966, with
2,904 singleton tuples. The direct small rank check
used a separate integer recurrence through prime 2047.
All 78 small rounded-shift tests differed from uniform
but stayed below the Parseval bound, with maximum
ratio .368 rounded up. The ordered-list implication
held in 6,003 test cases. A second prime-researcher
reviewed the whole-grid argument and its dependence
on local ordering. The final replay took .49 M4 CPU
seconds, .50 wall seconds and 36,487,168 bytes RSS.
