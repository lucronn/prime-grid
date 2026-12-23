# How many unequal representation pairs feed the two-bit selector?

## Protocol · 2026-12-19

For the [two-block selector](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryroute.md)
count the unordered unequal pairs in
\(\sum_j C_j^2=\sum_j C_j+2\sum_j\binom{C_j}{2}\)
before reduction modulo four. Use the extended
[split wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md), \(B=2\), and the
first blocks of 3,552 grids at \(q=1024\) and 254 at
\(q=16384\). Include all repeated occurrences, common
factors, both signs, the real cuts and the selector at
three. Seek an unconditional lower above \(10^{12}\)
unequal pairs per first block using two disjoint
short-factor ranges and only the fourth-moment contour
of the [integer calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md).
Compare the time per pair and an optimistic memory
charge for explicitly writing all coordinate tuples.
Distinguish expected cost from a tail bound and from
computing the parity directly.

Before numerical testing use the squarefree weight
\(f(p)=4\) at the primes \(1,7\bmod24\) outside the
wheel, zero elsewhere. Test \(f*f\le a b^2\) for
\(a=1*\chi_8,\ b=1*\chi_{-3}\) at each good prime,
including shared prime factors in the convolution.
Try carrying the same bound over to \(a b\) in place
of \(f\) as a negative control. Use \(2^{32000000}\)
as the small-factor cutoff and integrate untwisted
counts above \(2^{2000000}\) to bound the harmonic
sum. Verify the margins and local bounds by rational
arithmetic. Check both orientations with direct
square enumeration and integer divisibility at all
selected positions of the small laws
\((M,k,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\).
Require a failure without the unequal-pair term and
one with overlapping short-factor ranges. Reject any
identity on one disagreement. One low-priority local
process, no large powers or accelerator.

## Size of a complete unequal-pair enumeration

For the first block with \(q=1024\) the expected
number of unordered unequal pairs exceeds
**1,058,246,601,418**. For \(q=16384\) it exceeds
**1,210,786,652,072**. The result is unconditional.
The prime supply for the discovery schedule separately
uses Dirichlet GRH.

These are lower bounds for the mean work of reporting every
pair on the exact targets. Large multiplicities can have a
disproportionate influence on this mean. A bound on work
outside a given failure probability, or on directly reading
the resulting two bits, requires a different argument.

Use the [extended wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md) with
142,543 primes. All the odd primes from five through
1,024 are present. Keep both real cuts, orientations
and all multiplicities, including repeated draws.
Write \(K=166490646,\ d=111490646,\ D=2^d\),
\(T'=M2^{K-\ell},\ X={T'}^2,\ Q=6D,\ B=2\). The
[population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md) of grids is
\(\mathcal N=\delta X/(4DqB)\). Each selected norm
\(n\) lies in \([X/8,X)\) with \(n=c\bmod Q\), where
\(c=D-1\bmod 2D,\ c=1\bmod3\), and \((n,M)=1\).
Let \(\alpha=\chi_8,\ \beta=\chi_{-3}\),
\(a=1*\alpha,\ b=1*\beta\), using Dirichlet convolution.
For the [Eisenstein form](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md)
there are \(a(n)/2\) signed occurrences in the whole
population and \(C(n)=b(n)/2\) positive odd pairs
\(4u^2+3v^2=n\) at each. Holes at three give zero.
Let \(\mu_1,\mu_2,U\) denote respectively the expected
sums of \(C,C^2,\binom C2\) across one grid. With
pointwise products \(m=ab,\ g=ab^2\),
\[
 \mu_1=\frac1{4\mathcal N}\sum_n m(n),\qquad
 \mu_2=\frac1{8\mathcal N}\sum_n g(n),\qquad
 U=\frac{\mu_2-\mu_1}{2}.                                      \tag{1}
\]
All three sums here are on the exact high quotient.
In particular \(\mu_2\) sums the squares of the
individual position counts.

## A squarefree convolution below the second moment

Define \(f(1)=1\). Let \(f\) be multiplicative, with
\(f(p)=4\) at primes \(p=1,7\bmod24\) outside the wheel,
zero at all other primes, and \(f(p^e)=0\) for \(e>1\).
Then
\[
                          g\ \ge\ f*f .                          \tag{2}
\]
For a contributing prime, both characters equal one.
The Euler factor of \(g\) has coefficients \((e+1)^3\).
The terms of the convolution are \(1,8,16\) then zero,
so (2) even permits a common prime in the two factors.
At any other prime only the constant term of the lower
series is present. The more immediate proposal \(m*m\)
would give \(9+16+9=34>27\) at the square of a
contributing prime.

Put \(Y=2^{32000000}\). For these norms \(n>Y^2\),
so the cases where either factor of a factorization
\(n=rs\) is at most \(Y\) are disjoint. Positivity,
symmetry and (2) give
\[
 \sum_n g(n)\ \ge
 2\sum_{\substack{r\le Y\\f(r)>0}} f(r)
       \sum_{\substack{X/(8r)\le s<X/r\\s=cr^{-1}\bmod Q}} f(s).
                                                                    \tag{3}
\]
Every class \(cr^{-1}\) here is a unit where both
characters equal one. The support of \(f\) enforces
the wheel on both factors.

## Two counts using the same first-moment contour

Let \(\mathcal E=\{1,\alpha,\beta,\alpha\beta\}\) on the
units modulo \(Q\). Let \(R\) be the residue of the
untwisted series for \(m\) restricted to \((n,6M)=1\),
as given in the [first-moment proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md),
and \(R_f\) the residue for \(f\).
The latter satisfies
\[
                R\ge R_f\ge (1-9/1024)R>1/32 .                 \tag{4}
\]
Indeed \(f\le m\) on those units. For a prime outside
\(6M\) put \(z=1/p\). The ratios of the local factors
of \(f\) and \(m\) at one are
\[
 \begin{array}{c|c}
  (\alpha(p),\beta(p)) & \text{ratio}\\ \hline
  (+,+)&(1+4z)(1-z)^3/(1+z)\\
  (+,-),(-,+)&(1-z^2)^2/(1+z^2)\\
  (-,-)&1-z^2 .
 \end{array}
\]
All are at least \(1-9z^2\). For the first case
the deficit is \(z^2(9-11z+4z^2)/(1+z)\).
The total deficit is thus at most \(9/1024\) by
comparison with all integers above 1,024. The
numerical lower on \(R\) is detailed below.

For a character \(\xi\bmod Q\) write
\(z=\xi(p)p^{-s}\). The twisted series of \(f\) is
\[
                \prod_{\eta\in\mathcal E}L(s,\xi\eta)\,
                      H_\xi(s)
\]
where \(H_\xi\) has the following local factors away
from two and three.
\[
 \begin{array}{c|c}
   p\mid M &\prod_{\eta\in\mathcal E}(1-\eta(p)z)\\
   p\nmid M,\ p=1,7\bmod24 &(1+4z)(1-z)^4\\
   \text{otherwise}&(1-z^2)^2
 \end{array}
\]
At contributing primes the second expression is
\(1-10z^2+20z^3-15z^4+4z^5\). Thus on
\(\Re s\ge\sigma=.501\) the correction converges
absolutely and has magnitude at most
\(2^{4\omega(M)}\zeta(2\sigma)^{49}
   <2^{4\omega(M)+441}\).
The four twists indexed by \(\mathcal E\) equal the
untwisted series on its support. Only these twists
can contribute a pole.

For completeness, moving the earlier contour to
\(\sigma=.501\) still uses only the fourth moment.
Split each Dirichlet series \(L(s,\xi)\) at
\(V=\lfloor Q^{2/3}\rfloor\). Squaring the head,
averaging over characters, and grouping equal
residues gives fourth moment at most
\((1+V^2/Q)\zeta(2\sigma)^4\). For nonprincipal
characters the same interval argument and partial
summation give tail root mean square at most
\(1000|s|V^{1/2-\sigma}\) and maximum at most
\(4|s|\sqrt Q(1+\log Q)V^{-\sigma}\).
Their squared product bounds the tail fourth
moment. Here \(QV^{1-4\sigma}\le4Q^{1/3}\)
and \(1+\log Q<2^{27}\). The principal series
has absolute value below \(20|s|\) on this line
using the fractional part formula for zeta.
Consequently the mean fourth moment is below
\(2^{100}(1+|\Im s|)^4 Q^{1/3}\). Hölder handles
the four different \(L\)-factors. For the untwisted
sum over all integers, use only the four fixed
characters on the units modulo 24. Periodic partial
sums of each nonprincipal character have magnitude
at most eight, so the same bound with the factor
\(Q^{1/3}\) omitted suffices there.

Use the enclosing smoothed windows of the
[first-moment proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md) with
\(\epsilon=2^{-400}\). The transform bound
\(2^{3300}(1+|\Im s|)^{-9}\) still holds, and the
transform at one differs from \(7/8\) by at most
\(8\epsilon\). Combining the bounds above, the
absolute vertical error at scale \(t\) is at most
\[
         2^{6000+6\omega(M)}t^\sigma
           \begin{cases}
             Q^{1/3}&\text{in one progression},\\
             1&\text{for the untwisted count}.
           \end{cases}
\]
The integrands have polynomial growth in height
with the same vanishing horizontal integrals as
for the first moment. For \(t\ge X/Y\), the first
error is less than \(2^{-674210}t/D\), using
\(X>2^{2K-2}\). For \(t\ge T_0=2^{2000000}\)
the second is at most \(2^{-136742}t\).
Using (4) and writing \(e=2^{-256}\), the resulting
lower estimates are
\[
 \begin{aligned}
 \sum_{\substack{t/8\le s<t\\s=cr^{-1}\bmod Q}} f(s)
     &\ge (1-e)\frac78 t\frac{2R_f}{D}
                             &&(t\ge X/Y,\ f(r)>0),\\
 F(t)=\sum_{t/8\le s<t} f(s)
     &\ge (1-e)\frac78 t R_f &&(t\ge T_0).
 \end{aligned}                                                     \tag{5}
\]
The factor \(2/D\) is \(4/\varphi(Q)\). The untwisted
count has just one residue contribution, with no
progression projection.

Integrating the second bound of (5) gives
\[
 \frac78\sum_{r\le Y}\frac{f(r)}r
   \ \ge\ \int_{T_0}^{Y}\frac{F(t)}{t^2}\,dt
   \ \ge\ (1-e)\frac78 R_f\log(Y/T_0).
\]
In fact the full integral for one \(r\) would be
\(\int_r^{8r} dt/t^2=7/(8r)\).
Putting this bound and the first line of (5) into
(3) and (1) yields
\[
       \boxed{\displaystyle
       \mu_2\ge(1-e)^2\frac{7qB}{4\delta}R_f^2
                            \cdot30000000\log2.}                  \tag{6}
\]
This uses a lower convolution to avoid an eighth
moment of \(L\)-functions. It does not require
independent primality events or a prime-density model.

## Explicit prices and scope

For the wide grid use the previous lower 15,877 for
the original-wheel main term of \(\mu_1\) and the exact
[extension multiplier](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
\(\prod_{65536<p\le2^{23},\ p=1,7\bmod24}(p-1)/(p+1)\).
The resulting lower \(L_1\) exceeds 13,249.88.
The old first-moment formula implies
\[
 \frac{R_f}{\delta}
   \ge (1-9/1024)\frac{4L_1}{7\cdot2^{15}} .
\]
Use this inequality once directly, then a second time
after multiplying by the lower on \(\delta\) to obtain
a bound for \(R_f^2/\delta\) in (6). This keeps the
density rounding in the lower direction. The replay
rounds the survival and price factors down in fixed
units of \(2^{-96}\). The extended density exceeds
.15242279, \(R>.03521874,\ R_f>.03490920\), and
the harmonic sum exceeds 725,916. Use the upper
\(\mu_1<16000q/16384\) and \(\log 2>.693147\).

| Width | First-block grids | \(\mu_2\) lower | \(U\) lower | Unequal pairs per block, mean lower |
|---:|---:|---:|---:|---:|
| 1,024 | 3,552 | 595,860,572 | 297,929,786 | 1,058,246,601,418 |
| 16,384 | 254 | 9,533,769,165 | 4,766,876,582 | 1,210,786,652,072 |

The floor is taken after multiplying by the block
length in the last column. Use the earlier joint
read budget of 15,612,801–17,612,443 T4 seconds,
already allowing 75 reserve days, two setup and
decode hours and 86.06894–109.21294 modeled
T4-days for a proof with independent replay.
Attributing the full acquisition time to the unequal
pairs alone gives **less than 14.754–16.644
microseconds per pair** on the narrow plan and
**less than 12.895–14.547** on the wide plan,
in the ratio of available time to expected work.
The actual acquisition includes grid generation,
the diagonal counts, the selected block's circle
read, validation and retries.

For explicit full-coordinate output consider the
[320 GB/s scenario](quadratic_line_ntt.md).
Writing even a single fixed \(K\)-bit coordinate
per pair costs more than 796 or 911 expected days,
respectively, from \(K/(8\cdot320\cdot10^9)\)
seconds per item. Four such coordinates exceed
3,186 or 3,645 days. These costs apply to that
representation and output policy. A direct computation
of the bit can cancel pairs, and a deliberately
truncated enumeration would need its own probability
bound on losing a credited event.

## Exact parity of the unequal term

For a single selected norm the off-diagonal
contribution to the square is twice
\[
             \binom{C(n)}2\bmod2
                 =[\,b(n)=4\ \text{or}\ 6\bmod8\,].              \tag{7}
\]
This follows by checking \(C\bmod4\). Suppose \(b(n)>0\),
so all primes inert for \(\beta\) occur to even
exponents. Write \(e_p=v_p(n)\) and let \(J\) be the
primes with odd \(e_p\). Each splits for both
\(\alpha\) and \(\beta\), hence is one or seven modulo
24. The number congruent to seven is odd because
\(n=7\bmod24\) and every unit square is one there.

* For \(b=4\bmod8\) we need
  \(\sum_{p\in J} v_2(e_p+1)=2\). Either \(J=\{p\}\)
  with \(p=7\bmod24,\ e_p=3\bmod8\), or \(J=\{p,l\}\)
  with \(p=1,\ l=7\bmod24\) and both exponents one
  modulo four.
* For \(b=6\bmod8\) there is a single \(p\) in \(J\)
  with \(p=7\bmod24,\ e_p=1\bmod4\). The exact
  additional condition is
  \[
      [(e_p\bmod8)=5]+
      \#\{l\mid n\text{ prime},\ l\ne p,\ \beta(l)=1,
                                        e_l=2\bmod4\}
                      =1\bmod2 .
  \]
  Indeed the relevant odd product is
  \((e_p+1)/2\) times all the remaining split
  factors \(e_l+1\). Its residue must be three
  modulo four. This case is a composite ordinary
  mark, already debited in the routing proof.

The first singleton case \(e_p=3\bmod8\) also costs
very little over the production draw law. Write
\(n=pm^2\). Then \(p\mid m\) gives
\(m\ge X^{1/3}/2\) and \(p<4X^{1/3}<6D\).
For each admissible \(m\) the class \(p=cm^{-2}\bmod6D\)
therefore fixes at most one prime. The signed
multiplicity \(a(pm^2)/2\le a(m^2)\le d_3(m)\)
uses \(2h+1\le(h+1)(h+2)/2\) at each prime of
valuation \(h\) in \(m\). The factor at \(p\)
increases from \(2h+1\) to \(2h+2\) before division
by two. Summing the ordered three-factor count
through \(T'\) gives at most \(T'(1+\log T')^2\)
by the harmonic bound. Divide by \(\mathcal N\)
and multiply by the first block length. Since
\(D/T'<2^{-54999999}\), \(1+\log T'<2^{28}\),
\(\delta>2^{-8}\), \(4qB\le2^{17}\) and there
are fewer than \(2^{12}\) starts, the probability
of any such term is below \(2^{-54999900}\).

Consequently, outside the ordinary false-mark
debit and this additional event, (7) counts just
the norms
\[
          n=p l m^2,\qquad
          p=1\bmod24,\quad l=7\bmod24,\qquad
          v_p(m),v_l(m)\ \text{even}
\]
with \(p,l\) prime. These conditions are sufficient
as well, since all other exponents are even.
The many representation pairs giving (6) can
therefore cancel extensively in parity. Recognizing
the residual support cheaply is still open.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarysecond.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarysecond.py) verified 68
local comparisons. The unrestricted \(m*m\)
control failed 36. Over 1,344 grids the three
miniatures gave 829, 439 and 2,147 unordered
unequal pairs. The squared positive counts summed
to 3,284, 2,730 and 7,606. Direct integer
multiplicities, both disjoint orientations at
cutoff 32 and each diagonal decomposition agreed.
Dropping the unequal term changed 621 of the
grid residues modulo four. Allowing both full
factor ranges and doubling failed on 3,153
distinct norms across the three samples.
One low-priority run took **.16 M4 CPU seconds**,
.18 wall and 27,803,648 bytes peak RSS.
