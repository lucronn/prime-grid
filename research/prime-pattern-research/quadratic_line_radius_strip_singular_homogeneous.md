# The exceptional homogeneous probes of the Euler coefficient

## Protocol · 2026-12-19

Test the [remaining queries](quadratic_line_radius_strip_singular_quarter_probes.md)
with \(K=0\). Give an exact algorithm the first
200,000 low bits of each draw, up to 65,536 general
queries as before, and up to \(2^{67}\) additional
homogeneous queries. Predict that its empty path
must either use a homogeneous query of at least
\(2^{498000}\) terms or include the full source
progression, possibly multiplied by a square. Test
a stronger version allowing an arbitrary selected
set of terms per homogeneous observation. Require
all positions to be covered by square copies in
that version. Work under Dirichlet GRH only for
the planted singleton construction.

Use \(2^{499000}<q<2^{499001}\), a prime different
from seven modulo 24. Select it to avoid every
accidental alignment of a queried position with
a planted singleton. Allow the full geometric
weights, intermediate index of each nonzero term
and adaptive decisions on earlier replies.
Prohibit dependence on other hidden data in this
observation model. Check the available bit margin
for the cofactor prime after all earlier CRT steps.
Price both the shift identity and the cost of
enumerating the required terms. Distinguish a
lower bound on raw terms from a lower bound on
the complexity of their simultaneous computation.

On reduced inputs use \(H=3,4\) and fresh \(H=5,6\),
a wheel through five and \(n=5\). Plant a zero and
all five singleton supports at one stride. Check
levels zero and one and the target level. Include
unit, square and nonsquare dilations, integer
shifts of both signs, two fractional shifts when
available, a cut inside the geometric sum, and a
shift past its end. Compare exact divisor parity
with both the affine label formula and the
predicted singleton transfer. Test the failure
of a too-small auxiliary prime on a planted
input. Use small integers on one low-priority thread.

### Additional reduction before the replay

For every multiplier \(k\) try to divide the row by
the least perfect square divisible by \(d=(k,S)\).
Allow arbitrary multiplicities at each prime of \(d\).
Predict one residual progression and unary square
corrections, including when the least square fails
to divide the current label. Compare the two
parameterizations including fractional shifts by
direct divisor counts on complete miniature arithmetic
rows. Use multipliers 1, 25, 49, 73, 121, 169, 217,
289, 625, 1225, 2401 and 15625, every start seven
modulo 24 below its stride, and strides 120, 168,
600, 840 then fresh 1176, 3000. Allow shared factors
of start and stride as a negative control. At the
higher multipliers bound the work by using the first
three and last starts of each stride and a fixed
three-label row with endpoint shifts \(-1,0,1\).
Check every surviving term and the sequence of
weights via its exponent. Require a nonzero unary
correction and a difference on omitting it. Check
the exact local restrictions through the wheel for
every eligible multiplier up to 4096.

For the planted larger rows compare raw valuations
and divisor parity. If \(q\) occurs exactly once,
\(\tau(L)/2=\tau(L/q)\), whose parity can be checked
by a square test. Also check full divisor counts
on the boundaries and every term at the chosen
alignment. This avoids a large repeated divisor
calculation on the same classes.

### Shorter rows with the same proof format

For the original independent draws test an additional
claim on **fixed lists** selected from the revealed low
bits. On coprime input, among all nonempty reduced
progressions shorter than \(2^{67}\) and reaching the
prize size at a label \(-1\bmod2^{110730937}\),
predict that the surviving multiplier of the start
is exactly one except with probability below
\(2^{-50000000}\). Allow arbitrary signed shifts.
Split on \(k<2^{55000000}\), using a forced stride
residue below the split and the necessary start
interval above it. Check the residue count for all
\(3\le a\le 10\), \(0\le j\le(a-3)/2\), and
\(k=1,25,49,73,97,121,169,217,289\) at the available
levels, testing every hypothetical \(d\mid k\)
before imposing the gcd. Use every stride residue
modulo \(2^{a-2}\), shifts \(0,1,2,3,-1,-2\),
and the smaller proof modulus \(2^{a-2}\). Count
exactly how often the congruence can hold. Include a
case with nonunit residual multiplier where choosing
the shift after seeing the stride succeeds.

All six designated miniature strides are odd multiples
of 24. Before replay, add a companion at twice each
stride with a half-step shift on its first three and
last starts. Use the first-three-and-last cap on
integer probes for \(k>289\).

## Exact reduction of every homogeneous row

Use the [one-word draw](quadratic_line_radius_strip_singular_one_word.md)
and the [affine query convention](quadratic_line_radius_strip_singular_quarter_probes.md).
In particular \(N_*=N_0+(n-1)S,\ n=7460379,\ N_0<S\),
\(D=2^{110730945}=8\cdot4^H,\ \delta=4^{H-j}\)
and \(Q_j=D/\delta\). Denote the address offset by
\(c_0\). Vanishing of
\(K=g-\delta+D(3c_0+1-g)\) is equivalent to
\[
 g=\delta+\lambda D,\qquad 3c_0=g-1-\lambda,
 \qquad \lambda\ge0,\quad 3\mid\lambda .
\]
Indeed \(\delta=1\bmod3\) and \(D=2\bmod3\).
Write \(k=g/\delta=1+\lambda Q_j=1\bmod24\).
The geometric term at index \(r\ge0\) has weight
\(\alpha^r\) and label
\[
       L_r=kN_*+(t/\delta-r)S.
\]
Use only positive labels, all seven modulo 24.

Write \(d=(k,S)\) and let \(c\) be the product of
the primes appearing to odd exponent in \(d\).
Then \(dc\) is the least perfect square divisible by
\(d\). Since \(d\) is odd, \(d\mid S/\delta\).
For every \(L=L_r\), the marker \(f(L)=\tau(L)/2\bmod2\)
obeys
\[
 \boxed{\displaystyle
 f(L)=[dc\mid L]f(L/(dc))+
 \sum_{p\mid d}\big(\lceil v_p(d)/2\rceil\bmod2\big)
                 [L=p y^2,\ y\in\mathbb Z_{>0}]}
\]
over the binary field. If \(dc\mid L\), this follows
from [square multiplication](quadratic_line_radius_strip_singular_homogeneous_hecke.md).
Otherwise some odd exponent of \(d\) is attained
exactly in \(L\). A label with two odd exponents has
both sides zero. With one odd exponent \(v_p(d)\),
the parity is precisely \((v_p(d)+1)/2\bmod2\),
as required. The test for exceptional squares could
itself be costly on a general large multiplier.

There is a wheel exception to this expense. A contributing
prime \(p\) must be seven modulo 24. If \(A=k/p\le
Y+2,\ Y=2^{25}\), then \(A=7\bmod24\), and \(A-2=5\bmod8\)
has a prime divisor \(\ell\) with \((2/\ell)=-1\).
It exceeds three and differs from \(p\), since
\((2/p)=1\). Thus \(\ell\le Y,\ \ell\nmid k\).
But \(L/p=A=2\bmod\ell\) by the wheel and the stride,
impossible for a square. In particular all corrections
vanish for \(k\le Y\) on these production inputs.

Put \(e=(c,S/d)\). The ordinary part requires
\[
             (k/d)N_*+(t/\delta-r)S/d=0\bmod c .
\]
Since \((k/d,S/d)=1\), a solution exists precisely when
\(e\mid N_*\). When it exists take the least nonnegative
solution \(r_0\) modulo \(c/e\). The resulting labels
and weights are
\[
 \frac{L_{r_0}}{dc}-\ell\frac{S}{de},
 \qquad \alpha^{r_0}(\alpha^{c/e})^\ell,\quad \ell\ge0 .
\]
A nonpositive head gives no ordinary terms. On coprime
input only \(e=1\) can survive. For square \(k\), every
odd valuation of \(d\) lies below the corresponding
valuation of \(k\), so \(e=1,\ c\mid k/d\) unconditionally.
With integral nonnegative \(t/\delta\), the probe contains
every \(kN_i\). After the division their labels are
\(kN_i/(dc)\ge N_i\), spaced by \(k/c\ge\sqrt{k}\)
ordinary positions. These rows preserve or increase
the highest required label.

## Exact coverage with partially visible input

**Under Dirichlet GRH**, fix the two visible low words,
the algorithm's coins and the adaptive all-zero path.
An exact algorithm in the protocol either uses a
homogeneous row of at least \(2^{498000}\) geometric
terms on some input, or has to query a row containing
**all original labels multiplied by one square**.
For cropped queries returning fewer than \(2^{498000}\)
selected terms each, every original position must be
covered by such a square copy in the union. For the
cropped version require each effective shift \(t-\delta r\)
to have at most \(2^{80}\) bits. The selected indices
are specified by the observer. A zero reply reveals
no hidden length. A full query needs no shift bound.

To see the last point, \(t\le-gn\) gives an identically
empty row, and \(t\ge\delta 2^{498000}\) always gives
a long row. Otherwise even the effective offsets through
the cutoff fit the stated bound. For complete queries
first cap every response at the first \(2^{498000}\)
terms. If an actual query on a constructed input reaches
that length the first alternative holds. Otherwise the
capped and real transcripts agree.

Impose the [earlier CRT conditions](quadratic_line_radius_strip_singular_quarter_probes.md)
for up to 65,536 queries with \(K\ne0\). The modulus
per draw satisfies \(F\le2^{4394304}\) including the
low bits. For the at most \(2^{67}\) homogeneous
queries choose a prime
\[
        2^{499000}<q<2^{499001},\qquad q\ne7\bmod24
\]
avoiding all \(g\) and all **nonzero** integers
\[
           g(n-1-i)+t-\delta r,\qquad 0\le i<n ,
\]
over the selected indices. Rosser–Schoenfeld and
interval Brun–Titchmarsh as in the earlier proof
leave more than \(2^{499000-20}\) choices. The
forbidden list removes fewer than
\(2^{67+24+498000+81}\), counting even one prime
per input bit. Fix \(S=q\bmod q^2\) in the CRT
class. The total modulus per variable costs below
5,392,306 bits in its binary logarithm.

For a zero witness take \(N_0=zq\bmod q^2\).
Avoid the residues \(z=-i\) and
\(g(z+n-1)+t-\delta r=0\bmod q\). Fewer than
\(2^{498068}\) residues are excluded. Every positive
queried homogeneous label and target label now has
valuation exactly one at \(q\). All vanish by the
[odd-exponent criterion](quadratic_line_radius_strip_singular_riesel_window.md).

For a singleton at \(i\) change only the start,
imposing \(N_0=-iS\bmod q^2\). Choose \(N_i=q^2p\)
with \(p\) prime, distinct from \(q\) and avoiding
all multipliers \(k\). In fact the quotients range
through at least \(2^{165607694}\) consecutive terms
of a reduced class with step \(mF\). They are units
at the previous primes by the forced \(K\ne0\)
conditions. The [GRH endpoint bound](quadratic_line_radius_strip_grh.md)
after dividing by \(q^2\) costs less than
\(2^{166096416+30-499000}=2^{165597446}\),
against a main term above \(2^{165607666}\).
At most \(2^{96}\) choices of \(p\) divide any \(k\).
The gap exceeds the needed exclusions by many orders
of magnitude.

All unaligned positive terms still have valuation
one at \(q\). The only possible responding term is
\[
      r=k(n-1-i)+t/\delta,\qquad L_r=kq^2p,\qquad
      f(L_r)=[k\text{ is a square}] .
\]
The last equality uses \(p\nmid kq\).
If position \(i\) were uncovered this singleton and
the zero witness would have identical transcripts.
Covering \(i=n-1\) in a complete row requires square
\(k\) and nonnegative integral \(t/\delta\). That
same row contains the entire original progression.
An independent prime-researcher checked the prime
supply, shifted cutoff and 10,220-bit GRH gap.

These witnesses have a common divisor of start and
stride and intentionally plant **composite** marks.
A prime search could reject them together by one gcd.
The proof concerns exact marker computation under the
specified observations. It places no lower bound on
simultaneous computation, or on likely success after
seeing the full input. At the hypothetical 1 ms per
raw visit the long-row alternative alone takes more
than \(2^{497965}\) years by direct enumeration.

## A probability bound on short rows with the original proof

Here let \((N_0,S)=1\) be part of the event. Fix
lists of at most \(2^{67}\) homogeneous probes based
on the low words alone, including a predetermined
empty path. This probability is over the original
draws given those bits, before conditioning on replies.
Consider an ordinary reduced row with fewer than
\(2^{67}\) positions and a label at least
\(10^{99999999}>X/2\) equal to \(-1\bmod D'\),
\(D'=2^{110730937}\). This is a necessary low-bit
condition for using that power in the centered proof.
The probability that **any** such row has \(k\ne dc\)
is below \(2^{-50000000}\).

Indeed \(e=1\) and the reduced step is \(S/d\).
Since \(S<3X\), having a qualifying label forces
\(d<2^{70}\). The required residue implies
\[
           tS/\delta=k-dc\bmod D'.
\]
For \(k<2^{55000000},\ k\ne dc\), the nonzero
difference has valuation below 55,000,000. With
\(S=m(T/m+b)\), the coefficient of \(b\) therefore
has at most that valuation or the equation is
impossible. After the visible bits the union over
all \(d\) and probes costs at most
\(2^{67+70+200000+55000000-110730937}=2^{-55530800}\).

For larger \(k\), hold the entire stride fixed.
The largest raw label \(kN_*+tS/\delta\) is positive
and below \((2^{67}+1)c S\). Indeed the first
ordinary term loses less than \(cS\), and each
further raw period loses \(cS\). Hence the admissible
starts lie in an interval of length at most
\(2^{68}cS/(km)\) in the \(u\) coordinate.
Use \(c\le d\le k\) and, more sharply,
\(c\le d<2^{70}\). The budget for this union can
avoid counting \(d\) twice by first fixing \(S\),
which determines \(d\) for each probe. With
\(X/(mJ)<2^{2177248}\) the probability is at most
\(2^{-52822544}+2^{-170799863}\), using one extra
bit of slack and a conservative rounding allowance.
Thus the residual coefficient of \(N_*\) is one
except on the claimed small event. This leaves open
shorter **translated** intervals and choices that
use the actual draws. The [full-input calculation](quadratic_line_radius_strip_singular_homogeneous_alias.md)
treats one such choice.

## Measured controls

The [replay](quadratic_line_radius_strip_singular_homogeneous.py)
used \(m=15D,\ q=7001,\ X=256mq^2\) for the planted
rows. Take the first allowed stride above \(2X\)
with \(S=q\bmod q^2\) and first eligible start above
\(X\) in each forced residue, stepping by \(mq^2\)
until the cofactor is prime above 289 for singleton
inputs. Use \(z=2\) for zero. At levels zero, one
and \(H\) use multiplier lists \((1,25,73)\),
\((1,97,289)\) and \((1)\), respectively. Test shifts
\(t/\delta=-1,0,1,-5k\) and also \(1/2,1/4\)
when available. Compare all supports and their
restrictions to the first half.

| Heights | Probes | Terms | Direct boundary and aligned checks | Singleton transfers |
| --- | ---: | ---: | ---: | ---: |
| 3, 4 | 480 | 131,908 | 950 | 140 |
| 5, 6 | 480 | 131,846 | 950 | 140 |

All agreed. Each pair of heights had 84 empty
queries. With \(q=11,\ i=0,\ k=73,\ t=0\) the
nonsquare dilation gives an unintended mark at 17,
away from alignment 292. The large-prime condition
matters.

| Strides before doubling | Rows | Raw terms checked | Corrections | Longest scans changed on omission |
| --- | ---: | ---: | ---: | ---: |
| 120, 168, 600, 840 | 2,112 | 1,674,842 | 3,645 | 99 |
| 1176, 3000 | 4,368 | 1,147,755 | 1,632 | 100 |

Integer shifts reuse the longest scan. The second
group had 45 scans without an ordinary phase.
All 45 small wheel witnesses worked. The 1,404
stride congruences gave 23,952 solutions in total.
Choosing the shift using the stride gave
\(D=512,\ S=560640,\ k=73,\ t=9,\ r=72\),
and a prime reduced label 23,167 congruent to
\(-1\bmod128\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_homogeneous.py
~~~

One low-priority M4 run used 2.60 CPU seconds,
2.65 wall seconds and 34,373,632 bytes peak RSS.
All labels were miniature. No production evaluator
or prime discovery speedup was measured.

