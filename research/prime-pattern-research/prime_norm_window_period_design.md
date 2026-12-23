# One real level per start

## Protocol · 2026-12-20

Change the 56-quartet draw. Put all its ranks on one
level per independent start. Try to keep 23 sequential
binary replies and one primary, and remove the two
extra terminal periods. Compare with the original plan
and its two-primary version on the same wheel. Test
dyadic periods \(X/2^b\) at \(b=18,26,27,28\).
Keep all ranks and all candidate draws independent of
any primality labels or search history. The comparison
concerns different draws and a price per period, not
enrichment of one fixed holdout.

Try the following deterministic guard cover. Write
\(T=\lfloor 2^b/72\rfloor\). At inert primes through
\(T+1\) cover the class \(h=1\bmod p\) among the
nonzero lifts from \(-T\) through \(T+1\). At larger
inert primes through the wheel assign remaining lifts
individually. Use either one power and the appropriate
unary coordinate deletion, or two powers for individual
assignments in the unfiltered control at \(b=18\).
First count the remaining lifts against available primes.
Where supply allows, test prime class 7 against the last
32 unmatched lifts, reserving class 5 for either sign.
Count every assignment in the modulus cost. Reject an
uncovered level or any change to the exact live count.
Check complete small local norm tables, cyclic products
against clipped integer sums, and wrong-filter, no-filter
and sign controls. Compare halving a rank set by centered
coefficient selection against explicit integer masks.

For the conditional calendar use the first-prime Selberg
bound and the original deterministic proof and replay.
Check the minimum count of starts for dyadic rank lengths
from \(2^{13}\) through \(2^{18}\) and at most 23 replies.
Use rational bounds on probability, include wheel
conditioning, digit and proof guards, and test one fewer
start. Require .50 after all debits. Report the price
remaining per reply and per former period unit. Charge
construction of the guarded lists and scalar acquisition
to that budget and reject any claim of a one-year
method without an implementable reader. Use one
low-priority local thread and no production draws.

### After the first cover census

The one-power version passed at 27 and ran out of
large primes at 28. Try the same cover through 27
without deleting any unary terms. At each small prime
require \(N_0=-72P_b\bmod p^2\), leaving every
\(h=1\bmod p^2\) for later guards. Charge both powers
at every prime. When the free length at fixed low wheel
word falls below the GRH threshold, count prime and
false labels before conditioning on that word. Require
the unconditioned exponent above \(r+5{,}000{,}000\)
and retain the full debit for the short wheel density.
Check both methods on small products with actual
surviving aliases when a guard is missing.

### After the squared census

For the 28-bit fold try adding only those inert primes
above \(2^{25}\) actually needed for one-power guards,
bounded by \(2^{26}\). Keep the original unrestricted
wheel primes. Charge the new guards in both the CRT
width and the prime-density upper bound, using Bernoulli's
inequality for the added totient product. Test a doubled
setup charge per start as a sensitivity. Check that the
next fold fails the same single-assignment supply test
before doing any Legendre matching there. This uses
a short integer sieve and no production candidate tests.

### Paired lift protocol after the 28-bit run

The parent proposed filtering both axes by projection
of the entire live conic modulo each inert guard.
Check directly that the sums zero and twice the live
norm disappear for either sign of a class-5 assignment,
and for the sign giving nonsquare norm at class 7.
Use full local tables including the forbidden class-7
case, then clipped products and wrong-side controls.
At \(b=29,30,31,32\) use all inert primes through
\(2^{17}\) to delete \(h=1,-1\bmod p\). Assign the
uncovered absolute lifts in decreasing order, one per
larger guard, avoiding multiples of that guard. Reuse
the wheel, extended guard cap, probability and doubled
setup sensitivity above. Reject infeasible covers or
calendars using the same criteria.

### Large-guard sharing after the paired census

The fixed paired cutoff passed at 29 and 30. At 31
there are 2,697,372 uncovered absolute lifts for
1,973,200 larger guards. Revisit these guards in
increasing order, clearing the full pair of classes
of each chosen lift. First use the smallest available
lift. Then test up to 16 successive available choices
for a second live lift at distance \(p\) or with sum
\(p\), defaulting to the first. Compare against the
same primary and replay charges. Require every covered
lift to be nonzero modulo its guard. For memory use
count the failing 32-bit supply control only in blocks.

### Consistent rate after independent review

The independent reviewer observed that the pair term
and first moment share the same nominal prime rate.
Test monotonicity over the full wheel interval for
the first-16 cover. Use the first 702,999 added
inert primes and lower-bound their reciprocal sum by
adding terms rounded down to \(2^{-50}\). Require
the sum above .015 before testing 231 and 232 starts.
Preserve the original larger-count design for margin.

## Result

The single-level version can use **23 replies of period
\(X/2^{31}\)**, one deterministic primary and an
independent replay. A consistent-rate refinement gives
.500112194338 on 232 independent starts and
.507762483974 on 239. The period is
8,192 times shorter than the previous base \(P=X/2^{18}\).
With the original wheel and ordinary unfiltered unaries,
23 replies of period \(P/512\) also suffice. These are
changes of distribution. The [previous tree](prime_norm_window_address_cost.md)
used 21 copies of \(P\), one \(2P\) and one \(4P\)
for one primary. Its two-primary alternative used 21
copies of \(P\) and one \(2P\).

The shortest exhibited period still has
\(2^{332192777}\) positions. A shorter cycle alone
gives no measured reduction in discovery time.

### A single target band

Keep \(r=166096404,\ X=2^{2r},\ a=110730965,\ D=2^a\),
\(A=D/4,\ H=2r+1\) and let \(W\) contain every
prime from 5 through \(2^{25}\). Define
\[
 P_b=X/2^b,\quad T=\lfloor2^b/72\rfloor,\qquad
 g=2r-a-b-3.
\]
Let \(W'\) be \(W\) with any extra guard primes
adjoined once, \(J\mid W'\) the product of all
assigned guards, and \(e=1\) with coordinate deletions
or \(e=2\) without them. Put \(M=W'J^{e-1}\). Draw
\(0\le u<2^g\) as specified below, and use
\[
 N_0=X+1+D(3+18u),\quad t_0=(N_0-17)/72,\quad
 t_i=t_0+iAM,\quad N_i=72t_i+17,\quad 0\le i<n .
\]
All schedules here have \(M<2^{73000000}\),
\(n\le2^{18}\). Thus \(N_i=17\bmod72\) lies
between \(X\) and \(2X\) and has at least 100 million
digits. The same bounds hold one sampling step past
the last term in the counting arguments. The variable
displacement in \(t_i/P_b\) is less than
\(1/32+2^{-80}\). The fractional part of \(2^b/72\)
is between \(1/9\) and \(8/9\), so
\(T<t_i/P_b<T+1\). All ranks are distinct within
a start. Repeats across independent draws are allowed.

Use the [norm parity identity](prime_norm_window_strips.md)
with \(F=f(x)+b(v)=2x^2+x+9v^2-2v\). Clip each
unary separately to degrees in \([0,(T+1)P_b)\).
Every true site remains. A cyclic match has
\(F=t_i+hP_b,\ -T\le h\le T+1\). To protect \(h=0\),
give each nonzero \(h\) a guard among the primes
\(p=5,7\bmod8\). At such a prime
\[
               72F+17=9(4x+1)^2+8(9v-1)^2
\]
can vanish only if both coordinates vanish, since
\(-8\) is a nonsquare.

* **Single power.** Assign a nonzero residue \(s\bmod p\)
  and impose \(N_0=-72sP_b\bmod p\). This fixes the
  live norm \(m_p\) at every rank. If \(m_p\)
  is nonsquare, delete all \(9v-1=0\bmod p\).
  Otherwise, if \(8m_p\) is nonsquare, delete
  all \(4x+1=0\bmod p\). The live count is unchanged,
  and every lift \(h=s\bmod p\) disappears. At
  \(p=5\bmod8\), 8 is nonsquare and one side always
  works. At \(p=7\bmod8\), 8 and 2 are squares and
  \(-1\) is nonsquare, so require \(s\) square.
  This adapts the [horizontal guard](prime_norm_half_lottery_common_guard.md)
  to a prescribed dyadic period and either axis.
* **Two powers.** A single assignment can impose
  \(N_0=-72hP_b+p\bmod p^2\). The lift has valuation
  exactly one, impossible for a site. To share a
  guard instead impose \(N_0=-72P_b\bmod p^2\),
  killing \(h=1\bmod p\) except for
  \(h=1\bmod p^2\). No unary deletions are needed.

In both cases take \(u=c+J^e y\), with
\(0\le c<J^e\) determined by the guard congruences.
The slope \(18D\) is a unit there, and \(J^e\mid M\).
For each small guard \(p\le T+1\) use the shared
class \(s=1\), including its exceptions for the
two-power plan. List unmatched lifts in increasing
order. Visit larger inert primes in increasing order,
taking the last unmatched lift. For the one-power
case at class 7 scan backwards at most 32 entries
for the first square, skipping the prime if none
qualify. Swap the chosen entry with the last and pop.
All such primes exceed the absolute lift size.
The unfiltered \(b=18\) control instead uses just
one large prime per nonzero lift.

Write \(j=\sum_{p\mid J}\operatorname{bits}(p)\).
The [replay](prime_norm_window_period_design.py)
checks each assignment and the remaining count.

| \(b\) | \(e\) | Small | Large | \(j\) | Extra above \(2^{25}\) |
|---:|---:|---:|---:|---:|---:|
| 18 | 2 | 0 | 7,281 | 119,664 | 0 |
| 18 | 1 | 258 | 2,196 | 35,379 | 0 |
| 26 | 2 | 36,832 | 470,197 | 11,572,979 | 0 |
| 26 | 1 | 36,832 | 422,030 | 10,416,971 | 0 |
| 27 | 2 | 69,869 | 914,287 | 23,469,125 | 0 |
| 27 | 1 | 69,869 | 822,064 | 21,163,550 | 0 |
| 28 | 1 | 132,628 | 1,603,547 | 42,973,831 | 704,231 |

At \(b=28\) only 899,316 large primes are available on
the original wheel. Allowing inert primes through
\(2^{26}\) supplies 1,846,700. At \(b=29\) this
particular rule leaves 3,131,525 lifts and only
1,726,487 large primes. The count tests the stated
cover, leaving other assignments open.

### Two projections protect opposite turns

For the improved one-power version write \(S\) for
the squares modulo \(p\), including zero, and
\(R=8S\). For the two coordinates let
\(x'=9(4x+1)^2\), \(y'=8(9v-1)^2\).
At assigned live norm \(m=-72sP_b\bmod p\), keep
only
\[
         x'\in S\cap(m-R),\qquad y'\in R\cap(m-S).
\]
Every representation of \(m\) passes. A sum zero
forces \(x'=y'=0\) by inertness, requiring
\(m\in S\cap R\). A sum \(2m\) forces
\((m-y')+(m-x')=0\), with the two summands
in \(S\) and \(R\). Hence \(x'=y'=m\), again
requiring \(m\in S\cap R\). For class 5 only zero
is common and \(m\ne0\). For class 7 select the
sign of \(s\) that is square, making \(m\)
nonsquare. Exactly one sign qualifies since
\(-1\) is nonsquare. Thus **both** classes
\(h=\pm s\bmod p\) disappear while the target
count stays exact. For class 7 with square \(m\),
both unwanted sums really do survive the local
projections, at pairs \((0,0)\) and \((m,m)\).

Now track absolute lift sizes 1 through \(T+1\)
and first use \(s=1\) at all 6,128 inert primes
through \(2^{17}\). One large prime per remaining
size gives the following census. A skipped prime
would be needed if it divided the next lift, but
none arose in the two passing rows.

| \(b\) | Sizes left | Total guards used | \(j\) | \(E\) |
|---:|---:|---:|---:|---:|
| 29 | 650,082 | 656,210 | 15,270,475 | 0 |
| 30 | 1,329,858 | 1,335,986 | 32,568,917 | 304,042 |
| 31 | 2,697,372 | exceeds 1,973,200 available large primes | | |
| 32 | 5,440,206 | exceeds 1,973,200 available large primes | | |

For \(b=31\), at the next prime \(p\) take the
smallest remaining size \(h\) and clear **all**
sizes congruent to \(\pm h\bmod p\). Skip the prime
if \(p\mid h\). This already covers every size with
1,936,819 guards, \(j=48190575,\ E=904875\).
For the chosen version first take the smallest of
the first 16 remaining sizes for which
\(|p-h|\) or \(p+h\) also remains. Fall back to
the smallest size when none qualify. Apply the same
skip rule and clear both full classes. This uses
**1,734,943** guards, \(j=42941799,\ E=702999\).
The assignments and both filtered unaries are fixed
before drawing any candidates.

### Reading the bits

Write \(L,V\) for the two clipped, optionally
filtered, unary polynomials. A constant coefficient
of \(L(q)V(q)\sum_i q^{-t_i}\) in the binary ring
\(q^{P_b}=1\) gives the requested parity on any
rank mask. The two unaries are common to every start.
For a dyadic block \(j_0\le i<j_0+m\), \(m\mid j_0\),
use \(U=M^{-1}\bmod P_b,\ q=1+z,\ z^{P_b}=0\).
One [centered coefficient](prime_norm_window_zero.md)
suffices per block:
\[
 [z^{P_b-1-A(m-1)}]\,
 q^{-1+Ut_0+Aj_0} L(q^{-U})V(q^{-U}).
\]
Indeed Lucas selects exactly those sites where
\(U(F-t_0)-Aj_0\bmod P_b\) is a submask of
\(A(m-1)\), the \(m\) required ranks modulo the
period. The guards give the exact integer counts.
Sum the shifted products across starts for any
all-start question. No higher-period correction is
needed at the last two bits.

### Drawing and bounding the population

Put \(C=W'/J,\ w=g-ej-1,\ L_0=w+1-\operatorname{bits}(C)\)
and \(Y=C2^{L_0}\). Then \(2^w\le Y<2^{w+1}\)
and \(u=c+J^e y<2^g\) for \(0\le y<Y\).
Every \(p\mid C\) forbids exactly one residue of
\(y\) common to all ranks. As in the
[mixed-radix draw](prime_norm_window_translates.md),
map \(\operatorname{bits}(C)+86\) fair bits uniformly
to a passing \(y_0<C\), rejecting the last incomplete
multiple of \(\varphi(C)\). Append \(L_0\) fair bits
as \(y=y_0+Cv_0\). The seed cap is \(w+1+86\) bits
per start before byte padding. The passing probability
before conditioning is \(P_C=\varphi(C)/C>1/16\).
The [wheel bound](quadratic_line_radius_strip_grh.md)
\(W<2^{49000000}\) gives
\[
 L_0\ge w+1-49000000+j-\#\{p:p\mid J\}-25E>a,
\]
where \(E\) counts extra guard primes, each 26 bits.
All plans have \(w>r+5000000\), although \(L_0\)
can be below \(r\).

For each position count over **all** \(0\le y<Y\)
before imposing the wheel. A prime necessarily
passes. Its progression has reduced modulus
\(m_0=18DJ^e\). Under Dirichlet GRH the
[two-endpoint error](quadratic_line_radius_strip_grh.md)
is at most \(2^{r+32}\). Explicitly, with \(B_i\)
the first label of the slot and \(\mathcal P_i\)
its number of prime starts, the exact count and
conditional bound are
\[
 \begin{aligned}
 \mathcal P_i
 &=\pi(B_i+m_0Y-1;m_0,B_i)-\pi(B_i-1;m_0,B_i),\\
 \left|\mathcal P_i-
 \frac{\operatorname{Li}(B_i+m_0Y-1)-\operatorname{Li}(B_i-1)}
      {\varphi(m_0)}\right| &\le 2^{r+32}.
 \end{aligned}
\]
The prime arguments here specify a counting function,
without evaluating it at physical size. Divide by
\(YP_C\). The main factor is
\[
 \frac{m_0}{\varphi(m_0)P_C}=3B',\qquad
 B'=W'/\varphi(W').
\]
Thus the nominal rate \(\pi_*=3B'/(H\log 2)\)
lies between \(p_0=.000000134040796\) and
\(p_+=.000000134040802/(1-E/2^{25})\), by the
[original wheel product](prime_norm_split.md)
and Bernoulli's inequality. For the first calendar
use \(p_-=.000000134040800\) as a reference rate.
Since \(p_0>(1-3\cdot10^{-8})p_-\) and the endpoint
error is below \(2^{-200}\) relative, the true rate
exceeds \((1-10^{-6})p_-\). Each slot has more than
\(2^{w-27}\) possible prime starts. These are
conditional count bounds and involve no independent
prime assumption inside a start.

A false odd mark requires \(N_i=p's^2\), \(p'\)
prime and \(s>2^{25}\) coprime to \(6W'\). For
\(s\le2^{60}\), count \(p'\) on the interval
divided by \(s^2\), in the reduced class of \(N_i\)
times \(s^{-2}\bmod m_0\). Use the same endpoint
error divided by \(s\). Division by \(YP_C\) and
summation of \(s^{-2}\) give at most
\(H/((2r-120)2^{25})\) times \(\pi_*\), plus
negligible endpoint errors. Larger \(s\) cost
at most \(16(2^{-60}+2^{r+1-w})\) absolutely by
counting one residue of \(y\bmod s^2\) up to
\(\sqrt{2X}\). The total is below \(2^{-23}p_+\).

For two distinct ranks the difference \(18DM(i-i')\)
has no prime factor outside \(6W'\). In the
[first-prime sieve](prime_norm_window_translates.md)
there are zero remaining forbidden wheel classes
when the first label is prime. Use
\[
       z=\lfloor(w-r)/2\rfloor-200,\qquad Z=2^z.
\]
The Selberg normalizer there is at least
\(\log Z/(3B')\), by the same radical sum.
Each expanded term uses a reduced residue for
the first prime modulo at most \(m_0 Z^2<2^r\).
The \(Z^2\) endpoints cost at most
\(2^{r+32+2z-w}\le 2^{-368}\) before conditioning.
Dividing by \(P_C\) and \(\pi_*^2\) costs less
than \(2^{50}\). The pair probability is therefore
at most \(Kp_+^2\) with
\[
              K\ge H^2/(2rz)+2^{-200}.
\]
The replay rounds this bound up to eight decimals.
Here \(Z\) is a proof parameter, with no call
to a sieve of that size.

### Selection and proof

For \(n=2^l\), allow \(d=23-l\) questions about
starts. Partition the all-right path into groups
with capacities \(2^{d-1},2^{d-2},\ldots,1,1\),
balancing sizes subject to the caps. Ask each group
until an odd parity, then bisect to an odd start.
The final group has size one and needs no question.
Use the last \(l\) replies for sequential halving
of the ranks. An odd set always has an odd child.
For \(s_0\) independent starts and path sizes \(m\),
put \(\mu=np_+\), \(q=(1-10^{-6})np_--K\mu^2\).
The factorial moment bounds the probability of an
odd prime count below by \(q\). The net floor is
\[
 1-\prod_m\frac{1+(1-2q)^m}{2}
    -.002002-2^{-23}s_0\mu-2^{-60}-2^{-260}.
\]
Each factor includes its division by two. The
parity probability is at most the mean, below
one half, so the expression is monotone in the
individual odd probabilities. Each additional
start up to capacity increases the gross bound
by \(q(1-2q)^m\) times the failure factors for
the other groups. For the reported passing rows,
\(q>.001,\ q<.018,\ m\le 2^{d-1}\) and
\(q2^d<1.13\). Bounding every other failure
factor by \((1-2q)^{m'}\) gives an increment
above \(10^{-5}\), larger than the false debit.
Balancing minimizes the product by convexity of
\(\log(1+(1-2q)^m)\). This justifies binary search
for the first passing count in these schedules.

Use the [deterministic Euler guard](prime_norm_window_quartets.md)
on the selected label and independently replay in
base 6 after base 3. Skip if the residue of
\((N_i-1)/D\) modulo \(D\) is at most \(2^{H-2a}\).
The odd residue is uniform since \(L_0>a\) and
\(M\) is odd. The union over at most \(2^{23}\)
positions plus at most 1,024 seed failures is
bounded by \((2^{23}+1024)2^{-86}<2^{-60}\).

Above the final \(D/2\) the exponent quotient is
\(2^{2r-a-1}+1+9u+9Mi\). Put
\(j_*=\operatorname{bits}(J^e)\le ej,\ k=g-w\).
Before conditioning, the low \(w\)-bit word has
mass at most \(2/2^w\) per value by its odd slope.
The next \(j_*\) bits have mass bounded by
\[
 \frac{19}{Y}\left(\frac{2^w}{9J^e}+1\right)
   <\frac{20}{2^{j_*}}.
\]
Indeed the span is below \(18\cdot2^{w+j_*}\),
so each value occurs in at most 19 intervals.
Above these words the nonleading part occupies
at most five more bits since \(9Mi<2^w\).
Charge \(b+3\) high bits, including the leading
bit which balances the final isolated bit.
Hoeffding with excesses
\(\lfloor\sqrt{120w}\rfloor+1,\lfloor\sqrt{120k}\rfloor+1\)
costs at most \(2^{23}\cdot16\cdot22e^{-240}<2^{-260}\)
after wheel conditioning. Using \(k\) in the
second cap is conservative since \(j_*\le k\).

### Cost, controls and limits

The table chooses the largest passing dyadic
rank size tested per cover. The preceding count
is one fewer start. The final column is in seconds.

| \(b,e\) | Starts | Ranks | \(K\) | Net floor | Preceding | Left |
|---|---:|---:|---:|---:|---:|---:|
| 18,2 | 56 | 131,072 | 12.05219643 | .500026051856 | .495237374662 | 19,807,870.45 |
| 18,1 | 56 | 131,072 | 12.00777096 | .500331171560 | .495542702739 | 19,807,886.56 |
| 26,2 | 109 | 65,536 | 20.62089417 | .502363799314 | .499885853862 | 19,558,773.71 |
| 26,1 | 61 | 131,072 | 14.78119290 | .502926007596 | .498725304934 | 19,783,583.85 |
| 27,2 | 431 | 16,384 | 78.84237568 | .500583414177 | .499956111964 | 18,045,391.66 |
| 27,1 | 107 | 65,536 | 19.42565198 | .501297642699 | .498747318911 | 19,568,312.51 |
| 28,1 | 239 | 32,768 | 53.61764049 | .500356533642 | .499282858866 | 18,947,029.40 |
| 29,1 paired | 64 | 131,072 | 16.57048032 | .501804208089 | .497894003848 | 19,769,062.45 |
| 30,1 paired | 122 | 65,536 | 29.14472080 | .500543077700 | .498454705011 | 19,496,790.95 |
| 31,1 smallest | 457 | 16,384 | 92.60468152 | .500381755460 | .499808199589 | 17,922,763.16 |
| 31,1 first 16 | 239 | 32,768 | 53.47940999 | .500617276429 | .499543695548 | 18,947,029.46 |

The table charges the lower first moment and upper
pair rate separately. For the first-16 cover the
same \(\pi_*\) enters both. Every added guard exceeds
\(T+1\), so none is skipped. The first 702,999
inert primes above \(2^{25}\) give
\(\sum 1/p\ge17689013802279/2^{50}>.015\)
by rounding every term down. Thus \(\pi_*>1.015p_0\).
The lower odd probability
\((1-10^{-6})n\pi_*-K(n\pi_*)^2\) increases
throughout this interval since \(2Knp_+<.48\).
Use \(1.015p_0\) in both terms and retain \(p_+\)
in the false debit. This gives .498989204098 on
231 starts, **.500112194338** on 232, and
.507762483974 on 239. The smaller passing plan
uses 5,177,082,784 seed bytes and leaves
18,980,158.91 seconds. The independent reviewer
also obtained the 232-start result by analytic
reciprocal bounds. The added local prime census
and rate check took .20 wall and .18 CPU seconds,
with 20,250,624 bytes peak RSS in isolation.

At \(b=31\) with the first-16 rule,
\(w=178520009,\ L_0\ge153151891,\ z=6211602\).
Each slot offers over \(2^{178519982}\) prime starts
under Dirichlet GRH. The all-right group sizes are
\(111,64,32,16,8,4,2,1,1\), with up to eight
start decisions and 15 rank decisions.
The draw contains 7,831,552 positions and up to
5,333,287,868 input bytes. Charge 332,192,807
squares at .0066899224 seconds, 110,949,087 small
products at .002 primary and .003 replay, and
one handoff second each. This projects 2,444,243.27
T4 seconds for the primary plus one CPU second,
and 2,555,192.36 T4 seconds for replay. Deduct
75 reserve days, 4,700 seconds per start and
.0010003 seconds per position from 365.25 days.
Doubling the setup price leaves 17,823,729.46 seconds.
With the original setup allowance the budget
averages 823,783.89 seconds per reply, equivalent
to 6,748,437,624.10 seconds per old \(P\) in a model
linear in period. These allowances must cover
guard generation, CRT, any unary construction and
filtering, acquisition, transfers, decoding, records
and overruns. There is no fitted model or training
cost. The direct explicit lists remain infeasible:
even fixing one permitted residue of the left index
modulo \(J<2^{42941799}\) and restricting to
\(0\le x<2^{r-5}\) gives more than \(2^{123154599}\)
terms. Such a residue exists by CRT since a live conic
at an inert prime has \(p+1\) points, by the finite
field norm onto the nonzero residues. The direct-test
calendar therefore remains
[about 138,222 years](prime_norm_window_reciprocal.md)
for .50 on one T4 plus a concurrent M4 thread under
its own modeling assumptions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_period_design.py
~~~

The local replay took 10.61 seconds wall, 10.45 user,
.05 system and 131,432,448 bytes maximum RSS.
It checked 1,280 usable local assignments, rejected
480 incompatible class-7 assignments, and matched
3,442 exact integer counts and 2,880 centered masks.
Omitting filters admitted 104 actual aliases, swapping
axes changed 529 counts and reversing the coefficient
sign changed 2,271. The paired test passed at all
640 compatible live norms and found both aliases at
240 incompatible norms. Its 465 clipped counts
agreed, including 240 cases with a genuine opposite
lift. Dropping one projection changed 74 counts.
These arithmetic checks consume
no predictive holdouts. Independent reproduction
of the full cover and a measured scalar reader remain
open. The next test is to contract the unfiltered
\(b=27\) centered coefficient without emitting either
unary, then measure how its cost depends on period.
