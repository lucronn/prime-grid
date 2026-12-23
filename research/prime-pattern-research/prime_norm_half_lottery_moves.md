# Moving every address bit to the top

## Protocol · 2026-12-20

Start with the [22 missing bits](prime_norm_half_lottery_cut.md).
Check whether an odd dilation and a top block can
retain the TF25 wheel on a full row. Also check
the expected supply if a single unsieved dyadic
row keeps the same \(2^{23}\) address capacity.

For a constructive control take \(w=2^{22}\)
consecutive heights \(e+jg\) at \(g=2^{H-31}\),
\(H=332192840\). Use four unary rectangles with
the first degree cut into quarters. Give all
\(2^{20}\) possible upper spills distinct inert
primes in \((2^{24},2^{26})\) at exact valuation
one by including their squares in the anchor step.
Use the trace-four proof. Compare the dyadic
exponent, common product, cofactor and proof
costs with the translated pairs. Predict that
all 22 address bits can be recovered in the
unary phases with a single all-ones Hasse order
per rectangle and field moment.

* Use independent starts of the same row, charging
  all input entropy. With prime count \(Z\), use
  the fixed-gap additive large sieve averaged over
  actual differences. Compare the Cauchy bound
  for \(Z>0\) with integer quadratics touching
  adjacent counts through eight. For ordinary
  extras \(F\) price overflow \(Z+F>t\) by the
  prime pair and extra first moments together.
  Screen every decoded proposal through \(2^{16}\).
  Charge unremoved extras and adverse first stops,
  one proof and independent replay. Test \(t=4\)
  through 32, up to 128 rows. Compare 48, 64
  and 80 starts at capacities 12, 14, 16 and 24.
  Find the least number of separately priced
  moment and rectangle terms crossing .50. Keep
  the remaining acquisition price explicit.
* Check the gap factor average up to width 128
  by direct enumeration and divisor grouping.
  Test the quadratic and overload inequalities
  on all counts through 64 and prove their tails.
  On eight-slot rows with \(g=4096,8192,16384\),
  take the first four origins \(e=1\bmod4\)
  with inert 11 and 17 at valuation one in
  heights 8 and 9 respectively. Include the first
  sixteen unrestricted origins at each gap. Test
  all four normalized strips and odd field powers
  1, 3 and 5 on the binary field of order sixteen
  against positive norms and FLINT labels. Require
  errors from unguarded spills and a missing strip.
  Include a synthetic physical-degree decoder
  check at the chosen capacity. No physical prime
  search, extensive sieving or training.

For any small stride with fewer than four protected
origins use all of them. At equal term count choose
the larger probability lower bound. Charge .001
seconds for each rectangle, moment and raw-slot
combination as the expensive sensitivity case,
and one second for every possible recovered position
including the screen. Treat the remaining time
as a requirement on the unknown evaluator.

### Follow-up after the first moment calculation

At \(G=g/4,\ Q=2^k\) test whether **every**
high Hasse block of length \(Q\) is nonempty
in each unary factor, even after arbitrary cyclic
shifts of the two factors. Try injectivity on
the low keys and the positive-parameter mesh on
full turns. On the reduced \(w=8,\ G=65536,\ Q=4096\)
use all four strips at shifts \(0,1,Q-1,Q,Q+1,
G/2-1,G-1\) and check actual transformed blocks
with field weights. For a negative control
include two different high degrees with the
same low key and show that a covered high block
can then become empty. Keep this test separate
from entrywise complementary intersections.

## All addresses in the dyadic lifts

Every five consecutive labels \(24(e+jg)+7\), for
dyadic \(g\), hit zero once modulo five. An odd
dilation and translation of a full dyadic coset
only permute the lifts of one residue, when written
in the original real interval of one full cycle.
This rules out retaining TF25 on **all** those lifts.
Removing positions or changing the real interval
would change the argument. With the replacement
progression below even \(2^{23}\) slots have mean
less than .118 primes by the single-position upper
bound. Use several independent starts.

Write \(k=166096420,\ H=2k,\ X=2^H\), and set
\[
 w=2^{22},\quad B=w/4,\quad g=2^{H-31},\quad
 S=24g,\quad G=g/4=2^{332192807}.
\]
For each \(w\le j<w+B\) assign a distinct prime
\(p_j=2\bmod3\) in \((2^{24},2^{26})\), in increasing
order. The [two-endpoint estimate](quadratic_line_radius_strip_grh.md)
at modulus three under Dirichlet GRH gives more than
\[
 \frac{2^{26}-2^{24}}{2\cdot26\cdot.69315}
 - .69315(26\cdot2^{13}+24\cdot2^{12})
 >1{,}180{,}627>B
\]
choices. The list and its primality checks must be
obtained before the production draws.
Put
\[
 W=3\prod_j p_j^2,\quad
 \ell=\min\{r\ge\operatorname{bits}(W)+457:r\text{ odd}\},
 \quad d=k-\ell,\quad D=2^d,\quad
 m=2DW,\quad K=2^{k+400}.
\]
Then \(\operatorname{bits}(W)\le52B+2\),
\(\ell\le54{,}526{,}413\), \(3d-H-30\ge2{,}517{,}151\)
and \(mK/X<2^{-56}\). For the anchor
\[
 A_0=m\lceil X/(2^{27}m)\rceil+Dc_0-1,\quad
 A=A_0+ma,\quad N_j=A+jS
\]
choose \(0<c_0<2W\) odd by CRT so that
\(A_0=1\bmod3\) and \(A_0=p_j-jS\bmod p_j^2\)
at each guard. Draw \(0\le a<K\) uniformly and
independently per row. Now
\[
 X/2^{27}<A<X(2^{-27}+2^{-54})<S,\qquad
 N_j<X/2\quad(0\le j<w+B).
\]
All labels have at least 100 million digits and
are 31 modulo 96. Thus \(e=(A-7)/24\) satisfies
\(0\le e<g,\ e=1\bmod4\). The core labels are
distinct in a row and units modulo \(m\), since
each \(p_j>w+B\) and \(p_j\nmid S\).
Independent rows may coincide. At a guard, exact
valuation one at \(p_j\) precludes every solution
of \(4x^2+3y^2=N_j\), by anisotropy modulo \(p_j\).
This works with incomplete clipping as well.

Use the [trace-four certificate](prime_cube_certificate.md)
and its separately implemented signed replay.
The trace-four argument applies to the whole
progression independently of the residue at five.
Here \(c=(N_j+1)/D\) is odd, since \(2D\mid S\).
At each fixed position \(c\) advances by \(2W\)
with \(a\), giving uniform odd residues modulo
\(D\). Require distance from \(D\mathbb Z\) at
least \(2^{H-2d}\) before proving. The probability
of any distance rejection among at most \(128w\)
slots is at most \(2^{H-3d+30}<2^{-60}\).

### Four common products per odd moment

Use the [normalized unary degrees](prime_norm_half_lottery_cut.md)
\[
 a_u=u(3u-1)/2,\quad b_t=8t^2+3t,\qquad u,t\in\mathbb Z,
 \qquad E=(e-1)/4\in[0,G).
\]
For strip \(s=0,1,2,3\) take the ranges
\[
 sBG\le a_u<(s+1)BG,\qquad 0\le b_t<(w-sB)G .
\]
Every pair of sum \(E+jG,\ 0\le j<w\), occurs
exactly once. Each extra sum in this residue
class lies below \((w+B)G\), so the guard excludes
it. Let \(\beta\) generate the multiplicative
group of \(\mathbb F_{2^{23}}\), \(P=2^{23}-1\).
For \(r=1,3,\ldots,2t_*-1\) put
\(\xi=\beta^{rG^{-1}\bmod P}\). In the ring
with \(y=1+z,\ z^G=0\) use
\[
 \boxed{\displaystyle
 \xi^{-E}[z^{G-1}]\,y^{G-1-E}\sum_{s=0}^3
 \left(\sum_{a_u\text{ in }s}\xi^{a_u}y^{a_u}\right)
 \left(\sum_{b_t\text{ in }s}\xi^{b_t}y^{b_t}\right).}
\]
The all-ones coefficient of \(y^n\) is one
precisely for \(n=G-1\bmod G\) by Lucas's theorem.
Since \(\xi^G=\beta^r\), the result is
\(\sum_{j<w} f_j\beta^{rj}\), where \(f_j\) is
the ordinary positive norm parity at \(N_j\).
All 22 address bits have moved above the extracted
coefficient. Its order is \(2^{332192807}-1\).
Every row shares the same four products at each
moment, with only the shift and scalar depending
on its origin. The comparison order for the
translated pairs was
\(2^{332192808}-1-(2^{22}-1)2^{d_{\rm old}-4}\).

Squaring supplies the even powers among the first
\(2t_*\) moments. The [locator decoder](theta_decode.py)
recovers a support of at most \(t_*\) marks exactly.
Indeed two such supports with equal moments give
a Vandermonde system on at most \(2t_*\) distinct
nonzero elements in their symmetric difference,
with invertible diagonal factor from starting at
power one. Verify the moments, distinct roots and
address range. Discard invalid decodes. A larger
support may imitate a valid short one and is fully
charged below. Screen each recovered label through
\(2^{16}\), take the first survivor and stop after
one proof attempt, even on failure.

## A bound for a fixed dyadic gap

Assume Dirichlet GRH and zero prior exclusions.
Write \(Z\) for primes in the row and \(F\) for
ordinary marks on composites. Set
\[
 \rho=m/\varphi(m)=3\prod_j p_j/(p_j-1)\in[3,3.2],
 \qquad \alpha=w(1/(H\cdot.69315)-2^{-371}).
\]
The upper endpoint uses \(3\exp(B/(2^{24}-1))<3.2\).
At each core index the [single-position calculation](prime_norm_prefix.md)
applies to the interval
\((L,L+mK]\) with \(L=A_0+jS-1\) and class
\(A_0+jS\bmod m\). Its two endpoint errors divided
by \(K\) sum to less than \(2^{-371}\).
Therefore \(EZ\ge\rho\alpha\), each prime
probability is at most
\(\rho/((H-27)\cdot.69314)+2^{-371}\) and each
position has more than \(2^{k+373}\) prime anchors
since its lower probability exceeds \(2^{-27}\).

For any pair at gap \(h>0\) in the row take
\(Q=2^{83048000}\). Then \(Q^2/K=2^{-820}\).
At primes outside \(m\) up to \(Q\) the two
affine forms in \(a\) forbid two classes, or
one if the prime divides \(h\), because \(S\)
has no prime factors beyond two and three.
Both labels exceed \(Q\). The [additive large
sieve calculation](prime_norm_prefix_message.md)
gives
\[
 \Pr(N_i,N_{i+h}\text{ prime})
 \le \frac{2(1+2^{-820})\rho^2 C(h)}{\log^2 Q},
 \qquad C(h)=\prod_{p\mid h,\ p\ge5}(1+1/(p-1)).
\]
In its harmonic lower bound start with
\(\sum_{ab\le Q}1/(ab)\ge\tfrac12\log^2 Q\).
Restricting to \((a,m)=(b,mh)=1\) costs at
most \(\rho^2 C(h)\) by removing disallowed
prime powers. Grouping by the radical of \(ab\)
then gives local sums \(1/(p-1)\) at gap primes
and at most \(2/(p-2)\) elsewhere.

Expand \(C(h)\) over squarefree divisors \(r\).
In the ordered gap average each term has weight
at most \(1/r\), since
\[
 2\sum_{r\mid h,\ 0<h<w}(w-h)
 =2wn-rn(n+1)\le w(w-1)/r,\quad n=\lfloor(w-1)/r\rfloor .
\]
Thus the mean is at most
\(C_*=\prod_{p\ge5}(1+1/(p(p-1)))<1.11159703\).
The replay multiplies through 1000 and bounds
the tail by \(1000/999\) using
\(\sum_{n>1000}1/(n(n-1))=1/1000\).
With that outward-rounded product put
\[
 b_2=\frac{2w(w-1)(1+2^{-820})C_*}
 {(83048000\cdot.69314)^2}.
\]
Then \(E[Z(Z-1)]\le \rho^2 b_2\).
The lower mean exceeds .0546466651 and the
ordered pair upper is below .120863943.

Cauchy gives \(\Pr(Z>0)\ge\alpha^2/(\alpha/3+b_2)\),
above .01856262. For each positive integer \(r\)
one also has
\[
 \mathbf1_{Z>0}\ge\frac{2rZ-Z(Z-1)}{r(r+1)} .
\]
For \(Z\ge1\) the slack has numerator
\((Z-r)(Z-r-1)\). Minimize the expectation
bound over the two endpoints of \(\rho\), by
concavity. The best of \(1\le r\le8\) is
\(r=2\), giving \(h_0>.01871586045\).

### Composite marks, overload and stopping

An [extra mark](quadratic_line_radius_strip_riesel.md)
requires \(pf^2\) with \(p\) prime, \(f>1\) and
\((f,m)=1\). For \(f\le2^{128}\), divide the
interval endpoints by \(f^2\), and multiply
the reduced class by \(f^{-2}\bmod m\).
The smallest log is at least \((H-283)\log 2\)
and the summed endpoint error in probability
is below \(2^{-371}\sum_{f\le2^{128}}1/f\).
For \(2^{128}<f<2^k\) count at most \(K/f^2+1\)
anchors each. The combined tail and endpoint
error is below \(2^{-126}\) per slot. With
\(v=3.2/((H-283)\cdot.69314)\) this yields
\[
 EF\le w\big(v((22/7)^2/9-1)+2^{-126}\big)<.005683671,
\]
using \(\sum_{(f,6)=1} f^{-2}=\pi^2/9\).
After screening, any surviving extra requires
\(f>2^{16}\), hence its row probability is at
most \(w(v/2^{16}+2^{-126})<8.895\cdot10^{-7}\).

If \(Z+F>t_*\), for \(1\le r\le t_*\) we have
\[
 Z(Z-1)+2rF\ge r(2t_*+1-r).
\]
Up to \(Z=t_*+1\) substitute \(F\ge t_*+1-Z\)
and use \((Z-r)(Z-r-1)\ge0\). Beyond that point
the prime term alone increases. Divide expected
cost by this threshold and add the surviving
extra probability to give a row debit \(\delta\).
At \(t_*=6\) the minimum uses \(r=5\), with
\(\delta<.004443406\).

Outside those bad events a row succeeds on
\(Z>0\) and otherwise continues. Coupling to
this ideal rule costs at most \(\delta\) even
if an erroneous stop prevents a later success.
For independent future rows with success lower
bound \(x\), the new lower bound is
\(h_0-\delta+(1-h_0)x\). Start from zero,
round down after each step to 20 decimal
places, and finally deduct \(.002002+2^{-60}\)
for execution and distance. Among capacities
4 through 32 and up to 128 starts, the fewest
row moments crossing .50 are **342**, using
**57 starts of capacity six**, with conditional
floor **.5008127071**. These choices optimize
proved inequalities on the stated grid. No
sampled labels enter their selection.

| Capacity | 48 starts | 64 starts | 80 starts |
|---:|---:|---:|---:|
| 12 | .54481494 | .64142547 | .71283249 |
| 14 | .55486189 | .65324749 | .72596651 |
| 16 | .56181520 | .66142930 | .73505633 |
| 24 | .57598525 | .67810289 | .75358034 |

## High blocks after arbitrary shifts

Put \(U=2^k\), so \(wG=U^2/2^{11}\).
Within either unary list all low keys modulo
\(U\) are distinct. Indeed \(|u|<U/32\)
and \(|t|<U/100\) from the degree bounds.
Equality of two first keys would give
\(2U\mid(u-v)(3(u+v)-1)\). Exactly one
factor is even, and for different parameters
both factors have absolute value strictly
between zero and \(2U\). For the other list
\(b_t-b_v=(t-v)(8(t+v)+3)\) has odd second
factor. Neither reduction modulo \(G\) nor a
common monomial shift of a list changes
injectivity modulo \(U\).

On nonnegative parameters the successive gaps
\(3u+1,\ 16t+11\) are below \(U\) throughout
the range. Each strip domain has length at least
two complete turns of \(G\). Consequently every
shifted high interval of length \(U\) modulo
\(G\) has a full preimage interval in the domain
and contains a source term. Lucas factors the
Pascal transform into high and low transforms.
In output block \(\kappa\), a source in that
same high block survives the high transform
on its unique low key, with nonzero weight.
The low transform is invertible. This proves
that **all \(G/U=2^{166096387}\) high blocks**
are nonempty on both sides of each product
under any split of the shift. Pruning empty
complementary blocks alone therefore saves
nothing. The proof leaves entrywise intersections
and implicit evaluation open.

## Replay and calendar

Run [the replay](prime_norm_half_lottery_moves.py)
with the [single-thread command](prime_norm_half_mix.md).
All 127 direct and grouped gap sums agreed.
The count inequalities passed through 64.
On 60 toy panels with 480 core labels the
12 protected origins gave 39 correct field
comparisons including a repeated control.
Unguarded spills changed 54 of 141 comparisons.
Dropping the last strip changed nine protected
comparisons. A synthetic degree-23 field decode
recovered six positions including both endpoints.
All 896 transformed blocks in 56 shifted panels
were occupied. The repeated-low-key control
cancelled the entire first block. Two timed
low-priority runs, the initial replay and the
added block test alone, used **1.37 M4 CPU seconds**,
1.53 summed wall seconds and 53,510,144 bytes
peak RSS. These tests check identities. An
independent physical reader and its timing
remain open.

The 57 independent inputs occupy 1,183,439,871
bytes at 20,762,103 bytes per word. Allow 8–40
seconds per word, 10,800 seconds setup, 75
reserve days and one second for each of 342
possible recoveries including its small-prime
screen. Each [trace-four path](prime_cube_certificate.md)
uses at most \(3k+\ell-4=552{,}815{,}669\)
squares at .0066899224 T4 seconds and
\(5k+3\ell-4=994{,}061{,}335\) linear actions
at 0–.001 seconds. Include both paths. With
.001 seconds per visit the residual annual
allowances are as follows.

| Visit unit | Visits | Remaining seconds |
|---|---:|---:|
| Raw label | 239,075,328 | 15,418,792–17,408,738 |
| Moment and label | 1,434,451,968 | 14,223,415–16,213,362 |
| Rectangle, moment and label | 5,737,807,872 | **9,920,059–11,910,006** |

The remaining time must cover the guard-prime
list, CRT, dense starts, acquisition, traffic,
decoding, retries and any overruns. The products
are shared mathematically, with no measured
technology for obtaining the shifted coefficients
at this price. The [direct projection](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4
thread and one T4 at pilot prices. No target-size
prime test, GPU or cloud run was made.
