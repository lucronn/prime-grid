# Cancelling the common projection before evaluating it

## Protocol · 2026-12-20

The [reflected endpoint](prime_norm_window_crossings.md)
is still expensive within a block. Change the start
law and recovery tree of the [16-bit signed schedule](prime_norm_window_bilateral.md).
Force every query, including the selection tag, to
use an even number of blocks. Require the full
cyclic projection at every dyadic modulus through
the shared depth to vanish identically on each
query. Check a wrong odd-cardinality read and the
first higher modulus. Price the remaining exact
coefficient separately.

* Use \(D=2^a,\ a=2r/3+29\), with \(r=166096404\).
  Keep the same physical width by drawing \(u\)
  below \(U=W2^{2r-a-5-1417}\). Share \(k=2r-2a-220\)
  low bits of \(u\). Generate independent wheel-clean
  high parts conditional on these bits. Require every
  block to retain exactly its marginal law. Recheck
  rank separation and repeated starts. Test a short
  CRT enumeration, a small projected rank sum and
  actual base-3 and base-6 Euler proofs on toy bands.
* On Dirichlet GRH use the [smoothed character bound](prime_norm_window_gap.md)
  and Parseval on the complete progression, then
  restrict to the low classes in this draw. Require
  the conditional prime mean within one part per
  million of its nominal value except on a set of
  shared words of mass below \(2^{-36}\). Recalculate
  the true-pair large sieve both on a fixed word and
  in the full marginal. Target coefficients 73 and
  18.05. Debit every ordinary false mark in the draw
  by its marginal probability, including square tails.
  Compare an independent finite character sum with
  the restricted progression variance in a toy case.
* Compare 242 blocks ending on a pair and two
  attempted proofs with 244 blocks ending on a
  quartet and one proof. Use a common 16-bit tag
  on the entire final group. On a quartet locate
  the block with two binary pair parities. Check
  the actual selection rule on exhaustive short
  counts, false tags, a repeated start and the
  all-right path. Verify the conditional singleton
  bound, derivative and chord over the pair charge.
  Require net .50 including proof and execution
  risk. Compare removal of one terminal group.
* Charge all input bits, the larger quotient and
  remainder, primary and replay operations, reserve,
  position and setup costs. Try a length comparison
  that avoids the large discriminant altogether,
  charging each excluded case to the success floor.
  Keep a complete deterministic proof for every
  accepted output. Test the guard on a deliberately
  small instance where it can discard a prime.
  Use offline exact counts and directed or conservative
  numerical margins on a low-priority M4 thread.
  No production labels, GPU, cloud or holdouts.

### Refinement before replay

The prime-researcher observed that the two terminal
pair parities can be read first. On a quartet
singleton, the first picks a pair and the second
locates a block inside it. Compare the weighted
word of just that pair to the original four-block
word. Check both on singleton and nonsingleton
cases. Compute an expected pair bound on the full
marginal in addition to the fixed-prefix bound.
Interpolate the concave success function between
zero and the maximum conditional pair loss.

### Negative control after the first replay

Both schedules cleared .50. Also test independent
starts with the wider marginal and only one selected
block. Compare 239 and 240 blocks. Construct a
prime-researcher auxiliary block with no represented
ranks by forcing exact inert divisibility modulo
squares of 5, 7, 13 and 149. Give it the same low
digits as its real block and check every physical
rank. As a control without any number theory, split
the true box into rectangles below the half-period,
then pair with an unsupported half-period shift.
Count the duplicate work of these constructions.
Credit a change in the acquisition calendar only
with an evaluator for the resulting exact scalar.

## Result

All actual queries, including the weighted recovery
word, can now have **identically zero projection
through 221,461,621 low bits**. With 244 blocks
the floor is .502172805259 under Dirichlet GRH
and the stated timing conditions. The plan uses
one primary and one independent replay. The
[previous plan](prime_norm_window_bilateral.md)
used 256 blocks. Both have a 24-bit transcript.
A separate independent-start control reaches
.500519970446 with 240 blocks and more input bits.

| Sampling and final group | Blocks | Primary cap | Input cap, bytes | Net floor, rounded down | Seconds left, rounded down |
| --- | ---: | ---: | ---: | ---: | ---: |
| Independent single | 240 | 1 | 6,665,577,840 | .500519970446 | 18,934,770 |
| Shared pair | 242 | 2 | 3,385,363,311 | .500452483200 | 16,481,131 |
| Shared quartet | 244 | 1 | 3,413,227,129 | .502172805259 | 18,915,708 |

The remaining time must buy every exact high
coefficient and all unpriced work. Projecting
away a common component by itself gives no
measurement of this cost. A control below cancels
even more low digits with an artificial zero.

## Draw and arithmetic

Keep \(r=166096404,\ X=2^{2r},\ n=65535\),
the product \(W\) of primes from 5 through 1,024,
\(\ell=1417,\ \theta=W/2^\ell\in(.957,.96)\),
\(B=W/\varphi(W)=4.1332488628999\ldots\).
Keep the [signed triangular mask](prime_norm_window_bilateral.md)
\(Q=3W2^{r-1428},\ m=Q(2n-1),\ k_j=Q(4j+1)\)
for \(-32767\le j\le32767\). Change the two-part
and the start range to
\[
 \begin{aligned}
 a&=2r/3+29=110730965,\quad D=2^a,\\
 g&=2r-a-5=221461838,\quad U=W2^{g-\ell},\\
 k&=2r-2a-220=110730658,\quad C=2^k,\\
 N_0(u)&=X+1+D(3+18u),\\
 N_j(u)&=N_0(u)+12(m(m+1)-k_j(k_j+1)).
 \end{aligned}
\]
Use \(N_0(u)\) here for the right-end base label.
All \(N_j\) lie in \((X,Y)\), \(Y=2^{19}X\).
The base length \(18DU=18\theta X/32\) stays above
\(X/2\), the same length as before. The nearest
outside rank costs more than \(42nQ^2>2X\) extra.
As \(a=5\bmod6\), the labels are 17 modulo 72.
The exact two-part of every \(N_j-1\) is \(D\):
the base multiplier is odd, and all rank differences
have valuation \(r-1424+\nu_2(j-j')\). They range
from \(r-1424\) through \(r-1409\), strictly between
\(a\) and \(a+k\).

Draw \(c\) uniformly modulo \(C\) once. Conditional
on \(c\), draw each \(u=c+Ct\) independently and
uniformly below \(U\), restricted to \(N_0(u)\)
coprime to \(W\). Each class has \(J=U/C\) starts
before the restriction and \(J/B\) after it, since
\(W\mid J\) and \(C\) is a unit at every wheel prime.
Draw the passing residue of \(t\bmod W\) by rejection
of \(\ell\)-bit words and append \(g-\ell-k\) uniform
bits as the quotient. Rank differences are divisible
by \(W\), so this screens every label in the block.
Use no prior exclusions. The unconditional law is
exactly uniform over passing starts in the whole
band. Within a common class, different ranks cannot
coincide even across blocks, by the gap valuations.
Allow repeated starts at the same rank. The independent
control instead uses \(C=1\) and rechecks supply on
that complete marginal. The 16-bit field is unchanged.

### Cancellation for every answer

Write \(\nu_j=(N_j-17)/72\) and let \(F=2x^2+x+
9v^2-2v\) on the [full real clips](prime_norm_window_selector.md).
For any two starts in this draw,
\[
                 \nu_j(u')-\nu_j(u)=D(u'-u)/4 .
\]
Thus their targets agree through \(a+k-2\) low bits
for every rank. An even number of blocks with the
same rank weights has a zero multiplier on the
entire raw cycle of period \(2^{a+k-2}\), and at
all its dyadic divisors. In the centered chart the
multiplier contains \((1+q)^{2^{a+k-2}}\). This
includes the [whole \(8S\) endpoint](prime_norm_window_crossings.md).
In particular no reflected crossing at that precision
needs to be evaluated for these answers. The next
modulus can already distinguish two starts.

Use simultaneously disjoint groups along the
all-right path. The sizes below count terminal groups,
not individual blocks. Query the parity of the first
group of terminal groups. On an odd answer descend
to any odd terminal group by halving and querying
the left side. On an even answer move to the next
group. The last single terminal group is tried
without a query. Each size fits the remaining
binary depth. Every such question covers an even
number of blocks for either shared schedule.

* With 121 pairs use sizes \(57,32,16,8,4,2,1,1\).
  At the selected pair sum \(\gamma^j\) over
  marked ranks in both blocks. For a singleton this
  identifies the rank. Try that rank on both blocks
  if necessary. Seven binary decisions plus one
  16-bit word suffice.
* With 61 quartets use \(29,16,8,4,2,1,1\).
  Ask the parities of blocks \(\{0,1\}\) and
  \(\{0,2\}\) at the selected quartet. For a
  singleton the answers \(11,10,01,00\) identify
  blocks \(0,1,2,3\). Use the first bit to choose
  \(\{0,1\}\) or \(\{2,3\}\) and sum the tag only
  there. This halves the weighted input from the
  four-block version. There are six binary group
  answers, two locator bits and one 16-bit word.
* With 240 independent blocks use sizes
  \(112,64,32,16,8,4,2,1,1\) and read the selected
  block's own tag. The eight binary decisions and
  one word use the usual single-block decoder.

The proof credits only a selected singleton. A
zero tag can return failure immediately. All
proposals need a deterministic proof.

## Prime supply after sharing

The individual GRH endpoint error at modulus
\(18DC\) would exceed the main term. It is enough
to control the exceptional fraction of the **one**
common residue. For every fixed rank its labels
span a band \([A_0,A_1)\) of length \(V=18DU\).
The \(C\) selected residues are distinct reduced
classes of \(m_0=18DC\), with \(\varphi(m_0)=m_0/3\).
Every prime passes the wheel. Let \(p_{j,c}\) be
its conditional probability after screening and
put \(\rho=3/\log Y,\ z=nB\rho\).

Take \(\delta=2^{-64}\). Minorize and majorize
the band indicator by multiplicatively convolving
the intervals
\[
       [A_0,A_1 e^{-\delta}],\qquad [A_0 e^{-\delta},A_1]
\]
respectively with \(1_{[1,e^\delta]}/\delta\)
using measure \(dx/x\). Their integrals in \(dx\)
differ from \(V\) by at most \(4\delta Y\). For
each character use the [smoothed GRH estimate](prime_norm_window_gap.md)
with ambient upper scale \(Y\). The Mellin transform
at a nontrivial zero is bounded by
\(6\sqrt Y\min(1/|s|,1/(\delta|s|^2))\) by taking
the difference of the endpoint powers and either
bounding or integrating the short factor. The entire
smoothed von Mangoldt sum differs from its principal
main term by at most \(2^{41}\sqrt Y\) per character.
Indeed \(m_0<Y\), \(\log(2Y2^{64})<2^{28}\);
the first 65 zero bands and the remaining geometric
tail in that estimate cost at most
\[
         65\cdot48\cdot2^{28}+96(2\cdot2^{28}+2)
\]
in units of \(\sqrt Y\). The trivial-zero sum,
using the lower support \(>X/2\), and the removed
powers of two and three fit the slack.

Parseval over all reduced residues bounds the sum
of squared errors in progression sums by \(2^{82}Y\).
Restrict to the \(C\) chosen classes, average, and
divide by the nominal log-weighted count \(3J\).
The relative RMS for each envelope is at most
\[
        \sigma=\frac{2^{41}\sqrt{YC}}{3U}
              =\frac{2^{41+9.5+5-110}}{3\theta}
              <1.367\cdot10^{-17}.
\]
There is no independence assumption on the ranks.
The smoothing bias is below \(2^{-41}\) relatively.
Even prime powers are impossible since the class is
two modulo three. For exponents at least three,
\(2(2r+19)2^{28}Y^{1/3}/2^{g-k}<2^{-150}\)
bounds the relative charge even for a single class.
Use \(\log Y\) for the lower prime count and
\(\log X\) for the upper. Their ratio is below
\(1+6\cdot10^{-8}\). By the second-moment inequality
and a union bound over both envelopes and all ranks,
the common-word exception has probability at most
\[
                2n(\sigma/(8\cdot10^{-7}))^2
                <3.83\cdot10^{-17}<2^{-36}.
\]
Outside it, every \(p_{j,c}\) lies within \(10^{-6}\)
relatively of \(B\rho\). Each rank therefore has over
\(2^{g-k-27}=2^{110731153}\) prime choices on every
good word. On the whole marginal even the ordinary
[two-endpoint estimate](quadratic_line_radius_strip_grh.md)
suffices, giving over \(2^{g-27}=2^{221461811}\)
prime choices per rank.

### Conditional and marginal pair costs

For a single block write \(T_c=\mathbb E[C_1\mid c]\)
and \(M_c=\mathbb E[C_1(C_1-1)\mid c]\) for the
count \(C_1\) of true primes. The [two-root sieve](prime_norm_window_fibres.md)
at level \(Z=2^{\lfloor h/2\rfloor-200}\) uses
\(h=g-\ell-k\) free bits on a fixed low class,
or \(h=g-\ell\) in the complete marginal. In both
cases condition on a passing wheel residue. All
odd primes above the wheel see invertible slopes.
For the gap \(-48Q(j-j')(Q(4(j+j')+2)+1)\)
the [same log-product average](prime_norm_window_triangular.md)
applies with the second factor below \(2^{r+10}\).
More explicitly put
\[
 \begin{aligned}
 L_0&=2/1024^2+1/(3\cdot1024),\qquad t=40\log2,\\
 v&=\log(1.782(t+.5/t)/(3B)),\qquad
 \eta=(r+10)/(40(2^{40}-1)),\\
 L_1&=2L_0+(L_0+v)/(n-1)+\eta.
 \end{aligned}
\]
Here \(v+\eta<\log4\). The pair coefficient is
bounded by
\(18(1+2^{-190})(1+3L_1/\log4)/(\rho\log Z)^2\).
Thus uniformly \(M_c<72.1080 z^2<73z^2\);
averaging the **same factorial moment** under
the exact marginal law gives
\(\mathbb E M_c<18.0268z^2<18.05z^2\).
This distinction saves enough blocks to retain
the short transcript.

Couple the search to prime-only bits and debit
the probability of **any** false mark. The
[ordinary parity argument](prime_norm_window_bilateral.md)
requires \(N=p f^2,\ f>1,\ (f,6W)=1\).
For \(f\le2^{60}\) the endpoint error on the
whole band divided by \(U\) is below \(2^{-128}/f\),
as \(2\sqrt Y\log Y/U<2^{-128}\). Beyond that
sum \(1/f^2+1/U\) through \(\sqrt Y\).
Before multiplying by \(B\), the total is at most
\[
 \left(\frac{\pi^2}{9}\prod_{p\mid W}(1-p^{-2})-1\right)
       \frac{3}{(2r-120)\log2}
 +2^{-128}(1+60\log2)+2^{-60}+2^{-159}
 <.00013\rho .
\]
A union charge of \(.00013 z\) per block uses
only its marginal. No conditional false independence
or mixed-pair estimate is needed.

### Selection probability

Let \(s\) be the terminal group size in blocks.
Given \(c\) the groups are i.i.d. Their prime
count has mean \(sT_c\) and factorial moment
\(sM_c+s(s-1)T_c^2\). Put
\[
 T_\pm=(1\pm10^{-6})z,\quad
 R_c=sM_c+s(s-1)T_+^2,\quad G_c=sT_--R_c .
\]
For a good common class the singleton probability
is at least \(G_c+3d\), where \(d\) is the probability
of an odd prime count at least three and
\(d\le R_c/6\). Indeed the singleton indicator
dominates \(x-x(x-1)+3[x\ge3\text{ odd}]\).

Write \(\mathcal D\) for the list of group sizes on
the all-right path and
\[
     H(q)=1-\prod_{m\in\mathcal D}
                      \frac{1+(1-2q)^m}{2}.
\]
Before opening the terminal queries, the decoder
selects an odd group if and only if at least one
of the disjoint groups on this path is odd. Given
the vector of terminal parities, a selected odd
group has the ordinary conditional odd law. This
uses selection by parities alone. The credit at
singleton probability \(t\) and odd failure \(d\)
is \(t H(t+d)/(t+d)\). It increases with \(t\),
so use \(t=G_c+3d\). The derivative in \(d\) is
at least \(4H'-H/q\) by concavity on \([0,1/2]\).
Here \(q=G_c+4d\le sT_+\) and \(H/q\le\sum m\).
At the upper endpoint \(H'>43.06,21.65\) on
the pair and quartet trees respectively. Both
give \(4H'>\sum m\). Thus \(H(G_c)\) suffices.

This function is concave in \(M_c\). Use its chord
on \([0,73z^2]\), taking the expected pair charge
at most \(18.05z^2\). Equivalently, with
\(G=sT_--s(s-1)T_+^2\), the gross lower bound is
\[
 H(G)+(H(G-73s z^2)-H(G))18.05/73.
\]
Apply the chord on the whole distribution and
subtract the exceptional-word probability once.
For the independent control use \(H(T_--18.05z^2)\)
directly with the marginal proof. The net floors
in the table subtract .002002, the false union,
and \(2^{-36}+2^{-43}+2^{-78}+2^{-260}\) for
the common class, long discriminant, rejected seeds
and digit cap. Use the same conservative excess
debits for the independent control. Removing one
terminal group from the first size yields .499453570698,
.498356611568 and .498008928504 for singles, pairs
and quartets respectively, under these bounds.

## Deterministic proof and cost

For each prime both Euler powers at bases 3 and
6 give minus one by its residue modulo 24.
Conversely a pass at either base forces every
prime factor to be one modulo \(D\), since the
order modulo that factor contains the exact
two-part of \(N_j-1\). A composite would split
as \((1+Dx)(1+Dy)\) with \(x,y\ge1\). Then
\[
 xy<2^{b},\quad x+y\le xy+1\le2^b<D,\qquad
 b=2r+19-2a=110730897 .
\]
In the division of \((N_j-1)/D\) by \(D\), the
quotient and remainder would be \(xy,x+y\).
Skip a proposal with remainder at most \(2^b\).
A larger remainder and an Euler pass now give
a deterministic certificate without the possible
221,461,794-bit discriminant test.

The remainder is uniform among odd residues modulo
\(D\) before selection by CRT with the wheel.
Even conditional on \(c\) it is uniform among
lifts of one class modulo \(2^{k+1}\):
the start multiplier is 18, \(g-\ell-k\ge a-k-1\)
and the wheel is odd. Since \(k+1\le b\), the
per-position skip probability is exactly \(2^{b-a}\).
The whole draw has fewer than \(2^{24}\) positions,
so the union costs less than \(2^{-43}\). This
skip can lose primes. It is charged as a search
loss, never used as a compositeness proof.

The Euler exponent is \(D(C_j+9u)+D/2\) for a
known rank-dependent \(C_j\). Its quotient has
at most \(g+23\) bits. On the unrestricted \(g\)-bit
start the low \(g\) bits are uniform. The actual
marginal conditions on a subset of density
\(\theta/B>1/5\). Hoeffding with excess 150,000
and a union over all positions give risk below
\(2^{-260}\). The extra remainder bit and removal
of the leading bit balance. Use 110,880,942 small
products and 332,192,825 squares. This calculation
uses the marginal law before any adaptive selection.

With 512 independent \(\ell\)-bit proposals per
block the rejection risk is at most
\(244(1-\theta/B)^{512}<2^{-78}\). The shared
input cap is
\(\lceil k/8\rceil+\#\mathrm{blocks}\cdot
\lceil(g-k+511\ell)/8\rceil\) bytes. Set \(k=0\)
for independent starts. Use the [earlier prices](prime_norm_window_bilateral.md)
of .0066899224 seconds per T4 square and .001 per
linear action, with two actions per primary product,
three per independent replay product and one handoff
second per proof. The primary costs 2,444,107.105087
seconds and an independent base-6 replay costs
2,554,988.047087. Charge both primaries on the pair
path. Also deduct one CPU second per attempt, 4,700
seconds per block, .0010003 per slot and 75 reserve
days from 365.25 days. The table gives the remaining
budget for the query engine, setup overruns, decoding,
recording and all other unpaid work.

## Why cancellation alone cannot establish a speedup

For each independent real start, an artificial start
in the same physical band can have no representations
on **any** rank. Put \(P=5\cdot7\cdot13\cdot149=67795\).
Take \(u'\equiv u\bmod2^{g-33}\) and
\(N_0(u')=48Q\bmod P^2\). These are compatible
by CRT and fit since \(2^{33}\theta>P^2\).
At reversed rank \(i=32767-j\) one has
\[
               N_j(u')=48Q(1+i)\bmod P^2 .
\]
All four primes are inert for \(U_1^2+8C_1^2\),
and occur once in \(Q\). Since \(1+i\le65535<P\),
at least one has valuation exactly one in the
label, impossible for a represented norm. This
auxiliary block is not a draw or a source of prime
candidates. Combining it with the real multiplier
cancels every projection through \(2r-40\) bits.
Literal evaluation would introduce a second rank
mask per block. Dropping its known zero scalar
returns to the original query.

There is also a control without primes. Here
\(\nu_j<6000X\) by \(\theta<.96\). Partition
the true box into strips \(2000iX\le f(x)<
2000(i+1)X\), \(i=0,1,2\), and in each strip retain
\(g(v)<(6000-2000i)X\) with the [two unaries](prime_norm_window_pairing.md).
All actual hits remain. Each strip has \(F<8000X<L/2\),
where \(L=16384X\). Adding the same target shifted
by \(L/2\) supplies a zero in every strip. Every
proper dyadic projection then vanishes, at the price
of three strip products and a redundant shift.
The original requested coefficient has not been
evaluated by either identity.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_quartets.py
~~~

The [replay](prime_norm_window_quartets.py) covered
1,024 passing toy starts, 256 projected masks and
7,168 labels with both Euler bases. The complete
discriminant check agreed with independent primality.
The shortcut kept 339 toy primes and skipped 460 in
the deliberately narrow example. Finite character
transforms over 7,872 reduced classes matched direct
variance, with 20 classes in the restricted panels.
The independent auxiliary check covered all 65,535
physical ranks. The decision tests included 65,792
parity patterns, 4,160 terminal tags, 650 count
configurations and every physical singleton path.
The pair and quartet tags differed in 3,472 toy
cases outside the singleton guarantee. Decimal
checks use 55-digit arithmetic and explicit slack
in the displayed analytic bounds.

Two low-priority M4 invocations used .99 CPU seconds,
1.28 summed wall seconds and 61,833,216 bytes peak RSS.
Independent prime-researchers checked the conditional
variance, pair and quartet probabilities, proof
debit and auxiliary construction. No GPU, Colab,
production labels or predictive holdouts. No priced
route to the remaining coefficients has been validated.
The [direct independent median](prime_norm_window_reciprocal.md)
is still about 138,222 calendar years on one T4 and
one concurrent M4 thread. The December 20
[EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
still require a distinct qualifying prime, verifiable
UTC priority at deterministic proof, reproducible
records and certificate, unrestricted replication,
independent verification and approved refereed
publication.

Next try four **real** starts separated by one exact
dyadic displacement in \(\nu\). Then the group
parity replaces the four shifted masks by a single
factor \((1+q^P)^3\), with one factor for each pair
locator. Recalculate the wheel under the joint
four-translate screen and the pair factors at both
same-rank and different-rank gaps. Test whether
exponent sections can be eliminated before evaluating
the high coefficient.





