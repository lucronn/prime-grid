# A common norm screen with one or two proof attempts

## Protocol before the first checks · December 21, 2026

The [eight-form bound](gfn_theta_line_circle_joint.md)
used an upper bound on all occupied slots. Try to count
just **composite** occupied slots. On the same 25-bit
wheel as the [positive progression](gfn_theta_line_linear.md#two-complete-progressions),
take a 112-million-bit shift and all \(2^{23}\) indices.
The length in starts exceeds the square root of every
candidate. Each composite surviving the common primitive
support has a split prime divisor p below that square
root. On its one residue class of starts sieve the
cofactor against all forbidden primes up to roughly
\(\sqrt{W/p}\). Sum over p by partial summation using
the nested conductor bounds, retaining the shorter
length at the top endpoint.

On the original eight fields test two distinct uniform
proposals from the surviving indices. On extensions
with smaller discriminants and more characters, try
a single uniform proposal. For a prime-bearing panel
with c surviving composites try debits \(c/6\) and
\(c/2\) respectively. Require a net score above
.500087571661 at the .99 rate and nominal density
with the existing gate, execution and sampling charges.
Report extraction headroom under the same generic proof
price, 75 days, retries and independent replay. Treat
the per-candidate and aggregate rates as assumptions.
Use the same inputs for every comparison. Explore two
through fourteen fields with the odd conductors in
increasing order from five. Include complete reduced
form classes when a field has class number above one.
Use the 26-bit starts as a control for the required
range of the p sum.

Check the conditional start residues, the cofactor
sieve including its length correction, and the covering
of all composite hits on small complete progressions.
Use literal form representation to check the union
over classes. Include repeated primes and primes
requiring a nonprincipal class. Check the one- and
two-proposal losses on all small mixtures and a
failure of assuming independent outcomes. Hold out
a wheel and extra discriminants for transfer. Target
under one low-priority M4 CPU second plus audits.
Use no cloud, GPU, physical prime labels or fitting.

### Refinements before the rational replay

Floating pilots with the original eight fields missed
the target with one uniform upper bound on the cofactor
wheel. Use the *least* split divisor p so that all
primes below p can be forbidden. Split the cumulative
weighted prime sum at binary logs 1,000, 100,000 and
57,233,291. Test a special ten-field arm adding just
\(x^2+5y^2,x^2+13y^2\). Test a twelve-field arm adding
also \(x^2+37y^2,x^2+58y^2\). Verify these principal
forms suffice on this progression without their other
reduced classes. Try an arbitrary first hit, charging
the full probability of even one composite.

Try ordinary representations as well. First charge the
whole square risk, then refine the event by sieving
the cofactor after a square and charging a separate
multiple-square event. Test a single geometrically
weighted output for recovering one rank under a relative
error guarantee. Require exact handling of zero, adjacent
indices, the last index and high multiplicities on the
discarded event. Distinguish output precision from
internal precision. Charge the actual acquisition.

### Additional small-conductor control

Before replay include an all-integers ceiling on the
prime counting function for each unit interval in
binary log through 96. Use complete residue counts,
including a partial final period, or the previous
Brun–Titchmarsh bound when smaller. Apply this to
each prefix of the single-form list, including the
eleven-form list with 163 removed, and to all class
unions above. The comparison concerns alternative
proof bounds on one population.

### A single exact reply after the price pilot

The 14-field pilot put the chance of any ordinary
composite support below .044546 and the 13-field
pilot below .055237. Test a single mixed-radix integer
with linear and quadratic slot weights, no powered
multiplicity correction, to recover one of one or
two primes on the whole panel. Allow arbitrary
nonnegative ordinary multiplicities on the discarded
event. Include zero, a singleton, a pair, three-mark
aliases and physical endpoint addresses. Derive a
lower bound for one or two prime labels at *unequal*
independent rates using a splitting comparison. Test
whether the twelve single forms plus one further
field given by all reduced classes for −68 suffice
for this one-reply budget. Check the neighboring
twelve-field failure and a dropped-class control.

### Coupled control before the end-to-end replay

Form the joint ordinary coefficient by literal signed
lattice counts at each slot. Take ten successive odd
starts of the correct sign modulo three per wheel
5, 7 and 11, with respective shifts 7, 8 and 10. Use
the forms at −4, −8 and −20 and add −7 then −11 as
the wheel permits. Compare prime labels and base-three
proofs to trial division on each full panel. Test a
geometric first rank and the quadratic word against
the actual counts, checking the promised output only
on clean panels and, for the word, up through two
primes. Check the quadratic weights also by contracting
the reversed series after multiplying by a six-term
numerator and dividing by a cubed difference. Compare
with an independent affine read for one to three marks.
Count overlaps and coverage. Use these fixtures for
arithmetic validation only, since some inputs can
overlap the previous positive-line tests.

## A longer interval of starts

In the [positive progression](gfn_theta_line_linear.md#two-complete-progressions)
take \(Y=2^{25},\ s=112000000,\ M=332192808\). Write
\[
  F=2^s\prod_{5\le p\le Y}p,\quad H=Fw,\quad
  2^M\le H<2^M(1+2^{-26}),\quad H=1\bmod3.
\]
The product runs over primes. Draw uniformly from the W
odd starts \(w=w_0+6j\) satisfying this interval, with
\(0\le j<W\). Use **one-based** ranks \(1\le i\le n=2^{23}\),
\(k_i=3i-2,\ N_i=1+Hk_i\). The [primorial width](quadratic_heath.md#full-target-size-preparation)
gives
\[
 W\ge 2^{M-26}/(6F)-1>2^{171700000},\qquad
 \sqrt{N_i}<2^R,\quad R=166096418 .
\]
This time W exceeds the square root, unlike the
123,096,322-bit lower supply bound on the earlier
[26-bit arm](gfn_theta_line_circle_output.md#which-rows-pass).
The change from a 170M to a 112M shift increases
the proof price on the 25-bit panel.

There are \(nW\) distinct inputs of at least 100 million
digits. The ranges of \(Hk_i\) are disjoint since
\(k_i2^{-26}<1\), and a fixed k gives distinct values
as w varies. Every prime divisor exceeds Y, and at a
fixed start all inputs are pairwise coprime. They are
two modulo three, excluding squares. For an odd power
\(a^e=N_i,\ e\ge3\), the geometric quotient is odd,
so \(a=1\bmod 2^s\), impossible since \(a<2^s\).
Use the [base-three certificate and two-factor discriminator](gfn_theta_line_linear.md#certificate)
since \(2N_i<2^{3s}\). A separate implementation must
reconstruct and certify any winner.

## The simultaneous norm condition

Start with the [eight fields](gfn_theta_line_circle_joint.md#one-support-containing-every-prime)
of discriminants \(-4,-8,-7,-11,-19,-43,-67,-163\).
Extend to ten by adjoining \(x^2+5y^2,x^2+13y^2\),
then to twelve by adjoining \(x^2+37y^2,x^2+58y^2\).
For eleven drop −163 from twelve. Say a prime \(p>Y\)
is allowed if \(p=1\bmod8\) and \((p/q)=1\) for
each odd q on the list. For twelve these are
\(5,7,11,13,19,29,37,43,67,163\). Reciprocity gives
the simultaneous splitting criterion, since the two
binary signs fix both \((-1/p)\) and \((2/p)\).
Every prime input qualifies.

For each field count all signed lattice pairs in the
retained proper reduced classes. Divide by eight at −4,
four elsewhere. The classical form-ideal correspondence
takes representations up to units over all the classes
to integral ideals of that norm. An unramified prime
has two conjugate ideals if split, zero if inert.
At these nonsquare indices the ideals occur in distinct
conjugate pairs. An inert prime in an ordinary hit has
even valuation, and in a primitive hit it cannot occur.

One principal form per field suffices on the twelve
lists above. Indeed at \(-4q,\ q=5,13,37\) the only
other reduced class \([2,2,(q+1)/2]\) represents odd
integers three modulo four. At −232 the other class
\([2,0,29]\) represents odd integers five or seven
modulo eight. Here every input is one modulo eight.
For the increasing odd primes 5 through 43 in the
alternative comparisons, take all reduced classes of
discriminant \(-q\) for q three modulo four, \(-4q\)
otherwise. Adding q equal to 17 to the twelve needs
only \([1,0,17],[2,2,9]\) at −68. The other classes
\([3,\pm2,6]\) cannot represent one modulo four.
Prime 89 needs the second retained form. Each prime
slot has normalized count one in each field.

## Bounding the number of surviving composites

Write \(T=171700000-128,\ L=1+2^{-128}\). For this
wheel [Rosser–Schoenfeld Theorem 8](https://doi.org/10.1215/ijm/1255631807)
and the [finite constant bounds](quadratic_line_radius_strip_square_budget.md#one-wheel-parameter-for-the-whole-calculation)
give
\[
 \lambda=(\log 2)\prod_{p\le Y}(1-1/p)
 \ge [1.782\cdot25(1+1/(2(25\cdot.69314)^2))]^{-1}
 > .0224 .
\]
First count composites with all prime factors allowed.
Partition by the **least** prime factor \(p=2^v\),
\(25<v\le R\). The factor p hits one residue of j
modulo p since \(6Fk_i\) is invertible. In that
progression forbid every prime above Y below p,
and every disallowed prime above Y. Each forbids one
residue of the new progression parameter. Never forbid
p itself. For
\(B_p=(T-v)/2,\ X=2^{B_p}\), the progression length
minus one is at most \(W/p\) and \(X^2\le 2^{-128}W/p\).
Thus the [additive large sieve](gfn_theta_line_circle_occupied.md#simultaneous-survival-of-several-slots)
bounds the probability of this event at one slot by
\[
 \frac{L}{p}
 \left(\sum_{d\le X}^{*}\prod_{r\mid d}\frac1{r-1}\right)^{-1}
 \le \frac{LC_a}{p\lambda B_p}.
\]
Here d ranges over squarefree products of forbidden
primes. Grouping by the radical shows the denominator
dominates the harmonic sum on all forbidden-supported
integers through X, including one. Factor each
[Y-rough integer](gfn_theta_line_hit_volume.md#harmonic-bounds)
uniquely into parts supported on forbidden and remaining
primes. The latter have reciprocal mass at most
\(C_a=\prod(1-1/r)^{-1}\) over allowed primes
\(2^a<r\le2^{T/2}\) for a lower band edge \(a<v\).
When \(v>T/3\), \(B_p<v\) and one can take \(C_a=1\).

### Finite prime sums

Let A(x) count allowed primes above Y through x and put
\[
 J(b)=\sum_{\substack{Y<p\le2^b\\p\ {\rm allowed}}}
          \frac{T}{p(T-\log_2 p)} .
\]
For the first j odd signs set \(Q_j=8\prod q\),
\(\ell_j=\lceil\log_2 Q_j\rceil\) and
\(a_j=\prod((q-1)/2)\). With \(x=2^v\), bound A(x)
by \(a_j(x/Q_j+1)\) by counting integers and also
by \(x/[2^{j+1}(\log 2)(v-\ell_j)]\) for \(v>\ell_j\)
by the [Brun–Titchmarsh argument](gfn_theta_line_circle_joint.md#an-unconditional-bound-on-jointly-split-primes).
Bounds at different j concern the same counting function.

Use partial summation. For J the negative derivative of
the weight is positive and at most \(T/[x^2(T-v)]\)
through R. On each unit interval \([l,h]\) through
96 use the minimum over available j and bounds of
\[
 \frac1{2^{j+1}}\log\frac{h-\ell_j}{l-\ell_j},
 \qquad a_j\big((h-l)\log(2)/Q_j+2^{-l}\big)
\]
for the unweighted integral of \(A(x)/x^2\), then
multiply by \(T/(T-h)\) for J. Above 96 use all j
signs together. The weighted integral bound is
\[
 \frac{T}{2^{j+1}(T-\ell_j)}
 \log\frac{(h-\ell_j)(T-l)}{(l-\ell_j)(T-h)} .
\]
Include a single final endpoint \(A(2^b)/2^b\)
times the applicable weight \(T/(T-b)\) for J.
For \(\log C_a\) instead use the unweighted integral
and endpoint up to \(T/2\), drop the nonpositive
initial endpoint and add \(1/Y\) for higher powers
by telescoping.

With cuts \(a_i=25,1000,100000,57233291\) and
successive decreasing product bounds \(C_i\) ending
at one, the panel mean of all-allowed composites
is at most
\[
 \frac{2nL}{.0224T}
 \left[J(R)+\sum_{i=1}^3(C_i-C_{i+1})J(a_{i+1})\right].
\]
The positive differences allow upper estimates on
cumulative sums. The [checker](gfn_theta_line_circle_cofactor.py)
uses rational arithmetic rounded up. It strips binary
powers before bounding the log by the atanh series
through degree 23 and its geometric remainder.
For the exponential halve the argument into \([0,1]\),
use degree 16 with remainder \(2/17!\) and square back.

### Ordinary representations

A direct sum of the [prime-square bound](gfn_theta_line_square_tail.md#two-different-guarantees-on-the-same-line)
with \(\pi(Y)=2063689\) costs less than .020839 per
panel. A much smaller debit follows from requiring
the same joint support. Per slot a square of a prime
above \(2^{64}\) costs at most \(2^{-64}+2^{-192}\)
by summing \(1/p^2+1/W\) up to \(2^R\). Two distinct
smaller prime squares cost at most \(1/Y^2+2^{-192}\)
by the same argument on their products. These estimates
include endpoint errors since \(R+192<\log_2 W\).

Otherwise a nonsquarefree survivor has one squared
prime \(Y<p\le2^{64}\). In its one progression modulo
\(p^2\), every other disallowed prime is forbidden.
Use \(B=(T-128)/2\) so \(2^{2B}\le 2^{-128}W/p^2\).
Omitting p from the sieve increases the reciprocal
product bound by at most \(1+1/Y\). Summing over these
p, the additional panel mean is at most
\[
 n\left(2^{-64}+Y^{-2}+2^{-191}
   +\frac{LC_1(1+1/Y)}{Y\cdot.0224 B}\right).
\]
This even charges allowed squares again. It costs
less than \(2\cdot10^{-7}\) for each of the four
single-form lists. These are expectations over the
actual uniform start. They require neither a prime
forecast nor independent labels.

## Paying for one or two nominations

On a panel with a prime and c surviving composites,
choosing any one occupied slot has failure at most c.
One uniform choice has failure at most \(c/(c+1)\le c/2\).
For two uniform distinct choices, or the whole list if
smaller, the failure is at most \(c/6\). For \(c\ge2\)
it is at most \((c-1)/(c+1)\), and the inequality
reduces to \((c-2)(c-3)\ge0\) on integers. Sampling
with replacement fails this bound at c equal to one.
Draw an ordered tuple by one uniform integer. For the
start and any such draw use the bit length of the
range plus 128 fair bits and reject an incomplete last
period, charging \(2^{-127}\) together. Uniformity is
over **distinct occupied slots**, so a sampler over
representations cannot substitute without correction.

Use the [fresh-column model](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies)
with independent terminal decisions, no prior exclusions,
and total prime mean between \(t=np_{25}\) and 1.2,
\[
 p_{25}=\frac{1.781\cdot25\rho}{333192839}
     \left(1-\frac{1}{2(.69314\cdot25)^2}\right),
 \qquad \rho=1,\ .99 .
\]
In the independent comparison the chance of at least
one prime is at least \(1-e^{-t}\). Deduct .0040042001
for execution, \(1.2^2/(Y-1)\) for shared gate effects
and the sampling risk above. This gives .669426818797
and .665751612887 before the respective multiple of
the composite debit. The assumed label model must
approximate actual prime incidence over this family
of starts. Any J prior candidate exclusions can cost
another \(J/W\). No independence between the primes
and the contamination event is required.

| Single forms | Upper \(C_1\) | Upper \(J(R)\) | Ordinary composite mean upper | Choice | Nominal floor | .99 floor |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 8 | 1.168938 | .187989 | .896668 | Two uniform | .519982 | .516307 |
| 10 | 1.044063 | .051093 | .228540 | One uniform | .555157 | .551481 |
| 11 | 1.025833 | .029492 | .130679 | First | .538748 | .535073 |
| 12 | 1.018122 | .019953 | .088118 | First | .581309 | .577634 |

Floors use the unrounded bounds. On eight fields a
single product bound with Brun–Titchmarsh alone gave
1.011888 before the square charge, insufficient for
the .99 two-proposal target. Least-factor cuts gave
.944579 before adding the integer count refinement.
On eleven fields the prime-only bound missed at
.481787 after all debits. With increasing conductors
and all classes, the ordinary composite upper bounds
at 10 through 14 fields are .207905, .119700, .076723,
.055237 and .044546. Counting more fields reduces this
part of the risk while adding work in the reader.

## One scalar with two kinds of precision

Let \(A_i\) be the product of normalized ordinary
counts at **the same rank**. Off the event that any
composite survives, this equals the prime indicator.
At twelve fields that event costs less than .088118
by the first moment. The counts may be arbitrarily
large within the exceptional event.

* A positive relative estimate of
  \(G=\sum_i4^{n-i}A_i\) within 25%, with exact
  handling of zero, suffices to implement the first
  choice above on uncontaminated panels. If r is the
  first mark then \(1\le G/4^{n-r}<4/3\). Hence
  \(4\widehat G/(3\cdot4^{n-r})\) lies in \([1,20/9)\)
  and \(r=n-\lfloor\log_4(4\widehat G/3)\rfloor\).
  A count of four can imitate a unit one rank earlier.
  The small output precision alone gives no bound on
  cancellation inside a signed computation. Rescaling
  by \(4^{1-n}\) leaves a last singleton as small as
  \(4^{1-n}\).
* For one exact modular answer use the [two-moment code](prime_norm_window_wheel_pairwords.md#single-replies-and-the-precision-limit)
  with \(q=8388619,\ D=2n\), computing
  \[
        S=\sum_i (i+Di^2)A_i\bmod Dq .
  \]
  For one or two marks pad a missing rank by zero.
  The distinct positive ranks sum to less than D.
  Then \(s=S\bmod D\) is the exact rank sum and
  \(u=\lfloor S/D\rfloor\) the sum of squares modulo q.
  Take \(d=(2u-s^2)^{(q+1)/4}\bmod q\) since q is
  prime, three modulo four. The ranks are
  \((s\pm d)/2\bmod q\). Drop zero, reject invalid
  pairs, check the word again and certify at most one
  nominee. There are disjoint aliases on three marks.
  This uses 48 bits. Retain only the first \(n-22\)
  ranks **in advance**, use \(q=8388587\) and keep D
  unchanged for a 47-bit alternative. Assume the
  corresponding lower mean on that prefix.

The quadratic tag can be left unreduced until the
final modulus. With \(f(i)=i+Di^2\), contract the
coefficient of \(z^{m-1}\) in \((\sum_{i=1}^m A_i z^{i-1})
(\sum_{j=0}^{m-1}f(m-j)z^j)\). For
\(a=f(v),b=f(v-1),c=f(v-2)\) write
\(U_v=a+(b-3a)z+(c-3b+3a)z^2\). The second factor
is \((U_m-z^m U_0)/(1-z)^3\) by third differences.
Only three numerator terms affect that coefficient.
This saves a full weight table given the coefficient
series. The pointwise product that creates the series
remains unpriced.

### How often one exact reply suffices

Let the independent comparison have mean \(\mu\le1.2\).
Splitting a Bernoulli p into two independent halves
changes the probability of one or two marks by
\(p^2(P_2-P_1-P_0)/4\), where \(P_j\) are the masses
of the remaining count. Its mass sequence is
[log-concave without internal gaps](gfn_theta_line_circle_sketch.md#conditional-probability-and-the-one-query-obstruction).
If \(P_2>P_1+P_0\), then \(P_1>P_0\) by log-concavity,
unless both vanish and the mean is already at least
two. Also \(P_0+P_1<1/2\). The mean is therefore
at least \(2-2P_0-P_1>1.25\), impossible. Splitting
cannot increase success. Repeated splitting converges
to Poisson, giving the lower bound
\(e^{-\mu}(\mu+\mu^2/2)\), increasing for
\(0\le\mu\le1.2\). Evaluate at the lower mean and
subtract the same execution, gate and sampling charges
and the whole ordinary contamination bound.

| Fields | Composite upper | 48 bits nominal | 48 bits .99 | 47 bits .99 |
| --- | ---: | ---: | ---: | ---: |
| Twelve single forms | .088118 | .477846 | .476449 | .476449 |
| Twelve plus −68 | .058304 | .507659 | .506263 | .506262 |
| Increasing through 41 | .055237 | .510727 | .509330 | .509329 |
| Increasing through 43 | .044546 | .521418 | .520021 | .520021 |

The [two adaptive affine sums](gfn_theta_line_circle_sketch.md)
cover up to three marks at .551302 for twelve forms
and .99 density. Their second answer depends on the
first and they can visit 13,981,014 slots.

## Price and validation

Use 75 days for generation, sampling, checkpointing,
incidents, retries and handoff, plus a [generic price](gfn_theta_line_linear.md#price-and-reproducibility)
of twice 6.6899224 ms per operation. A full proof
attempt and a separately implemented replay each
cost 7,390,834.534344016 seconds at this tariff.

| Proof attempts | Attempts, replay and reserve in T4-years | Seconds left in one year | Seconds per raw slot at zero fixed cost |
| ---: | ---: | ---: | ---: |
| 1 | .673742 | 10,295,930.931 | 1.227370 |
| 2 | .907944 | 2,905,096.396 | .346314 |

With equal rates in the independent comparison and
the same debits, reaching .500087571661 directly
requires 5,257,258 / 5,310,361 trials at nominal / .99
density. These cost 1,231,257.695553 / 1,243,694.493227
T4-years including a replay. Relative to this generic
nominal control, the one-attempt component alone is
1,827,492× smaller (99.999945% less). The two-attempt
component alone is 1,356,095× smaller (99.999926% less).
Neither includes extraction. All the field counts,
rank matching, summation, candidate recovery, extra
setup and validation must jointly fit the seconds left.
A literal Gaussian coordinate sweep alone has more than
\(2^{166096400}\) positions for a single physical norm.
The [compositum orbit count](gfn_theta_line_circle_orbit.md)
reproduces the Cartesian multiplicity. There is no
evidence for a cheap joint reader. **0% end-to-end
time saving, 1.0000×** against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_cofactor.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_pick.py
~~~

The [literal controls](gfn_theta_line_circle_pick.py)
passed 1,513 prime/discriminant checks, with 21 needing
the second class at −68. The progression checks covered
377 split composites including 13 repeats among 3,775
slot inputs, and 555 conditional sieves. A longer
progression of 11,765 had 8,463 hits left against a
bound of 8,839.913. All 383 small codes passed and
373 triples aliased a disjoint decoded support. There
were 4,530 relative endpoint checks and both physical
widths passed the boundary-address cases. An independent
review checked the cofactor, class and ordinary-square
arguments and the initial costs.

In 30 coupled small panels there were 90 occurrences
with 28 prime occurrences and four duplicate inputs.
All base-three decisions matched trial division. The
three wheels had zero, one and zero contaminated
panels. Among clean panels, 10 were blank, 11 had
one prime, seven had two and one had three. All 30
quadratic contractions matched direct sums. Both
decoders and the first-rank estimates passed on their
respective promised supports. These are arithmetic
controls, with no use of the small label rates to
calibrate the 100-million-digit population.

Parent pilots and checks through the first coupled
replay used .89 CPU / 1.00 elapsed M4 seconds, peak
21,954,560 bytes. A combined low-priority replay of
the four scripts including the affine and orbit checks
used .72 CPU / .74 elapsed, peak 23,904,256 bytes.
Small exploratory arithmetic and independent algebraic
checks were additional. No accelerator or cloud use.

## Follow-up protocol for residue projections

Can the joint coefficient be replaced by much smaller
joint products on the same progression, without querying
the nonlinear word? Include the −4 and −8 forms in
every group, and distribute the ten odd signs of the
twelve-form list cyclically into g groups. Test g from
two through ten. For each group ask only which residues
of the ranks modulo m are occupied. If a residue occurs
in all groups, recover the rank in the first such
residue by a single additional rank sum in one group.
Try powers of two m dividing n. Do not assume a limit
on the number of true prime marks.

Charge even one surviving full composite, and every
nonsquarefree survivor in each group. For any choice
of one witness per group at a common residue, partition
the groups by equality of their chosen ranks. For two
or more distinct ranks, test a mixed large sieve with
the harmonic product for each union of signs and a full
simplex. Sum over all partitions excluding the single
block. Require .500087571661 at .99 after all debits,
first for two balanced groups with \(m\le2048\), then
minimize the peak group size at the cost of more bins.
Compare against a naïve product of list sizes, and
test an upper bound with no repeated product work.
Check all possible witness configurations on tiny
boards for blank, same-residue aliases, repeated marks,
multiple primes, and more than one mark at a residue.
Retain a cross-field square control. Record CPU time
and report the actual extraction problem at the end.
