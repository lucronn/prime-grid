# Two binary replies on the same progression

## Protocol before the replay · December 21, 2026

Compare the [14-query signed tree](gfn_theta_line_circle_prefix.md)
and the [two-arm method on independent panels](prime_norm_window_wheel_panels.md)
with just one arm parity and a single 22-bit XOR
on the same \(2^{23}\) positions. Use the ordinary
parity of the [signed product](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read).
Choose a fresh random nonzero binary linear functional
s of the 23-bit address. The two arms are its value
one and zero. Choose arm one if its parity is odd,
arm zero otherwise. On the chosen arm read the XOR
of all marked addresses with one pivot coordinate
omitted, then reconstruct by the arm equation,
including the zero word. Allow one proof attempt plus
independent replay.

Use the gate transfer to independent Bernoulli marks
with the same total mean range, without requiring
an upper bound on group concentration, exchangeability
or randomness of the actual arithmetic labels. For
one, two or three marks the success weights should
be at least \(1,1/2,3/4\) over the random functional.
Ignore larger sets. Predict a lower bound
\[
                 e^{-T}(T+T^2/4+T^3/8).
\]
Minimize the symmetric expectation at equal fractional
probabilities or a certain slot. Check splitting for
maximal probability at most .4, then handle the small
cases directly. Require .500087571661 after charges
at .99 and nominal density. Compare fixed arms with
adversarial placements. Include an arm with two marks,
a triple, a blank and an odd false mark. Exhaust
small address sets and compare independent Bernoulli
controls, then transfer to physical-sized addresses
without building a full candidate.

Try representing each read as one coefficient at
the same index with a rank-linear polynomial in
\((1+q^R)^{-1}\), \(R=3H/16\). Verify all masks
on miniature systems including the pivot and omitted
diagonal. Test against literal sparse products.
Count individual binary endpoints if the evaluator
does not natively supply the 22-bit vector, including
the cost of both arm assignments, tensor or recurrence
expansion, and full formation of any unary input.
Report pricing and compare a packed one-pass control.
Check the Boolean polynomial width required for
the random split. Prefer symbolic reasoning, aim
at one low-priority M4 CPU second plus audits. No
target-size labels, cloud, GPU or fitting.

### Alternative constants before the support pilot

Independent review suggests splitting the largest
Bernoulli first. Bound the sum of the remaining odds
by two and compare adjacent probabilities in pairs.
Also test a fair bit choosing which side is queried
first. With a uniform functional try rewards \(1/4\)
at four and \(5/16\) at five on independent affine
positions, charging every affine parallelogram by the
four-slot sieve. Check all small dependent sets.

For an input-sparser version try uniformly selecting
s with Hamming weight h for h from one through 23.
Compute the exact separation profile over pair distances.
Use the identity that a split triple has exactly two
separated pairs. Prescribe a target pair separation r
and triple success \(3r/2\), charging any positive
distance shortfall on **actual pairs** via the original
arithmetic large sieve. This should allow cheaper masks
even for badly clustered predicted rates. Test every
profile breakpoint and \(r=1/2\). Keep r between .4
and .5 for the splitting inequalities, or prove a
suitable extension. Count the mask rational terms and
operator ranks, compare h equal to one with a uniform
split, and check a smaller h under the same costs.

### A single-coordinate transfer before replay

The Hamming pilot gives .505208 at weight three.
For just one uniformly chosen direction coordinate,
try an extra *marginal* condition from the arithmetic
sieve. Require the modeled marginal probabilities
to respect the true one-slot upper bound \(L/D\).
In particular this holds if the model is calibrated
to the true one-slot probabilities. Conditional on
k independent successes, sample k slots proportional
to their odds and condition on distinctness.
The maximum normalized atom is at most
\(m=L/((D-L)np_{25})\). Try the entropy defect
\(\sum b_j^2\le2\log(nm)\) for the binary biases.
A still simpler bound follows by testing the sign
score in its own bias direction on the positive
half only. Try \(\sum b_j^2\le nm/2\) by symmetry
and Cauchy–Schwarz. Charge any collision through
three draws, then the preceding splitting argument.
Test the same calculation at a fixed top bit, and
decide whether that single fixed contiguous arm can
pass using just the marginal bound. Test genuine
address counts and binary polynomial masks rather
than a lookup that assumes the marks are already
available. Include the cost of reducing the second
answer to separate binary endpoints.

### Additional controls after the first checks

The first address check incorrectly required wins
to equal the number of separated pairs. When the
pair contains zero and both are in arm zero, the
unseparated pair can return its nonzero position.
Verify the separation count independently and test
these extra wins. For one-coordinate arms try a
uniform first side with credit at **every** count k
by comparison with iid odds draws. Check derivative
signs and the transfer to 13 and 12 high bits.

Before pricing a vector operation try interleaving
the 23 lanes with one cyclic shift and a rational
input. For \(Y=(1+z)^{-1}\), work through degree
\(n-1\) with n a power of two. The vector with
coordinates \(Y^{2^j}+1\) should be obtained from
its copy at \(z^2\) plus one lane. Multiply by the
arm selector with the diagonal restored. Compare
an implementation using this lift with the separate
binary filters and prefix differences, including the
cost of producing the coefficient before any final
bit packing.

## Two answers with no assumption on the two arm means

Use \(d=23,\ n=2^d,\ Y=2^{25},\ D=.0224\cdot85849936\)
and \(L=1+2^{-128}\). Draw the [same uniform start](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
for \(N_i=1+H(1+3i)\) at \(0\le i<n\). The
\(nW\) inputs are distinct with \(W>2^{171700000}\).
Every prime factor exceeds Y. Call the parity of
the [signed count](gfn_theta_line_circle_euler.md#one-product-for-every-signed-read)
a mark. Pay .000291 once for any nonsquarefree
positive ordinary Gaussian count. Off that event,
marked positions are exactly prime positions.
The second answer needs only binary arithmetic.

Independently draw \(s\ne0\) in the binary address
space. Split ranks by \(s\cdot i\) computed modulo
two. Initially choose side one, optionally choosing
the initial side by a separate fair bit.

1. Ask for the parity of the marks on that side.
   If odd, keep it. Otherwise choose the other side.
2. Omit any coordinate p with \(s_p=1\). Ask for
   the bitwise XOR of the other 22 address bits
   of the marked positions on the chosen side.
   Fill in bit p from the side equation. Nominate
   that rank for the one deterministic proof.

A singleton in the selected side always works,
including address zero. A pair split across sides
always works. Three positions split across sides
also work, since the singleton side is odd and the
double side even. The algorithm need not know the
cardinality. The protocol extends [earlier arm
selection on separate panels](prime_norm_window_wheel_panels.md)
to the same progression with a random linear partition.

For uniform nonzero s each distinct pair separates
with probability \(n/(2(n-1))\ge1/2\). Every split
triple has exactly two separated pairs. Thus its
success probability is at least \(3/4\). With a
fair initial side and affinely independent positions
the induced labels have the distribution of iid
fair bits if s can also be zero. This follows by
the full rank of the position vectors augmented by
a constant. Removing s equal to zero can only
improve the credited split events. At four marks,
one of four must be on the initially queried side,
giving \(4/16\). At five either side can have just
one, giving \(10/32\).

Any affine dependence of four or five distinct
binary addresses contains four whose XOR vanishes.
There are \(n(n-1)(n-2)/24\) such unordered fours,
by freely choosing the first three in order. The
[mixed four-slot sieve](gfn_theta_line_circle_project.md#a-mixed-large-sieve-for-the-same-start)
charges at most \(24L/D^4\) per true prime four.
The debit for counting the extra credit on dependent
supports is at most
\[
       \frac5{16}\frac{n(n-1)(n-2)L}{D^4}
           \le.000013488623.
\]
Using only the first three sizes needs no such debit.

### Unequal independent probabilities

Let K count genuine primes and start with the
[fresh-column and independent terminal law](gfn_theta_line_linear.md#conditional-prime-model-and-the-number-of-replies).
For \(t=np_{25}\) assume \(t\le T\le1.2\), with
total mean T. Transfer a bounded function of K
to the independent comparison law at cost
\(1.2^2/(Y-1)\). All explicit arithmetic exceptions
are charged over the original uniform start, by
pointwise domination before this transfer. No
conditioning on an exception-free sample is needed.
For the lower bound through triples assign rewards
\(f(0)=0,f(1)=1,f(2)=r,f(3)=3r/2\), zero
afterwards, with \(.4\le r\le.5\). The five-size
version takes \(r=.5\) and adds \(f(4)=1/4\),
\(f(5)=5/16\).

Split a **largest** Bernoulli probability p into
two independent probabilities \(p/2\). Let \(P_j\)
be the count probabilities of all other variables.
Their sum of odds is at most two. For \(p\le.8\)
use \((1.2-p)/(1-p)\le2\). Otherwise their
total probability is below .4 and their sum of
odds is below \(2/3\). Their elementary symmetric
sums then give
\[
        (j+1)P_{j+1}\le2P_j .
\]
The change of expected reward is
\(p^2\sum_j P_j\Delta^2 f(j)/4\) for forward
differences. Through triples the four differences
are
\[
       r-2,\quad 1-r/2,\quad -2r,\quad 3r/2.
\]
In the five-size case they are
\(-3/2,3/4,-3/4,9/16,-3/8,5/16\).
Pair consecutive entries starting at zero to see
the change is nonpositive. Repeated largest splitting
sends the largest probability to zero, since each
step removes \(p^2/2\) from the sum of squares.
The product generating function tends to the
Poisson one. The resulting lower bound through
three is
\[
       e^{-T}(T+rT^2/2+rT^3/4).
\]
At \(r=.5\) the five-size rule adds
\(e^{-T}(T^4/96+T^5/384)\).
Both increase on the physical interval. For the
first the derivative after removing the exponential
is \(1-T+rT(1+T/4-T^2/4)>0\) on \([1.1,1.2]\),
and the other two terms increase individually.

Use t at nominal and .99 density, no prior exclusions,
the gate debit, .0040042001 execution loss, the
square debit, \(2^{-127}\) for the start and
\(2^{-128}\) for the mask draw. Drawing uniformly
from a choice of size m uses \(\lceil\log_2 m\rceil\)
bits, rejecting out of range up to 128 attempts.
Failure is below \(2^{-128}\). All scores below
include these costs. The three-size bound gives
**.52063755 / .51907319** and the fair orientation
through five gives **.52745273 / .52567862** with
the parallelogram debit. None requires group
concentration or a ceiling on individual rates.

## Three chosen coordinates suffice

Choose s uniformly among masks of Hamming weight h.
At distance j between ranks the probability of
separation is exactly
\[
 p_j=\binom{23}h^{-1}
             \sum_{a\ {\rm odd}}\binom ja\binom{23-j}{h-a}.
\]
For a proposed r use the same reward on K. At
two primes the possible shortfall is at most
\((r-p_j)_+\). At three it is at most **half**
the sum of these shortfalls over the three pairs,
so one full charge per pair suffices for both.
There are \(n\binom{23}j/2\) unordered pairs at
distance j. Each has true joint primality probability
at most \(2L/D^2\) by the mixed sieve. Deduct
\[
         \frac{nL}{D^2}\sum_{j=1}^{23}
                  \binom{23}j (r-p_j)_+ .
\]
The net lower bound is piecewise linear in r.
The [checker](gfn_theta_line_circle_half.py) tests
both endpoints and every breakpoint in \([.4,.5]\)
for all 23 weights.

| h | r | Pair debit upper | Nominal lower | .99 lower |
| ---: | --- | ---: | ---: | ---: |
| 1 | 2/5 | .178960 | .309784 | .308616 |
| 2 | 102/253 | .013009 | .476744 | .475563 |
| 3 | 76/161 | .005062 | .506661 | .505208 |
| 4 | 80/161 | .005578 | .514069 | .512517 |
| 5 | 2384/4807 | .000935 | .518409 | .516861 |
| 12 | 3712/7429 | .000135 | .520395 | .518832 |

At **three** the optimal breakpoint is \(p_6\).
Only distances one through five fall short, with
weighted deficit exactly \(15619/7\). There are
1,771 choices, each described by three bit positions.

To keep longer contiguous runs, take the highest
bit of s always set and only the next eight random.
Every pair differing in the top nine bits separates
with probability at least half. Charge a half-unit
deficit on every pair in the same \(2^{14}\)-slot
chunk. The debit \(n(2^{14}-1)L/(2D^2)\)
gives .50205619 / .50049184. Using just eight high
bits misses at .48190935. This comparison also needs
no restriction on individual probabilities.

## One coordinate with a marginal bound

For this section require each modeled marginal
\(\pi_i\le L/D\). The [one-slot sieve](gfn_theta_line_circle_project.md#a-mixed-large-sieve-for-the-same-start)
proves this for the true uniform-start marginal.
The extra requirement is that the modeled rates
respect that ceiling. The independent gate
comparison preserves each such marginal. This
condition replaces any assumption on how the mass
is arranged among the arms.

Given count k in the independent law, the marked
set has the distribution of k iid draws with
probabilities \(\nu_i\) proportional to the odds
\(\pi_i/(1-\pi_i)\), conditioned on distinct
positions. This follows by expanding the Bernoulli
product on a fixed set. Use
\[
 \nu_i\le m=\frac{L}{(D-L)t_{.99}}<4.694\cdot10^{-7},
             \qquad A=nm<3.937246.
\]
The checker uses this same stressed bound even
at nominal density. Pick the tested coordinate
uniformly from any fixed d' coordinates. For the
uniform sign cube X of all 23 bits put \(g(X)=n\nu_i\)
at the corresponding rank, and let b be the mean
of the selected signs under \(\nu\). Then
\[
 \|b\|^2=\mathbb E[g\, b\cdot X]
 \le\sqrt{\mathbb E[g^2]\mathbb E[(b\cdot X)_+^2]}
 \le\sqrt{A\|b\|^2/2}.
\]
Use \(g^2\le Ag\) and antipodal symmetry. Thus
the unconditional pair separation is at least
\(1/2-A/(4d')\). The positive-part argument is
tight at A equal to four for a uniform subcube
fixing two tested signs. The entropy alternative
\(\sum b_j^2\le2\log A\) follows from entropy
subadditivity and the binary entropy deficit
of bias b being at least \(b^2/2\). It is weaker
here.

Conditioning a pair to be distinct can only help.
Given a separated pair, a third draw avoids both
with probability at least \(1-2m\). Conditioning on
all three being distinct divides by a probability
at most one. The triple identity therefore permits
the common rate
\(r=(1-2m)(1/2-A/(4d'))\). Without a random
choice a single fixed bit can fail: putting the
entire mean in one side respects this marginal cap.
A pair then never separates. With uniform rates
on that side alone the count-one probability is
about .366 and accidental pair or larger decodes
carry no singleton guarantee.

### Every count with randomized orientation

For iid addresses and one tested coordinate with
one-side probability u, take the first side by
a fair bit. At \(k\ge2\) the probability of choosing
a singleton arm is
\[
       \frac{k}{2}u(1-u)(u^{k-2}+(1-u)^{k-2})
\]
for even k, twice that for odd k. For even k one
needs exactly one mark on the queried side. For
odd k either singleton side works. By convexity
of the powers for \(k\ge3\), and directly at two,
this is at least \((1-b_j^2)h(k)\), where
\[
      h(k)=k\,2^{1-k}(3-(-1)^k)/4 .
\]
Averaging gives \(f(k)=c h(k)\) for \(k\ge2\),
\(c=1-A/(2d')\). Use \(f(1)=1,\ f(0)=0\).
Replacing conditioned draws by iid ones costs
at most \(\binom{k}2 m\) by coupling. In expectation
this is at most \(.72m\).

The first two second differences are \(c/2-2\)
and \(1-c/4\). At even \(k\ge2\) the next pair
is \(-3c(k+2)/(4\cdot2^k),3c(k+1)/(4\cdot2^k)\).
The same largest-first splitting proves the lower
bound
\[
 (1-c)Te^{-T}+\frac{cT}4(3e^{-T/2}+e^{-3T/2}).
\]
It increases on \([1.1,1.2]\) for the tested \(c>.8\).
The second component before weighting by c has
derivative at least \((3\cdot.54\cdot.4-.8\cdot.2)/4\),
and the first at least \(-.2/e\).
The [independent implementation](gfn_theta_line_circle_half.py)
uses the weaker common cap at both densities.

| Coordinates eligible | .99 through triples | Nominal all counts | .99 all counts |
| ---: | ---: | ---: | ---: |
| 12 | — | .500268 | .498849 |
| 13 | — | .502368 | .500921 |
| 16 | .499696 | — | — |
| 17 | .500836 | .508297 | .506772 |
| 23 | .505593 | .513323 | .511732 |

Choosing among the top 13 keeps runs of at least
1,024 original consecutive ranks. The .99 threshold
is .500087571661. The advantage here is the simpler
mask on each of the same physical starts.

## Binary filters at one index

Use \(R=3H/16,\ t_i=H(1+3i)/16,\ z=q^R\) and
\(F(q)=E(q)\sum_{j\in\mathbb Z}q^{12j^2+j}\)
over the binary field. Work through \(z^{n-1}\)
in the masks, since \(t_0<R\). For each mask M
the coefficient at \(q^{t_{n-1}}\) of FM weights
slot i by the coefficient of \(z^{n-1-i}\) in M.
Write
\[
 Y=(1+z)^{-1},\qquad Y_j=Y^{2^j}=(1+z^{2^j})^{-1}.
\]
Through the cutoff \(Y=(1+z)^{n-1}\). Its terms
are all binary subset sums from \(0\) to \(n-1\).
The mask \(Y Y_j\) removes factor \(1+z^{2^j}\),
so it selects precisely those i with bit j equal
to one. For \(j\ne k\), \(Y Y_jY_k\) selects
the conjunction. A repeated bit requires only
one removal.

For desired side \(\beta\) define
\[
 A_\beta=1+\beta+\sum_{k:s_k=1}Y_k .
\]
The first reply uses \(Y A_\beta\) on the initial
side. On the chosen side use the vector with
components
\[
       Y\left(A_\beta Y_j+s_j(Y_j^2+Y_j)\right),
                      \qquad j\ne p .
\]
The diagonal correction replaces the spurious
second removal. For side zero combine the one
with the pivot term by \(1+Y_p=z^{2^p}Y_p\).
Thus that reversal of the pivot bit can be a shift
of the requested coefficient. The same formulas
work for either side queried first.

For a compact recurrence let the j-th component of
B be \(B_j=Y_j+1\). Write \(\mathcal S\) for a
one-lane shift toward higher indices with zero fill.
Then
\[
       B(z)= e_0\,z/(1+z)+\mathcal S B(z^2).
\]
Even cyclic shift works through the cutoff because
\(B_{22}(z^2)\) starts at \(z^n\).
The coefficient at positive k has ones in the
lowest \(1+v_2(k)\) lanes. Add the all-ones
constant to recover the vector of \(Y_j\), and
use its copy at \(z^2\) for the diagonal. This
is a small mask description. It still needs the
coefficient of the product with F.

### Counting the scalar operations

With an evaluator for arbitrary binary denominator
powers and shifts, the first parity uses h scalar
values. In the second reply use all unordered pairs
of distinct bits meeting the support of s, once
each. A pair involving the pivot supplies just the
other bit's lane. The h single-bit diagonal values
are already known if the first side was one. If it
was zero the shifted pivot is the only changed
single term, and its diagonal is omitted. The
total number of distinct shifted binary values is
\[
             h+h(23-h)+\binom h2 .
\]
At h equal to one this is 23, at three it is 66,
and at 23 it is 276. When the first side is one
and only **unshifted** values at the common index
are allowed, the complement second mask can require
\(23-h\) further single-bit terms. Indeed the
filters \(Y^j,\ 1\le j\le n\), truncated at
\(z^n\), are distinct-degree polynomials
\((1+z)^{n-j}\). Their coordinates on arbitrary
binary input words are unique. The shift identity
is what avoids that extra cost.

With only a [plain cumulative parity endpoint](gfn_theta_line_circle_endpoints.md#cost-of-a-difference-at-either-end)
the situation changes again. For a binary weight
sequence w the required prefix coefficients are
the differences \(w_i+w_{i+1}\) and the last
weight \(w_{n-1}\). This expansion is unique by
triangularity. At weight three and initial side
one, let the chosen bit positions be \(a<b<c\)
starting at bit zero. There are
\[
        V=n/2^a-n/2^b+n/2^c-1
\]
transitions of the split along consecutive ranks,
by counting the increments whose carry reaches an
odd number of chosen bits. The first and last
sides differ, and both sides have \((V+1)/2\)
runs. Every mixed edge is read for the first
parity. Every edge inside the selected side is
needed for the word since the pivot-deleted
addresses there are distinct. The final endpoint
is needed for the first parity. No other edge is
used. This gives \(n/2+(V+1)/2\) distinct ordinary
prefix bits. Even adaptively, flipping an unread
independent prefix in this set changes the first
parity or a required second bit on the realized
branch. This count applies to exact reproduction
of the two replies for arbitrary mark tapes.

Over all 1,771 masks the minimum, mean and maximum
are **4,194,307 / 5,108,477.36 / 8,388,607**.
The two-answer rule is expensive under this access
model. With direct access to individual labels a
1 MiB bitmap supplies every answer. One pass can
even keep just the parity of the first side and a
22-bit XOR accumulator for each side, 45 bits
excluding the current rank and mask. In that case
the old parity tree can also use one traversal.

## Cost and validation

Two native vector requests reduce sequential rounds
by 91.30% (11.5×) against 23 and 85.71% (7×)
against 14. The output stays at 23 binary bits.
At scalar prices the one-bit selector uses the same
number of terms as the 23 ordinary parities. The
three-bit selector uses 2.8696× as many. For
corresponding scalar prices \(p_1,p_2\) on the
single- and double-bit filters and p for an ordinary
endpoint, the three-bit plan is cheaper when
\(3p_1+63p_2<23p\) at equal overhead. A native
vector reader must price both coefficients, any
reuse, all data preparation and verification.

Keep the [same proof tariff](gfn_theta_line_circle_cofactor.md#price-and-validation)
of 7,390,834.534344016 seconds each for one
deterministic proof and independent replay and 75
days for generation and reserves. The reader and
all other excess costs must fit **10,295,930.931
seconds**. Before other costs this gives
5,147,965.4655 seconds per equal native reply, or
155,998.9535 per equal term at h equal to three.
The [shared section construction](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
still has exponentially many sections. The direct
same-family estimate is 1,231,257.695553 /
1,243,694.493227 T4-years. Credit 0% measured
saving and 1.0000× against the [matched campaign](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_half.py
~~~

The replay checked 205 largest-first Bernoulli
rows and 6,560 antipodal weight systems. It tested
154,076 independent affine decoding paths, separated
1,891 dependent sets and found 3,035 misses at a
fixed initial coordinate. Across 111,573 physical
address cases the guaranteed split counts agreed.
A first check assumed necessity of separation. The
corrected control also found 5,687 extra wins when
zero and the other mark both fell on side zero.
The scores give those no credit.

All 35,112 mask positions matched, with 25,676
errors upon dropping the diagonal. The interleaved
recurrence passed 8,680 full-vector coefficients
with 7,172 errors on the corresponding negative
control. There were 98 direct endpoint counts and
189 complete checks against actual small signed
products at \(H=160,640,1120\). These use arithmetic
fixtures only. A separate implementation checked
209,662 paths including dependent supports, 223
probability rows, all weight-two through weight-five
profiles, 65,805 antipodal systems and 990
binomial selection probabilities. It reproduced
the stressed scores independently.

The final M4 run used .55 CPU / .63 elapsed seconds.
Including the initial failure and extensions, 1.62
CPU / 1.76 elapsed, peak 23,134,208 bytes. The
sequence exceeded the one-second target including
pilots. Independent checks took .65 CPU seconds,
peak 18,464,768 bytes. Small exploratory arithmetic
was unmetered. No GPU, cloud, training or target
labels. Next try transporting the two dilated
masks through a dissection of the actual signed
product. Count the remaining independent sections
after cancellation before assigning any price to
the vector reader.
