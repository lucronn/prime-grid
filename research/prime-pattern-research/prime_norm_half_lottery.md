# Twenty-three scalar coefficients on one progression

## Protocol · 2026-12-19

Test whether the [TF25 prefix method](prime_norm_prefix.md)
can use a **single** full anchor and slope. Require
an explicit coefficient for each parity, including
every reply after deciding which interval to keep.
Use the [fixed residues](prime_norm_half.md) and
the sharper [prime moments](prime_norm_split.md).
Charge execution, any composite mark, repeated
prefix terms, proof distance and both verification
paths. The threshold is one half after debits.
The preliminary design calculations use only the
stated moment bounds and no fitted prime frequencies.

* First try randomizing a blocked progression of
  length \(2^{24}\). Shuffle 256 equal blocks.
  Check the success function at every odd-block
  count by two exact combinatorial methods. Compare
  independent assignment with sampling without
  replacement, and an unqueried last block with
  stopping on all even. Price the underlying
  [prefix reads](prime_norm_half_lottery_replay.py).
* Then replace the shuffled sets by ordinary
  progressions with the **same** stride. For
  \(R=2^t,\ M=2R,\ W=M2^{22}\), take one progression
  at capacity \(W\). At probe \(i=1,\ldots,h\)
  choose a uniform independent \(r_i<R\) and take
  the \(b_i=2^{23-i}\) slots \(r_i+Mj\). Test
  \(t=10,\ldots,26\), including the projected
  crossing at 12, and compare 6, 8 and 10 probes.
  Search all cutoffs through 23 at each size. Use
  the same constants throughout. Require a lower
  bound using only unconditional first and second
  moments on the parent progression.
* Compare a union bound using the excess over
  nominal mean counts with an induction tracking
  the excess of the conditional union probability.
  Check rational bounds, the direction of every
  second-moment coefficient, residual costs and
  every possible bisection depth. Test correlated
  finite column populations and a counterexample
  to multiplying unconditional success rates.
  Check the actual Euler series, earlier terms,
  overlapping samples, all-even stopping, odd
  descent and false marks against independent
  [small-label arithmetic](prime_norm_half_lottery_stride_replay.py).
  Compare a variant that halves the number of
  positions by doubling the stride at each split.
  Count both coefficient calls and their actual
  term counts. No production search.


### Additional tests after the algebraic audit

At each step try also a covariance bound on the
previous union and the current average prime count.
An independent calculation predicts a crossing
even at \(t=11\). Check monotonicity on the full
possible interval before using a lower mean in
the variance bound. As a second design, keep the
original stride at capacity \(2^{22}\) and translate
each origin by a small multiple of the **anchor**
step. Price the new same-slot pairs by the
[large sieve](prime_norm_prefix_message.md).
Keep both variants subject to the identical
one-year test.


### Follow-up after the first shared-stride replay

Test whether charging the joint error over all
later nested rectangles helps at \(t=10,11\).
Compare coincident origin ranges with ten disjoint
ones. Also test the corresponding 22-reply
schedule even with correct mark identification
on every nonempty sampled arm, using free proof.
The test concerns the stated sampling scheme only.
Check the closed second moment of the aggregate
against a direct sum over all ordered rectangle
pairs and the exact union expansion on tiny inputs.

## Result

One long progression with a single full anchor
and slope suffices for a conditional net floor
above **.51135841**. Use ten independent 17-bit
choices of where to start. All 8,380,416 selected
positions are distinct. The reader needs at most
**23 scalar coefficients of one binary series**.
This includes finding an individual candidate.
With just ten 10-bit choices the same construction
gives **.50365900**. A 22-bit schedule of this
particular shape has success below **.489924**
at ten bits per choice even if every nonempty
arm succeeds and proof costs nothing.

These are selection bounds under Dirichlet GRH,
zero prior exclusions and the stated cost model.
The size of the parent progression is used to
prove the bounds. The method needs only the sampled
parts of it. No demonstrated algorithm yet supplies
the 23 coefficients at the required price.

### Why change the block sampler?

Cut \(2^{24}\) successive positions into 256
equal blocks and permute the blocks uniformly.
Use the first 64 as a group, the next 32 as a
group, and continue through one. Stop at the
first group with odd total and locate a hit in
it by parity bisection. On all even, optionally
descend the next block without testing its root.
This costs at most 23 Boolean replies. A single
Boolean reply can need many physical prefixes.

For \(w\) odd blocks, the probability of missing
every tested group is the degree-\(w\) coefficient
of
\[
 (1+z)^{129}\prod_{a=1,2,4,\ldots,64}
        \frac{(1+z)^a+(1-z)^a}{2}
\]
divided by \(\binom{256}w\). For the optional
block reduce 129 to 128, crediting only an odd
last block. The numerator for the first rule is
\(\big[\binom{257}{w+1}-(-1)^j\binom{128}j\big]/256\)
where \(j=\lfloor(w+1)/2\rfloor\). This follows
by summing the geometric progression of the
128 products with exponents \(0,\ldots,127\)
on \(1-z\). For the second rule replace 257
by 256 and use the correction only for odd \(w\).

The [independent replay](prime_norm_half_lottery_replay.py)
verified all 257 values of both rules and fit
the lower quadratic \(aw-bw(w-1)\) through three
and four odd blocks. For seven groups the
coefficients are \(384737/1101056,34321/688160\).
For the extra block they are
\(3823/10880,3277/65280\). If \(Z\) counts
primes and \(J\) counts ordered pairs within
blocks, \(w\ge Z-J,\ w(w-1)\le Z(Z-1)-J\).
With the first two moment bounds below this
gives net floors .52565651 and .52837035.
The worst paths actually needed 270 and 271
distinct prefix endpoints with caching. This
motivates arranging each group as a progression
that can be read by one coefficient.

## A common stride

Take \(H=2k=332192840,\ X=2^H,\ K=2^{k+400}\).
Use \(m=2^{d+1}W_0\) for the [TF25 anchor
step](prime_norm_prefix.md), where \(W_0\) is the
odd primorial through \(2^{25}\). Use the [fixed
units](prime_norm_half.md), including three at
seven and two at five. For the principal design
set \(R=2^t,\ M=16R,\ W=M2^{22},\ J=K/W\).
Use \(t=10\) or 17. Independently sample one
anchor word \(0\le a<K\) and one slope word
\(0\le b<J\), uniformly. The ordinary low origin
\(A_0\) is as in the prefix construction with
the specified units. Put
\[
 A=A_0+ma,\qquad
 s=m\left(\left\lfloor\frac{255X}{256Wm}\right\rfloor+b\right),
 \qquad N_j=A+js,\quad 0\le j<W .
\]
In arm \(i=1,\ldots,10\) use a fresh uniform
\(r_i\in[(i-1)R,iR)\), a width \(b_i=2^{23-i}\)
and the labels
\[
               A+r_i s+l S,\qquad S=Ms,\quad 0\le l<b_i .
\]
Every slot index is below \(W\). Different
residues give disjoint sets. In the earlier
overlapping design take \(M=2R\) and use the same
range \([0,R)\) for every arm, independently.
That version can repeat positions. Both have
\(A<X/2^{26},\ S>(255/256)X/2^{22}-Mm\).
Hence \(0<A+r_i s<S\) in both designs, even
when \(A>s\).

Let \(E(q)=\prod_{j\ge1}(1+q^j)\) over the
binary field. For each requested prefix of
length \(u\) in arm \(i\), read
\[
   [q^{(A+r_i s+(u-1)S-7)/24}]
             \frac{E(q)^7}{1+q^{S/24}} .                     \tag{1}
\]
The [Euler and Jacobi identities](prime_norm_prefix.md)
give precisely the parity of ordinary positive
norm marks. There is no earlier term because
the origin is strictly below \(S\). Ask for
each entire arm until an odd one is found.
Within it, keep the left half if the prefix
through its midpoint is odd, otherwise keep
the right. The discarded prefix is always
even, so a single new coefficient suffices for
each decision. The final position is marked.
The path consumes \(i+\log_2 b_i=23\) replies,
or ten on the all-even stop. Test the one
proposal with the deterministic primary and
independent replay. An unsuccessful proposal
ends the attempt.

### Endpoints and supply

The parent satisfies \(W\le2^{49}\) in the
comparisons, \(WJ=K,\ mK/X<2^{-56}\). Thus
\(X/2^{27}<N_j<511X/512\). All labels clear
100 million digits. In the [two-endpoint prime
count](prime_norm_prefix.md) freeze \(a+j\Delta\)
at the first slot, writing \(\Delta=s/m\).
There are fewer than \(2K\) first indices and
each leaves an interval of slopes. The second
step \(m(j'-j)\) adds at most one prime above
\(2^{25}\), because \(j'-j<2^{50}\). The class
is reduced when the first label is prime, as
that prime exceeds the gap. Its extra totient
ratio is at most \(1+2^{-25}\). Within any one
column the multiplier is \(M(l'-l)\), supported
entirely on the original wheel. The first-slot
error is at most \(2^{-371}\), the additional
pair error is at most \(2^{30}2^k/J\le2^{-321}\),
inside the original \(2^{-180}\) relative slack.
Here and below averaging a pair includes the
random slope. The lower and upper single means
hold at each slope.

Set
\[
  L=2^{21},\quad u=.2811038975/L,\quad v=.2811039304/L,\quad
  c=.0790194197/L^2,\quad c'=c(1+2^{-25}).
\]
The [directed reciprocal bounds](prime_norm_split.md)
give single probabilities in \([u,v]\), distinct
same-column pairs at most \(c\) and general
distinct pairs at most \(c'\). There are over
\(2^{k+377}\) eligible prime anchors per slot
at every slope after the proof guard. No prior
exclusions are assumed. For ten arms, charge
the full 8,380,416 position occurrences even
when an earlier odd arm stops the search.
The [cofactor allowance](prime_norm_prefix.md)
is \(\epsilon/L\) per occurrence with
\(\epsilon<8.4\cdot10^{-9}\). The distance loss
for these independently preselected positions
is below \(2^{-60}\). The common execution
debit is .002002. The ambient row requires no
enumeration.

## Averaging the possible origins

Condition on the entire parent progression.
Let \(p_i\) be the fraction of available residues
in arm \(i\) giving an **odd prime count**, and
\(T_i\) the average prime count across the same
residues. Put \(x_i=b_i u,\ y_i=b_i v\).
For a count \(z\), its odd indicator dominates
\(z-z(z-1)\), giving
\[
 p_i\le T_i,\qquad x_i\le E T_i\le y_i,\qquad
 E p_i\ge a_i=x_i-b_i(b_i-1)c .
\]
Define \(D_i=T_i-x_i\). Direct expansion gives
\[
 E D_jD_k\le B_{jk}=
 b_j b_k(c'-u^2)+\frac{m_{jk}}R(v-c'),                  \tag{2}
\]
where \(m_{jk}=\min(b_j,b_k)\) for equal origin
ranges and zero for disjoint ranges. Indeed the
two rectangles have \(R m_{jk}\) identical
positions. All other ordered pairs use \(c'\).
Take \(\sigma_i=\sqrt{B_{ii}}\).

Conditional on the full parent, the sampled
residues are independent even when they may
coincide. The conditional success probability
through arm \(i\) is exactly
\[
 Q_0=0,\qquad Q_i=(1-x_i)Q_{i-1}+p_i-Q_{i-1}(p_i-x_i).
                                                               \tag{3}
\]
The last term is bounded above by \(Q_{i-1}D_i\).
Averaging first and multiplying the marginal
failure probabilities could give .875 success
where the true value is .5, for two equally
likely parents with every column empty or every
column occupied once.

### Charging all later errors together

Let \(C_i=1-\prod_{j\le i}(1-x_j)\), \(C_0=0\),
and \(\alpha_i=\prod_{j>i}(1-x_j)\) through the
chosen final probe \(h\). Unrolling (3) gives
a lower bound of \(\sum_i\alpha_i a_i\) minus
the expected sum of \(\alpha_j Q_{j-1}D_j\).
Expand \(Q_{j-1}\) about \(C_{j-1}\) by repeated
use of the exact recursion. Grouping by the
first departure gives
\[
 \sum_j\alpha_jQ_{j-1}D_j
 =\sum_j\alpha_j C_{j-1}D_j+
   \sum_i(1-Q_{i-1})(p_i-x_i)H_i,\qquad
 H_i=\alpha_i\sum_{j>i}\frac{D_j}{1-x_j}.
\]
Here \(E H_i\ge0\), so \(E(H_i)_-\le\|H_i\|_2/2\).
On negative \(H_i\) the corresponding product
costs at most \(x_i(H_i)_-\). On positive \(H_i\)
use \((D_i)_+(H_i)_+\) and Cauchy–Schwarz. Thus
a sufficient gross probability is
\[
 \sum_i\alpha_i\left[
 a_i-C_{i-1}(y_i-x_i)
 -\left(\frac{x_i}2+\sigma_i\right)
   \sqrt{\sum_{j,k>i}\frac{B_{jk}}{(1-x_j)(1-x_k)}}\right].
                                                               \tag{4}
\]
All coefficients of \(B_{jk}\) here are
nonnegative. The prime-researcher working on
the sampler derived this joint estimate. The
[rational calculation](prime_norm_half_lottery.py)
uses a backward sum and checks it separately
against the entire double sum. All square
roots are rounded up at 24 decimal places.

### Local controls and the shorter schedule

For a simple lower bound on (3) charge at most
\(E(D_i)_+\le(\sigma_i+y_i-x_i)/2\) after the
first step. Alternatively maintain
\(\|(Q_i-C_i)_+\|_2\le\tau_i\) with
\(\tau_i=(1-x_i)\tau_{i-1}+\sigma_i,\ \tau_0=0\).
Charge the simple term times \(C_{i-1}\) plus
\(\tau_{i-1}\sigma_i\) by Cauchy–Schwarz.

For the covariance control let \(Q=Q_{i-1}\),
\(C=C_{i-1},\tau=\tau_{i-1},\ z=E Q\). Since
\(E Q^2\le Cz+\tau\sqrt{E Q^2}\), put
\(r(z)=(\tau+\sqrt{\tau^2+4Cz})/2\). Then
\[
 E Q_i\ge (1-y_i)z+a_i-\sigma_i\sqrt{r(z)^2-z^2}.
\]
This follows by bounding \(E Qp_i\le E QT_i\)
and centering both factors. For a prior lower
bound \(F>0\) with \(F<C\), the square root
can grow from its value at \(F\) by at most
\(C(z-F)/\sqrt{F(C-F)}\). Indeed the derivative
of \(r^2\) is at most \(2C\) and the outer
square root is concave. The replay checks
\((1-y_i)\sqrt{F(C-F)}>\sigma_i C\) before
substituting \(F\). The first step has \(Q=0\).
With coincident ranges at \(t=11,h=10\), the
three local lower bounds after charges are
.49526647, .49961344 and .50008377. Formula
(4) gives .50255011.

For the shorter schedule set \(b_i=2^{22-i}\)
for up to 22 probes, allowing the origin ranges
to repeat. Even granting success on **any**
nonempty sampled column, its conditional hit
probability is at most \(T_i\). An upper bound
starts at zero and iterates
\[
          F_i=(1-x_i)F_{i-1}+x_i+(\sigma_i+y_i-x_i)/2 .
\]
This follows from (3) with the nonempty
indicator and \(0\le1-Q_{i-1}\le1\). It gives
.48992311 at \(t=10\) and .46720641 at 17.
This comparison only bounds the schedule with
these arm sizes and independently drawn origins.
It permits giving the remaining probes the
same origin ranges when there are more probes
than disjoint ranges.

### Moving only the anchor

A second construction keeps the original
capacity \(2^{22}\), original \(J=K/2^{32}\)
and unscaled stride \(S=s\). Start the arms at
\(A+mr_i\). The offsets are tiny compared
with \(K\), and the endpoint margins apply
even after translation. For two different
positions the frozen first index leaves a
contiguous slope interval, with the second
intercept shifted by \(m(r'-r)\). At a prime
dividing the position gap, the fixed label is a
wheel unit. The slope step therefore gives the
same bound \(c\). For the **same** position and
different offsets apply the [fixed-gap large
sieve](prime_norm_half_aliasloss.md) with
\(\eta=7.15\cdot10^{-13}\). The few extra
anchor indices at the top fit the original
size and distance margins. The version of (2)
for these origins is
\[
 b_jb_k(c-u^2)+\min(b_j,b_k)(\eta-c)
                      +m_{jk}(v-\eta)/R .
\]
Everything else, including (4), uses the
same arithmetic. This places all the starts
of the ten disjoint streams in an interval of
width below \(10Rm\).

## Probabilities, costs and checks

Each entry includes execution, proof distance
and ordinary composite debits. For the two
disjoint columns use ten arms. The supplied
digits are rounded down.

| Bits per choice | Same range, (4) | Disjoint stride, (4) | Disjoint anchor, (4) |
|---:|---:|---:|---:|
| 9 | — | .49969296 | .49964609 |
| 10 | .49821168 | .50365900 | .50359628 |
| 11 | .50255011 | .50628768 | .50620271 |
| 17 | .51092317 | .51135841 | .51089353 |

The disjoint stride design at 17 uses a parent
of \(2^{43}\) slots, with 41,524,221 packed
bytes for one anchor, slope and ten choices.
At ten bits it uses \(2^{36}\) ambient slots
and 41,524,213 bytes. The fixed-stride series
(1) can revisit prefixes. If arm \(i\) wins,
the largest total number of terms in the
requested sums is
\[
        \sum_{j<i} b_j+b_i\log_2 b_i+1 ,
\]
attained at the last position of that arm.
The overall maximum is 92,274,689. To visit
fewer terms, query the even-indexed positions
of the current odd sequence at each split.
If their parity is even, keep the odd-indexed
positions. In either case the new stride doubles
and the new start is below it. This uses at
most 23 individual coefficients with at most
\(2^{23}-1\) terms altogether. It changes the
denominator during descent.

Charge 75 reserve days, 10,800 setup seconds,
16–80 input seconds and .001 seconds per term,
including repeated visits. Use the [T4 primary
and independent signed replay](prime_cube_compact.md)
each at 546,863,877 squares at .0066899224
seconds and 761,534,917 linear operations
at zero to .001 seconds each. This leaves
16,112,821–17,635,955 seconds for the single
series or 16,196,707–17,719,841 seconds for
doubling. The allowance includes all remaining
generation, traffic, acquisition, selection
and retries. In the first case the 23 coefficients
have 194.59–212.99 hours each at equal cost.
Even the first coefficient has an index above
\(2^{332192830}\). A dense pass exceeds the
time budget. The [direct estimate](prime_near_precision.md)
remains 139,017–159,354 years for 50% under the
pilot extrapolation and survivor model.

Use the [single-thread runner](prime_norm_half_mix.md)
on the three linked scripts. The block replay
checked 86,016 subset orders, 1,024 arbitrary
occupancy paths, 280 physical sparse paths and
2,240 labeled paths. Composite marks changed
365 proposals. The [stride replay](prime_norm_half_lottery_stride_replay.py)
independently built the binary Euler product and
geometric expansion. All 4,032 signed label checks,
2,016 prefix checks and 44,352 overlapping-design
paths agreed. Keeping earlier terms gave 352
errors, including 48 forced by the predecessor
127. All 36 conditional product laws passed.
Sharing a residue across arms broke 32. Of the
ordinary proposals 35,260 were prime and 5,860
were composite in this deliberately small test.
The disjoint check verified 2,448 draws, 9,792
coefficient calls, 18 product laws and 21 sparse
physical paths covering all ten successful depths
and the stop. The [certificate replay](prime_norm_half_lottery.py)
checked 128 nested paths, 384 excess and expansion
identities and 512 stride-doubling paths. The toy
rates serve only to check the arithmetic.
