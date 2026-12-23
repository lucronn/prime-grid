# The effect of omitting a small window of the anchor

## Protocol · 2026-12-20

The [cell construction](prime_norm_cell_pulses.md)
can synthesize nonconstant responses entirely
from low target data. Challenge arbitrary predictors
that use much more. Keep the two paired TF25
rows with shared slope, full support, zero
historical exclusions and the original proof
budget. Give away the full slope, independent
coins and all retained input bits. Optimize the
probability of choosing a prime, and separately
the probability of matching the required responses.
No charge for algorithm complexity in these upper
tests. No extra labels, prime-rate fitting or GPU.

* Hide 25 consecutive raw bits at a fixed location
  per anchor. Test both endpoints of the word and
  a uniform bound at every interior location.
  Use simultaneous prime counts of \(s\) shifts
  by the additive large sieve for \(2\le s\le32\).
  For a non-endpoint, group the shifts by
  differences from the smallest one. Include
  the factor from extending the visible input
  intervals and compare to treating the hidden
  completions as independent. Use a discrete
  convex envelope for the best list of \(m\)
  guesses and compare with the second moment.
  Require a one-guess upper below 100 times
  the GRH lower unselected prime rate, even for
  an arbitrary predictor, and at least 100,000
  guesses for half odds when the top block is
  omitted. Check the exact neighboring list
  thresholds within these moment bounds.
  Include ordered guesses with only failure
  feedback and arbitrary extra binary answers.
* For any nonzero fixed binary functional of one
  exact 44-bit answer, hide just the leading
  25 bits of that row, granting even the other
  complete anchor. The prime-researcher predicts
  error above .19932 using the two-completion
  variance of the conditional mean. Test one
  missing top bit and any single fixed missing
  bit. Include the exact shared clip in a separate
  version by hiding a band of the smaller anchor.
  Couple prime and ordinary norm parities before
  taking any credit. Check recovery of both
  44-bit words together by the actual decoder,
  aiming at joint error above .58 with the top
  25 bits hidden on both rows.
* Independently reproduce the prime-researcher's
  miniature \(127+96(a+i(127+b)),\ i=0,3,\ b=0,1\),
  with \(a=l+4096x,\ 0\le l<4096,\ 0\le x<32\).
  Expect 92,367 norm XOR and 84,631 prime XOR
  Bayes errors among 262,144 draws, and 14,522
  different outcomes under coupling. Check
  conditional prime-count moments, dependence
  of slots and the omitted-bit role against
  exact integer tables. Use new short panels for
  arbitrary block locations, every order up to
  the number of hidden completions and every
  list size. Test grouping by positive shifts,
  zero or repeated shifts, the missing factor
  in the unrestricted sum, the moment envelope
  and the cost of assuming gaps stay distinct
  without restricting their size. Reject a
  proposed identity after one discrepancy.

Price only the work justified by the observation
model. Keep adaptive high-precision calculations
outside its scope if they obtain additional data.
Use a single offline low-priority M4 thread.

### Refinement after the grouped tests

The end-window moment method excluded 157,988
guesses while the direct interior treatment
excluded 109,862. The prime-researcher proposed
removing this gap by a Selberg square with level
\(2^{82900000}\) and a mean discrepancy bound
for the missing digit interval over odd moduli.
Use \(m/\varphi(m)<30.87\). Check the uniform
cost with \(s=32\), the position split at
\(U=K2^{-270000}\), both coefficient norms and
the available margin in the simpler rational
moment cap. On small panels check the Selberg
weights and lcm sum exactly, compare the Fourier
discrepancies, and include an even-modulus
counterexample to the no-pole assertion.
Use the worst moment inflation at every order
and retain earlier results for comparison.

The first scalar replay also showed that the
upper endpoint needs rounding from the negative
character bound. Use 2,143,504 live positions
in the adverse upper estimates.

### Sharpening the uniform test before local verification

Use the agent's order-dependent level
\(\log_2 Z=\lfloor(166096820-27(9s^2+3s)-6000)/2\rfloor\)
and position split at \(K2^{-243s^2-3000}\).
Check the uniform Selberg error below \(K2^{-1469}\)
with elementary rational log bounds. Compare missing
windows of length 20 through 25 and require the
100-fold exclusion at length 21, including a
control at 20. Compare the same discrete tangent
summed over both rows and a refinement multiplying
failure probabilities after clipping each row's
moment excess. The latter should exclude at least
160,552 guesses for the 25-bit window, even if
the allocation uses the visible input. Exercise
all allocations and clipped cases on a small
rational grid. Keep the direct tangent thresholds
and any sufficient improved thresholds distinct.

## Result

If **any fixed window of 25 consecutive bits**
is hidden in each of the two anchors, the
probability of selecting a prime in one proposal
is below **.000010074**. Even 160,552 choices
on that same draw give probability below .50.
The selector can see every other anchor bit,
the whole slope, independent coins and unlimited
computations on those inputs. The upper bounds
are unconditional. Compared to the unselected
rate under Dirichlet GRH, the one-guess upper
is below **75.153-fold**. Hiding 21 consecutive
bits still excludes 100-fold enrichment.

On the same hypothesis, if just the top 25 bits
of one anchor are hidden, even one prescribed
nonzero linear bit of its exact 44-bit answer
has prediction error above **.19932297**.
This latter result also admits a version with
the precise shared clip. The hypothesis enters
through the actual prevalence and moments of
prime flags. No independence of prime flags is
used. These results concern specified omissions
of input information. Readers using arithmetic
on all anchor bits remain possible.

### The observation and selection model

Use the [paired TF25 law](prime_norm_cyclic_guards.md)
with \(k=166096420,\ K=2^{k+400},\ J=2^{k+368}\),
\(n=2^{22}-1,\ X=2^{2k}\).
The two rows have independent anchors \(a<K\)
and a shared slope word \(b<J\). Each physical
label is \(A_0+m(a+i(\Delta_0+b))\) with all
primes through \(2^{25}\) on the step and none
on any label. The step satisfies
\(m/\varphi(m)<30.865\) by the [wheel product](prime_norm_split.md).
Use no historical exclusions. Set \(P=2^t\)
with \(20\le t\le25\). At each row choose a
window starting at bit \(j\), counting from zero.
The locations may differ and may depend on the
slope. Hold them fixed before seeing the anchors.

Put \(B=2^j,\ U=BP\). The visible base \(a_0\)
is uniform over \(a_0<K,\ a_0\bmod U<B\).
The hidden word \(x<P\) is independent uniform,
and \(a=a_0+Bx\). Given the visible data let
\(Y_i\) be the number of \(x\)'s making a
particular row and slot prime. A menu of \(g\)
positions has success probability at most the
sum of the selected \(Y_i/P\). This includes
successive guesses with only success or failure
feedback by following the all-failure path.
Likewise \(j_0\) arbitrary extra yes/no answers
and one proposal give a menu of at most \(2^{j_0}\)
positions by taking all leaves. Full revelation
of hidden labels after each unsuccessful proposal
would be a different observation model.

### Sieve for simultaneous shifted labels

At one slot fix \(s\) different values of \(x\),
\(2\le s\le32\). Each prime \(2^{25}<p\le Z\)
forbids exactly \(s\) residues of the base for
simultaneous primality. The step and \(B\) are
units there and the nonzero differences are
smaller than \(p\). Every label exceeds \(Z\).
For squarefree \(d\le Z\) supported on these
primes write
\[
 f(d)=s^{\omega(d)}/d,\qquad
 h(d)=\prod_{p\mid d}\frac{s}{p-s},\qquad G=\sum_d h(d).
\]
Then
\[
       G\ge\frac{(\log Z)^s}{s!(m/\varphi(m))^s}.            \tag{1}
\]
Indeed the sum of \(1/(a_1\cdots a_s)\) over
\(a_1\cdots a_s\le Z\) dominates
\(\log^s(Z)/s!\) by the integral comparison in
each variable. Remove the small prime parts
of each factor, losing at most
\((m/\varphi(m))^s\). Group the rest by the
radical of the product. At each allowed prime
the local sum is at most
\((1-1/p)^{-s}-1\le s/(p-s)\) by Bernoulli's
inequality. This proves (1).

At either end of the word the visible bases form
one interval or one progression of power-of-two
step. The [additive large sieve](prime_norm_prefix_message.md)
bounds the fraction by \((1+PZ^2/K)/G\).
A first treatment at any interior uses the
differences from the smallest of the \(s\) values.
For fixed differences the base plus that smallest
shift is a unique ordinary anchor. Enlarge its
domain to all \(K\) anchors. There are
\(\binom{P-1}{s-1}\) gap lists. Dividing by the
visible count \(K/P\) costs
\(P\binom{P-1}{s-1}=s\binom Ps\), a loss of
\(s\) against the endpoint moment bound.
The unrestricted shifts still leave all labels
larger than the sieving primes.

### Removing the loss at interior windows

A prime-researcher proposed the following
uniform Selberg square. Choose
\[
 z_s=\left\lfloor\frac{k+400-27(9s^2+3s)-6000}{2}\right\rfloor,
 \quad Z=2^{z_s},\quad D=Z^2,\quad A=243s^2+3000 .
\]
For each odd \(d\le D\) let \(E_d\) be the
largest absolute difference between the number
of visible bases in one class modulo \(d\)
and \(K/(Pd)\). Then
\[
       \sum_{d\le D,\ d\ \mathrm{odd}}(3s)^{\omega(d)}E_d
                              < K2^{-1469}.                  \tag{2}
\]

For \(U>K2^{-A}\) use the \(K/U\) ordinary
intervals of length \(B\), giving \(E_d\le K/U\).
For integral \(v\ge1\), \(v^{\omega(d)}\le d_v(d)\)
by prime powers. The sum of this divisor function
to \(D\) is at most \(D(1+\log D)^{v-1}\).
Since \(1+\log K<2^{27}\), the exponent in
(2) relative to \(K\) is at most
\(2z_s-(k+400)+A+27(3s-1)\le-3000\).

Otherwise, in a class modulo \(d\) expand the
interval \([0,B)\bmod U\) in additive characters
on the progression of step \(d\). The constant
has count error at most \(1/P\). Pairing the
two signs of frequency and bounding the two
geometric sums gives
\[
 E_d\le1/P+\sum_{r=1}^{U/2}\frac{1}{2r\|rd/U\|}.
\]
Here \(\|\cdot\|\) is distance to the nearest
integer. There is no pole for odd \(d\).
At \(q=U/\gcd(r,U)\), the nonzero fractions
over a full period have reciprocal-distance sum
at most \(2q(1+\log q)\). Sum complete and
partial periods to obtain
\(\sum E_d\le D/P+(D+U)(1+\log U)^2<2^{60}(D+U)\).
Also \(dE_d\le2K\). By Cauchy–Schwarz the square
of the left side of (2) is bounded by
\[
 (1+\log D)^{9s^2}\,2K\cdot2^{60}(D+U)
       < K^2 2^{243s^2+62-A}=K^2 2^{-2938}.
\]
The harmonic sum estimate here follows by
dropping the product cutoff in \(d_{9s^2}/d\).
This proves (2) everywhere.

For completeness, for each visible base let
\(W\) be the product of the \(s\) shifted labels.
Majorize the survival indicator by
\((\sum_{d\mid W}\lambda_d)^2\) on the squarefree
support above with \(\lambda_1=1\).
The main quadratic form in the average is
\[
 \sum_{d,j}\lambda_d\lambda_j f([d,j])
    =\sum_r h(r)^{-1}\left(\sum_{r\mid d}\lambda_d f(d)\right)^2 .
\]
This follows from \(1/f((d,j))=\sum_{r\mid(d,j)}1/h(r)\).
Use inner sums \(\mu(r)h(r)/G\); inversion gives
\(\lambda_1=1\), main term \(1/G\), and
\[
  |\lambda_d|=\frac{h(d)}{G f(d)}
        \sum_{\substack{j\le Z/d\\(j,d)=1}}h(j)\le1 .
\]
Indeed \(h(d)/f(d)=\prod_{p\mid d}(1+h(p))\),
and multiplying out gives distinct terms of \(G\).
At an lcm \(l\) there are at most \(3^{\omega(l)}\)
ordered pairs and \(s^{\omega(l)}\) forbidden
residues. Thus the total remainder before
normalization is bounded by (2).

Consequently for each slot, conditional on any
slope, the following holds at **every fixed
window position**:
\[
 E\binom{Y_i}s\le \binom Ps \eta_s,\qquad
 \eta_s=(1+2^{-700})s!\left(\frac{30.865}
                               {z_s\cdot .69314718}\right)^s .       \tag{3}
\]
Indeed the additive error after dividing by
\(K/P\) is below \(2^{-1469+t}\), and the
base of the power exceeds \(2^{-21}\). The
replay checks all exponents and rational
rounding for \(s=2,\ldots,32\).

### Turning the moments into proposal ceilings

Let \(T_s=2n\binom Ps\eta_s\). For any integer
\(j\ge s-1\) and integer \(Y\ge0\), convexity gives
\[
 Y\le j+\left(\binom Ys-\binom js\right)/\binom j{s-1}.
\]
Sum this over the \(g\) selected slots, then
bound their positive moment sum by that on
all slots before taking expectations. This
allows arbitrary ranking on visible data.
The bound on success is
\[
  \frac{gj}{P}+\frac{T_s-g\binom js}{P\binom j{s-1}}.          \tag{4}
\]
Use the largest \(j\) with \(g\binom js\le T_s\),
capping at \(P\), and minimize over \(s\).
The straight segments between binomial values
give precisely this inverse. The replay brackets
the crossing by integer search with exact rational
arithmetic.

| Bound at 25 missing bits | Best one-guess upper | First list size still allowed by (4) |
|---|---:|---:|
| End-window direct sieve | .0000101120 | 157,989 |
| Interior via gap lists | .0000118074 | 109,863 |
| Uniform Selberg | .00001007357 | 158,823 |

The first two rows use \(Z=2^{83048000}\),
31 and .69314. For the last row the second
moment by itself gives .00219630. Order 17
at \(j=338\) gives the one-guess bound. For
158,822 and 158,823 choices the order-five
bounds at \(j=105\) are .4999976684 and
.5000001956 respectively. A 17-bit auxiliary
reply gives at most 131,072 choices and
probability below .428487. For one proposal,
at least 18 additional binary answers are
necessary within this observation model.

For a stronger list bound, condition on the
slope. Define for the two rows
\[
 a_i=\frac{\sum_{\rm row\ i}\binom{Y}s}{P\binom j{s-1}},
 \qquad \alpha=\frac{T_s}{2P\binom j{s-1}},\qquad
 d_i=\frac{g_i}{P}\left(j-\frac{j-s+1}s\right),\quad d=d_1+d_2 .
\]
Take a menu padded to \(g=g_1+g_2\) positions,
so \(d\) is constant. Its allocation may use
both rows' observations. Given those observations
the hidden words are independent, so failure
is at least \(\prod_i(1-a_i-d_i)_+\). For \(d<1\)
this is at least
\[
              (1-d)\prod_i(1-a_i/(1-d))_+ .
\]
Each factor on the left dominates
\((1-d_i)(1-a_i/(1-d))_+\). The \(a_i\)
are independent before the allocation at fixed
slope, and \(E a_i\le\alpha\). When \(d+\alpha<1\)
the resulting success upper is
\(d+2\alpha-\alpha^2/(1-d)\).
At \(s=5,\ j=103\) it gives .49999867091
for 160,552 choices and .50000113101 for
160,553. This proves the necessary size
**160,553**. It gives no algorithm achieving
half odds with that list.

For an enrichment comparison the [Dirichlet
GRH rate](prime_norm_split.md) of one unselected
slot is at least \(u=.2811038975/2^{21}\).
Divide the one-guess upper by \(u\).

| Hidden bits | Moment | Pivot | Enrichment upper |
|---:|---:|---:|---:|
| 20 | 11 | 17 | 121.882 |
| 21 | 13 | 28 | 99.753 |
| 22 | 15 | 49 | 87.236 |
| 23 | 16 | 90 | 80.474 |
| 24 | 17 | 173 | 76.955 |
| 25 | 17 | 338 | 75.153 |

These ratios are ceilings. No enrichment was
measured on actual target labels. For 20 bits
the calculation by itself leaves 100-fold open.

### Comparing with the exact outputs

Assume Dirichlet GRH for the remainder of the
probability calculation. Put
\[
 v=.2811039304/2^{21},\quad c=.0790194197/2^{42},
 \qquad \epsilon=8.4\cdot10^{-9}/2^{21}.
\]
These are the [single, distinct-pair and false
mark uppers](prime_norm_shared_phase.md).
The two 44-bit field words identify singletons
and unordered pairs uniquely including their
addresses. From a predicted word use that
decoder to propose a slot. On a genuine count
of one or two and no false mark, a correct word
then finds a prime. The per-row probability
of these counts is at least \(p=nu-n(n-1)c/2\).
For the first nonempty of two rows the credited
event has probability at least \((2-nu)p\)
by the shared-slope calculation, which conditions
on slope before averaging the second moment.
Subtracting the false-mark debit and the
single-guess ceiling \(b_*\) from (4) gives
\[
 \begin{aligned}
  \Pr(\text{error on one full word})&\ge p-n\epsilon-b_*>.40415884,\\
  \Pr(\text{at least one wrong word})&\ge (2-nu)p-2n\epsilon-b_*
                                      >.58110089.
 \end{aligned}
\]
Here the 25-bit windows in the two anchors
may occupy different positions.

### One prescribed scalar and the shared clip

The prime-researcher supplied an independent
test for each nonzero binary linear functional
of the true field word. The [circle character
bound](prime_norm_one_index.md) gives 2,050,800
through 2,143,504 live slots. Indeed the transform
has magnitude below 92,705 and equals one modulo
four, so its lower endpoint is at least −92,703.
The two nonphysical indices may remove zero,
one or two live positions. Write \(I\) for
the number left. The functional is fixed before
the draw.

Hide the top 25 bits of one anchor and grant
everything else, including the full other row.
Let \(Z\) be the conditional expected number
of primes on the \(I\) live slots. Expand
\(E Z^2\) by taking two independent completions
of the hidden word at the same visible data.
For different slots and any such shifts the
[translated endpoint argument](prime_norm_wheel_carries.md)
gives upper \(c\) averaged over visible words
and slope. For a repeated slot and different
shifts, no gap prime lies outside the wheel,
so the additive sieve gives
\(\eta=5.801\cdot10^{-13}\). For an identical
shift and slot use \(v\). Therefore
\[
 \operatorname{Var} Z
 \le I^2(c-u^2)+I(\eta-c)+Iv/P <.000001232835 .
\]

Let \(q_*\) be the conditional probability that
the prime count is odd. Then \(q_*\le Z\) and
\(E q_*\ge Iu-I(I-1)c\) by crediting singletons.
The minimum prediction error on this bit is
\(E q_*-E(2q_*-1)_+\). For \(\mu=E Z<1/2\),
\((2Z-1)_+\le(Z-\mu)^2/(1-2\mu)\).
Thus the advantage over always reporting zero
is at most .000002898292. The probability of a
discrepancy between ideal prime parity and the
true norm parity is at most \(I\epsilon\).
The resulting **true** scalar error exceeds
.19932297.

With only one hidden top bit the Bayes error
is \(E q_*\) minus the probability both choices
have odd prime count. Charge the latter by
\(I(I-1)c+I\eta\), giving true error above
.1222136. For any one fixed hidden bit extend
the bit-zero anchors to all \(K\) anchors,
keeping the positive power-of-two shift. This
costs a factor two on the cross term. The
expanded second anchor is below \(2K\), within
the endpoint margin. The error is at least
\(Iu-3I(I-1)c-2I\eta-I\epsilon>.0396614\).
Thus on the raw Boolean input every anchor
coordinate has influence above .0793228:
a fair missing bit has half that disagreement
probability as error. A randomized reader
with the same coins on neighboring inputs
either inspects the differing bit on both
paths or cannot distinguish them. If its
error is \(\delta\), each unprovided bit must
therefore be inspected with probability at
least \(.0793228-2\delta\). After all targets
through depth \(k\) this still demands over
8,800,000 distinct raw anchor bits on average
for exact evaluation. The bit count permits
fast parallel word operations.

For the exact shared clip reveal the top 32
bits of each anchor. If they differ, reveal
the larger anchor completely, and hide just the
next 25 bits of the smaller. The endpoint of
the clip is now known exactly. Conditional on
these leading words, fixing the hidden values
leaves an interval of length \(K'=2^{k+343}\).
The [two-endpoint count](prime_norm_prefix.md)
has single error at most \(2^{-314}\). In
the pair proof the frozen index has fewer
than \(K'+nJ\) values, giving second error
\(2^{k+29}(K'+nJ)/(K'J)<2^{-291}\).
The fixed-gap sieve ratio is \(2^{-763}\).
The cofactor tail still fits because the extra
rounding term is at most \(2^k/K'\). All
constants above are checked with these larger
errors. The smaller row's functional, or a
fixed XOR using a nonzero projection on both
rows, therefore has error above .19932297
after accounting for the equal-prefix event.
For a fixed row alone charge just the probability
that it is smaller with unequal prefixes,
giving error above .09966148. This clip variant
concerns scalar prediction. The earlier menu
bound used no such extra endpoint.

### Verification and cost

Use [the offline replay](prime_norm_hidden_window.py)
with the [single-thread command](prime_near_stream_order.md)
substituting this filename without arguments.
The local FLINT and independent positive-norm
calculation reproduced the prime-researcher's
92,367 norm and 84,631 prime XOR errors over
262,144 draws. The two outcomes differed 14,522
times. Every one of 8,192 contexts had both
answers. The conditional count variance was
.00723589734, with squared-count numerator
\(705313+643524=1348837\). The prime-error
inequality yielded .29004013 before the coupling
debit. These reduced labels are arithmetic
controls only.

The replay also verified 50 grouped shift counts,
200 menus, 1,560 tangent inequalities, 294
individual sieve checks, 27 dual coefficients,
21 Selberg squares, 336 lcm remainder bounds,
200 Fourier discrepancy comparisons and 9,295
row allocations. Ignoring the enlarged domain
failed 16 comparisons, independence failed
all 50, five even-modulus examples gave poles,
and ignoring clipping failed 3,832 allocations.
Three low-priority M4 invocations used 1.06 CPU
seconds, 1.11 summed wall seconds and 41,615,360
bytes peak RSS. Additional agent controls separate.
No GPU, cloud or target labels.

The [paired proof budget](prime_norm_cyclic_guards.md)
retains over \(2^{k+377}\) eligible prime anchors
per slot and slope under Dirichlet GRH. Its
.57910896 floor for two exact timely answers
allows 16,082,413–17,631,792 seconds after
reserve, input, visits, setup, deterministic
proof and independent signed replay. The upper
bounds above grant free proposal verification.
No annual evaluator follows from them.
