# Approximating a group answer after seeing the directions

## Protocol · 2026-12-18

The [exact rank proof](quadratic_line_affine_rank.md)
covers a simultaneous binary expansion for all offsets.
Test a different question. After seeing all nonconstant
coefficients, allow an arbitrary low real rank answer
as a function of the two halves of a single random
offset. Each separated term uses arbitrary real functions
of the two words. Use the same original line, split at
41,694,290 low bits, and the 1,951,424-position first
query in the six-million plan. Compare the full
\(2^{21}\) dyadic first query. Include the affine
and four- or six-wise laws on identical raw populations.
Allow rank choices to use the sampled map. Keep a
fresh uniform intercept and charge the entire .000387
per \(2^{23}\) false-mark allowance where needed.

* Center the prime count and expand its normalized
  rectangular fourth moment across offsets. Check
  the cases of repeated addresses, two pairs, a
  parallelogram and independent addresses. For axis
  correlations use a prime density cap .00000224
  on either half via the one-dimensional Selberg
  bound at 20 million bits. Try a second uniform
  Fourier cap at 800,000 bits to bound the mean
  square of the pair correlations. Charge all three
  pairings and the additive excess from the
  [energy bound](quadratic_line_energy.md).
* Use the moment to bound the squared norm captured
  by the leading real singular modes. Test half
  relative mean-square error in the centered count,
  rounding the best real rank projection, and
  Boolean estimators of the ordinary mark parity.
  Check both the equal error allowance .0003306 and
  the entire first-query margin .007605 or .018504.
  Require a certified nontrivial rank floor. Price
  explicit factors transmitted per requested scalar.
* Test all flags of a four-element output space on
  four affine addresses and four independent draws.
  Use direct rectangular products and direct
  correlations. Check exact allocation formulas,
  arbitrary signs and constants, missed dependence
  cases, the paired shift and the centered subtraction.
  Compare the variance and Boolean inequalities
  by direct singular values on small controls.
  Use one low-priority thread and no fresh holdout,
  target powers, GPU or cloud.

### Refinement before replay

The prime-researcher proposed completing the normalized
flag matrix to a coupling of the two uniform marginals.
Test the resulting centered operator norm bound by
the maximum row or column density and use it in the
single-address term. Compare both orientations in
the numerical controls. Report the first allowed
rank as a necessary condition, giving every local
factor for free.

### Refinement after the two-by-two run

The centered two-by-two flag controls did not
distinguish all negative cases. Add all two-by-four
flags to test unequal axes. Verify the exact
rectangular expansion on these inputs after
discarding a row and a column of the Walsh transform,
including DC. Compare both axis-restriction moments
with the squared sums of squared coefficients.

Apply the prime-researcher's proposed deletion of
the \(K=2^{200}\) heaviest Walsh rows and columns of
the prime indicator. Charge the removed component
by its full variance and the remainder by the
fourth moment. Require the same Boolean threshold
test on the original flags. Check the projection
cost conditional on each fixed half-word and the
residual norm by orthogonal contraction. Compare
the real rank cost with a binary rank factorization.

### Second refinement before the extended replay

Test an ordinary exponential expansion of the
positive sieve, using the two-axis frame estimate
proposed by the prime-researcher. Take level
\(2^{10000000}\) and omit all sieve primes through
\(2^{160}\). Bound the Euler overhead using the
zeta function and elementary log sums. Aim at mean
below .006 and centered operator norm below
\(2^{-164}\). Remove singular values at least
\(2^{-75}\) from the prime matrix before selecting
the heavy Walsh rows and columns. Use positivity
to charge the removed energy and require an explicit
real rank lower bound above \(2^{100}\) for a
Boolean answer, allowing the entire error margin.
Test the singular energy and the two-axis frame
on small odd-denominator controls. Require an
example where a shared divisor of the translation
step invalidates the spacing assumption.

### Direct selector test after the spectral replay

Use the [split-prime reciprocal sum](quadratic_line_triple_sum.md)
in place of the elementary Euler cost to omit primes
through \(2^b\) for \(b=160,4096,65536,2700000\).
Test a 23-answer adaptive selector with one fixed
output slot on every leaf after conditioning on the
relative offsets and nonconstant coefficients. Bound
its **actual** prime probability by the sieve operator
norm and the sum of the leaf nuclear norms. Include
a binary-rank comparison and an interactive protocol
between the two halves. Test the leaf calculation
on every depth-two tree over a two-by-two word,
optimizing the translated mark independently per leaf.
Try to exclude Boolean answers of binary rank through
234,700 at the largest cutoff even with arbitrary
local computation and no prime-density assumption.

## An upper bound on the probability of selecting a prime

The [original line](quadratic_line_cubes.md) has
\(D=83388608\) offset bits. Split at \(a=41694290\)
low bits and write the integer index as \(x+2^a y\).
Use normalized counting measures on each axis.
An array \(F(x,y)\) represents the operator
\(v\mapsto\mathbb E_y F(x,y)v(y)\). Its squared
Hilbert–Schmidt norm is \(\mathbb E F^2\).
All ranks here are real unless explicitly qualified.

Condition on all nonconstant coefficients and on
the relative XOR offsets of the independent scans.
The remaining common offset is uniform on this
rectangle. Each possible slot is an XOR translation
of that offset, permuting the rows and columns
separately. Consider a selector that reads at most
23 Boolean answers and chooses a fixed slot per
transcript. For each answer on a branch assume
an extension to all offsets for which both outcome
indicators have real rank at most \(2^r\).
In particular this holds for a binary rank-\(r\)
answer, since there are at most \(2^r\) distinct
rows, also after complementing the output.

**At \(r=234700\) the prime probability is below
.482653.** This holds for arbitrary questions meeting
the rank bound, even inaccurate parity answers. It
requires no lower bound on prime density. Extra
access to the common offset for the final choice or
an unrestricted answer on a branch lies outside this
argument.

### A sieve with small operator norm

Use the [centered prime majorant](quadratic_line_walsh.md)
with \(Y=2^{10000000}\), dropping all split primes
through \(z=2^b\), \(160\le b\le2700000\).
Let \(S\) denote its nonnegative square and
\(\mu=1/G\) the constant term on the CRT period.
In the [ideal sum](quadratic_line_triple_sum.md),
remove both split Euler factors at all additional
omitted primes. This overcharges any divisor of
\(A\) already charged once. The reciprocal-sum
bound there gives
\[
 \mu\le\mu_b=
 \frac{9.636613\,\exp((\log(b/25)+E_b)/(1-2/B))}
 {.3115(10000000-20)\log2},\qquad B=2^{25}.
\]
The power of two in the column step is a unit at
every active prime.

Every nonconstant term in the rational Fourier
expansion is at a reduced odd denominator
\(d\le Y^2\) and has magnitude at most
\(\mu\prod_{q\mid d}6/(q-2)\le6\mu/(z-2)\).
It separates as two exponentials of frequencies
\(\theta\) and \(2^a\theta\). Both frequency lists
are distinct modulo one and have spacing at least
\(\Delta=2^{-40000000}\). The second list retains
the reduced denominators. On an axis of length \(m\)
the normalized Gram entry between distinct frequencies
is at most \(1/(2m\|\theta-\theta'\|)\). Summing in
each circular direction, the off-diagonal row sum
is at most \((1+\log(1/\Delta))/(m\Delta)<2^{-100}\).
Thus both synthesis operators have norm at most
\(\sqrt{1+2^{-100}}\). Inserting the diagonal
coefficients between them gives
\[
       \|S-\mu\|_{\rm op}
       \le(1+2^{-100})\,6\mu/(z-2)
       <\kappa_b=7\mu_b 2^{-b}.
\]
Subtraction here is of the CRT constant, including
its exact value on the finite interval. No array of
sieve coefficients needs to be generated.

### Charging every adaptive leaf

A leaf indicator \(H\) is the pointwise product of
up to 23 outcome indicators, so its real rank is at
most \(2^{23r}\) by multiplying separated forms.
Its nuclear norm is at most \(2^{23r/2}\sqrt{\mathbb E H}\).
The selected prime indicator on that leaf is bounded
by the corresponding translate of \(S\). Sum the
constant terms by leaf mass and use operator/nuclear
duality for the others. Cauchy over at most \(2^{23}\)
leaves yields
\[
       \Pr(\text{prime})\le\mu_b+
                \kappa_b 2^{23(r+1)/2}.
\]
A two-party protocol on the two offset words with
a fixed output per transcript and at most \(c\) bits
of communication has rank-one transcript rectangles.
Its bound is \(\mu_b+\kappa_b 2^{c/2}\). Condition
on independent coins to cover randomized protocols.

| Omitted bits \(b\) | Answer exponent \(r\) | Selector upper | Communication \(c\) | Protocol upper |
| ---: | ---: | ---: | ---: | ---: |
| 160 | 10 | .000028596 | 296 | .000028645 |
| 4,096 | 350 | .000732196 | 8,168 | .000733447 |
| 65,536 | 5,690 | .01171523 | 131,048 | .01173525 |
| 2,700,000 | 234,700 | .482653 | 5,399,976 | .483478 |

These results apply to a fixed translation of one
common offset per leaf. The communication bound lets
each side do arbitrary local work. The number of
exchanged bits alone is inexpensive at the modeled
hardware throughput. It is a restriction on information
flow across a specific cut.

## Approximating the first count or its parity

Here assume \(p=\mathbb E f\in[1.10,1.30]/W\),
\(W=2^{23}\), for the true prime indicator \(f\).
For any mean-zero function \(g\) let
\[
 C_g(x,y)=\sum_v g((x,y)+L_v),\quad
 J(g)=\mathbb E_{x,x',y,y'}g(x,y)g(x,y')g(x',y)g(x',y').
\]
Addition in this formula is XOR. Here \(L_v\)
is the nonconstant part of the sampled address.
The quantity \(J\) is the sum of fourth powers
of the real singular values. Write
\(c_g(d)=\mathbb E_z g(z)g(z+d)\),
\(A_X,A_Y\) for the mean square of this correlation
with \(d\) uniform on the two separate axes, and
\(A\) for its mean square on the whole word.
By Parseval \(A=\sum\widehat g^4\). The two
axis quantities are the sums of squares of the
total Walsh energy in each row or column.

For \(n\) distinct addresses and \(P\) zero-XOR
four-sets under the affine law, or \(P=0\) for
the four- and six-wise laws, the exact identity is
\[
 \mathbb E_L J(C_g)
 =nJ(g)+n(n-1)(A_X+A_Y+A)+24PA .
\]
Indeed the four corners share a uniform origin and
two independent uniform axis differences. With one
address the result is \(J(g)\). Two pairs can
match across either axis or the diagonal. Conditional
on the differences the two starts are independent,
giving the three correlation averages. Any singleton
among up to three distinct positions has mean zero.
Four independent positions also give zero, and an
affine parallelogram has uniform images subject to
zero XOR, preserved by the rectangle shifts. Its
product mean is \(A\).

### One-axis caps and an initial comparison

Each row or column of \(f\) has density at most
\(\lambda=.00000224\) by the [single polynomial
sieve](quadratic_line_triple_sum.md) with level
\(2^{20000000}\), unit step or \(2^a\). Its main
term is below .000002232 and the endpoint error is
at most \(2^{40000000}(1+20000000\log 2)^2/2^a
<2^{-1694000}\). At level \(2^{800000}\) the
[Walsh sieve](quadratic_line_walsh.md) on either
axis gives mean parameter below .0000559 and
relative Walsh error below \(2^{-850}\). Use cuts
at 4,096 and 100,000 denominator bits with final
limit 1,600,000. The first transition factor is
below \(2^{-1150}\), the middle bin growth exponent
below .05 and the last rate below .886 per bit.
The power-of-two step permutes the rational frequencies
and the fixed term changes only their phases.

For \(g=f-p\) the axis estimates give
\(A_X,A_Y\le .000056\lambda p^2\).
Indeed \(c_f\) restricted to one axis has nonnegative
Walsh coefficients summing to \(p\), with DC at
most \(\lambda p\) by averaging squared fiber densities.
In \(\mathbb E_{z,d}f(z)f(z+d)c_f(d)\) majorize
the second flag on that axis. This gives at most
\(.0000559\,p(\lambda p+2^{-850}p)\).
Centering removes the global zero Walsh coefficient
and decreases both sums of squared energies.

Also \(J(f-p)\le p(1-p)\lambda^2\). Complete the
density \(f/\lambda\) to a coupling of the two uniform
marginals by adding the product of the two deficit
functions divided by \(1-p/\lambda\). On the coupled
space, multiplication by the ratio of \(f/\lambda\)
to the coupling density is a positive contraction.
Subtracting \(p/\lambda\) times projection onto constants
keeps operator norm at most one. Testing against a
function of each axis yields \(\|f-p\|_{\rm op}\le\lambda\).
Use the squared Hilbert–Schmidt norm for the two
remaining powers. Finally
\(A\le.746(.000028)p^3\) by the
[compressed energy bound](quadratic_line_energy.md).

### Removing large singular values and Walsh groups

The following separate elementary price suffices
for \(b=160\). For \(z=2^{160}\) use
\(\sum_{q\le z}\log(q)/q\le2\log z\) over primes,
by bounding \(\sum\lfloor z/q\rfloor\log q\)
by \(\log(z!)\) and charging one endpoint per prime.
Replacing \(q\) by \(q-1\) in the denominator adds
at most four since \(\log n\le\sqrt n\) and
\(\sum_{n\ge2}2n^{-3/2}\le4\). With \(l=2\log z+4\),
compare the prime Euler product at one to that at
\(1+1/l\) by integrating the log derivative.
The former is at most \(e\zeta(1+1/l)\le e(1+l)\).
The product through \(B\) is at least \(\log B\)
by the harmonic sum. The extra removed Euler factors
cost at most \([e(1+l)/\log B]^2<1266\).
Hence \(\mu<.006\), \(\|S-\mu\|_{\rm op}<2^{-164}\)
even on this coarser calculation.

Let \(H\) be the singular projection of \(f\) onto
singular values at least \(\tau=2^{-75}\), with
energy \(R=\mathbb E H^2\). Factor
\(H=\langle u_x,v_y\rangle\) by sharing each
singular value's square root. Then
\(\|u_x\|^2\le\lambda/\tau\) from the squared
norm of the corresponding row of \(f\), while
\(\mathbb E\|u_x\|^2\le R/\tau\). The column
bound is identical. Use the tensor squares of
these vectors against the centered sieve to get
\[
 R^2=(\mathbb E fH)^2\le p\,\mathbb E S H^2
 \le p(\mu+2^{-164}\lambda/\tau^2)R .
\]

Choose the \(K=2^{200}\) heaviest Walsh rows and
columns of the original \(f\), including both zero
frequencies. They are maximal at zero in each
orientation by nonnegativity on the opposite fibers.
Each selected axis costs at most \(\epsilon p\),
\(\epsilon=.000056\), by applying the projection
bound on each fiber with \(K2^{-850}\) relative
loss. On \(f-H\) every individual row and column
energy only decreases, since singular truncation
can be applied as a projection on either side.
Project away the selected rows and columns from
\(f-H\), leaving \(g\) with mean zero. Thus
\[
 J(g)\le p\tau^2,\qquad A_X,A_Y,A\le\epsilon p^2/K .
\]
Indeed both outside projections contract the operator
and Hilbert–Schmidt norms. Each remaining group has
energy at most \(\epsilon p/K\). By pairwise
independence of the addresses, the discarded centered
count has RMS at most
\[
 h=\sqrt{np(.006+2^{-164}\lambda/\tau^2)}
                       +\sqrt{2n\epsilon p}.
\]

### Rank thresholds

With \(J_*\) the resulting bound on
\(\mathbb E_L J(C_g)\), any rank-\(m\) subspace of
left singular directions captures at most
\[
       V_m=\big[h+(mJ_*)^{1/4}\big]^2
\]
in mean square from the full centered count. For the
tail use Cauchy on the first \(m\) squared singular
values followed by Jensen. Add the discarded part by
the RMS triangle inequality. The subspace may depend
on the full nonconstant map. For the initial comparison
use \(h=0\) and the untruncated rectangular moment.

Let \(b_0\) be the appropriate prime odd floor from
the [affine](quadratic_line_affine_moments.md) or
[polynomial](quadratic_line_bch.md) argument.
Put \(y=b_0-e-.000387n/W,\ d=1/2-np_{\max}\)
for allowed ordinary parity error \(e\). This debits
every possible false ordinary mark on the first query
even when its primality and mark parities agree.
Capturing half the centered count variance needs
\(V_m\ge np(1-p)/2\). Rounding the best centered
rank-\(m\) singular approximation after adding back
the mean needs \(V_m\ge yd^2\). For any Boolean
answer of rank \(m\) and mean \(t\), centering costs
at most one additional rank. Its joint probability
with odd prime count is at most
\(np\,t+\sqrt{V_{m+1}t(1-t)}\) by projecting onto
its column space, then averaging. Minimizing the
resulting error bound gives \(V_{m+1}\ge y(2d+y)\).

Before truncation the equal debit .0003306 required
Boolean rank above 26,299 for the affine prefix,
570,251,174 for four-wise and 571,272,415 for six-wise.
After both projections all three designs obey these
strict lower bounds on real rank.

| Positions | Allowed error | Best count projection rounded | Boolean output |
| ---: | ---: | ---: | ---: |
| 1,951,424 | .0003306 | \(2^{133}\) | \(2^{144}\) |
| 1,951,424 | .007605 | \(2^{132}\) | \(2^{144}\) |
| 2,097,152 | .0003306 | \(2^{131}\) | \(2^{144}\) |
| 2,097,152 | .018504 | \(2^{130}\) | \(2^{144}\) |

Capturing half the variance needs rank above
\(2^{144}\) and \(2^{145}\) at the two sizes.
A Boolean output of binary rank through 144 is
also ruled out at these error budgets. An explicit
pass reading one bit per real term at 320 GB/s
takes over \(2^{77}\) years for the Boolean result.
The dimension bound permits a fast implicit circuit
whose output has large real rank. In particular,
thresholding a general low-rank real score can
increase its rank dramatically.

## Replay

Run [the implementation](quadratic_line_rectangle.py)
in the [one-thread environment](quadratic_line_supply.md).
It checked 10,240 offset tables across 64 exact laws,
1,024 Boolean comparisons, 14 failed plane omissions,
56 failed pair omissions and 60 centering failures.
The two-by-two controls made the two axes identical
in mean square. Enlarging to two by four distinguished
184 flags and verified 131,072 projected tables.
There were 24 good frames, eight nonunit-step failures,
72 singular cutoffs and 65,536 optimized tree cases,
54,144 of which improved over a uniform choice.

The M4 run used .59 CPU seconds, .94 wall seconds
and 63,881,216 bytes peak RSS. Earlier passes used
.34 and .38 CPU seconds including the symmetric
two-by-two negative control. The prime-researcher
derived the coupling, frame and spectral refinements
and checked the rectangle law. No target power, GPU,
cloud or fresh predictive data. These bounds constrain
approximations and selectors. They provide no measured
discount to the [direct cost](quadratic_line_deep.md).
