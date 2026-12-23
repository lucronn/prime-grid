# One finite triangular sum for a two-dimensional prime search

## Protocol · 2026-12-20

Can the [shared product](prime_norm_window_masktrace.md)
be read without forming either interval? Switch to the
[Gaussian parity](quadratic_line_radius_strip_ternary_line.md)
on \(5\bmod8\) and identical dyadic intervals. Try one fifth
power in characteristic two. First consider a common tag
for row and column with seven moments and inert divisibility
conditions beyond the end of the panel. Then try retaining
the column as a coordinate of the trace output. This should
remove all guard primes and leave just one tagged calculation.
Use the whole ternary period for the anchor word so the
cost of an anchor recurrence can be tested on the actual
sampling domain.

* Test the latter design on positive integer norms and
  cyclic polynomial arithmetic. Include repeated rows,
  multiple marks in one column, the last slot, out-of-panel
  contributions of both signs, an insufficient output field,
  a missing fifth root and wrong row weights. Test the physical
  row polynomial separately. Reject on any discrepancy in
  the specified design. Seek independent direct checks.
* For \(2^{16}\) rows and \(2^{12}\) columns use a uniform
  start and one uniform shorter slope. Bound prime pairs,
  false marks and collision loss without assuming independence.
  Check local factors, small complete windows, the integer
  pointwise bound and the deterministic witness criterion.
  Price two witness attempts and independent replay. Require
  a net conditional lower bound greater than .50, including
  setup and execution loss. Preserve zero prior exclusions.
* Test whether the entire trace as a function of the new
  anchor can be obtained with a short fixed linear recurrence,
  or by keeping a few coordinates after the first trace.
  Test a full-period rank certificate on small instances,
  including zero inputs and corrupted wraps. Examine the
  cost of the exact finite chirp before assigning a speedup.
  Use directed or rational bounds at the physical sizes.
  Low-priority offline CPU, no new predictive data or GPU.

### Refinement after the first full replay

All 1,566 coefficients passed with the original slope bound
\(b<2^{221245401}\). Shorten that bound by 32 bits. This lets
one test a recurrence for **one bit of one selected column**,
without imposing a twisted wrap or using all the other columns.
Compose the column formula with a recurrence by the
[one-residue lemma](prime_norm_slope_order.md). Test the
finite-window loss on actual small norm sequences and include
a zero polynomial control. Keep the original, looser probability
bounds. Test the revised bit budget separately, including a
single-witness direct benchmark.

### Direct completion test

The one-bit recurrence bound passed. Next complete one
quadratic interval at arbitrary frequencies and try reading
the projected answer directly by lifting square roots. Test
the unshifted complete interval, arbitrary offsets, repeated
roots, short endpoints, zero discriminants and dependence on
the anchor. Count how many possible anchors even one completed
term can reach. Allow \(2^{67}\) terms and up to 110,622,400
bits of arbitrary advice about the anchor in selecting their
positions. Compare completing both axes. A rare-support
result must cover the desired output after the row summation.

## Outcome

A single relative trace of a fifth power gives a tagged
answer for **268,435,456 labels**. The selector reads 8,704
bytes from that answer. Given exact, timely acquisition, the
lower bound for a qualifying prime and a successful witness
is **.63466751** under Dirichlet GRH and the stated execution
model. Acquisition remains open. The explicit interval has
\(2^{166096411}\) entries. Completing it cheaply by reflection
loses almost all answers. A short linear recurrence fails
even for a bit of one column.

### Sampling the entire ternary period

Put
\[
\begin{aligned}
 H&=332192840,\quad X=2^H,\quad M=2^{166096402},\quad R=512M,\\
 D&=3^{70000000},\quad g=3^{209590327},\quad K=g/D,\quad
 B=2^{221245369},\\
 m&=8D,\quad S=8g,\quad U=65536,\quad L=4096,\quad n=UL .
\end{aligned}
\]
Draw \(0\le a<K,\ 0\le b<B\) uniformly and independently.
The labels for \(0\le u<U,\ 1\le j\le L\) are
\[
 N_{u,j}=1+4D+m(a+ub)+Sj=5+8(e+D ub+gj),\qquad
 e=(D-1)/2+Da .
\]
They are one modulo \(D\) and five modulo eight.
Here \(\log_2 K\in(221245433,221245434)\),
\(UB/K<2^{-48}\), \(28<g/M^2<29\), and \(D^3>2X\).
Consequently \(0\le e+D ub<2g\) and
\[
 10^{99999999}<2^{H-30}<8g<N_{u,j}<4R^2<X .
\]
Even the extension to a full slope interval at a frozen row,
allowing a negative row difference, stays between \(2^{H-34}\)
and \(X\). All labels are distinct when \(b>0\). Pair estimates
below include \(b=0\) and count positions with multiplicity.

### A single fifth power

For \(N=5\bmod8\), write \(x^2+4y^2=N\), \(x,y>0\).
Both are odd. There are eight signed, ordered two-square
representations per such pair. The sum-of-two-squares
formula makes the number of pairs zero if an inert prime
has odd valuation, and otherwise half the product of
\(1+v_p(N)\) over split primes. A prime has one pair.
Odd count at a composite forces \(N=p f^2\) with \(p\)
prime and \(f>1\). This only gives a necessary condition on
a false mark. With \(x=2i+1,\ y=2t+1,\ F(i)=i(i+1)/2\),
\[
 x^2+4y^2=5+8(F(i)+4F(t)).
\]
Every target pair fits \(0\le i,t<R\) by the upper bound.
Use this common square even at the edges.

Take \(C=3^9=19683\), \(\alpha\) the class of \(X\)
modulo \(X^{17}+X^3+1\) over the binary field, and \(z\)
of order \(3Cg\). The tag cycle has length 131,071.
Write \(\zeta=z^g\) and
\(\mathcal A=\mathbb F_{2^{17}}(\zeta)\).
Since two has order \(2\cdot 3^{t-1}\) modulo \(3^t\)
(by lifting the valuation of \(4^{3^i}-1\)), and 17 is
coprime to these orders, the base has degree \(34C\)
over the binary field and adjoining \(z\) has relative
degree \(g\). Its conjugates are all \(g\) roots of
\(Z^g-\zeta\). Their power sum at exponent \(h\) is
zero unless \(g\mid h\), when it is \(\zeta^{h/g}\).
This also holds for negative exponents.

Set \(\Theta=\sum_{0\le i<R}z^{F(i)}\), and take
\(1/5\) in the exponent modulo \(3Cg\). Evaluate
\[
 V=z^{-e/5}(1+\alpha z^{-Db})^{13107}\Theta,\qquad
 W(a,b)=\operatorname{Tr}_{\mathcal A(z)/\mathcal A}(V^5).
\]
The exponent \(13107=(U-1)/5\) has eight set bits.
Raising to the fifth power supplies the second axis by
\(\Theta^4\) and the full row sum by
\((1+Y)^{U-1}=\sum_{u<U}Y^u\) in characteristic two.
The identity includes \(Y=1\). Thus the contribution of
a pair and a row is \(\alpha^u\zeta^j\) if
\(F(i)+4F(t)-e-Dub=gj\), and zero otherwise.

The largest possible \(j\) is below
\(5R^2/(2g)<23381<2C\). The only negative possibility
is \(-1\). The basis \(1,\zeta,\ldots,\zeta^{2C-1}\)
over the tag field has relation
\(\zeta^{2C}+\zeta^C+1=0\). The negative term therefore
appears at \(C-1,2C-1\), both above \(L\). It follows that
\[
       W_j(a,b)=[\zeta^j]W(a,b)
          =\sum_{u<U}\alpha^u [N_{u,j}\text{ marked}],
          \qquad 1\le j\le L .
\]
The total field word is 669,222 bits. The useful coefficients
occupy 69,632 bits. One table of consecutive field powers
suffices for lookup. Retain a column if its value is one of
the \(U\) powers and choose uniformly among retained columns.
A singleton always returns its actual row. Any number of marks
in another column can produce at most one competing choice.
An empty list fails. This eliminates the auxiliary divisibility
conditions and the multi-moment decoder of the initial design.

## Probability on this draw

Assume Dirichlet GRH and use the [two-endpoint estimate](quadratic_line_radius_strip_grh.md)
for primes in a reduced class. For all the large physical
intervals below the absolute error per class is less than
\(2^{H/2+30}\). The logarithms of all moduli are below
\(\log X\) and the endpoints are below \(2X\). Each
progression can be counted with a left-open interval exactly
its number of terms times its step. All logarithmic lower
bounds have slack for the extra step.

Use \(\epsilon=2^{-180}\), with natural logarithms in
the denominators, and set
\[
 p_-=\frac{3}{H\log 2}-\epsilon,\quad
 p_+=\frac{3}{(H-34)\log 2}+\epsilon,\quad
 q_+=\frac{3}{(H-290)\log 2}+\epsilon.
\]
At fixed \(b,u,j\) the index \(a\) runs over a reduced
progression of length \(K\), with \(m/\varphi(m)=3\).
The prime probability is between \(p_-\) and \(p_+\).
Each slot has more than \(2^{221245406}\) prime starts.
There are no prior exclusions.

Let \(Z\) be the number of primes, \(E\) the number of
composite marks, and \(T\) the number of ordered pairs of
a prime and a different marked position in the same column.
Write \(A=\sum_{(f,6)=1}f^{-2}=\pi^2/9\).

**Squares.** For \(f\le2^{128}\) coprime to six, the condition
\(f^2\mid N\) fixes one class modulo \(f^2\) of \(a\).
Divide through to get a prime quotient progression of step
\(m\), with logarithm above \((H-290)\log 2\). Its probability
including the divisibility condition is at most \(q_+/f^2\).
For larger \(f\) sum \(1/f^2+1/K\) up to \(\sqrt X\).
The tail is at most \(2^{-128}+2^{H/2}/K\).
Hence \(\mathbb E E\le n((A-1)q_++2^{-126})\).

**Pairs within a row.** Fix \(b\). The two index shifts
differ in label by \(8g(j-j')\). Apply the
[additive large sieve and radical grouping](prime_norm_prefix_message.md)
at \(Q=2^{105000000}\). Away from \(m(j-j')\) there
are two forbidden classes. At primes dividing the gap but
outside \(m\) there is one. In the harmonic double sum over
\(rs\le Q\), remove primes dividing \(m\) in both variables
and extra gap primes in just one variable. The loss is at
most \(3^2\cdot 2\), since
\(\prod_{p\mid |j-j'|,\ p\ge5}p/(p-1)<1.74\).
Grouping by the radical gives sieve denominator at least
\((\log Q)^2/36\). As \(Q^2/K<\epsilon\), the pair cap
is \(36(1+\epsilon)/(\log Q)^2\).

**Different rows.** Freeze \(x=a+ub\) with fewer than
\(K+UB\) possibilities. For an upper bound extend \(b\)
to its full interval. The first label is \(1+4D+mx+Sj\).
The second runs with signed step \(m(v-u)\). Write
\(d=|v-u|\), \(r=\prod_{p\mid d,\ p\ge5}p\).
At each \(p\mid r\), simultaneous primality excludes
\(2-[p\mid j-j']\) classes of \(x\). The two endpoint
counts, first for \(x\) in each allowed class modulo \(r\),
then for the full \(b\) interval, give the bound
\[
 (1+UB/K)p_+^2
 \prod_{p\mid r}\frac{p(p-2+[p\mid j-j'])}{(p-1)^2}.
\]
The class count costs at most \(2^{16}\) endpoint errors
over \(K\). For the second count divide by \(B\). Both
fit the displayed \(\epsilon\) allowances even after
multiplying by \(2^{256}\) for the square restriction below.

Expand the product in positive multiples of
\([s\mid j-j']\) for \(s\mid r\). Averaged over the \(L^2\)
column pairs this indicator is at most \(1/s+1/L\) by
counting each congruence class. The \(1/s\) terms sum to
one by multiplication of local means. The remainder costs
at most \((r/\varphi(r))/L<2/L\). The ratio is at most
\(5005/2880\), since the five smallest permitted primes
already have product above 65,535. Thus
\[
 \mathbb E[Z(Z-1)]\le
 n^2(1+2^{-16})(1+2/L)p_+^2+
 n(L-1)\frac{36(1+\epsilon)}{(\log Q)^2}.
\]

**Loss of isolated prime columns.** In a common column let
the second label be \(p f^2\), including \(f=1\).
If \(f\) and \(d\) have a common prime, the first label
would be divisible by it too. Otherwise the square condition
forces one \(b\) class modulo \(f^2\). Its quotient has
step of absolute value \(md\), giving an upper probability
\(1.74 q_+/f^2\) at fixed \(x\) for \(f\le2^{128}\).
A nonunit class contributes zero. Sum larger \(f\) on the
original draw as above, dropping the first prime condition.
This proves
\[
 \mathbb E T\le nU\big((1+2^{-16})1.74p_+q_+A+2^{-126}\big).
\]

**Selection.** At most \(T\) primes lose isolation.
Write \(w=Z+E\), and set a zero-denominator fraction to
zero. Choosing one retained column succeeds with probability
at least \(Z/w-T/2\), since there are at most \(w\) choices
and any collision requires \(w\ge2\). For integer counts,
\[
 \frac{Z}{w}\ \ge\ \frac{Z(9-Z)}{20}-\frac{E}{5}.
\]
For \(1\le Z\le4\) use \(1/w\ge(9-w)/20\), equivalent
to \((w-4)(w-5)\ge0\). For \(Z\ge5\) use \(Z/w=1-E/w\)
and \(Z(9-Z)\le20\). Thus the following conditional bounds
use only first and second moments.

| Quantity | Bound |
|---|---:|
| Expected prime count | above 3.49740079 |
| Expected ordered distinct prime pairs | below 12.245445 |
| Expected extra marks | below .337929 |
| Expected same-column ordered collisions with a prime first | below .005699 |
| Prime selected, before witness and execution costs | above .71625319 |

## Deterministic verification and the year

For the proposed \(N\), draw a uniform base \(1\le h<N\).
Put \(w=h^{(N-1)/3}\bmod N\) and require \(w^2+w+1=0\bmod N\).
At a prime exactly two thirds of bases pass. At every prime
divisor the order of \(w\) is three since \(3\nmid N\).
Consequently the order of \(h\) contains the full power of
three in \(N-1\), so each prime divisor is one modulo \(D\).

For a composite passing this check, grouping one prime divisor
and its complement gives \(N=(1+Dx)(1+Dy)\) with positive
integers \(x,y\). Since \(D^3>2N\),
\(x+y\le xy+1<D\). The quotient and remainder of \((N-1)/D\)
divided by \(D\) are \(xy\) and \(x+y\). Reject exactly
when the resulting quadratic has two positive integral roots,
including equality. Such roots exhibit a composite, so
the check preserves every prime. Replay the accepted base
with an independent exponentiation and integer-root check.
A verifiable base plus the integer check gives a deterministic
certificate even though searching for that base uses randomness.

Allow up to two independent attempts, then replay a passing
base once. Use at most 80 draws of the minimal bit length for
each of the start, column and two base ranges. The slope is
a power-of-two draw. Rejection failure is at most \(4\cdot
2^{-80}\). Stream at most 8,883,966,932 packed input bytes.
The net floor is
\[
  \frac89\left(\frac{8np_- - \mathrm{cap}_{Z(Z-1)}}{20}
       -\frac{\mathrm{cap}_{E}}5-\frac{\mathrm{cap}_T}2\right)
       -.002002-2^{-60}>.63466751 .
\]
The last two terms charge the assumed execution losses and
sampler failure. This models discovery given a timely exact
answer and proof. Competition and publication are outside
this probability.

A five-bit table uses at most 30 products after the base,
then at most \(\lceil H/5\rceil\) products, \(H\) squares
and a final square. The verifier can use a separately
implemented reverse or fixed-window power within the same
fixed-window budget. With a product priced as two squares at
.0066899224 seconds per T4 square, each path needs at most
3,111,283 modeled seconds. Charge three such paths, 75 days
reserve, three setup hours, 120 seconds for input and .001
second per row and column. This leaves **15,711,162 seconds**
for the trace, integer setup and final root operations, output,
unfused arithmetic, any sampler overruns and retries.
The target-size throughput and remaining costs are unverified.

For comparison, on independent fresh draws of this unsieved
family the two prime rates imply 53,201,012–53,201,017 trials
for a 50% encounter rate. Charging one full path per draw
and one replay gives about 5.25 million T4-years. With a
single random base per fresh draw the corresponding model
uses 79,801,518–79,801,526 trials or 7.87 million T4-years.
The [screened independent](prime_near_stream_order.md) and
[clustered](prime_near_affine_trials.md) reference estimates
remain 138,830–159,129 and 150,971–173,427 T4-years
respectively under their own assumptions.

### Further test after fixed completion

The lifted traces passed on 540 cases. To allow a frequency
to use the entire anchor, test quadratic exponent functions
after conditioning on all TF25 residues. This includes
completing a quadratic at any affine frequency. Try a
dichotomy for up to \(2^{134}\) terms. Either a term has
small common period after tracing, or a nonzero contribution
requires a rare anchor. Separate a stationary set at
\(3^{240}\) from the other roots. Aim for total exceptional
mass below \(2^{-240}\) and one-proposal probability under
\(1.35\cdot10^{-7}\), even granting free sieving. Exhaust
reduced quadratics, nonunits, mixed powers and the small
period case. Check a frequency tracking a selected site
as a control.

## What can be skipped when reading the trace?

### The finite input and the first projection

For any \(i\) with \(3\nmid2i+1\), \(F(i)\) is unique
modulo \(g\) on the interval. Indeed in
\((i-t)(i+t+1)/2\) at most one factor is divisible by
three and their absolute values are below \(g\). Thus
more than \(2^{166096410}\) terms of \(\Theta\) survive
even after collecting coefficients in the relative basis.
At 320 GB/s a year moves under \(2^{67}\) bits. Retire
explicit construction.

Let \(\tau=z^D\), so \(\tau^K=\zeta\). First take the trace
of \(z^{-(D-1)/2}\Theta^5\) to \(\mathcal A(\tau)\), calling
this value \(P\). Form
\[
 Q_b=P(1+\alpha\tau^{-b})^{U-1}.
\]
In the basis of powers \(0,\ldots,K-1\) of \(\tau\), coefficient
\(a\) of \(Q_b\) is exactly \(W(a,b)\), by transitivity
and the same relative trace applied to \(\tau^{-a}Q_b\).
In particular the entries of \(P\) lie in \(\mathbb F_2(\zeta)\).
For each prime start at \(u=0,j=1\), the corresponding
entry of \(P\) is nonzero. Also
\[
 Q_b+\alpha\tau^{-b}Q_b=P+\alpha^U\tau^{-Ub}P .
\]
The right side has at least the support of \(P\), since
\(\alpha^U\) lies outside \(\mathbb F_2(\zeta)\) and the wrap
is a power of \(\zeta\). Thus at least half that support
survives in \(Q_b\) for **every** slope. Under the prime
supply estimate this exceeds \(2^{221245405}\) entries.
The \(K\) twisted shifts of \(Q_b\) have rank \(K\) over
\(\mathcal A\) because multiplication by a nonzero field
element is invertible. This argument uses the prescribed
wrap. The next bound dispenses with it.

### One bit of one column on the finite anchor interval

Fix a column \(j\). Write \(p(a)\) for the binary mark of
\(1+4D+ma+Sj\), \(0\le a<K\). Assume Dirichlet GRH.
Take \(s=221245398\). The [one-residue lemma](prime_norm_slope_order.md)
requires at least \(2^s\) nonzeros, at least \(s\) appropriate
primes and length at least \((2p+1)2^s\) for each such prime
\(p\). The supply above gives the nonzeros. For primes
\(p=3\bmod4\) in \((2^{25},2^{34})\) the step \(m\) is a
unit. When \(p\) divides the label, a Gaussian pair requires
\(p^2\) to divide it. Thus along the progression of step
\(p\) there is only one possible nonzero residue of the
progression index modulo \(p\). The modulus-four endpoint
bound gives more than 360,587,113 eligible primes, using
\[
 \frac{2^{34}-2^{25}}{2\cdot34\cdot .69315}
 -.69315(34\sqrt{2^{34}}+25\sqrt{2^{25}}).
\]
Also \(K>2^{s+35}\). The lemma forces homogeneous forward
linear recurrence order at least \(2^s\) for \(p(a)\).

Let \(E\) now denote the forward shift. For any nonzero
binary linear functional \(\ell\) on the tag field,
\[
 \ell(W_j(a,b))=Q(E)p(a),\qquad
 Q(E)=\sum_{u<U}\ell(\alpha^u)E^{ub}.
\]
Use the equality wherever all shifted inputs fit.
For every \(b>0\), the polynomial is nonzero because the
first 17 tags span and the exponents are distinct. The
degree is below \(2^{221245385}\). At \(b=0\) require
\(\ell(\sum_u\alpha^u)=1\), or the tape is identically zero.
A recurrence of order \(r\) for the observed bit on the
whole interval gives one of degree \(r+\deg Q\) for \(p\),
by multiplication of the two nonzero polynomials over the
binary field. All needed equalities fit on the interval
\(0\le a<K-r-\deg Q\). Hence
\[
 r\ \ge\ 2^{221245398}-\deg Q\ >\ 2^{221245397}.
\]
The same composition works with nonzero fixed row weights
over any field for a weighted sum in that field, excluding
a zero polynomial. This eliminates short linear recurrences
across consecutive starts. It leaves a calculation at the
sampled start open.

### Complete sums and direct lifted evaluation

Let \(J_0=3Cg\). For \((A,3)=1\), the complete sum
\[
 \sum_{i\bmod J_0}z^{Ai^2+Bi+H_0}=z^{H_0-B^2/(4A)}
\]
by pairing opposite points about the vertex. In particular
the completed triangular interval is \(z^{-1/8}\).
Completing both axes directly gives \(z^{-5/8}\) and
the trace vanishes: a surviving row would need
\(1+4D+m(a+ub)=0\bmod g\), impossible modulo three.

A single completed term \(z^w\) times one exact interval
\(\Theta^h\), \(h=1,4\), contributes only where
\[
 h F(i)\equiv e+D ub-w\pmod g .
\]
The number of lifted sites is small. With
\(v=(e+D ub-w)/h\bmod g\) solve
\((2i+1)^2=8v+1\bmod g\). A zero discriminant gives
one class modulo \(3^{\lceil G/2\rceil}\), \(G=209590327\).
For nonzero discriminant of valuation \(2k\), lift the unit
root and its negative after removing \(3^{2k}\). Each gives
one class modulo \(3^{G-k}\). Odd valuation or a nonsquare
unit gives none. In all cases the spacing per class is at
least \(\sqrt g\). At most \(2(1+R/\sqrt g)<197\) sites
per row remain. Each returns the exact wrap phase by division
of the integer difference by \(g\).

For fixed \(w,b,u\), reduce the equation first modulo \(D\).
The same argument permits at most \(2(1+R/\sqrt D)\)
indices, strictly fewer than \(2^{110622725}\).
Each index fixes exactly one \(a\bmod K\). Even allowing
\(2^{67}\) completed terms per side, both axis choices, and
\(2^{110622400}\) possible joint lists of positions depending
on the anchor, the probability of any surviving mixed term is
at most
\[
       2^{1+67+110622400+16+110622725}/K < 2^{-224}.
\]
Base-field weights may be arbitrary here. With both inputs
replaced by lists independent of \(a\), the bound is
\(2^{134+16}/K<2^{-221245283}\) because each pair and row
fixes at most one anchor. Unrestricted position choices can
follow the target. The replay forces such hits.

### Frequencies depending on the whole anchor

A complete quadratic at an **affine frequency** becomes a
monomial with a quadratic exponent in the anchor. There is
a stronger obstruction for these sums, even with free access
to a small-prime sieve.

Fix the slope and all independent coins. Also grant the
residue of \(a\) modulo the product \(W_0\) of primes
\(5\le p\le2^{25}\), giving every label's TF25 residues.
Write \(a=t+W_0 x\), with \(t\) the granted residue.
By the [primorial bounds](quadratic_line_radius_strip_grh.md)
the conditional \(x\) is uniform on a consecutive interval
of length \(I>2^{172245433}\).
Grant \(x\bmod P_0\), where \(P_0=3^{1060}\), to the selector.
Allow up to \(2^{134}\) projected terms. Each has
one quadratic phase \(f(x)\) over the integers modulo
\(3Cg\), up to \(U\) fixed row offsets and either
one exact \(\Theta^h\) with \(h=1,4\), or no interval.
All anchor shifts are included in \(f\). The phase
coefficients and offsets may depend on \(t,b\) and the
coins. Base-field amplitudes may also use \(x\bmod P_0\).
The selector can compute arbitrarily with these data and
term outputs to choose one position. Only the final
identification and proof receive the remaining raw anchor.
This class includes the two completed lists of \(2^{67}\)
terms each and their cross-products, up to the total term cap.

For one term write
\[
 f(x)=c+d(Ax^2+Bx),\quad d=\gcd(g,\text{both nonconstant
 coefficients}),\qquad Q=g/d .
\]
If \(Q\le3^{1050}\), then \(3CQ\mid P_0\), so the entire
term has period \(P_0\). Otherwise one of \(A,B\) is a
unit at three. Fix a row. A necessary condition modulo
\(d\) fixes \(F(i)\bmod d\) if the interval is present.
This allows at most \(2(1+R/\sqrt d)<200\sqrt Q\) indices,
including the single-site case with no interval.

Set \(J=3^{240}\). The derivative \(2Ax+B\) vanishes
modulo \(J\) in at most one residue class, costing at most
\(1/J+1/I\) **once per term**. Else each eligible index
requires a quadratic congruence modulo \(Q\) with at most
\(2J\) roots outside that class. For nonunit \(A\) the
unit derivative gives a single lift. For unit \(A\), complete
the square. The root valuation is below 240, so there are
at most two classes lifted with multiplicity below \(J\).
Thus the probability of any contribution from a large-\(Q\)
term anywhere is at most
\[
 2^{134}\left(\frac1J+\frac1I+
    U\cdot 200\cdot 2J\left(2^{-832}+\frac{\sqrt g}{I}\right)\right)
 <2^{-240}.
\]
Here \(2^{380}<J<2^{381}\), \(\sqrt g<2^{166096405}\)
and \(Q>2^{1664}\) on this branch.

Replace all large-\(Q\) terms by zero. The proposed position
then depends only on the granted residues, slope and coins.
The original detector can differ only on the exceptional
set just bounded. At each fixed position and residue the
label progression has step \(m W_0 P_0\). A nonunit class
gives no prime. A unit class has density at most
\[
 \frac{1/.03225094861}{(H-34)\log 2}+2^{-180}
\]
by the same two-endpoint GRH estimate, since
\(P_0<2^{1681}\) and the progression length exceeds
\(2^{172243751}\). Including the exceptional set gives
a prime-proposal ceiling of **\(1.34661\cdot10^{-7}\)**.
Even an exact reader of this type cannot attain the
required selection rate. This argument uses the separable
exponent \(f(x)+h F(i)\). A term proportional to \(xi\)
inside the remaining interval changes the root count.

## Evidence and next experiment

[Replay](prime_norm_window_chirp.py) on one low-priority M4 thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_chirp.py
~~~

* 29 reduced panels, 1,600 labels and 1,566 output coefficients
  agreed, including 65 negative and 5,116 upper spill pairs.
  The first 28 panels were too dense for a singleton control.
  A planted last-cell test recovered row 15 of column four.
  Insufficient output capacity changed 26 of the original
  28 panels. Dropping the fifth root or changing row weights
  changed all 28. Five full-width row tests matched all
  327,680 expanded contributions at reduced periods.
* An independent implementation summed explicit Frobenius
  conjugates. It matched 432 coefficients across ten traces.
  All 16 affected target columns changed on four deliberately
  undersized panels. A separate count confirmed the probability
  constants with the original, looser slope allowance used
  in the bound.
* Four full binary shift ranks summed to 3,564. All 66 starts
  and 195 row differences agreed. The 150 nonzero bit filters
  included 42 actual order drops. The 18 zero filters exhibited
  the required exception. The completion replay checked 3,276
  root intervals, 304 full sums, 540 traces, 36 support bounds
  and 81 adaptive hits. Quadratic controls checked 4,482 period
  identities, 2,226 stationary and 9,528 regular residues and
  1,360 mixed counts.
* The selection checks covered 15,375 integer bounds, 19,683
  three-by-three panels, 392 local pair cases, 40 gap averages
  and 312 excluded square classes. All 64,404 bases on 33
  certificate inputs gave the predicted rates. At \(N=79381\),
  \(D=81\), base seven passes the order check but the final
  discriminant rejects.
* Seven timed main replays, including the incomplete singleton
  control, used 7.94 CPU seconds and 8.71 summed wall seconds,
  peak RSS 81,870,848 bytes. Two timed diagnostics added .65
  CPU seconds. Independent work and exploration are separate.
  No target powers, GPU or cloud charges.

### Moving frequencies, protocol after the quadratic controls

Now allow \(f(x,i)=A x^2+Bxi+H i^2+Lx+Mi+c\) inside the
surviving interval. For a square of a linear form, the zero
discriminant can give a hit at every anchor even at full
precision. Test whether these moving classes convey enough
information to select a prime. Include the output wrap and
all possible row shifts in the cost. For each individual
phase, try lifting hits with low derivative valuation to
distinct 3-adic roots. Test whether all remaining terms
have one common period, even for polynomials through degree
\(2^{256}\) and arbitrary coefficients per site. Use a
single-root sieve after conditioning on that period. Require
an unconditional one-proposal ceiling below .000015. Check
nonprimitive polynomials, repeated roots, local perturbations
and wrong wrap. Compare the original moving-square control
with a unit-slope phase.

The moving tests passed. For the original draw without the
extra TF25 residue, try leaving just the ten highest trits
unseen. A preliminary inclusion-exclusion calculation
through 37 suggests a lower bound above \(K/2^{37}\) on
the total degree needed for half odds. Check every subset
count on short progressions and charge the rounding loss.

### Unconditional limit for polynomial phases at moving sites

Fix the slope and independent coins. In the TF25 version
also fix \(t\) as above. Use \(x\) for the remaining
consecutive index and \(I\) for its length. In the
original version take \(x=a,\ I=K\). Write \(c=209590327\).
Allow a fixed list of arbitrary polynomials \(f_i(x)\)
over the 3-adic integers, with a separate polynomial for
each site, row and expansion term. These polynomials must
be fixed before reading any further information about \(x\).
Their coefficients can depend on the fixed data. Count
total degree \(T=\sum_i\deg f_i\), charging zero for
constants. Give the selector **every individual value**
\[
    \operatorname{Tr}(z^{f_i(x)})=
    [3^c\mid f_i(x)]\,\zeta^{f_i(x)/3^c}
\]
with the power used only on hits. Grant a further residue
\(x\bmod P\) defined below. The selector can combine these
data arbitrarily, including nonlinear postprocessing and
choosing to ignore any terms. It may use the remaining
digits of \(x\) after choosing the position for proof.

Choose \(0<2\ell<c\), \(D_0=3^{c-\ell}\) and
\(P=3^{10}D_0\). At a hit of a nonconstant polynomial
with derivative valuation \(v<\ell\), Hensel's lemma
applies since \(c>2v\). It gives a 3-adic root congruent
to \(x\bmod 3^{c-v}\). Explicitly, at precision \(j\ge c\)
adjust by a digit times \(3^{j-v}\). The normalized derivative
is a unit, the quadratic error is divisible by \(3^{j+1}\),
and the derivative valuation stays fixed. Iterate to the
root. Distinct classes modulo \(D_0\) give distinct roots,
so at most \(\deg f_i\) such classes occur per polynomial.
The probability of **any** low-valuation hit is at most
\[
                 T(1/D_0+1/I).                         \tag{1}
\]

Give a substitute transcript that returns zero when the
derivative valuation is below \(\ell\), including at misses.
The derivative condition is preserved under translation by
\(P\) because \(P\) is divisible by \(3^\ell\). In the other
case the linear Taylor term is divisible by \(3^{c+10}\)
and all higher terms are multiples of \(P^2\), also divisible
by \(3^{c+10}\). Thus **the substitute transcript has period
\(P\)**, including the wrap in \(\zeta\). Its selected slot
is fixed on each residue. The original selector can differ
only on (1). Bound the substitute's success before adding
(1), so the residual index stays uniform.

**Moving one entire interval.** Give the TF25 residue.
Take \(\ell=104794651\). Allow \(R U\,2^{134}\) phases
of degree up to \(2^{256}\) each. This includes the cross
term \(xi\) with arbitrary weights per site. Here
\[
  T\le 2^{166096817},\quad
  \log_2 D_0>166097216,\quad \log_2 P<166097233 .
\]
Equation (1) is below \(2^{-398}\). Conditional on \(x\bmod P\)
the remaining length exceeds \(2^{6148199}\), with step
\(mW_0P\). Its ratio to its totient is below
\(1/.03225094861\). Use the [single-root version of the
additive sieve](prime_norm_prefix_message.md) at
\(Z_0=2^{3000000}\). The sum of \(1/r\) through \(Z_0\)
is at least \(\log Z_0\). Removing the primes of the step
costs at most the totient ratio. Group remaining terms by
their radical. The unrestricted positive-exponent mass at
each allowed prime \(p\) is \(1/(p-1)\), exactly the
single-forbidden-root weight. All labels exceed \(Z_0\).
Consequently the one-position success upper bound including
the exceptional set is
\[
   \frac{1+2^{-180}}{.03225094861\cdot3000000\log 2}
     +2^{-398}<.000014912 .
\]
This uses no prime distribution conjecture.

**Almost the whole anchor.** Start instead from the original
draw. Take \(\ell=70000020\), so \(D_0=K/3^{20}\),
\(P=K/3^{10}\). All but the highest ten trits of the anchor
are available to the selector alongside the entire transcript.
There are exactly \(3^{10}\) residual choices. Each slot runs
through a progression of step \(mP\), a unit at each of the
ten primes from 5 through 37. For each nonempty subset the
divisibility count differs from its length divided by the
subset product by less than one. Inclusion-exclusion gives
the bound
\[
  \prod_{5\le p\le37}(1-1/p)
      +\frac{1023}{3^{10}}+\frac{T(3^{20}+1)}K
        < .488858\qquad (T\le K/2^{37}).
\]
Thus a fixed polynomial phase representation supporting a
half-odds single proposal requires total degree **above
\(K/2^{37}>2^{221245396}\)** in this model. The fully
expanded fifth power uses \(UR^2\) anchor-linear terms.
The argument bounds expanded degree. A circuit can generate
many terms without storing them. It also matters that
the polynomial list precedes the residue grant. Choosing
\(3^{\ell-1}(x-r)\) after learning \(r=x\bmod P\)
produces a hit everywhere with a low derivative.

The [replay](prime_norm_window_chirp.py) covered 134 low
lifts, 11,952 periodic hits, 728 wrong wraps at shortened
period, 60 degree bounds, and 9,801 moving squares. An
independent check on 280 polynomials of degrees one through
seven found 635 low and 510 high hits, all consistent.
The ten-trit test compared every one of 4,096 subset counts
and 236,196 direct sites on four progressions.

### Next test

Test a circuit that keeps both finite sums inside products.
For \(A_n(Y)=\sum_{i<n}Y^i z^{F(i)}\) use
\(A_{2n}(Y)=A_n(Y)+Y^nz^{F(n)}A_n(Yz^n)\).
Carry the projected fifth power and its two mixed terms
through the split. Determine whether a common subcalculation
can serve distinct shifts after tracing. Charge the number
of distinct simultaneous products required at the middle
split, with both endpoints included.

On December 20 the [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) specify
$150,000 for the first discovery of a distinct prime of at
least 100 million decimal digits, with deterministic proof,
UTC discovery time, unrestricted disclosure, hardware and
timing information, cooperation with verification, and an
EFF-approved refereed publication before submission. There
is no qualifying discovery in these tests.
