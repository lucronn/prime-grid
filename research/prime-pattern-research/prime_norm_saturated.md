# Searching blocks with a capped positive norm count

## Protocol · 2026-12-19

Keep the [reverse two-band law](prime_scalar_bands.md) and
[calendar, proof and execution assumptions](prime_norm_budget.md).
Group the actual slot indices into consecutive blocks, with a
possibly shorter last block. For each interval ask for the number
of positive ordinary norm witnesses capped at two. Compare two
readers.

* Skip a block returning two, and bisect the first singleton to
  identify its slot. Price the loss of any prime sharing a block
  with a different occupied slot, including composite slots.
* Visit both children of each occupied block, down to individual
  slots. Keep only singleton slots. Also test the weaker interface
  returning presence on internal nodes and a capped count on a
  leaf. Charge a finite cap on all requests, using the expected
  number of occupied slots. Binary presence alone at a leaf
  cannot distinguish a prime from a multiply represented integer.

Upper-bound occupied slots by a sieve on inert primes avoiding the
wheel. For a distinct pair freeze the first label, then sieve
the second over the remaining slope interval. Do not assume
independence of labels. Use the same prime and false-mark estimates
for both designs. Compare blocks of lengths \(2^b\), \(0\le b\le21\),
and 3 to 12 reads with one common slope, aiming at a net floor of
.502 after the .002002 execution loss. Also check arbitrary integer
block lengths for the skip rule. Use the best sufficient request
cap within each comparison. Retire a schedule that fails the
probability floor or whose actual query implementation exceeds
its all-in acquisition allowance.

For reduced controls, compare exact enumeration of positive
\(4x^2+3y^2=A+is\) on identical wheel survivors against both
readers. Include a nonempty composite slot with several witnesses,
a prime in a mixed block, a composite singleton if present,
trailing partial blocks and exhausted caps. Verify on disjoint
size bands. Compare full count parity and the earlier coordinate
tree on the same labels. Check each inert-prime exclusion at
valuation one and retain a represented example divisible by an
inert prime square as a negative control. Check the sieve and
collision inequalities on complete small progressions separately.
These are identity checks with no fitted ranking or extrapolation
of the toy prime proportions.

## A uniform bound on occupied labels

Use the [wheel and slope parameters](prime_scalar_bands.md)
\[
 k=166096420,\quad K=2^{k+400},\quad J=K/2^{32},
 \quad R=J/8=2^{166096785},\quad l=2^{21}-1 .
\]
The slope is \(s=m\Delta-t\), with \(R\) equiprobable values
of \(\Delta\) spaced by seven. The anchor is \(A=A_0+ma\),
\(0\le a<K\). Write \(N_i=A+is\) and let \(O_i\) indicate at
least one positive solution \(4x^2+3y^2=N_i\). Each prime
has exactly one such point by the [ordinary norm count](prime_norm_budget.md).
The same source gives
\[
 L=L(1,\chi_{-3})=\pi/(3\sqrt3),\qquad
 \mu=L\prod_{p\mid m}(1-\chi_{-3}(p)/p)<1.174727,
 \quad m/\varphi(m)<29.
\]
The following occupancy upper bound uses no prime-density
assumption. In particular the average number of points per
label, which can exceed one, is a different quantity.

### A short proof of the half-dimensional sieve estimate

Let \(D=2^{83048000}\), and take the inert primes
\(\mathcal P=\{p\le D:p\nmid m,\ p=2\bmod3\}\).
For \(p\in\mathcal P\), the congruence
\(4x^2+3y^2=0\bmod p\) forces both coordinates to vanish
modulo \(p\), since \((-3/p)=-1\). Thus a represented
integer has either no divisor in \(\mathcal P\), or a
square divisor \(p^2\) with \(p\in\mathcal P\).

Write \(\mathcal D\) for the squarefree integers up to \(D\)
supported on \(\mathcal P\), including one, and set
\[
 G=\sum_{d\in\mathcal D}\frac1{\varphi(d)} .
\]
Let \(f\) indicate integers supported on inert primes off \(m\),
and \(g\) those supported on the complementary prime set. Repeated
prime powers are allowed in both. Grouping by radical gives
\(\sum_{n\le D} f(n)/n\le G\), because
\(\sum_{\operatorname{rad}(n)=d}1/n=1/\varphi(d)\) for
squarefree \(d\). Unique decomposition between the two supports
gives
\[
 \log D\le\sum_{n\le D}1/n\le G\sum_{n\le D}g(n)/n .
\]

Write \(\chi=\chi_{-3}\), and let \(c_m\) have Dirichlet
series \(\prod_{p\mid m}(1-\chi(p)p^{-w})/(1-p^{-w})\).
These coefficients are nonnegative. Comparing prime powers
gives \(g*g\le \mathbf1*\chi*c_m\) pointwise for Dirichlet
convolution. There is equality at every wheel prime and every
split prime. At other inert primes the right side permits
even exponents. The partial sums of \(\chi\) are zero or one,
so \(\sum_{a\le u}\chi(a)/a\le L+2/u\) for \(u\ge1\)
by partial summation. Therefore
\[
 \sum_{n\le x}\frac{(\mathbf1*\chi)(n)}n
 \le L(1+\log x)+2 .
\]
Square the sum of \(g(n)/n\) through \(D\), extend the
product cutoff to \(D^2\), and apply the last estimate at
\(x=D^2/d\) to each summand from \(c_m(d)/d\). Since
\(L\sum c_m(d)/d=\mu m/\varphi(m)<34.068\),
\[
 \frac1G\le
 \frac{\sqrt{34.068(2\log D+5)}}{\log D}<.0010885 .
\]
Here \(1+2/L<5\) and \(\log D>57550000\).

For completeness choose the Selberg weights
\[
 \lambda_d=\frac{\mu_{\rm Mob}(d)d}{G\varphi(d)}
       \sum_{\substack{b\in\mathcal D,\ b\le D/d\\(b,d)=1}}
                  \frac1{\varphi(b)}\qquad(d\in\mathcal D).
\]
The symbol \(\mu_{\rm Mob}\) denotes the Möbius function.
Then \(\lambda_1=1\) and \(|\lambda_d|\le1\), by multiplying
each inner summand by the sum of \(1/\varphi(t)\) over
\(t\mid d\) and comparing with \(G\). Inversion over multiples
gives \(\sum_{d\in\mathcal D:\,r\mid d}\lambda_d/d
=\mu_{\rm Mob}(r)/(G\varphi(r))\) for \(r\in\mathcal D\).
Expand \((d,e)=\sum_{r\mid d,e}\varphi(r)\) to obtain
\(\sum_{d,e}\lambda_d\lambda_e/[d,e]=1/G\).
The nonnegative majorant and its mean on complete unit-step
progressions are thus
\[
 F(Y)=\left(\sum_{d\mid Y,\ d\in\mathcal D}\lambda_d\right)^2+
          \sum_{p\in\mathcal P}[p^2\mid Y],\qquad
 \tau=\frac1G+\sum_{p\in\mathcal P}\frac1{p^2}
       <.0010885+2^{-21}<.001089 .
\]
All primes through \(2^{21}\) are on the wheel. These weights
are a proof device. The algorithm never constructs a sieve
through \(D\).

### Keeping the two guard tests in the sieve

Consider an interval of \(T\) integer parameters with label
\(Y\) affine in that parameter and step coprime to every
\(p\in\mathcal P\). At each guard prime remove at most two
residue classes of the parameter. Combine duplicates at a prime.
Let \(M\) be the number of parameters passing these restrictions.
This setting includes both of the following applications.

* For a fixed slope vary \(a\), so \(T=K\) and the step is \(m\).
* For distinct slots \(i,j\), fix \(z=a+i\Delta\) and vary
  \(\Delta\) on its step-seven progression, retaining exactly
  \(0\le z-i\Delta<K\). This gives one possibly empty interval
  with \(T\le R\). The step of \(N_j\) is \(7(j-i)m\), with
  every prime divisor on the wheel. The two guard coefficients
  are units by the [reverse assignment](prime_scalar_bands.md),
  since \(0<g_b-i,\ g_b+b_b-i<p_b\) at each guard \(b\).

For a compatible intersection of bad classes of modulus \(h\),
the sum of \(F(Y)\) over that intersection is
\(T\tau/h\) with absolute error at most \(D^2+D\).
Each term in the expanded square and each square-divisor test
has one CRT class, since its modulus is coprime to \(h\).
Use Bonferroni through ten failures for this nonnegative sum,
and through nine for \(M\). There are fewer than \(2^{221}\)
terms through order ten, including the empty set. The difference
of the two main terms after removing \(\tau\) is at most
\(T(.22)^{10}/10!\), using \(\sum_b 2/p_b<.22\).
Consequently
\[
 \sum_{\rm passing} [Y\text{ represented}]
 \le \tau M+10^{-16}T+2^{223}D^2 .                         \tag{1}
\]
The endpoint allowance applies even to very short intervals.
At each fixed slope \(M>.803K\). Since \(R/D^2=2^{785}\),
the accepted probability satisfies
\[
                \Pr(O_i=1\mid\Delta)<p_*:=.00109 .          \tag{2}
\]

## Prime collisions without independent labels

Use the [accepted prime moments](prime_scalar_bands.md) under
Dirichlet GRH, with \(Z\) the number of prime slots. Use the
same rounding as the [earlier budget](prime_norm_budget.md),
\[
 u=.26347447784,\quad v=.26347593000,\quad
 c=.06941920653,\quad \epsilon=.000000156412.
\]
Thus \(u\le E[Z\mid\Delta]\le v\) and
\(E[Z(Z-1)]\le c\). The allowance \(\epsilon\) covers any
ordinary odd composite mark per accepted read. In particular
it covers each possible composite singleton submission.

Write \(e_\Delta\) for the fraction of accepted anchors and
\(e_0=\prod_b(1-2/p_b)-2^{-300}>.803\). Then
\(e_\Delta\ge e_0\). The two bad anchor classes coincide
only at one slope residue modulo \(p_b\), increasing the
complete-period acceptance by at most \(1/p_b\) there.
The slope step seven is a unit. Accounting for both endpoint
errors from the [guard law](prime_scalar_bands.md) gives
\[
 \frac{E_\Delta e_\Delta}{e_0}
 \le 1+\frac{.110(2^{-21}+1/R)+2^{-299}}{.803}
 <1+7\cdot10^{-8}.                                        \tag{3}
\]

Fix an ordered pair of distinct slots. Freeze \(z\) as above.
The first label \(A_0-it+mz\) is constant, so restrict to
those \(z\) at which it is prime and apply (1) to the second
label. There are fewer than \(2K\) possible \(z\), and the
sum of interval lengths is at most \(KR\). Divide raw counts
by \(KR e_0\) to upper-bound the accepted joint probability.
The \(\tau M\) term becomes at most
\(\tau E_\Delta[e_\Delta\Pr(N_i\text{ prime}\mid\Delta)]/e_0\),
where the inner probability uses accepted anchors.

Let \(H_B\) count ordered pairs in the same block, with first
slot prime and second slot occupied. There are at most \(B-1\)
neighbors per first slot. Sum first over neighbors and then
over slots, using (3) and the uniform upper \(v\). This gives
\[
 E H_B\le(B-1)
 \left[\tau v(1+7\cdot10^{-8})+
        \frac{l(10^{-16}+2^{224}D^2/R)}{.803}\right]
 \le(B-1)h,\qquad h=.0002872 .                             \tag{4}
\]
For \(B=1\) the expectation is zero. This argument retains
the actual shortened intervals at fixed \(z\). Enlarging them
before imposing the guards need not preserve the same constant.

## From requests to a conditional probability floor

Let \(p_0=u-c/2\), \(A_q=\sum_{j=0}^{q-1}(1-v)^j\),
\(A_0=0\), and \(d_q=q\epsilon+.002002+2^{-60}\).
The last term covers the inherited sampler cap and proof-distance
allowances for up to twelve reads. Use zero prior exclusions.
For any event in one read with conditional probability
\(x_\Delta\le v\), independent accepted anchors at a common
slope give
\[
 1-(1-x_\Delta)^q\ge A_q x_\Delta .
\]
This holds pointwise in the slope. All query counts are conditional
requirements on an exact interval reader. None of these inequalities
provides the reader.

### Skip multiply represented blocks

On each read there is a prime in a singleton block with indicator
at least \(Z-Z(Z-1)/2-H_B\). Indeed the first two terms have
value one at one or two primes, and are nonpositive at every
other count. When all primes have a neighbor, \(H_B\) is at
least one for a nonempty prime set. Use (4) and the common-slope
inequality. Even if a composite singleton causes an immediate
wrong stop, a sufficient floor and request cap are
\[
 P_{\rm skip}=(p_0-h(B-1))A_q-d_q,\qquad
 Q_{\rm skip}=q\lceil l/B\rceil+\lceil\log_2 B\rceil .       \tag{5}
\]
Scan until the first singleton, then query just the left child
of that block. The other child's count follows from the parent
total of one. Bisect until the slot is known. Across the whole
run there is only one descent, one deterministic primary and
at most one independent replay, stopping even on a failed primary.
On the complement of the debited errors a winning singleton
supplies a prime.

For each \(q\) the largest allowed integer width in this bound is
\(\lfloor1+(p_0 A_q-d_q-.502)/(h A_q)\rfloor\).
All such widths are below 324. Increasing the width through this
range always decreases the request cap at fixed \(q\), since
the decrease in \(l/B\) exceeds one. The dyadic comparison
rounds the allowed width down to a power of two.

### Follow every occupied branch

Take \(B=2^b\). Align the roots at multiples of \(B\) and pad
the last block with known zeros. Query presence at all roots.
For each nonempty node, query both children recursively. At
width one query the capped count in place of presence. Accept
the first singleton slot. This version keeps every prime on a
collision, up to the request cap. The lower bound without the
cap is \(p_0 A_q-d_q\) by the same proof with \(H_B\) omitted.

The root charge per read is \(U_b=\lceil l/2^b\rceil\).
By (2) the expected number of occupied blocks at width \(2^j\)
is at most the smaller of the number of blocks and \(lp_*\).
Thus the conditional mean number of descendant queries at
**every fixed slope** is bounded by
\[
 V_b=2\sum_{j=1}^{b}\min(\lceil l/2^j\rceil,lp_*).
\]
Couple to an ideal search stopping after the first read containing
a prime, charging that entire read. An earlier wrong singleton
stop is covered by \(q\epsilon\). If the first \(j\) rows have
no primes the next row is still an independent accepted draw
conditional on the slope. The probability of reaching it is
at most \(1-p_0 A_j\) after averaging slopes. Therefore the
expected total descendant charge is at most \(V_b T_q\), where
\[
 T_q=\sum_{j=0}^{q-1}(1-p_0 A_j)
     =q-p_0(q-A_q)/v .
\]
Charge the roots deterministically and apply Markov only to the
descendant charge. Whenever the denominator is positive, a
sufficient total cap for .502 is
\[
 Q_{\rm both}=q U_b+
  \left\lceil\frac{T_q V_b}{p_0 A_q-d_q-.502}\right\rceil . \tag{6}
\]
For \(b=0\) this is just the direct scan of individual slots.
The split between roots and descendants is a sufficient bound,
so minimizing (6) does not optimize over all possible stopping
or traversal rules.

### Arithmetic of the comparison

| Reads | Largest skip width | Skip cap | Best both-child width | Both-child cap |
|---:|---:|---:|---:|---:|
| 3 | 27 | 233,024 | 8 | 2,663,003 |
| 4 | 142 | 59,084 | 64 | 850,600 |
| 5 | 207 | 50,668 | 64 | 668,594 |
| 6 | 247 | 50,954 | 128 | 603,164 |
| 7 | 273 | 53,783 | 128 | 582,225 |
| 8 | 291 | 57,665 | 256 | 579,732 |
| 9 | 303 | 62,307 | 256 | 579,449 |
| 10 | 312 | 67,229 | 256 | 585,987 |
| 11 | 318 | 72,554 | 256 | 596,853 |
| 12 | 323 | 77,925 | 256 | 610,617 |

At five reads and width 207, (5) gives **.50218967**
rounded down. Changing the width to 208 gives less than
.501336 by the same lower-bound formula. Among dyadic skip
widths the smallest cap is **57,352** at seven reads of width
256 with floor **.51889016**. For (6), nine reads and width
256 give \(T_9<4.270901\) and \(V_8=36574.31344\).

## Acquisition gate

Keep [the earlier calendar](prime_norm_budget.md) with
553,315,605 squares and 774,438,373 linear operations per
path at .0066899224 projected T4 seconds per square and zero
to .001 seconds per linear operation. Charge both deterministic
proof and independent signed replay, 75 reserve days, two setup
hours, 12–60 input seconds and the same additional hour for
bookkeeping. The remaining 16,092,986–17,641,911 seconds give
these required all-in averages at the sufficient caps, rounded
down to hundredths of a second.

| Reader | Maximum requests | Seconds per request |
|---|---:|---:|
| Skip, width 207 | 50,668 | 317.61–348.18 |
| Skip, width 256 | 57,352 | 280.60–307.60 |
| Both children, width 256 | 579,449 | 27.77–30.44 |

Include random inputs, the shared slope, up to 64 proposals
per read, CRT setup, guard rejection, interval preparation,
memory, validation, recovery and retries in these allowances.
There is no learning or inference stage. Counting true points
in an interval even up to two still requires a new algorithm
at the physical scale. The [explicit unary lists](prime_norm_budget.md)
already exceed the calendar, and the occupancy proof gives
no construction of a fast empty-block certificate. These are
conditional query prices with no measured discovery speedup.
