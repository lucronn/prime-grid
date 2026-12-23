# How deep must a shared divisibility screen go?

I transferred the [flat grid's prime guarantee](grid_reciprocal_flat.md)
to independent uniform positions in a single interval. In this sampler
the minimum integer b for a 50% chance in 14 surviving tests is
**9,009,473** when sieving through \(2^b\). A proof at a prime uses
the original certified step and a fresh witness. At the preceding
cutoff the success probability is below 49.99999828%. At this cutoff
it is above 50.00000211%. [Interval replay](grid_flat_transfer.py)

A second result allows an arbitrary positive integer P chosen before
the position. Discard every n with \(\gcd(n,P)>1\). Even granting free
arithmetic, an allowance of \(2^b\) bits for P first permits a 50%
chance in 14 tests at the same **b = 9,009,473**. This measures the
integer being reduced, regardless of how succinctly it is specified.
For example, checking each target against 250 million preselected
affine companions falls below **0.00043146%** in 14 tests.

| Survivor tests | Minimum b, sieve primes through \(2^b\) | Minimum b, optimal P with up to \(2^b\) bits |
|---:|---:|---:|
| 13 | 9,684,209 | 9,684,209 |
| 14 | 9,009,473 | 9,009,473 |
| 365 | 353,858 | 353,859 |

The trial counts measure individual accepted candidates. The 14-test
case is a comparison with the projected Mersenne throughput. The dense
candidates here have different arithmetic. Constructing or evaluating
the enormous sieve cheaply remains open.

## Sampling and bounds at smaller cutoffs

Use the [fresh distribution of q](grid_radial_seed.md#distribution-of-the-product),
including the abort rule. Set \(N=332192810,\ X=2^N,\ H=2^{N+44}\).
After obtaining q, draw h uniformly and independently from
\[
 h_0+1,\ldots,h_0+L,\quad
 h_0=\lfloor(X-1)/q\rfloor,\quad L=\lfloor X/q\rfloor,\quad n=1+qh.
\]
Thus \(X<n\le2X\), with exactly 100,000,001 decimal digits.
After each rejection draw again. Test the first k survivors in order,
allowing repeats. Shortfall at \(2^{30}\) proposals counts as failure.
For each test give the [order and cubic certificate](grid_radial_order_tree.md#certificate)
a fresh uniform witness in \([1,n)\). The table bounds the number of
tests needed for a 50% chance, including the cap, step and witness
losses.

| Screen | Necessary tests | Sufficient tests |
|---|---:|---:|
| All primes through \(2^{28}\) | 4,614,722 | 4,619,625 |
| All primes through \(2^{64}\) | 2,019,808 | 2,020,218 |
| All primes through \(2^{84}\) | 1,538,967 | 1,539,148 |
| All primes through \(2^{128}\) | 1,009,981 | 1,010,032 |
| All primes through \(2^{1024}\) | 126,251 | 126,251 |
| All primes through \(2^{100000}\) | 1,293 | 1,293 |
| Any P up to \(2^{58}\) bits, optimized | 2,249,135 | 2,249,783 |

The upper bound on success also lets P depend on q, earlier outcomes
and private coins. Each choice precedes the new independent h.
Every survivor counts as a test. Additional selection using the actual
candidate, a rule ranking all positions on a known grid, or a collective
primality computation would require a separate analysis.

## Shared divisibility

Take a target \(n=1+qh\) and companions \(m_i=a_i h+b_i\) in
\([1,H)\) throughout the interval. Then
\[
 \gcd(n,m_i)=\gcd(n,qm_i-a_i n)=\gcd(n,qb_i-a_i)
\]
because \((q,n)=1\). For example a translated companion
\(1+q(h+d)\) tests just \(\gcd(n,d)\). Exclude identically proportional
companions, which would reject every n under this rule.
Every nonzero determinant has magnitude below \(2H^2\) since
\(|a_i|<H\). Their product in absolute value has at most
\(250000000(2(N+44)+1)<2^{58}\) bits. This gives the 14-test bound
and at least 2,249,135 tests for such a rule. The sufficient number in
the last row uses a primorial of the allowed size and can involve
more companions.

## Prime numerator

With probability greater than \(1-2^{-38}\) the step succeeds and has
the [uniform discrepancy](grid_radial_seed.md#discrepancy-on-the-920562-scales)
\[
 \sup_{x\le 3H}
 |\varphi(2q)\theta(x;2q,1)-\theta(x;2,1)|\le H2^{-100}.
\]
Fix such a q. Then \(q/\varphi(q)<1+2^{-492}\), \(q^3>H\)
and \(L>2^{221243945}\). Let \(x_0=1+qh_0\) and \(x_1=x_0+qL\).
The prime labels are exactly the primes 1 modulo \(2q\) in this
interval, since all these primes are odd. Using
\(|\theta(x)-x|\le0.05x/\log^2 x\) at the endpoints gives the relative
error in the log-weighted sum
\[
 6(0.05)/((N-1)\log 2)^2+2^{-54}<2^{-50}.
\]
Here \(qL>X/2\), \(x_0>X/2,\ x_0+x_1\le3X\).
Divide the sum by the largest or smallest possible log. The probability
of primality per raw proposal lies between
\[
 \frac{q}{\varphi(q)}\frac{1-2^{-50}}{(N+1)\log2}
 \quad\hbox{and}\quad
 \frac{q}{\varphi(q)}\frac{1+2^{-50}}{N\log2}.
\]
[Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

## Two-sided sieve denominator

Let \(Z=2^{9700000}, D=2^{105700000}\). Take any subset S of
primes up to Z coprime to q. Write \(A(S)=\prod_{p\in S}(1-1/p)\)
and \(M(x)=\prod_{p\le x}(1-1/p)^{-1}\).
For each p there is one forbidden residue of h. The
[Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with squarefree indices \(d\le D\) supported on S gives
\[
 \Pr(\text{survive }S)\le 1/G(S)+D^2/L,\qquad
 G(S)=\sum_d\prod_{p\mid d}(p-1)^{-1}.
\]
There is a single class modulo each lcm, with endpoint error at
most one and weights bounded in magnitude by one.

The exact identity
\[
 A(S)G(S)=\Pr\left(\sum_{p\in S}B_p\log p\le\log D\right)
\]
uses auxiliary independent Bernoulli variables \(B_p\) of means \(1/p\).
It follows by expanding by the selected subset of primes. This
identity concerns the sieve weights and requires no independence
of actual divisibility events.

For \(z=Z\) or \(z=\sqrt Z\), take \(S\subseteq[2,z]\),
\(v=\log z,\ x=27\log2,\ u_p=\log p/v\). For \(j=1,2,3\),
\[
 \sum_{p\le z} u_p^j/p
 \le (1+x)(x/v)^j + 1.0002(1/v+1/j).
\]
Below \(2^{27}\) use the harmonic sum. Above that point integrate
\((\log t)^{j-1}/t\) against \(d\theta(t)\). This function decreases
there and \(\theta(t)<1.0002t\), giving the second term by partial
summation. The three bounds are below 1.001, 0.501 and 0.335.
With \(s=3.5\), the exponential moment bound for the missing
probability is
\[
 \delta_z=\exp\left(1.001s+0.501s^2/2+
 0.335(e^s-1-s-s^2/2)-s\log D/v\right).
\]
Indeed \(u_p^j\le u_p^3\) at \(j\ge3\). The replay gives
\(\delta_Z<3.654\cdot10^{-11}\) and
\(\delta_{\sqrt Z}<10^{-27}\).

For a matching lower bound, partition rejected positions by their
**first** excluded prime p. Apply the upper square for the earlier
primes \(S_{<p}\) on the single class modulo p. The mass of this part
is at most
\[
 \frac{A(S_{<p})}{p(1-\delta_z)}+D^2/L,
\]
with \(z=\sqrt Z\) for \(p\le\sqrt Z\) and Z otherwise. Summing
\(A(S_{<p})/p\) telescopes to \(1-A(S)\). In the later range alone
its sum divided by \(A(S)\) is at most \(M(Z)/M(\sqrt Z)-1<1.001\).
The earlier range costs at most \(M(Z)<12000000\) in this ratio.
All endpoint errors together cost at most \(ZD^2/L<2^{-140000}\).

For any P of at most \(2^{9684211}\) bits take S to consist of its
eligible prime factors up to Z. Even charging one distinct prime per
bit, larger factors together strike at most
\(2^{9684211}(1/Z+1/L)<2^{-15000}\) of the proposals.
Consequently the actual survival probability, including these larger
factors, is between \(A(S)(1-4\cdot10^{-11})\) and
\(A(S)(1+4\cdot10^{-11})\).

## From these estimates to exact thresholds

For a sieve through \(2^b\), use \(x_-=x_+=2^b\). For the budget
of \(2^b\) bits instead take \(x_-=0.693\cdot2^b\),
\(x_+=0.694\cdot2^b\). At every b used here
\(\theta(x_-)<2^b\log2<\theta(x_+)\) for the budget case.
The primorial through \(x_-\) fits. Any allowed product has fewer
distinct factors than the primorial through \(x_+\), since replacing
its primes by the earliest ones can only decrease size. This
replacement also increases the inverse survival multiplier. Thus
\(1/A(S)\le M(x_+)\) in both cases. For the lower construction
\(1/A(S)\ge M(x_-)\varphi(q)/q\), and every prime target survives.
For the cutoff calculations the largest primorial has fewer than
\(2^{9684211}\) bits.

Use \(M_\pm(x)=e^\gamma\log x(1\pm0.2/\log^2 x)\), and set
\(\epsilon=4\cdot10^{-11}\). Conditional on survival, the attainable
lower and universal upper prime rates are
\[
 r_-=\frac{(1-2^{-50})M_-(x_-)}{(N+1)\log2(1+\epsilon)},\quad
 r_+=\frac{(1+2^{-50})(1+2^{-492})M_+(x_+)}{N\log2(1-\epsilon)}.
\]
The lower construction samples independently conditional on q.
The upper bound holds at each surviving test even if the filter is
chosen adaptively after earlier observations. Iterating conditional
failure probabilities gives the same upper bound as k independent
tests of rate \(r_+\).

For the lower construction the expected number of survivors in
\(2^{30}\) draws is at least \(E=2^{30}(1-\epsilon)/M_+(x_+)\).
The replay checks \(E>k\) and
\(\exp(-(E-k)^2/(2E))<2^{-40}\) at every reported endpoint.
The chance of a failed witness at any prime costs at most
\(2^{30}\cdot216697/2^{511}<2^{-460}\). Including the step loss,
the bounds on success are \(1-(1-r_-)^k-2^{-37}\) for the
construction and \(1-(1-r_+)^k+2^{-37}\) for the upper limit.
For each threshold the replay compares the upper bound at b minus
one and the lower bound at b with \(1/2\). For the tightest positive
case, the 14-test product budget, the lower bound exceeds
0.5000000002504.

## Finite checks

At \(q=29\cdot31,\ X=2^{22}\) the replay visited all 4,665 labels.
The cubic order proof and FLINT agreed on 318 primes and all remaining
labels. Four simultaneous affine gcd checks agreed with the fixed
determinant product at every position. All 256 subsets of the primes
through 19 satisfied the upper square and first-exclusion lower bound
at level 12. The large-parameter calculations use 180-bit interval
arithmetic. The replay used 0.43 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_flat_transfer.py
~~~
