# Can interference sample primes from the grid?

A small classical simulation raised the prime fraction from **12.13% to
33.84%** among returned candidates. An ordinary divisibility screen
through the same cutoff reached **43.10%**. The Fourier calculation
is useful for bounding the resources needed to improve candidate selection.
[Simulation and interval arithmetic](grid_select_fourier.py)

At prize size an ideal version could reach 50% in 14 draws with
64,585,264 logical qubits in its three main registers alone. It assumes
a coherent signed state, exact operations and access to the
[certified step distribution](grid_radial_seed.md#distribution-of-the-product).
A matching limitation below explains why shrinking the frequency list
fails. Even with free preparation, any billion complete denominator groups
give at most **0.000217%** in 14 draws under this rule.

## Small checks

Take all 16,384 labels \(33,556,075+1,798k\), starting at \(k=0\).
FLINT and independent [order certificates](grid_circle_certified.py)
using the factors 29 and 31 agree on 1,987 primes. Neither classification
enters the Fourier coefficients. The simulation propagates the full
complex waves, projects onto uniquely identifiable frequencies and
performs the inverse transform. These probabilities sum the resulting
squared amplitudes over the verified primes.

| Maximum denominator D | Tags | Correctly erased | Prime and erased | Prime among returned | Prime after ordinary screening through D |
|---:|---:|---:|---:|---:|---:|
| 7 | 13 | 99.96% | 23.23% | 23.24% | 26.53% |
| 15 | 43 | 99.80% | 26.93% | 26.99% | 31.61% |
| 31 | 111 | 99.12% | 29.63% | 29.89% | 37.06% |
| 63 | 621 | 96.17% | 32.54% | 33.84% | 43.10% |

The table uses the full block and starts after signed state preparation.
At D = 63 the preparation accepts 1.4761% per attempt. Removing the signs
gave 0.4573% joint probability. Rounding each frequency to its nearest bin
gave 22.25%. The ordinary screen retained 4,610 labels and all 1,987 primes.
These comparisons measure selection quality. They exclude time spent
constructing the distributions.

Eleven simulations with one to 256 blocks checked the signed wave sum
against a real-space formula at every label, bin uniqueness, recovery
of both integers, retained probability and the spectral error bound.
An independent simulation with step 34 and D = 15 gave joint rates
of 31.38% to 32.36% on four adjacent 8,192-label blocks.

## Full interval

Use \(N=332192810,\ X=2^N,\ H=2^{44}X\). Draw a fresh q by the
[seed procedure](grid_radial_seed.md#discrepancy-on-the-920562-scales).
The estimates here use the [existing discrepancy bound](grid_flat_transfer.md#prime-numerator)
as an input. With probability exceeding \(1-2^{-38}\) the draw
succeeds and, uniformly for \(x\le3H\),
\[
 |\varphi(2q)\theta(x;2q,1)-\theta(x;2,1)|\le H2^{-100}.
\]
The probability is over the step draw. The analysis gives no certificate
that a particular saved q satisfies the discrepancy bound.

Set \(m=2q,\ n_0=1+m(\lfloor X/m\rfloor+1)\). Take the largest power
\(M=2^B\) with \(n_0+m(M-1)\le2X\). Then \(B\ge221243944\)
and \(mM>X/3\), since \(q<2^{110948864}\). This adaptive length
prevents the interval from becoming too short at the lower end of the
possible step sizes. Every \(n_k=n_0+mk\) for \(0\le k<M\) has
100,000,001 decimal digits.

Apply the discrepancy estimate at \(n_0-m\) and \(n_0+m(M-1)\).
The endpoint sum is at most \(3X\) and the smaller endpoint exceeds
\(X/2\). The relative error for the log-weighted sum is bounded by
\(9(0.05)/((N-1)\log 2)^2+6\cdot2^{-56}<2^{-48}\) using the
[same explicit theta estimate](grid_flat_transfer.md#prime-numerator).
For each good q the raw prime fraction therefore satisfies
\[
 \frac{m(1-2^{-48})}{\varphi(m)(N+1)\log 2}\le p_{\rm raw}
 \le\frac{m(1+2^{-48})}{\varphi(m)N\log 2}.
\]
For each draw take a fresh uniformly chosen aligned block of
\(T=2^w\) positions, \(w=2b+160\le B\). Write its first label as L.
The probability estimate averages over all blocks. A single block may
have a very different prime fraction.

## Signed input and ideal output

Let \(D=2^b-1\), \(1\le b\le110600000\). For every squarefree
\(1\le d\le D\) coprime to m use all \(0\le a<d\) coprime to d,
including \((a,d)=(0,1)\). Put
\[
 u_d=\frac1d\prod_{p\mid d,\ p\le31}\frac p{p-1},\quad
 S=\sum_d u_d,\qquad Z=\sum_d\varphi(d)u_d^2 .
\]
Prepare the pair with signed amplitude \(\mu(d)u_d/\sqrt Z\).
Using \(e(t)=\exp(2\pi i t)\), the formal wave on \(0\le k<T\) is
\[
 f_k=\frac1{\sqrt{TZ}}\sum_d\mu(d)u_d
       \sum_{a\bmod d}^{*} e(a(L+mk)/d).
\]
For every prime label the inner Ramanujan sum equals \(\mu(d)\)
because the label exceeds D. Thus the ideal squared mass on prime
positions, averaged over blocks, is \(p_{\rm raw} S^2/Z\).
The finite transform can have a small normalization error. The
projection below gives a physical success branch with its loss counted.

Termwise \(\varphi(d)u_d\le1\), hence \(Z\le S\).
For each odd \(n\le D\) coprime to q, write its part over primes
above 31 as a square times a squarefree integer. Combine that
squarefree integer with the product of distinct prime divisors at
most 31 to form d. Summing \(1/n\) at fixed d and relaxing the
upper cutoff yields at most \(u_d F\), with
\[
 F=\prod_{p>31}(1-p^{-2})^{-1}
   =\frac{\pi^2}8\prod_{3\le p\le31}(1-p^{-2})=1.00621644\ldots
\]
where products are over primes. The odd harmonic sum through D is
at least \(b\log 2/2\). Removing multiples of primes in q costs
less than a \(2^{-492}\) fraction. Consequently
\[
 S\ge(1-2^{-492})b\log 2/(2F),\qquad
 p_{\rm raw}S^2/Z\ge\frac{(1-2^{-48})(1-2^{-492})b}{F(N+1)}.
\]

For the preparation cost, choose a uniform shell \(0\le j<b\), a
uniform \(2^j\le d<2^{j+1}\) and a uniform \(0\le a<2^{j+1}\).
Keep valid pairs with extra amplitude \(\mu(d)2^j u_d/4\).
The product over odd primes through 31 is below four. After erasing
j and workspace the success probability is \(Z/(32b)\).
Since \(\sum_{p\mid d,p>31}1/p\ge1-\varphi(d)u_d\) and
\(\sum_{d:p\mid d}u_d\le S/p\) for each such p,
\(S-Z\le S\sum_{p>31}p^{-2}<S/31\). Acceptance exceeds 1.0416%.
Capping preparation at 2,048 independent tries loses less than
\(4.862\cdot10^{-10}\) per draw. This assumes reversible access to
the sign and support for d. The replay uses a tiny explicit table.
An affordable implementation at the required widths remains open.

## Removing the frequency labels

Attach phase \(e(aL/d)\), form the uniform wave \(e(k\beta)\)
with \(\beta=(ma\bmod d)/d\) and take the negative Fourier transform.
The bin amplitudes per input frequency are
\[
 C_{j,\beta}=T^{-1}\sum_{k=0}^{T-1}e(k(\beta-j/T)),\qquad
 |C_{j,\beta}|\le\min(1,1/(2T\|\beta-j/T\|)).
\]
The reduced fractions are separated on the circle by at least
\(D^{-2}\). Flag success only when \(\|\beta-j/T\|<1/(2D^2)\).
The strictly disjoint neighborhoods allow recovery of the unique
fraction by continued fractions with the circular endpoint identified.
The denominator and the inverse of m modulo d recover the pair,
with a separate convention for d = 1. Erase the pair reversibly on
success, clear scratch and keep an explicit success flag. Apply the
positive transform on the retained branch. Disjoint support in the
bin register makes the erasure an isometry there.

For the discarded matrix E, at fixed frequency each shell of width
\(1/T\) in circular distance has at most two bins. At fixed bin,
shells of width \(1/(2D^2)\) have at most two frequencies. Starting
each sum at shell one gives
\[
 \|E\|_1\le1+\log T,\quad
 \|E\|_\infty\le(2D^2/T)(1+\log T),\quad
 \|E\|_2\le\sqrt2(1+\log T)D/\sqrt T<2^{-52}.
\]
This is a bound on the complete discarded amplitude, including
interference. It also holds for a uniform mixture of blocks by taking
their orthogonal direct sum. The square root of the true joint prime
probability is therefore at least the square root of the ideal prime
mass minus \(2^{-52}\). Independently, erasure failure is below
\(2^{-132}\) since each discarded entry is at most \(D^2/T\) and
each column's discarded absolute sum is less than \(2^{28}\).

## Trials and costs

Count preparation or erasure failure against each draw. Use a fresh
[order witness and cubic check](grid_radial_order_tree.md#certificate)
on each label, with miss probability below \(2^{-493}\) for a prime.
If r is the resulting lower bound per draw given a good q, the
overall bound in h attempts is \((1-2^{-38})(1-(1-r)^h)\).
The table uses the first b clearing 50% under these inequalities.

| Draws | b | Transform width | Logical qubits for d, a and k |
|---:|---:|---:|---:|
| 2 | 97,901,863 | 195,803,886 | 391,607,612 |
| 3 | 68,957,223 | 137,914,606 | 275,829,052 |
| 5 | 43,269,493 | 86,539,146 | 173,078,132 |
| 10 | 22,384,250 | 44,768,660 | 89,537,160 |
| 14 | 16,146,276 | 32,292,712 | 64,585,264 |

For \(b=110600000\) the two-draw floor is 55.2281% with 442,400,160
logical qubits for these registers. The estimates assume ideal arithmetic
and exact controls. Workspace, error correction, gate synthesis and the
classical candidate proofs are extra. The existing proof schedule allows
up to 1,510,882,765 modular products per witness, plus verification.
The table gives a conditional query count. No hardware timing follows.

## Can a smaller list reproduce the gain?

Allow at most R distinct denominators in a block. Retain the same
restrictions on d, D, T and m. Give each complete group of reduced
numerators a common complex coefficient \(v_d\) before the phase,
normalized by \(\sum_d\varphi(d)|v_d|^2=1\). The groups and weights
may depend on the block and previous outcomes. Cauchy–Schwarz bounds
the ideal prime gain at each prime by \(G=\sum_d1/\varphi(d)\).
Allowing nonsquarefree denominators in addition also respects this
bound with G summed over squarefree denominators alone. At a prime
larger than D each additional group's Ramanujan sum is zero.

Write \(\operatorname{rad}(n)\) for the product of distinct prime
divisors of n. Summing a geometric series at each prime gives
\[
 G=\sum_{\operatorname{rad}(n)\ {\rm selected}}1/n .
\]
All such n are odd. Terms through R contribute at most
\(1+\tfrac12\log R\). For larger terms write \(n=ds\) with
\(d=\operatorname{rad}(n),\ r=\operatorname{rad}(s)\mid d\).
For fixed odd s the eligible d exceed \(R/s\), number at most R and
are spaced by at least \(2r\). If the first is \(d_0\), the integral
bound for the decreasing reciprocal gives
\[
 \sum_d 1/d\le 1/d_0+\log(1+2rR/d_0)/(2r)
 \le [1+\tfrac12\log(1+2rs)]/r\le2\sqrt{s}/r.
\]
The last inequality uses \(r\le s\) and \(1+\frac12\log3+\log s
\le 2\sqrt{s}\) for \(s\ge1\). Sum over s to get
\[
 G\le C+\tfrac12\log R,\qquad
 C=1+2\prod_{p\ge3}\left(1+\frac1{p(\sqrt p-1)}\right)<7.473 .
\]
For an explicit upper bound on C, multiply through 31 and bound the
remaining product by \(\exp(2/(\sqrt{31}-1))\) via the integral from
31 to infinity. The resulting constant is 7.47214127788 rounded up.

Grant free input preparation and condition on successful erasure.
Use \(P=2(1+2^{-492})(1+2^{-48})/(N\log2)\). The probability
per returned candidate from a fresh uniform block is at most
\[
 U=\frac{(\sqrt{P(C+\tfrac12\log R)}+2^{-52})^2}{1-2^{-132}} .
\]
For 14 draws, granting automatic success on a bad step gives at most
\(1-(1-2^{-38})(1-U)^{14}\) when \(U\le1\). At
\(R=2^{16046501}\) this is below **49.99999935%**. The replay
also checked the bound at every support size up to 1,661 by ordering
all odd squarefree denominators through 4,095 by increasing totient.

Thus even optimized complete groups need more than \(2^{16046501}\)
denominators to reach 50% in 14 draws. This counts distinct terms
in the state. A coherent implementation can represent them implicitly.
The result is specific to uniform fresh blocks, one coefficient per
complete numerator group and the stated projection. Arbitrary
numerator weights, additional screening and selective block choice
would each require a different bound.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_fourier.py
~~~
