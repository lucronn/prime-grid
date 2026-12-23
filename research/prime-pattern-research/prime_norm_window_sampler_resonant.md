# Shortlists from displaced frequencies and deep strike records

Grant free access on a row to **every** prime strike through
\(2^{128}\), including repeat strikes. Even with arbitrary
processing of those records, keeping at most 1,024 of the
32,767 positions per row gives probability below **.498769**
that any selected position on the 300-row draw is prime.
This ceiling uses no prime supply hypothesis. It grants
perfect downstream selection, proof and replay.

Under Dirichlet GRH the same exclusion extends to all strikes
through \(2^{410}\) and an extra ten million bits of the
progression partition defined below. With records through
\(2^{108}\) and 43 million extra bits, even a **single initial
decision** on each row, followed by perfect processing of at
most 32 admitted rows and abort on overflow, has probability
below **.499853**. This directly tests the first measurement
of the [signed admission rule](prime_norm_window_sampler_admission.md).

## What the row can use

Use the [cubic grid](prime_norm_window_sampler_cubic.md) and the
[unwrapped labels](prime_norm_window_sampler_bulk.md)
\(n_i=o+m(x+i y)\), \(x,y\) uniform on
\([0,K)\), \(K=2^{219000000}\). There are \(w=32767\) slots.
For an individual row fix its slope \(y\), independent randomness
and training. The selector may use the identity of its row.
It observes the start \(x\) through the following data.

* At each prime \(2^{20}<p\le 2^T\) reveal all slots it strikes.
  One strike identifies \(x\bmod p\) because \(m\) is a unit.
  There are \(\nu_p\le w\) possible striking residues. A blank
  excludes all of them. The proof also allows arbitrary sets
  of at most \(w\) distinguished residues per prime fixed
  before the start, reporting an exact hit residue or a blank.
* The record of positive replies gives a single equality
  progression with step \(D\), the product of hitting primes.
  Before enforcing the misses, permit a further partition
  of that progression into at most \(2^B\) disjoint arithmetic
  progressions on which the entire proposal is fixed. The
  partition may depend on the full report. Complete paths
  on inconsistent inputs without exceeding the same bound.

These are separate row rules. Fixed common randomness independent
of the rows can be conditioned on throughout. The
[whole-grid comparison](prime_norm_window_sampler_centers.md)
addresses choices using other rows before the cut.

### Charging arbitrary batches after ranking information arrives

At an intermediate progression of step \(u\) query a batch of
64-bit words \(\lfloor 2^{64}\{\alpha_j x+\beta_j\}\rfloor\).
Include a separate index for each slot. For a phase on a label
the effective slope already includes the multiplier \(m\).
Write \(\alpha_j=a_j/Q+\epsilon_j\) with a common denominator
in that batch. Reveal \(x\bmod Q\) too. The residue split costs
\(q=Q/\gcd(Q,u)\) children. At each such residue the rational
parts are fixed modulo one. For start span \(J\) the unwrapped
floors of the remaining affine functions are monotone with at
most
\[
 W=1+\sum_{\epsilon_j\ne0}(1+\lfloor 2^{64}J|\epsilon_j|\rfloor)
\]
constant-answer intervals in the joint partition. This counts
both signs and exact endpoint ties. Allow subsequent choices
of frequencies, shifts and centers to depend on prior replies.
A path limit \(\sum\log_2(qW)\le B\) suffices by assigning each
child \(1/(qW)\) of its parent's weight. Repeated rational
denominators only charge for their new least common multiple.

A joint batch of 5,026,590 directions, each read on the whole
row and drifting at most one turn across the box, costs at most
102 extra interval bits. Exact rational directions can instead
be chosen sequentially with zero interval charge. With 35-bit
denominators even the joint displaced batch gives a first-cut
retention ceiling below .797415 under the supply assumption,
short of the [.81450625 cumulative requirement](prime_norm_window_sampler_cascade.md).
The count comes from dividing the stage budget by the
[synthetic phase timing](prime_norm_window_sampler_phase.md).
A different producer has its own price. The theorem counts
observations and allows unlimited subsequent computation.

The [neighbor experiment](prime_norm_window_sampler_neighbors.md)
uses a whole packet of numerators per prime. Summing them
leaves only the strike record and one shared phase. To give a
selector even the **exact** value of a trigonometric combination
one needs control of its actual partition. For this particular
ranking, tie order is fixed and the scores have the form
\(a_i+b_i\cos(2\pi x/K+c_i)\) at fixed slope and report.
Any pair difference is constant plus one sinusoid, with at most
two zeros on the half-open period unless identical. Cutting out
even the individual ties costs at most \(1+4\binom w2<2^{32}\)
intervals. Thus the bound for \(T=52,\ B=49000000\) covers
this exact ranking with ample room. Floating-point ties require
their own partition or a specified word implementation.

## Product-weighted record and miss bounds

Put \(Z=2^T,\ l=20\ln2,\ h=T\ln2,\ V_+=.04049846092782\).
By the [wheel estimate](prime_norm_window_sampler_log.md),
[prime product inequality](quadratic_line_radius_strip_square_budget.md)
and [integration of its logarithm](prime_norm_window_sampler_transcript.md),
\[
 \begin{aligned}
 M&=e^\gamma(h+1/(2h)),\\
 \sum_p\nu_p/p&\le\lambda=w\ln(V_+M),\\
 \sum_p(\nu_p/p)\log_2p&\le\mu=w(T-20+2T/(2l^2-1)).
 \end{aligned}
\]
Use \(r=1.07,\ L=\lceil r\mu\rceil+T\) and
\(\delta=\exp((r-1-r\ln r)\mu/T)\). In the independent
residue model, Chernoff at \(t=\ln(r)/T\) bounds the chance
that the total hit weight exceeds \(L-T\) by \(\delta\).
This uses the chord bound on \(e^{tv}-1\) for \(0\le v\le T\).

For the actual start, expand
\(\prod_p(1+I_p(e^{t\log_2p}-1))\), with \(I_p\) the hit
indicator, retaining only subsets of product at most \(2^L\).
On a path above the cutoff, the first prefix of hits crossing
\(L-T\) still has weight at most \(L\). All its subsets remain
in the expansion, so the partial sum exceeds \(e^{t(L-T)}\).
Each retained intersection has probability at most twice its
independent value by counting complete periods and the one
remaining fragment. Positivity gives an actual tail at most
\(2\delta\). The number of retained records is bounded by
\[
   \sum_{d\le2^L}\prod_{p\mid d}\nu_p
       \le 2^L\prod_p(1+\nu_p/p)\le 2^{C},
     \qquad C=L+\lceil\lambda/\ln2\rceil ,
\]
where \(d\) is squarefree on the specified support.

Set \(s=219000000-C-B-256\). Discard progressions with
fewer than \(2^s\) points before enforcing misses. The loss,
summed even over inconsistent records, is at most \(2^{-256}\).
On any remaining progression with step \(u\), a missed prime
dividing \(u\) permits everything or rules out the progression.
For all other misses put
\[
 g_p=(\nu_p-p I_p)/(p-\nu_p),\quad
 \Psi=\sum_{d\le2^L}\prod_{p\mid d}g_p,\quad
 G=\sum_{d\le2^L}\prod_{p\mid d}\nu_p/(p-\nu_p).
\]
These sums now use only those remaining misses. Let \(A\)
indicate that they are all satisfied. The
[lower bound after conditioning on misses](prime_norm_window_sampler_phase.md)
applies at this new level. In detail the squared norm of
\(\Psi\) is \(G\), and \(G\ge(1-\delta)G_\infty\) for
\(G_\infty=\prod(1-\nu_p/p)^{-1}\). On a hit at \(p\),
pair products with their extension by \(p\). Only products
larger than \(2^L/p\) omitting \(p\) remain, of squared norm
at most \(\delta G_\infty\) by the same independent tail.
Using \(AG^2\ge (1-\sum I_p)\Psi^2\) gives
\[
      \operatorname{mean} A\ge b/G,\qquad
 b=1-\xi-(1+\xi)\lambda\delta/(1-\delta),\qquad \xi=2^{-280}.
\]
Here the [frequency separation error](prime_norm_window_sampler.md)
on the original and each restricted progression, relative to
its nominal length, is bounded by
\(2^{T+2L-s}(2+2L\ln2)<\xi\). The [replay](prime_norm_window_sampler_resonant.py)
checks \(b>1-2^{-29}\) for each setting.

## Two prime ceilings on an admitted progression

For a fixed position let \(E_i\) denote primality. Define
\[
 R=\lfloor(s-320)/2\rfloor-L,\qquad
 M_*=\frac{M}{1-219000000/(T(2^T-1))}.
\]
This last denominator charges all prime support of \(u<K\)
above \(Z\). For any allowed row event \(F\), both methods give
\[
       \Pr(E_i\cap F)\le c\Pr(F)+\tau .
\]
The same proof bounds the expected number of primes in any
ordered list of at most \(k\) choices by \(k(c+\tau)\).
The position can be chosen separately on each progression.

**Sieve.** Multiply \(\Psi\) by the ordinary Selberg sum for
the selected position at level \(2^R\) using only primes
above \(Z\) coprime to the step. The late squared norm is at
least \(R\ln2/M_*\) by the
[harmonic bound](prime_norm_window_sampler.md). On a prime
satisfying the misses both sums take their respective squared
norms as values. Their frequency supports use coprime
denominators and \(2(L+R)\le s-320\), so the relative error
of the joint square is below \(\xi\). Divide by the lower
bound on the admitted fraction. This gives
\[
 c=(1+\xi)M_* /(bR\ln2),\qquad \tau=2\delta+2^{-256}.
\]

**Dirichlet GRH.** On one progression of \(N\) points sum
\(\Psi^2 [E_i]\). For a squarefree index \(d\) the product
of centered factors has absolute residue-table sum
\(\prod_{p\mid d}2\nu_p\), since each factor has that local
sum. The table expansion of \(\Psi\) therefore costs at most
\(2^L\prod_p(1+2\nu_p/p)\le 2^Le^{2\lambda}\).
For the square, multiply these costs. Each compatible pair
of assignments gives one congruence modulo their least common
multiple. Incompatible pairs contribute zero.

Apply the [explicit progression estimate](prime_norm_window_sampler_local.md)
to each such assignment, keeping the **same** two physical
endpoints until summing all signed terms. Use the first and
last labels on this progression, including a possible endpoint
correction. The error per term is at most \(2^{H/2+30}\) for
\(H=332192840\). Indeed \(u\le 2^{219000000-s+1}\), so
\(m u 2^{2L}<2^H\). A nonunit class has no prime since the
moduli are smaller than every label here.

The main integral divided by \(mu\) is at most
\(N/((H-34)\ln2)\). For the base progression multiply by
\(mu/\varphi(mu)\). The remaining factor after summation
is the expectation of \(\Psi^2\) over independent uniform
residues avoiding the one residue at each remaining prime
that would make the target label divisible. This follows
term by term from the progression density \(1/\varphi(d)\)
on compatible assignments. Its value is at most the ordinary
norm \(G\) times \(\prod p/(p-1)\) over these primes,
by nonnegativity. Those primes are disjoint from \(mu\).
Together the density corrections are at most \(M_*\).
Divide by \(G^2\) for the upper indicator and by the earlier
lower fraction \(b/G\) for the main term. Sum endpoint errors
absolutely over all records and leaves using \(G\ge1\).
When
\[
 B+C+2L+4\lambda/\ln2 < 219000000-H/2-30-512,
\]
the summed normalized error is below \(2^{-512}\). Thus
\[
 c=M_* /(b(H-34)\ln2),\qquad
 \tau=2\delta+2^{-256}+2^{-512}.
\]

## Probability over rows and prime recall

For lists chosen separately on the ideal rows, the events
that a list contains a prime are independent through order
four. They each have probability at most \(v=k(c+\tau)\).
Enlarge the events independently to common probability \(v\).
The first three inclusion-exclusion terms give the upper bound
\(300v-\binom{300}2v^2+\binom{300}3v^3\). Charge a further
\(8.763\cdot10^{-10}\) for the cubic tape and guards. For prime
recall only, divide \(v\) by \(w\rho\) using the
[Dirichlet GRH supply bound](prime_norm_window_sampler_bulk.md).
Thus the sieve rows give unconditional probability ceilings
and conditional recall ceilings. Values round upward.

| \(T\) | Extra bits \(B\) | List | Method | Recall upper | Any prime in all lists, upper |
| ---: | ---: | ---: | --- | ---: | ---: |
| 32 | 0 | 1,024 | Sieve | .152989 | .149005 |
| 32 | 51,000,000 | 1,024 | GRH | .050130 | .051477 |
| 32 | 160,850,982 | 1,024 | Sieve | .585883 | .466397 |
| 32 | 175,930,752 | 1,024 | Sieve | .797415 | .586480 |
| 52 | 49,000,000 | 1,024 | GRH | .081280 | .082127 |
| 128 | 0 | 1,024 | Sieve | .640454 | .498769 |
| 410 | 10,000,000 | 1,024 | GRH | .640613 | .498862 |
| 512 | 100,000 | 1,024 | GRH | .799983 | .587866 |
| 1,400 | 2,000,000 | 32 | Sieve | .640789 | .498964 |
| 1,960 | 2,000,000 | 1 | Sieve | .170582 | .164665 |

## Can the first signed measurement come from these reports?

Fix independent shared coins. Let \(F_j\) be the decision to
admit row \(j\), using that row alone, and write \(H_j\) for
admission with a prime anywhere on that row. With
\(m_0=\sum_j\Pr(F_j)\),
\(\sum_j\Pr(H_j)\le w(cm_0+300\tau)\). At \(m_0\le32\)
use this directly. Otherwise write \(m_0=32+x\). Given \(H_j\)
of positive probability, the other admission indicators remain
pairwise independent with their original means by three-wise
independence. Their count has mean \(a\ge31+x\) and variance
at most \(a\). At most 31 others may be admitted because this
schedule aborts above 32. Cantelli gives conditional probability
at most \(a/(a+(a-31)^2)\le(31+x)/(31+x+x^2)\).
Multiply by the sum of the \(H_j\) probabilities, using
\[
 (32+x)\frac{31+x}{31+x+x^2}-32
       =\frac{31x(1-x)}{31+x+x^2}\le1/4 .
\]
Thus success is at most \(32.25wc+300w\tau+10^{-9}\) including
the rounding cubic and tape allowance. This grants perfect
processing of every admitted slot. The bound is uniform in
the fixed common coins.

At \(T=108\) sharpen the transition near the cap. Set
\(d=w(c+\tau),\ z=35.5wc+300w\tau<1\). For \(x\ge3.5\)
the product of the linear and Cantelli bounds decreases,
giving \(z\cdot34.5/(34.5+3.5^2)\) before tape costs.
For \(m_0\le35.5\) use \(p_j=\Pr(H_j)\le d,\ S=\sum p_j\le z\).
Third-order inclusion-exclusion gives
\[
 S-S^2/2+S^3/6+(1-S)\sum_j p_j^2/2+\sum_j p_j^3/3
 \le z-z^2/2+z^3/6+(1-z)dz/2+d^2 z/3 .
\]
Indeed replace the power sums by \(dS,d^2 S\), after which
the derivative on \([0,z]\) is at least \((1-d)/2\).

For the actual root request, let \(G_0\) denote a guaranteed
prime win and \(A_0\) a possible admission at error \(1/32\).
Then \(G_0\subseteq A_0\). The
[admission analysis](prime_norm_window_sampler_admission.md)
gives a forced prime win probability above \(p=.00326141\)
and possible admission probability below \(q=14.68/300\).
These are ideal-row probabilities over all randomness.
For one proposed decision \(F\), the disjoint events
\(G_0\setminus F\) and \(F\setminus A_0\) both force an
impossible reply. Write their probabilities as \(u_0,v_0\).
Then \(p-u_0\le w(c(q+v_0)+\tau)\). Since \(wc<1\), the
invalid rate is at least \(p-w(cq+\tau)\). These bounds
use Dirichlet GRH.

| \(T\) | Extra bits | Impossible reply probability, lower | Success with abort at 33, upper |
| ---: | ---: | ---: | ---: |
| 32 | 51,000,000 | .00298558 | .181781 |
| 52 | 49,000,000 | .00281420 | .294733 |
| 64 | 47,000,000 | .00271108 | .362701 |
| 88 | 45,000,000 | .00250479 | .498654 |
| 108 | 43,000,000 | .00233288 | .499853 |
| 128 | 40,000,000 | .00216095 | .725263 |
| 350 | 15,000,000 | .00025253 | 1 |

## Checks

The [replay](prime_norm_window_sampler_resonant.py) checks the
constants at 192-bit precision, 128 product-truncation controls
and 13,107 inputs to a two-stage adaptive partition, including
negative drift, zero drift, shared factors and exact ties.
Independent estimates confirmed the \(T=128,410\) progression
lengths and probability ceilings. All numerical tests here use
small controls or parameters of the analysis.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_resonant.py
~~~
