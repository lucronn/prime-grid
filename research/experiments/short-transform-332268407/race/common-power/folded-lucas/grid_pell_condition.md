# Can a rare pattern of surviving neighbors pick a prime?

On a random translation of the [wide Pell grid](grid_pell_six.md), I
allowed the target pixel to be chosen **after seeing every strike**
through \(2^{20}\) on all 33,554,432 positions. Every nonempty pattern
gives an actual prime fraction below **9.586 per million** at that
target. This requires at least **72,314** fresh independent draws
for 50% even with free choice of the pattern.

The following bounds instead allow a complete map through \(2^{19}\),
then adaptive neighbor probes through \(2^{128}\), and a free screen
of the target through \(2^{128}\).

| Adaptive probes | Upper prime fraction | Necessary fresh independent draws for 50% |
|---:|---:|---:|
| 1,024 | 0.000134373 | 5,159 |
| 4,096 | 0.000232162 | 2,986 |
| 6,144 | 0.000452480 | 1,532 |
| 8,000 | 0.003167446 | 219 |

Draw counts use unrounded bounds. With 4,096 probes, the chance across
14 nominations in the same translated window is below **0.326%** by
the union bound. This allows binary prime replies. Fix the selector's
coins and simulate all prime replies as failures, retaining the actual
screen replies. Any first success is on this list. Count all screen
replies used to adapt the list toward the probe budget.

## Selection rule

Set \(a=7700000,\ s=55365436-a,\ T=2^{a+25}\). Use the labels
\[
 u_j=10^9 2^a+1+10j,\quad b_j=2^su_j,\quad
 N_j=1-44b_j^2+21296b_j^6,\qquad 0\le j<T.
\]
All have 100,000,001 digits. Choose a uniform origin
\(0\le i<T-2^{25}\). A probe selects any offset \(0\le h<2^{25}\)
and any ordered subset of primes through \(B=2^{128}\). It returns the
first prime in that order striking \(N_{i+h}\), or reports survival.
Offsets and lists can depend on the supplied map and all earlier replies. This includes
row, column and diagonal survival patterns, their overlaps, and selecting
the target offset by any function of the replies. The high cutoff is a
mathematical allowance. The analysis charges no time for screening.

The bound holds conditional on any nonempty transcript and, optionally,
on survival of the chosen target through B. Without the latter condition
the extra translations are all composite at the target. Mixtures of
transcripts inherit the bound, so any pattern can be used for acceptance.
The selector observes the grid through these probes. The theorem leaves
open selectors using the actual origin within a tie, exact primality of
companions as a condition for accepting a window, and the distribution
of primes on the original fixed list.

## Turning a transcript into local constraints

Fix a path with at most \(q\) replies. At primes with any strike,
partition further by the origin's residue. There are at most q such
primes. Also pin the origin modulo each represented prime
\(p=x^2+11y^2\) up to \(Y=2^{19}\). By the
[six-root identity](grid_pell_six.md#why-only-six-matches-occur),
only represented primes can strike. The product of the latter small
primes has fewer than 126,000 bits. Each consistent part therefore
runs down a progression of at least
\[
 H_0=2^{7700024-126000-128q}
\]
consecutive parameters. Discard any part contradicting a pinned reply.

At each remaining prime \(Y<p\le B\), all that is required is avoidance
of a union of forbidden residue classes. This includes every prime
examined before the reported hit on each query. If the union has size
\(r_p\), then \(r_p\le(q+1)\rho(p)\), with \(\rho(p)=6\) for
represented primes and zero otherwise. The extra term covers the
target screen. The progression step is invertible at all unpinned
primes. Thus this reduction handles overlapping queries and adversarial
choices of the probe lists.

Write \(\alpha_p=r_p/p,\ V=\prod(1-\alpha_p),\
\eta=6(q+1)/Y<1\). The
[ideal product and moment estimates](grid_pell_six.md#bounding-even-the-free-128-bit-screen)
give \(P(B)<97\) and \(\sum_{p\le B}\rho(p)\log p/p<106\).
The [replay](grid_pell_condition.py) verifies \(P(Y)>7.4\) and that
the corresponding small-prime moment exceeds 9. At represented primes
the log of the ideal factor is \(-6\log(1-1/p)\ge6/p\). Hence
\[
 \sum\alpha_p\le M=(q+1)\log(97/7.4),\qquad
 \sum\alpha_p\frac{\log p}{\log B}\le J=(q+1)\frac{106-9}{\log B},
 \qquad -\log V\le C=-M\frac{\log(1-\eta)}{\eta}.
\]

## A product cutoff for rare events

Let \(X_p\) be the indicator of a forbidden residue, and
\(X_n=\prod_{p\mid n}X_p\) on squarefree products of the unpinned
primes up to B. Expand \(\prod(1-X_p)\) in increasing prime order,
stopping a term the moment its product exceeds \(L=2^d/B\). The exact
expression consists of the usual signed terms for \(n\le L\), plus
\[
 \mu(n)X_n\prod_{p>P^+(n)}(1-X_p)
 \quad\text{for each } n>L,\quad n/P^+(n)\le L,
\]
where \(P^+(n)\) is the largest prime of n. These boundary products
are at most \(2^d\). Replacing the trailing product by zero or one
according to sign gives pointwise upper and lower brackets with
coefficients of magnitude at most one.

In the independent residue model, their expected gap divided by V is
at most
\[
 V^{-1}\sum_{n>L}\prod_{p\mid n}\alpha_p
 \le \exp\!\left(C+M+(e^t-1)J-\frac{t(d-128)}{128}\right),
 \qquad t=1.8 .
\]
Indeed multiply each summand by \((n/L)^{t/\log B}\), take the Euler
product, and use convexity \(p^{t/\log B}\le
1+(e^t-1)\log p/\log B\). This relative bound controls even extremely
rare joint survival.

## From local counts to actual primes

Use the [Selberg upper square](grid_classselection.md#the-selberg-square)
on the target with primes **above** B and level \(Z=2^z\). Every target
prime exceeds Z. The square is nonnegative, so the upper bracket may
multiply it. Its independent-model expectation factors into that of
the bracket and the Selberg expectation \(1/G_{>B}(Z)\), since the
two prime sets are disjoint. By the
[large-prime ideal sum](grid_pell_six.md#from-ideals-to-a-survivor-fraction),
\[
 \frac{1}{G_{>B}(Z)}
 \le \frac{97\exp(3/B)}{0.31559\log Z-1}.
\]

For the actual progression of length \(H\ge H_0\), each specified
residue class contributes counting error at most one. The total number
of small residue classes summed in either bracket is at most
\(\sum_{n\le2^d}\prod_{p\mid n}r_p\le 2^d\prod(1+\alpha_p)\le2^de^M\).
Each pair of Selberg indices \(j,k\) has coefficient magnitude at most
one and at most \(\tau_6(j)\tau_6(k)\) target classes, with
\(\tau_6\) counting ordered six-factor decompositions. The two sets of
residues combine by CRT. Therefore the total rounding error divided
by \(HV\), for both the upper numerator and the lower denominator,
is bounded by
\[
 \frac{2^d e^{M+C}Z^2(1+\log Z)^{10}}{H_0}.
\]

| \(q\) | \(d\) | \(z\) |
|---:|---:|---:|
| 1,024 | 830,000 | 3,300,000 |
| 4,096 | 3,180,000 | 1,910,000 |
| 6,144 | 4,760,000 | 980,000 |
| 8,000 | 6,200,000 | 140,000 |

Both relative errors are below \(2^{-1000}\) in each row. Dividing
the bounds gives the stated rates using the displayed upper estimate
for \(1/G_{>B}(Z)\) times \(1+2^{-500}\). The calculation applies
separately to every pinned part and then to their mixture.

For the separate complete map through \(2^{20}\), pin every represented
prime through that cutoff. Their product has fewer than 252,000 bits.
These residues determine all strike locations, so each pinned part
fixes the choice of target. At a target with no strike the large-prime
square applies directly with \(B=2^{20}\), \(P(B)<7.8\) and
\(z=3,720,000\). The rounding error is bounded by
\(Z^2(1+\log Z)^{10}/2^{7448024}<2^{-1000}\). This gives the
first bound with no restriction on the number of probes at that depth.

The replay also exhausts all 512 strike vectors of a nine-prime
boundary example. A separate adaptive two-query example on reduced
Pell labels compared the local transcript counts with all 256,573
translations modulo \(47\cdot53\cdot103\). All 16 path counts agreed,
including one empty path and 188,798 target survivors across the others.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_condition.py
~~~
