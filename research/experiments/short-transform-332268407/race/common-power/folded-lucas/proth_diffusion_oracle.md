# How much final noise can even perfect guidance tolerate?

The [26-bit Proth archive](proth_diffusion_cm.md) contains
4,798,585 eligible labels. Give a sampler free access to the
locations of **all** primes in the archive. Force one final
independent flip per bit with rates in \([f,1/2]\), rejecting
ineligible and previously tested labels. The table brackets the
best possible chance of testing at least one prime under the
independent equal-odds archive model. Each row includes the
chance that the whole archive contains no primes.

| Minimum rate \(f\) | 12 discovery tests and one replay slot | 13 discovery tests |
|---:|---:|---:|
| 15% | 52.43–53.50% | 53.45–54.44% |
| 16% | 47.83–49.06% | 49.23–50.42% |
| 16.5% | 45.04–46.27% | 46.58–47.80% |
| 20% | 22.93–23.51% | 24.37–25.01% |

The endpoints are rounded outward. A one-T4 year at the modeled
2,256,001 seconds per direct test has 13 slots. The 12-test column
reserves a full independent verification slot. Its 50% threshold
for perfect guidance lies between 15% and 16%, by nesting of the
allowed rates. Further rejection based on a score, continued
denoising and ranking clean outputs fall outside the sampler.
Measured outcomes of trained models are available for the
[generator](proth_diffusion_generate.md) and [quadratic-sign
ranking](proth_diffusion_signheat.md). [Replay](proth_diffusion_oracle.py)
· [Integer transform](proth_diffusion_floor.cpp)

## A conditional bound for any set of winners

Let \(A\) be the archive, \(W\) a fixed nonempty subset of desired
labels, \(d\) Hamming distance, \(\rho=f/(1-f)\), and
\[
 a_x(u)=\rho^{d(x,u)},\qquad H_x=\sum_{u\in A}a_x(u).
\]
A center \(x\) can be any 26-bit word. Any flip rate \(b\in[f,1/2]\)
is obtained by first flipping with probability \((b-f)/(1-2f)\)
and then with probability \(f\). For the rates in the table this
is a mixture of centers followed by the common rate \(f\). After
conditioning on acceptance the mixture weights can change, yet
the maximum conditional probability is bounded by that of a
single center. This argument also permits new centers and rates
after a rejected draw or a failed test.

For a lower bound, use a winner of minimum \(H\) as center at
every draw. After any misses the target still has weight one
and the denominator can only decrease. Thus at \(k\) tests the
chance of any hit is at least
\[
                    1-(1-1/\min_{t\in W}H_t)^k .                 \tag{1}
\]
For a unique winner \(t\), continuously centering at \(t\) is
optimal. At any state, triangle inequality gives
\(a_x(u)\ge a_x(t)a_t(u)\). Thus any conditional draw is a
mixture of drawing from the weights centered at \(t\) and
deliberately removing a loser. The centered policy draws in
size-biased order without replacement, realized by sorting
independent exponential clocks of rates \(a_t(u)\). This follows
by the exponential minimum law and memorylessness. Removing a
specified loser improves the rank of \(t\) by at most one place
under this coupling and uses one test. Inducting on tests left
proves optimality. Equation (1) ignores the decrease of the
denominator.

For a general set of winners define the overlap
\[
 Q=\sum_{\{s,t\}\subset W,\ s\ne t}\rho^{d(s,t)}
\]
with each unordered pair counted once. When \(x\in W\) the total
winner weight is at most \(1+Q\). When \(x\notin W\) it is at
most \(\rho+Q/\rho\). Indeed, apply the two-term Bonferroni
inequality to independent events with probabilities
\(a_x(t)/\rho\le1\). Their union has probability at most one,
and \(a_x(s)a_x(t)\le\rho^{d(s,t)}\).

After \(j\) failed tests, every center retains at least
\[
 R_0=\min_x H_x,\qquad
 R_j=\min\{\min_x H_x-j\rho,\ \min_{x\in A}H_x-1-(j-1)\rho\}
 \quad(j\ge1).
\]
The second term allows deletion of the center itself. A winning
center is still in the pool. At most \(n_1(x)\) other labels
have distance one from it, with each further weight at most
\(\rho^2\). For \(j\le12\) its remaining mass is at least
\(M-j\rho^2\), where
\[
 M=\min_{x\in W}\big(H_x-\min(12,n_1(x))(\rho-\rho^2)\big).
\]
Consequently at every history the hit probability is bounded by
\[
 b_j(M)+\frac{Q}{\rho R_j},\qquad
 b_j(M)=\max\left\{\frac1{M-j\rho^2},\frac{\rho}{R_j}\right\}.
\]
All baseline terms lie in \([0,1]\) in the replay. Multiplying
the conditional miss bounds after clipping, then telescoping
the product difference, gives the upper bound
\[
            1-\prod_{j<k}(1-b_j(M))+
                         Q\sum_{j<k}\frac1{\rho R_j}.             \tag{2}
\]
No independence between tests is needed.

## Averaging over the archive model

The assumption for this step is independent winner labels with
common probability
\(p=e^\gamma\log_2(17183108573)/332192807\),
about \(1.823\cdot10^{-7}\). The mean count is 0.87476 and
the chance of any winner is about 58.30%. The empty set contributes
zero. For bins of increasing mass, if \(l\) labels occur strictly
earlier and \(n\) lie in the bin, its probability of being the
first occupied bin is
\((1-p)^l-(1-p)^{l+n}\). Apply this separately to the minimum
in (1) and the minimum in (2). Linearity of expectation gives
\[
                   \mathbb E Q=\frac{p^2}2\sum_{x\in A}(H_x-1).
\]
No further assumption about correlations with the first occupied
bin is required. For different winner models the conditional
inequalities still hold and the averaging must change.

## Computation and checks

Use the [rounded integer transform](proth_diffusion_floor.md)
on all 67,108,864 centers. With \(c=65535(1-f)^{26}\), stored
heat \(h_x\) satisfies \(h_x\le cH_x<h_x+26\). The profile adds
counts by heat and number of eligible distance-one neighbors,
capped at twelve. In (1) and the overlap expectation use the
upper endpoint. In (2) use the lower endpoints, rounding the
subtraction in the scaled \(M\) upward to the next integer.
The probability calculation uses 100-bit Arb intervals.

| \(f\) | Minimum heat | Witness label | Occupied joint bins |
|---:|---:|---:|---:|
| 15% | 3,584 | 23,528,354 | 9,297 |
| 16% | 3,748 | 23,528,354 | 8,260 |
| 16.5% | 3,824 | 23,528,354 | 7,722 |
| 20% | 4,205 | 23,614,875 | 4,768 |

Independent distance histograms confirmed the rounding intervals
at the witnesses. The earlier three-rate transform also reproduced
its original results. On the three-bit cube excluding zero,
exact two-test adaptive optimization over all centers after
every miss lay within the bounds for 252 cases, covering every
set of one, two or three winners at all four rates. The centered
policy attained the optimum for every singleton.

The final low-priority M4 replay used 7.22 user and 0.63 system
CPU seconds including compilation, 12.78 elapsed seconds and
147,554,304 peak resident bytes. Development runs and the
separate regression replay were additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_oracle.py
~~~
