# What seven check bits change in a noisy diffusion search

On the [quadratic pool](proth_diffusion_fareypool.md), give the sampler a
desired surviving label as its center, flip bits independently at 20%,
and allow twelve distinct accepted proposals. In 512 paired simulations
on the actual sieve, the original 26-bit sampler recovered its supplied
target **56 times**. The same method with seven check bits recovered
it **490 times**. The coded sampler spent more raw proposals.

| Representation | Supplied targets recovered | Accepted proposals | Raw proposals |
|---|---:|---:|---:|
| 26 bits | 56 / 512 | 5,835 | 20,014 |
| 33 bits | 490 / 512 | 2,245 | 786,623 |

The sampler received the target in each trial. These are controls
for transmission through noise. The [separate ranking experiment](proth_diffusion_fareylearn.md)
tests whether the model can identify actual primes. If a center is already
known, testing that center directly is cheaper than adding noise and
recovering it. [Reproduction code](proth_diffusion_capacity.py)

## What can change with a different encoding?

Use one fixed, injective assignment of eligible candidates to a set
\(A\subseteq\{0,1\}^d\). Let \(W\subseteq A\) be the desired labels.
At each proposal use any center or mixture, with independent final
flip rates in \([f,1/2]\), \(0<f\le 1/2\). Reject exactly the words
outside \(A\) or already tested. Even a strategy told every winner
may adapt after each draw. Further selective rejection, clean ranking,
changing the code during the search or allowing multiple encodings
per candidate can change the bounds.

Here is a ceiling that holds across all fixed encodings of the given
length. Set
\[
 \rho=\frac f{1-f},\quad K_{xy}=\rho^{d_H(x,y)},\quad
 H_x=\sum_{y\in A}K_{xy},\qquad q_x=1/H_x\ \ (x\in A).
\]
Then
\[
               \sum_{x\in A}q_x\ \le\ [2(1-f)]^d=:C.              \tag{1}
\]
To see this, extend \(q\) by zero off \(A\). The full kernel is a
tensor product with one-coordinate eigenvalues \(1+\rho,1-\rho\).
It is positive semidefinite, so retaining just the constant
eigenvector gives \(q^T Kq\ge(\sum q_x)^2/C\).
Conversely \(2q_xq_y\le q_x^2+q_y^2\) on the support gives
\(q^TKq\le\sum_{x\in A}q_x^2H_x=\sum q_x\). This proves (1).

For \(s=\sum_{t\in W}q_t\), success within \(k\) distinct tests
is at most
\[
 F_k(s)=1-\prod_{j=0}^{k-1}\left(1-\frac{s}{1-j\rho s}\right)
 \quad\left(s<\frac1{1+(k-1)\rho}\right),
 \qquad F_k(s)=1\text{ above or at the cutoff}.                  \tag{2}
\]
Indeed every eligible untested word \(x\) has proposal weight at
least \(K_{tx}\) times that of \(t\). The inequality holds bit by
bit and survives mixing and conditioning on acceptance. At most
\(j\rho\) of the mass in \(H_t\) can be removed by \(j\) misses.
Below the cutoff the next conditional hit probability is therefore
at most
\[
 \sum_{t\in W}\frac{q_t}{1-j\rho q_t}
       \le\frac{s}{1-j\rho s}.
\]
Multiplying conditional miss bounds proves (2).
This also works for a sampler satisfying the same pointwise weight
ratios without an explicit flip step.

The function \(F_k\) is increasing and concave. On the open part of
(2) let \(P=1-F_k\), and
\(D_i=1/((1-i\rho s)(1-(1+i\rho)s))\).
Differentiating twice gives
\[
 \frac{P''}{2P}=\sum_{i=0}^{k-1} D_i
       \left(\sum_{j<i}D_j-\frac{i\rho}{1-i\rho s}\right).
\]
Each inner sum is at least
\(\sum_{j<i}\rho/((1-j\rho s)(1-(j+1)\rho s))=i\rho/(1-i\rho s)\)
by telescoping. At zero use continuity. Clipping at one decreases
the slope, preserving concavity.

## Pricing a fixed 26-bit representation

For any assignment fixed before the winner information, suppose
each candidate has marginal probability at most \(p\) of being
a winner conditional on the assignment. By Jensen and (1),
the expected success is at most \(F_k(pC)\), allowing arbitrary
dependence. If winners are uniform conditional on their count \(h\),
we can average \(F_k(h C/|A|)\) over that count instead.

Use \(|A|=19\,616\,945,\ p=1.78825/|A|\) and \(d=26\). The
mean is a [heuristic](proth_diffusion_fareypool.md), with substantial
uncertainty for this fixed polynomial. Equal marginal odds are an
additional assumption. At 2,300,000 seconds per proof, a 365-day
year allows 12 discovery tests, one independent replay and 1,000
seconds of setup. The following ceilings give away all guidance
and generation. The last column additionally assumes independent
equal odds and uses the binomial count law. Values round upward.

| Minimum final flip rate | Marginal ceiling | Independent ceiling |
|---:|---:|---:|
| 16% | 58.56% | 50.71% |
| 16.1% | 57.32% | 49.82% |
| 17% | 46.63% | 41.77% |
| 20% | 20.54% | 19.69% |

The calculation uses exact fractions in (2) and 140-bit ball
arithmetic for probabilities. It stops summing binomial terms
when the conditional upper bound reaches one, assigning all
remaining mass to success. The independent ceiling at 16% makes
no claim of attainability.

## A 33-bit construction

Use a binary \(7\times33\) parity check matrix \(B\). Start its
columns with the word 1 and repeatedly shift left by one, taking
the XOR with 203 if the eighth bit is set. This gives 33 distinct
nonzero columns. The first seven form the identity. Encode every
26-bit label \(x\) as the unique word with \(x\) in the data
coordinates and zero check result. Keep exactly those words
whose data part passes the original sieve. For the experiment
the data occupy the low bits. Coordinate order is immaterial at
equal flip rates.

Suppose a desired word is supplied as the center before every
proposal. At \(f=1/5\) the probability of that word conditional
on acceptance is at least \(1/H\), where
\[
 H=\sum_{Be=0}4^{-\operatorname{wt}(e)}
   =\frac{950649931477187500000}{4^{33}}=12.88370901226\ldots .
\]
Any rejection of other codewords only helps. The calculation
counts the check results of errors, starting with unit mass at
zero. For column \(v\), update each entry \(a_s\) simultaneously
to \(4a_s+a_{s\mathbin{\mathrm{xor}}v}\). An independent character
projection gives the same numerator by averaging
\(5^{33-w}3^w\) over all 128 check vectors \(y\), with
\(w=\operatorname{wt}(y^TB)\).

The probability of recovering a supplied target within twelve
accepted draws is at least \(1-(1-1/H)^{12}=0.6207433\ldots\).
Each proposal has probability at least \(0.8^{33}\) of acceptance
until success, so fewer than 18,933 raw proposals suffice **in
expectation**. Under the independent pool model the chance of any
prime is \(1-(1-p)^{|A|}=0.8327474\ldots\). If told a prime's
location whenever one exists, the coded sampler would succeed
with probability at least \(0.5169224\). This conditional calculation
exhibits the role of the encoding. The assumed oracle already
solves the prime selection problem.

## Validation

At final rates \(1/5,1/3\) the replay solves 2,187 two-test
adaptive games each, using every subset of the three-bit cube
and every nonempty winner set up to translating a winner to
zero. It optimizes over all eight centers after each possible
miss. All optima obey (2) and all 128 translated supports obey (1).

The planted experiment uses the independently regenerated
[byte sieve](proth_diffusion_fareypool.md), checked by SHA-256.
Sample 512 distinct eligible targets uniformly without replacement
using Python seed 20261217. For each arm use seed 20261217 plus
the word length. Each proposal consumes one uniform 36-digit
base-five word. Zero digits flip the corresponding bits and high
unused bits are discarded. Stop on the supplied label or after
twelve accepted trials. All 512 trials in each arm used the
actual label set and simulated hits. Primality at the target
exponent remains unknown.

The final single-thread, low-priority M4 replay used 1.5165
internal CPU seconds, 1.81 elapsed seconds and 119,930,880 peak
resident bytes. Earlier pilot checks were additional. GPU and Colab
usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_capacity.py
~~~
