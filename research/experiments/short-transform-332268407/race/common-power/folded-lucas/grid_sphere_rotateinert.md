# Releasing the inert primes while keeping every trial flag

There are more than \(2^{83504145}\) coefficients of the original
[rotation](grid_sphere_bandrotate.md) that preserve every divisibility
flag through **110,000,000** across the entire signed strip. Keeping
every old residue gave fewer than \(2^{7406707}\) coefficients.

Choose one of the new admissible coefficients uniformly. Even after
seeing the individual trial flags through **200,000,000 at all
12,266,645 positions**, the chance of finding a prime with 13 picks
is below **0.01253%**. The rule can use any grid patterns or predictions
from these flags. It can also inspect up to 100,000 bits of the
coefficient as specified below. [Replay](grid_sphere_rotateinert.py)

| Power g | Coefficient bits B | Trial horizon Z | Fully inspected positions | One pick, conditional upper bound | 13 picks, overall upper bound |
|---:|---:|---:|---:|---:|---:|
| 166,096,453 | 166,096,332 | 200,000,000 | 12,266,645 | 0.000964% | 0.01253% |
| 166,096,453 | 166,096,332 | 759,250,124 | 4,000,000 | 0.001252% | 0.01628% |
| 110,730,948 | 221,461,893 | 759,250,124 | 10,000,000 | 0.001878% | 0.02441% |
| 125,000,000 | 249,000,000 | 759,250,124 | 12,266,645 | 0.000848% | 0.01103% |

The one-pick bounds hold for every observed report outside a set of
probability below \(2^{-109}\). The last column includes that exception.
The first two rows use the original size and proof. The third changes
the power and stays near 100 million digits. The fourth permits up to
112.6 million digits. The estimates are probability ceilings, with
no assumption about the distribution of primes. They concern this
random sampling and information rule. An algorithm using the whole
coefficient, a fixed assignment such as the [pixel address map](grid_sphere_bandgrid.md),
or more extensive tests has information outside the calculation.

## Which coefficients work?

Use \(R=166096393,\ T=2^R,\ E=332192841,\ Y=110000000\), and
the [original positions](grid_sphere_orbitsigns.md). Write
\[
 N_j=2^E-(1+Tj)^2,\qquad
 N'_j=N_j+\Delta,\quad\Delta=2+2^g C,\quad 0<C<2^B.
\]
Require C odd and \(2^g C=-1\bmod3\). This gives \(N'_j=17\bmod24\)
on the eligible labels. For \(5\le p\le Y\) the square
\((1+Tj)^2\) covers all squares modulo p as j varies. Two cases
are necessary and sufficient to preserve all flags on full periods.

* For \(p=1,7\bmod8\), the original \(2^E\) is a square. Retaining
  its roots requires \(\Delta=0\bmod p\).
* For \(p=3,5\bmod8\), the original is a nonsquare. Any nonzero
  nonsquare value of \(2^E+\Delta\bmod p\) works. This allows
  \((p-1)/2\) choices.

Let S be six times the product of primes in the first case and I the
product in the second. The first restrictions and the conditions at
two and three give one class of C modulo S. The remaining square tests
are the inert masks. Uniform sampling can use CRT by picking uniform
allowed residues and a uniform lift number up to the maximum lift count,
retrying an out-of-range C. This costs no primality tests.

For each row put \(d=2^{\min(g,R+1)}\). Since \(g\ne R+1\) and
\(N_j+1\) has valuation \(R+1\), d is the exact power of two in
\(N'_j-1\). Also \(N'_j<2^{\max(E,g+B)+1}\le d^3/2\).
A prime passes \(3^{(N'_j-1)/2}=-1\bmod N'_j\) by quadratic
reciprocity. A pass forces every prime divisor to be 1 modulo d.
For a composite, write \(N'_j=(1+ad)(1+bd)\) with positive a,b.
Then \(a+b\le ab+1\le d/2\). Division of \((N'_j-1)/d\) by d
recovers quotient \(ab\) and remainder \(a+b\). A positive quotient
and nonnegative square discriminant detect such a factorization exactly.
This adds a terminal integer square test on the two wider variants.

## Small controls

The replay used \(Y=13\) and the extra flags at 17 and 23.
It compared each inert mask with the full set of excluded residues
and independently checked the base-three proof against FLINT.
The first row uses eight source positions from the
[viewer](<../../../../../../Explore Prime Grid.html>),
\(j=-21,-15,-11,-9,13,15,19,21\). Both mirrored pixels agreed
on all 1,047 distinct translated values in its 1,056 cells.

| r, b, g, B | Exact residue transfers | Flag transfers | Prime cells | Different reports | Held-out hits / picks | Uniform survivor mean |
|---|---:|---:|---:|---:|---:|---:|
| 10, 4, 10, 16 | 2 | 132 | 281 | 32 | 23 / 66 | 19.08 |
| 30, 3, 42, 17 | 4 | 258 | 127 | 14 | 22 / 129 | 18.83 |
| 24, 3, 20, 17 | 4 | 265 | 143 | 9 | 20 / 132 | 19.25 |

Training used alternate bands in increasing C order, removing any
training band sharing a number with evaluation. For each complete
flag report, rank the surviving positions by observed training hits,
breaking ties in ascending j. In total that gave 65 primes in 327
picks, versus 57.16 expected choosing a uniform survivor in each
held-out band. The small controls are separate from the proof below.

## Distribution after the mask

Before requesting extra flags allow the rule to read a prefix of C
and residues of C modulo arbitrary integers. Let h be the prefix
length and m the least common multiple of the requested moduli, with
\(h+\log_2 m\le100000\). This includes low bits and prescribed
diagonal residues. Fix the rule's coins and any possible report of
these observations. Adaptive choices up to this point leave a single
interval and one class modulo \(S'=\operatorname{lcm}(S,m)\).
Write \(C=c+S'w\) in that interval. There are
\(H\ge2^{B-100000-1}/S\) consecutive w. Drop inert primes dividing
m, whose masks are determined. Call the remaining product \(I'\).

For any one residue class of w modulo f coprime to \(S'I'\),
the conditional probability under the remaining masks satisfies
\[
 \left|\Pr(w=a\bmod f)-1/f\right|
       <\epsilon=2^{119300000+100000-B}.                         \tag{1}
\]
To prove this, write W for the product of the local mask densities
\((p-1)/(2p)\). At a nonzero frequency modulo p the absolute Fourier
coefficient of a mask, normalized by its density, is at most
\((\sqrt p+1)/(p-1)=1/(\sqrt p-1)\). Indeed twice the indicator of
a nonsquare is one minus the quadratic character minus the indicator
of zero. The quadratic Gauss sum has magnitude \(\sqrt p\), as follows
by squaring its absolute value and grouping nonzero pairs by their
ratio. The affine argument has invertible slope, including after
restricting to a class modulo f.

For frequencies of reduced denominator \(q\mid I'\), the normalized
bound multiplies over the primes of q. Summing the absolute geometric
sums over nonzero reduced frequencies of that denominator costs at
most \(q(1+\log q)\), by pairing a and \(q-a\) and using \(q/(2a)\)
for the progression sum. Including endpoint rounding gives a count
of the form \(W(H/f+O_*)\), where
\[
 |O_*|\le D=(1+\log I)\prod_{p\mid I}(1+p/(\sqrt p-1))
     \le (1+\log I)\sqrt I\,\exp(6\sqrt Y).
\]
The latter uses \(1/\sqrt p+1/(\sqrt p-1)<3/\sqrt p\) and sums over
all integers through Y. Normalizing by the count at \(f=1\) costs
at most \(4D/H\). The [split prime counter](grid_sphere_bandtransfer.py)
gives \(\log_2 S<79440000,\ \log_2 I<79466000\). The replay groups
primes between successive distinct quotients of \(2^{30}\), adding
Y as an endpoint and rounding every log up to its right endpoint.
These bounds give (1). With no disclosures,
\(W\ge 2^{-3152179}/33\) by the inert count and Mertens bound
through Y, so \(WH/2>2^{83504145}\) at the original B.

## What the extra trial reports disclose

Let M be the number of inspected positions in the first table.
For each \(Y<p\le Z\) allow M adaptive equality queries
\(w=a\bmod p\), in any order. One query gives a candidate's divisor
flag since \(N'_j\) is affine in w. At primes dividing m these flags
are fixed. Stop at t distinct primes with a positive answer.

In an auxiliary distribution with independent uniform residues, the
number of positive primes is dominated by a sum of independent
Bernoulli variables of means \(M/p\). At each prime generate a uniform
rank in \([1,p]\) for its first successful distinct query. For every
adaptive path, a positive answer needs rank at most M. With
\[
 \lambda=M\log\left(\frac{\log Z+0.2/\log Z}{\log Y-0.2/\log Y}\right),
\]
the mean is at most \(\lambda\) by the explicit product bounds.
The probability of reaching t is at most
\((\lambda/(t-s))^s<2^{-220}\), by the binomial moment of order s.
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

| Z | M | Stop t | Moment s | Sieve exponent b | Rounding slack, bits above |
|---:|---:|---:|---:|---:|---:|
| 200,000,000 | 12,266,645 | 420,000 | 8,000 | 5,100,000 | 142,367 |
| 759,250,124 | 4,000,000 | 420,000 | 9,000 | 4,200,000 | 178,093 |
| 759,250,124 | 10,000,000 | 1,040,000 | 22,000 | 2,800,000 | 1,940,806 |
| 759,250,124 | 12,266,645 | 1,280,000 | 24,000 | 6,200,000 | 839,950 |

Fix one leaf of this stopped tree. The positive primes determine one
class modulo their product Q. At each remaining prime let \(\nu_p\le M\)
be the number of excluded residues. These conditions reproduce the
entire path. Its auxiliary probability is
\[
       \mu=Q^{-1}\prod_p(1-\nu_p/p)
           \ge Z^{-t}\exp(-\lambda/(1-M/Y)).
\]

## Bounding the conditional prime probability

Use squarefree indices \(d=uv\). The u part has at most t distinct
primes with \(\nu_p>0\), each with its \(\nu_p\) excluded classes.
For bounding a prime at any selected j, take \(v\le z=2^b\) supported
on \(Z<p\le z,\ p\nmid m\). Its excluded classes are the single
roots of \(N'_j\). To bound just the leaf probability, take \(v=1\).

Write \(g(p)\) for the excluded proportion and extend it
multiplicatively. The [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
have absolute value at most one and \(\rho_1=1\). Their square
\((\sum_d \rho_d [w\text{ excluded at every }p\mid d])^2\)
is one when all exclusions are avoided. Its auxiliary mean is
\(1/(G_uG_v)\), where each G sums the multiplicative weights
\(g(p)/(1-g(p))\) over its indices. The identity in the linked
derivation applies because both index sets contain all divisors
of every member. Equivalently, for either index set use
\(\rho_d=\mu_{\rm Mob}(d)\sum_{d\mid k}h(k)/(Gg(d))\)
with \(h(p)=g(p)/(1-g(p))\).

The full product corresponding to \(G_u\) is
\(\prod_p(1-\nu_p/p)^{-1}\). The retained fraction is the probability
of at most t successes for independent Bernoulli trials with means
\(\nu_p/p\), hence at least \(1-2^{-220}\) by the same moment.
For the extra v part group the harmonic sum through z by the radical
of its allowed prime factors. Summing all powers at omitted primes
costs the Mertens product through Z and an extra factor for divisors
of m. Since at most \(100000/27\) of them exceed Z, this gives
\[
  1/G_v\le A=
    \frac{e^\gamma(\log Z+0.2/\log Z)\exp(100000/(27Z))}{\log z}.
\]

Multiply the square by the condition of the positive class modulo Q.
For each term indexed by \(d,e\), apply (1) to each compatible class
modulo \(Q[d,e]\). If n primes lie between Y and Z, the total absolute
error is at most
\[
 \epsilon z^2\left(\sum_{i=0}^{t}\binom ni M^i\right)^2
 \le \epsilon z^2\left((t+1)(\exp(1)nM/t)^t\right)^2
 <2^{-1000}\mu .
\]
Each u contributes at most \(M^{\omega(u)}\) classes, each v at most
one. The replay verifies the last inequality using the displayed lower
bound on \(\mu\), with \(n=4775628\) or 32852174.

Thus each leaf has actual probability at most \((1+2^{-218})\mu\).
Summing this over leaves reaching t bounds their total actual
probability by \(2^{-219}\). Across all leaves the total deficit from
the auxiliary probabilities equals the total excess, at most \(2^{-218}\).
Consequently leaves of actual probability below \((1-2^{-108})\mu\)
have total probability at most \(2^{-110}\). Outside these exceptions
every proposed label, even one picked after seeing the whole report,
has conditional prime probability at most
\[
          \frac{A/(1-2^{-220})+2^{-1000}}{1-2^{-108}}.
\]
The exceptional probability is below \(2^{-109}\). For 13 proposals,
simulate every previous primality answer as a miss and union bound over
the resulting list. A first hit must occur on that list.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_rotateinert.py
~~~
