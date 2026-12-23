# How useful are all shared prime divisors of one grid?

On 4,096 reduced grids, rejecting positions known to share a divisor
raised the number of first-pick primes from 227 to 258. Ranking by the
remaining pair pattern also gave 258. Direct divisibility checks through
the same range gave 429. I tested all **57,344** labels independently
and verified all 2,942 primes by an order certificate.

At full size the selection experiment uses **one common random integer**
for 7,189,692 candidates. Give the selector every shared prime divisor,
the common integer's residue there and any previous yes/no primality
answers. Even with those reports free, **14 choices have less than
0.041% probability** of finding a prime in either construction below.
One bound uses a deterministic counting argument. The second keeps
more of the original screen fixed and uses a randomized audit.

The probability is over fresh grids, with the common shift hidden except
for the specified observations. The original Mersenne coefficient is
fixed. Its search odds and algorithms reading the full shift are outside
this result. Fourteen is the [optimistic direct search budget](grid_census.md#one-year-of-direct-tests).
The bound concerns selection from the indicated observations and places
no limit on how much faster individual primality tests might become.

[Replay](grid_heritage_joint.py) · [Pair counts](grid_heritage_lattice.md) · [Proof of primality](grid_heritage_split.md) · [Original visualizer comparison](grid_heritage_pairs.md)

## Two fresh grids at prize size

Write \(Y=2^{27},\ h=27683000,\ b=55365203,\ A=2^{458270}(2^{82589933}-1)\).
Use exactly the \(N=7189692\) multipliers \(1\le v<Y\), coprime to six,
that passed the [archived screen](grid_heritage_supply.md) through Y
at A. This set is fixed before drawing any shift. Define
\[
 M_B=\prod_{\substack{q\le B\ {\rm prime}\\q=1\bmod8}} q,\qquad
 W_B=6M_B.
\]
Take the smallest \(k\ge 2^b-2^{b-100}\) satisfying \(k=1\bmod6\)
and \(2^h k=A\bmod M_Y\). Use
\[
 u_v=(k+W_B t)v,\qquad n_v(t)=1+(2^h u_v)^4,\qquad
 0\le t<2^L .
\]
Draw t uniformly **once** for the whole set. At each odd prime dividing
a label, its fourth-power base has order eight. All trial-prime
decisions through B therefore match the original grid. The first row
can have fresh single hits between \(Y/2\) and Y. Its fixed list still
contains exactly the same v values as the second row.

| Fixed screen B | L | Pair counting | Upper probability in 14 | Tests necessary for 50% |
|---|---:|---|---:|---:|
| 67,108,864 | 31,100,000 | Deterministic | 0.040716% | 17,193 |
| 134,217,728 | 6,960,000 | Randomized audit | 0.040987% | 17,079 |

The upper bounds include the possibility that the grid contains no
prime. The test counts are necessary conditions under this observation
rule. They do not estimate how many tests would suffice.

### Actual arithmetic and proof cost

I formed both wheels and the common coefficient at t zero and at both
maximum shifts. Their wheel lengths were 24,188,767 and 48,396,949 bits.
Direct remainders confirmed agreement with A modulo the corresponding
\(M_B\). The setup took 6.35 CPU seconds, 7.62 including endpoint
checks on a single low-priority thread. The [replay](grid_heritage_joint.py)
also bounds \(\log_2 W_B\) from above by 24,250,000 and 48,397,385
by counting primes in intervals of width 2,048.

These bounds give \(W_Y+2^LW_B<2^{b-100}\) for each row, so
\(2^b(1-2^{-100})\le k+W_Bt<2^b\). Hence
\(2^{332192811}<n_v(t)<2^{332192920}\), or 100,000,001 to
100,000,034 digits. With \(D_0=2^{4h}\), every label is below \(D_0^3\)
and 5 modulo 12. A supplied \(z=3^{u_v^4}\bmod n_v\) suffices when
\(z^{D_0/2}=-1\) and the [split check](grid_heritage_split.md#the-split-check)
passes. At every prime both checks pass. The producer needs at most
221,460,915 large squares plus short word products. The verifier uses
110,731,999 large squares plus the split check. I used reduced inputs
for actual primality testing.

## Reduced test with known answers

Use \(Y=64,h=19,k=2147487157,W=4182\), matching the small-prime
decisions of \(2^7(2^{17}-1)\) through 64. The 14 surviving positions
are 7, 11, 17, 19, 23, 25, 29, 31, 41, 43, 49, 53, 59 and 61.
Take every t from 0 through 4,095. For all pairs, the shared primes
predicted from the multipliers agreed with direct pairwise gcds. Some
pair shared a prime at 2,240 shifts. All of the base-three proofs and
rejections agreed with FLINT.

| Choice fixed before reading the answers | First-pick primes |
|---|---:|
| First position | 227 |
| First position clear of shared hits | 258 |
| Rank the clear positions by blank reports | 258 |
| First position clear of all trial primes through 4,096 | 429 |

For a blank at a prime q with \(d_q\) possible pairs, a position with
a partner is clear. An unpaired position loses four more residue
classes among the \(q-4d_q\) that remain. Multiply the score of each
paired position by \((q-4d_q)/(q-4d_q-4)\). This ranking assumes local
uniformity and independence and breaks ties by the smaller v.

For comparison I also used the answers to find the best possible single
choice in each report class. For a given class take the column with the
largest count of primes and add those counts over the classes. With one
constant choice the maximum was 246. With 349 distinct shared-prime
reports it reached 515. Including the exact t residues produced 786
classes and 697 wins. These are exhaustive maxima using prior knowledge
of all answers. Only the preceding table tests rules chosen without
that knowledge.

## Counting shared hits

For each split prime \(q>B\) (meaning \(q=1\bmod8\)), let \(R_q\)
contain exactly the residues of t that strike two or more different
positions, and put \(\rho_q=|R_q|/q\). A report gives the exact residue
on a hit in \(R_q\), and a blank otherwise. Once these reports are known
all shared prime divisors and their affected positions are known.
For \(q>Y\), each position has at most one partner at q. A pair can
share at most one prime above Y, dividing \((v^2+w^2)/2<Y^2\).
This follows from the [two-position calculation](grid_heritage_bands.md#how-often-two-candidates-share-a-strike).
In particular \(R_q\) is empty for \(q\ge Y^2\).

Use the following two sums. Uniform residues here define local densities,
even though the actual t has a finite range.
\[
 \mu=\sum_q\rho_q,\qquad V=\sum_q\rho_q(q^{1/256}-1).
\]

For \(B=Y/2\), the [Fourier and lattice bound](grid_heritage_lattice.md)
gives contributions below 134,921 and 11,221 above Y. Between \(Y/2\)
and Y the pairs satisfying \(v^2+w^2=0\bmod q\) add at most 113,091
and 8,578. Distinct odd multipliers cannot be equal modulo such q,
since a nonzero even difference would be at least \(2q>Y\). Opposite
residues can sum to \(2q\). Their endpoints exceed \(2q-Y\) and each
equals q modulo three because neither is divisible by three. For
each of the 911,650 primes let \(c_q\) count those possible endpoints
using a prefix count in the actual sorted list. The sum
\[
 \sum_q 4\lfloor c_q/2\rfloor/q <38021
\]
is evaluated with upward rounding in units of \(2^{-30}\).
Multiplying by \(2^{27/256}-1\) gives less than 2,884. Each pair
allows four residues at most, and counting multiple pairs at the
same residue only increases the bound. Thus \(\mu<286033,\ V<22683\).

### Audit when the entire original screen is fixed

For \(B=Y\), choose a uniform ordered pair of distinct positions.
If \(m=(v^2+w^2)/2\) has a prime divisor \(q>Y\) congruent to one
modulo eight, set
\[
 X=\frac{Y(q^{1/256}-1)}{q(Y^{1/256}-1)}.
\]
Otherwise set \(X=0\). The function \((x^{1/256}-1)/x\) decreases for
\(x\ge Y\), so \(0\le X\le1\). There is at most one such q. Each pair
corresponds to four t classes, disjoint across pairs at fixed q. Thus
\[
 V=\binom N2\,\frac{4(Y^{1/256}-1)}Y\,E[X].
\]
If \(V\ge2300\), the mean is at least \(p=0.0393701090\ldots\).
The pre-set acceptance threshold was a sample mean of at most 0.032
on 131,072 independent draws with replacement. I used the operating
system random source, rejecting out-of-range or equal indices.
The [stored pairs](grid_heritage_joint.draws) are six bytes each,
little endian, with the two zero-based indices in consecutive 23-bit
fields. Each weight was rounded up using the next power of two in
the numerator and fixed-point arithmetic with 36 fractional bits,
capped at one. The upper sample mean was 0.027122. A fresh repeat
gave 0.027675.

Under independent uniform sampling, the probability of accepting
when \(V\ge2300\) is at most
\(\exp(-131072\,D(0.032\Vert p))<2^{-144}\) by the bounded-variable
Chernoff inequality with binary relative entropy in nats. The claim
uses the original single sample. For \(V<2300\) we have
\(\mu\le V/(Y^{1/256}-1)<30400\). This gives a randomized check of
the moment hypothesis for the second row only.

## Transferring the information to a single t

Fix any private randomness used by the selector. Given a transcript of
reports, follow the choices it makes if every primality answer is no.
The first actual success must occur at one of these choices. It suffices
to bound one such choice averaged over transcripts and then take a
union bound. The following argument makes no independence assumption
about primality or actual residues.

| B | K | z | \(\mu\) cap | V cap |
|---|---:|---:|---:|---:|
| \(2^{26}\) | 8,420,000 | 2,090,000 | 286,033 | 22,683 |
| \(2^{27}\) | 900,000 | 2,042,000 | 30,400 | 2,300 |

Set \(Z=2^z,\ D=2^K Z,\ \delta=\exp(V)2^{-K/256}\).
Keep transcripts whose product a of positive report primes is at most
\(2^K\). On a discarded transcript take positive primes up to the
first crossing of this threshold. Their product is at most \(2^{K+54}\).
Expanding the following nonnegative expression over subsets r of
positive primes gives a value at least \(2^{K/256}\), since every
subset of this first crossing is included:
\[
 \sum_{\prod_{q\in r}q\le2^{K+54}}\prod_{q\in r}(q^{1/256}-1).
\]
For each subset, the Chinese remainder theorem bounds its probability
by \((1+2^{K+54-L})\prod_{q\in r}\rho_q\). Removing the product
restriction in the resulting expectation gives at most
\((1+2^{K+54-L})e^V\). Discarded transcripts therefore cost less
than \(2\delta\) in total.

### Sieve of the blank reports and the chosen position

Fix a kept transcript and its selected v. At every blank prime forbid
all classes in \(R_q\). Additionally for \(Y<q\le Z\), if v has
no possible partner at q, forbid all four classes striking v. These
are disjoint from \(R_q\), since a simultaneous hit would supply a
partner. Write \(\alpha_q\) for the resulting forbidden density.
All are below one, since \(|R_q|\le2N\) and \(q>Y/2\).
The selected label exceeds Z and any prime value must avoid all
forbidden classes.

Use the [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
of support \(d\le D\), with \(h(x)=x/(1-x)\) and
\(G=\sum_{d\le D}\prod_{q\mid d}h(\alpha_q)\) over squarefree d
on blank primes. The ideal independent-residue mean is \(1/G\),
and every weight has absolute value at most one. On a transcript
with all positive residues specified, the ideal contribution is
\(1/(aG)\). Actual finite-interval error is bounded separately below.

Use \(h(x+y)\ge h(x)+h(y)\) for disjoint densities. In each term
choose a part r for the blank-report factors and a coprime part s
for the additional factors \(h(4/q)\). Restrict \(r\le2^K,\ s\le Z\)
so \(rs\le D\). The expanded sum counts each colored term once.
The r terms alone sum to at least
\[
 (1-\delta)\prod_{q\ {\rm blank}}(1-\rho_q)^{-1}.
\]
Indeed, after normalizing, the unrestricted weights on r are those
of independent Bernoulli inclusions with means \(\rho_q\), and
Markov's inequality on \(r^{1/256}\) bounds the lost mass by \(\delta\).

For every r the s sum exceeds \(0.543\log Z/C\) by the
[character convolution](grid_record_gfn_density.md#arithmetic-behind-the-bound).
The replay checks the character sums with interval arithmetic. The
Euler product covering 2, all split primes through Y and all nonsplit
primes is below 18.125. Up to 16,384 the factors are evaluated directly.
Above that, the split log factors are bounded by \(4/(q-1)\) rounded
up in units of \(2^{-48}\), and the nonsplit tail by \(2/16384\)
using the telescoping sum of \(2/(n^2-1)\).
Above Y, omit at most \(N-1\) possible partner primes for v and
\(2\lfloor K/27\rfloor\) primes from r and a. We may take
\[
 C=18.125\exp\left(4(N-1+2\lfloor K/27\rfloor)/Y\right).
\]
Consequently \(1/(aG)\) is bounded by the ideal probability of
this transcript times \(C/((1-\delta)0.543\log Z)\).

### Summed rounding error

For a fixed positive residue vector and squarefree
\(m=[d,e]\le D^2\) from expanding the square, each compatible residue
class modulo \(am\) costs at most \(2^{-L}\) in absolute error.
There are at most \(3^{\omega(m)}\) ordered pairs of divisors
with that least common multiple. Thus the error per vector is at most
\[
 2^{-L}D^2\sum_{m\le D^2}\prod_{q\mid m}(3\rho_q+12/q)
 \le 2^{-L}D^2 e^{3\mu}(1+2\log D)^{12},
\]
where m runs over squarefree integers. Expand the product and sum
the report factors unrestrictedly. The remaining sum of
\(12^{\omega(j)}/j\) for squarefree \(j\le D^2\) is bounded by the
twelfth power of the harmonic sum, assigning each prime to one of
twelve ordered factors.

The number of kept exact positive vectors is at most
\(2^K\prod_q(1+\rho_q)\le2^K e^\mu\), by weighting each vector by
\(1/a\ge2^{-K}\). Summing even when v depends on the transcript,
the total rounding cost per choice is at most
\[
 E=2^{3K+2z-L} e^{4\mu}(1+2\log D)^{12}<2^{-300}.
\]
The overall probability with m choices is therefore at most
\[
 2\delta +m\left(\frac C{(1-\delta)0.543\log Z}+E\right).
\]
Evaluating the two rows gives the bounds above. The larger bound
on \(2\delta\) is below \(2^{-164}\).

## Replay

Run from the research directory. The first file verifies the deterministic
lattice estimates. The second replays the saved draws and small grids.
The optional construction flag builds the full-size coefficients. The
fresh-audit flag draws a further independent sample.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_lattice.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_joint.py --construct --fresh-audit
~~~
