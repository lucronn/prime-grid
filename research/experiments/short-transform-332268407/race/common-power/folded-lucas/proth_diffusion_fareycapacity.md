# How concentrated must the diffusion scores be?

The [ten-phase experiment](proth_diffusion_fareycompass.md) gives a
fixed set of features and a fixed training density. Give a sampler
the locations of **every prime** and let it put arbitrary nonnegative
mass on the \(4^{10}\) signatures before running the diffusion.
In the following model it has twelve chances to test candidates.

| How it selects labels after diffusion | Modeled chance of at least one hit |
|---|---:|
| Proportional to diffused mass | At most 1.390% |
| Proportional after dividing by training density | At most 6.571% |
| Any adaptive powers from zero through two of the density-corrected scores | At most 27.579% |
| Fourth powers, with a single well-chosen source | At least 50.950% |
| Highest score first with uniform ties, using the best source | 65.3242% |

The fourth-power strategy **requires identifying a signature
containing a prime**. The observed classifier failed to do so reliably
on held-out inputs. The calculation shows how much guidance could
survive the noise if the information were supplied.
[Bound calculations and checks](proth_diffusion_fareycapacity.py)

## Population and assumptions

Use the [latest sieve](proth_diffusion_fareyunitprobe.md) with
\(N=16\,670\,138\) unresolved labels among \(2^{26}\).
The following are design calculations under the independent model
in which each remaining label is prime with probability
\(p=1.78825/N\). The actual locations are fixed and unknown.
Each selection consumes one test with binary feedback. Sampling
is without replacement. Once guidance is supplied, the only data
used to distinguish eligible labels are their fixed signatures.
There is no access to factors revealed by failed proofs in this
model. All twelve draws together have probability about 0.000129%
when uniform.

A budget of 31,536,000 T4 seconds pays for twelve tests, one
independent replay and 1,000 setup seconds at the assumed 2,300,000
seconds per test. It leaves 1,635,000 seconds for selection and
other overhead. The calculations give the oracle information for
free. At constant independent success rates, twelve tests need
about 523,206 times the current probability per test. Without
enrichment, 6,461,546 tests plus one replay project to 471,257
T4-years. [Earlier timing model](proth_diffusion_fareybelt.md)

## Why the choice of the final sampling rule matters

Let \(x\) be a word of ten residues modulo four, \(c_x\) its
population, and \(t_x\) its population in the original training
set of 19,138. Define
\[
 B(v)=\prod_{j=1}^{10} b(v_j),\quad b=(19,6,1,6),\qquad
 d=B*t,\quad F=B*g,\quad f_x=F_x/d_x.
\]
Here the star denotes convolution. Take any nonzero \(g\ge0\),
with all entries finite. The choice can depend on the hidden
answers, previous failures and all other available information.
An individual draw with power \(\beta\) has probabilities proportional
to \(f_x^\beta\) per remaining label in cell \(x\).

The census gives
\[
 \min (B*c)=9\,503\,224\,450\,787\,757,\quad B(0)=6\,131\,066\,257\,801,
 \quad \min d=9\,520\,614\,814\,892,\quad
 \max d=45\,026\,621\,538\,477 .
\]
For \(F\) alone, a single source assigns any one label probability
at most \(B(0)/(\min(B*c)-iB(0))\) after \(i\) removals. A mixture
satisfies the same bound by positivity. Division by \(d\) costs
at most \(\max d/\min d\). Sum over the twelve attempts and
multiply by the mean number of winners for the first two bounds.

The ratio of training densities at any pair of neighboring words
is strictly below two, verified over all \(10\cdot4^{10}\)
undirected edges. The smallest integer value of twice the lesser
density minus the greater was 1,004,620,254,328. Write
\(k_v=B(v)/B(0)\) and let \(r(v)\) be the sum of cycle distances
of the ten coordinates from zero. Then
\[
 k_v\le (6/19)^{r(v)},\qquad
 k_v d_x/d_{x+v}\le(12/19)^{r(v)} .
\]
In particular a single source at \(x\) makes \(x\) the unique
highest-scoring word. This fact allows us to attain the clean
ranking optimum below.

### A ceiling for every adaptive power through two

For each coordinate and all residues \(a,v\), the four entries
of \(b\) satisfy
\[
 \frac{b(a+v)b(a-v)}{b(a)^2}\ \ge\ \frac{b(v)^2}{b(0)^2}.
\]
Multiply over coordinates. By Cauchy–Schwarz applied to the
sum over sources, for \(y=x+v,\ z=x-v\) we get
\[
       \sqrt{F_y F_z}\ge k_v F_x .
\]
For \(0\le\beta\le2\), the geometric mean of the two relative
sampling weights is at least
\((k_v d_x/\sqrt{d_y d_z})^\beta\), hence at least
\(k_v^2d_x^2/(d_y d_z)\) by the neighbor bound. This holds
even when \(y=z\).

Set \(D=2^{44}\), \(a_y=c_y(D/d_y)^2\) and
\(h_y=\min(a_y,10)\). Then
\(\sqrt{a_y a_z}\ge h_y+h_z-10\), since the latter is at most
the smaller clipped value. Pair the two cells in the total
normalizer relative to one label at \(x\). The arithmetic mean
of their population-weighted terms exceeds or equals the geometric
mean. Summing gives the following lower bound for that normalizer.
\[
 Z_x=c_x+(d_x/D)^2
 \max\left(0,\ \sum_{v\ne0} k_v^2(2h_{x+v}-10)\right).
\]
A removal at \(x\) costs one unit in this bound. Removing a
different label at \(y=x+v\) costs at most
\(2k_v^2(d_x/d_y)^2\le 2(12/19)^2<1\). Hence the normalizer
is always at least \(Z_x-i\) after \(i\) failures, even with
new sources and powers. For \(Z_x>12\), multiplying the miss
bounds \(1-1/(Z_x-i)\) telescopes. Any particular winner is
therefore selected with probability at most
\(\min(1,12/Z_x)\). Sum over all possible winners and take the
expectation to get
\[
            p\sum_x c_x \min(1,12/Z_x)<0.27579
\]
with empty cells omitted. If the policy would stop on an earlier
winner, one may continue it arbitrarily for the bound.

The replay rounds \(d_x/D\) down and up in multiples of \(1/256\).
For \(h\) take the upper density and floor to units \(2^{-16}\).
Convolve by the ten factors of \(k^2\) with downward rounding
after each stage. Subtract the clipped center contribution at the
same precision and round the constant deduction upward. Multiply
the positive part by the lower squared density and floor \(Z\)
to hundredths. Round each final per-label bound up to billionths.

### How to clear 50% given the answers

Choose a cell \(x\) containing a winner and put a sole source
there. For \(\beta=4\) every label in \(x\) has relative weight
one, with total outside weight
\[
 s_x=(d_x/D)^4\sum_{v\ne0} k_v^4 c_{x+v}(D/d_{x+v})^4.
\]
To lower-bound the probability of selecting one designated winner,
restore each outside label after sampling it, counting its draw
as a miss. This can only delay the designated winner. Independent
exponential clocks of the indicated rates produce the ordinary
ordering by first arrival. Extra arrivals of the outside clocks
insert additional misses in that ordering.

With \(n\) labels remaining in the cell and outside rate \(s\)
fixed, the resulting probability satisfies
\[
 L_0(n,s)=0,\qquad
 L_j(n,s)=\frac{1+(n-1)L_{j-1}(n-1,s)+sL_{j-1}(n,s)}{n+s}
 \quad(n\ge1).
\]
Use \(L_j(0,s)=0\). Increasing \(s\) adds extra arrival events
so preserves the lower bound. Compute each \(s_x\) using upper
densities in the outside multiplier and lower densities in the
convolution input, rounding up to units \(2^{-16}\) throughout
the convolution. Remove the rounded center term and round the
resulting outside weight up to tenths. Its maximum is 28.7.
Round the recurrence down to billionths at each step and the
final bound down to thousandths.

Let \(C_j\) be the number of labels in cells certified at least
\(j/1000\). The oracle chooses the highest certified cell with a
winner. Its mean success probability is at least
\[
 \frac1{1000}\sum_{j=1}^{1000}(1-(1-p)^{C_j})>0.5095091 .
\]
Higher powers work for this construction as well, since each
outside weight is strictly less than one before sharpening. The
construction is a feasibility test for the sampling rule. It
offers no way to locate the required cell by itself.

## The exact limit with uniform ties

Given \(h\) winners among \(n\) labels in one cell, after learning
the count but no within-cell locations the probability of missing
on \(j\) attempts is
\[
     m_{n,h}(j)=\binom{n-h}{j}/\binom{n}{j},\qquad 0\le j\le n.
\]
Conditioned on all counts, the locations in separate cells are
independently uniform. Along the path of twelve misses any strategy
fixes a draw allocation once its independent randomness is fixed.
For occupied cells with winners where twelve draws guarantee a hit
the optimum is one. Otherwise the successive miss ratios
\(1-h/(n-j)\) decrease. Log concavity gives
\(m_{n,h}(j)\ge m_{n,h}(12)^{j/12}\). Cells with zero winners
have miss probability one at every feasible draw count.
Multiplying the bounds shows that twelve attempts in the single
best cell are optimal, completing the list arbitrarily after a
guaranteed hit. A centered source realizes this ranking.

This argument uses the joint conditional law. For example, if
two four-label cells instead have complementary subsets of two
winners at corresponding indices and those indices are accessible,
one can guarantee a hit by testing the same index in both cells.
Two tests in one cell give only \(5/6\).

| Retained phases | Empty cells | Largest cell | Optimal chance in 12 tests |
|---|---:|---:|---:|
| First nine | 0 | 133 | 18.7450% |
| Nine and parity of the last phase | 1 | 75 | 37.3437% |
| All ten | 167 | 46 | 65.3242% |

To compute the expectation of the maximum success probability,
integrate its survival function over the exact rational thresholds.
At each threshold multiply the independent binomial probabilities
of each cell falling below it. Group identical cell sizes. Treating
four or more winners in a cell as zero gives a lower bound, with
error at most \(\sum_x\binom{c_x}4p^4\). The first two rows allow
arbitrary ranking of their coarser cells.

## Two ways to quantify the information needed

Consider arbitrary lists of twelve distinct labels chosen on the
all-failure path, including lists produced without diffusion.

**A finite menu.** If all winner-dependent advice selects one
of \(A\) predefined lists, the optimal chance is exactly
\(1-(1-p)^{\min(N,12A)}\). Their union has that many positions
at most. Disjoint lists up to exhaustion attain the bound if the
sender knows the winners. Independent randomness cannot improve
it, since one may freeze that randomness before revealing the
winners. At least 538,463 lists are needed. With 19 bits of
fixed-length advice the optimum is 49.0793%. With 20 bits it is
74.0709%. These bit counts refer to the menu index.

**Mutual information.** Let \(W\) be the random winner set,
\(H=|W|\) and \(L\) the list. Given \(H=h\), a list chosen
independently has hit probability
\(a_h=1-\binom{N-h}{12}/\binom N{12}\). Let \(q_h\) be the
actual conditional hit probability. Data processing for the hit
event, comparing the joint conditional law with the product of
its marginals, gives
\[
 I(W;L)\ge I(W;L\mid H)\ge
 \sum_h \Pr(H=h)\,D_{\rm KL}(\operatorname{Bern}(q_h)
                           \Vert\operatorname{Bern}(a_h)).
\]
For \(c>1\) each divergence in bits is at least
\(q_h\log_2 c-\log_2(1+(c-1)a_h)\). Equality holds for
\(q_h=ca_h/(1+(c-1)a_h)\). To attain the bound at those values,
let an encoder that knows \(W\) start with the uniform law on
lists and multiply the weight of each hitting list by \(c\),
renormalizing given \(W\). Its marginal list stays uniform
conditionally on \(H\) by permutation symmetry, and the joint to
product likelihood ratio is constant on each hit or miss event.

At 50% success the minimum mutual information in this model is
between **8.90556030432 and 8.90556030466 bits**. For the lower
bound charge the mass above 32 winners at most
\(\binom N{33}p^{33}\log_2 c\) in the normalizing term. For
the upper bound use uniform lists above 32 and a common tilt
near 1,152,829.320098 for \(1\le h\le32\). The first 32 counts
alone supply success above 0.500000000016. This quantity is the
average statistical dependence on the hidden winner set. It
says little about the computational work of obtaining that dependence.

## Checks and replay

The code uses 192-bit ball arithmetic for probability intervals and
checked 788 count configurations by exhaustive allocation. A separate
74-digit decimal recurrence through 100 winners, Newton iteration
and direct binary divergences gave 8.905560304324475 bits. An
independent mask rebuild using quadratic forms reproduced both
the updated mask and all 31 newly struck labels. Binomial expansion
of the local powers and tensor contraction of the four-state
matrices reproduced the frequency digest and minimum diffused
population. A second numerical bracket used the first occupied cell
in increasing order of size, with an error allowance for any
cell containing two winners. Its intervals were 0.1874490–0.1874558,
0.3734364–0.3734398 and 0.6532414–0.6532432. The clipping, removal
and clock bounds were separately reviewed.

The SHA-256 values below cover the replay, full survivor bytes and
signature counts in increasing order as little-endian unsigned
32-bit integers.

~~~text
1420342d367f4d08cd4d2ed5419a04a65a201a1ddbe170259041d6344a298386
1b6c0e23431076bb404cea9d343d53cb180788bf61b379383c378006594e50c5
c855d5ba71fde42cf30d3a800331fdcba13e194a19bf244c8ce6433b96c19bea
~~~

The final single-thread low-priority M4 replay used 3.0796
internal CPU seconds, 4.30 elapsed and 266,387,456 peak resident
bytes. Independent census verification used 2.3531 internal CPU
seconds, 3.17 elapsed and 183,451,648 peak resident bytes.
Exploratory power scans and development checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareycapacity.py
~~~
