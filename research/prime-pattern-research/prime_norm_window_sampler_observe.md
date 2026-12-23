# Adaptive observations of the shared cubic coefficients

On **one draw of the 300-line generator**, reveal seven of the eight
coefficients, all wrap decisions, and adaptive residue and interval
information about the remaining intercept. Allow free computation
and three guesses anywhere among the 9,830,100 labels. With
52,903,441 bits of observation budget as defined below, the chance
of reaching a prime is below **.0000004053633849** under Dirichlet
GRH. Even 20 additional arbitrary binary answers give a ceiling
of **.425054316683**. An unconditional bound allows a much larger
budget of 218,999,398 bits and still gives **.499404469656** for
three guesses without the additional answers.

## What the selector can see

Use the [cubic generator](prime_norm_window_sampler_cubic.md) and
[straight labels](prime_norm_window_sampler_bulk.md) with
\(K=2^{219000000}, U=K-3, H=332192840\). Reveal all four slope
coefficients and the three nonconstant start coefficients. Freeze
them and all independent coins. For the remaining uniform intercept
\(x=a_0\), the start on line \(j\) is \((x+c_j)\bmod U\) with
known \(0\le c_j<U\). Since \(c_0=0\), revealing every wrap splits
the possible \(x\)'s into at most 300 intervals. On each, every
label has the form
\[
              n_{ji}=o+m(x+s_j+i y_j)
\]
with known shifts and slopes. The initial support length \(L\) can
be \(U\) or \(K(1-2^{-64})\) if conditioning on the high-word
guard. Aborting on guard failure can only reduce success per draw.

At a node the selector can request \(x\bmod q\) at any positive
integer modulus, including a composite or prime power. It can split
the current progression into \(r\) consecutive pieces, for example
by comparisons. Choices can use all previous answers and every
line. This grants arbitrary functions of all label residues at
each requested modulus, including cross-line bitmaps, overlap
scores, and learned rankings. Charge along each path
\[
       \log_2\operatorname{lcm}(q_1,q_2,\ldots)
                          +\sum\log_2 r .
\]
The charge measures the information used to define the partition.
Even a one-bit statistic can require a large modulus. Repeated
moduli are free. A comparison that splits the current progression
into two intervals costs one bit. Revealing an entire prefix of
\(d\) bits at once costs at most \(d\).

Each final cell is an arithmetic progression. A new modulus splits
a cell of step \(D\) into at most \([D,q]/D\) cells of step
\([D,q]=\operatorname{lcm}(D,q)\). Assign each child its parent's
weight divided by this factor, or by \(r\) on an interval split.
Starting at weight one per wrap interval, total final weight is at
most 300. Thus a path budget \(B-9\) gives at most \(2^B\) cells,
even if different branches choose disjoint sets of moduli.
More generally the proofs only need an expected count at most
\(2^B\) over the frozen inputs and coins of progression cells on
which the proposed address and its shift are fixed. The cells may
have unequal lengths and unrelated steps.

At \(B=52,903,450\) each of these plans fits the budget.

* Full strike reports through \(2^{25}\) on every line and 4,329,280
  further bits. The [prime product](quadratic_line_radius_strip_ternary_line.md)
  from 5 through \(2^{25}\) costs under 48,574,161 bits.
* Up to 1,653,232 arbitrary 32-bit moduli or 1,017,373 arbitrary
  52-bit moduli chosen adaptively across the whole draw.

For \(B=218,999,400\) the full \(2^{25}\) reports leave 170,425,230
bits. One may instead reveal every bit of the intercept except one
contiguous 609-bit window using a prefix and a power-of-two residue.
These observations are alternatives under one common budget.
A full strike bitmap through \(2^{32}\) has no automatic progression
count certificate from its compressed output size. Supplying the
whole bitmap as free extra input would need another argument.

## A support bound for a variable progression step

Write \(R(d)=d/\varphi(d)\), \(W=2^{20}\), \(z=2^k>W\) and
\(P=\prod_{W<p\le z}p\). Write \(R_z=\prod_{p\le z}p/(p-1)\).
The prime support of \(m\) consists of all primes through \(W\).
For any \(D\ge1\),
\[
 R(mD)\le R_z(D/P)^\sigma,\qquad \sigma=1/(z\log z).
\]
Indeed for \(p>z\), \(\log(p/(p-1))\le1/(p-1)\le\sigma\log p\).
For \(p\le z\) the reverse comparison follows from \(1/p\).
Charge the extra primes and subtract the omitted ones. Repeated
prime powers and factors already in \(m\) only enlarge the bound.

For cells of lengths \(n_c\) and steps \(D_c\) put
\(w_c=(n_c-1)/L\). Give leftover weight to zero. Since
\((n_c-1)D_c<L\), the expected sum of \(w_cD_c\) is at most
\(2^B\). Concavity of the power, also averaging over frozen data,
gives
\[
           \mathbb E\sum_c w_cR(mD_c)
                   \le R_z(2^B/P)^\sigma .
\]
In particular, a rare large modulus need not obey an individual
cap when a bound on the total cell count is available.

## Progression counts under Dirichlet GRH

For one proposed address on a cell of length at least two, count
prime labels from the first endpoint excluded to the last included
in the class modulo \(mD_c\), then allow the first label separately.
The step is below \(mK<Y\), below every label. A nonunit class has
no prime. Every endpoint is between \(2^{H-34}\) and \(2^H\),
and the modulus is smaller than the endpoints. The
[explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
therefore gives an upper count
\[
      \frac{(n_c-1)R(mD_c)}{(H-34)\log 2}
                       +2^{H/2+30}+1 .
\]
This also covers singletons. For \(B=52,903,450\) the summed
endpoint contribution divided by \(L\) is below \(2^{-98}\).
Take \(k=25\). The [wheel estimate](quadratic_line_radius_strip_singular_one_word.md)
gives \(R_z<1/.03239948080246\). The
[product lower bound](quadratic_line_radius_strip_ternary_line.md)
and the [initial wheel size](prime_norm_window_sampler_bulk.md)
give \(\log_2P>48,284,613-2^{21}\).
The averaged support bound is below 31.112789225140.

The one-proposal probability is below .0000001351211283.
Thus at least **3,700,384** possible proposals per observation
record are necessary in the worst case for half odds. For a
uniform cap of \(d\) proposals, multiply the one-proposal upper
bound by \(d\). If only primality verdicts are returned, simulate
the all-failure path up to this cap. The first successful position
is on that path. For \(b\) further arbitrary binary answers at any
times, simulate each of the \(2^b\) fixed answer tapes and take the
union. Enforce the observation budget on every simulated path,
truncating excess queries. For the more general average cell count
assumption, require it separately on each simulated tape. One
proposal and 21 extra answers give at most .283369544455.
No independence of the proposed labels enters these estimates.

## An unconditional ceiling close to full disclosure

For every nonsingleton cell, \(D_c<K\). Use the support bound at \(k=27\)
with \(D=K\) on the right. The central binomial coefficient at
\(z=2^{27}\) is at least \(2^z/(z+1)\). Its valuation at each prime
is at most \(\lfloor\log_p z\rfloor\). Excess powers occur at
fewer than \(2^{14}\) primes and cost at most 27 bits each.
Thus \(\log_2 P>z-28-27\cdot 2^{14}-2^{21}\). With the
[Rosser–Schoenfeld product estimate](quadratic_line_radius_strip_square_budget.md)
this gives \(R(mD_c)<M=34.212225715625\).

Apply the [interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on an interval of length \(n_cmD_c\) ending at the last label.
For \(n_c\ge8\) this gives an upper count \(2M n_c/\log n_c\).
For \(a=\log(L/2^B)>10\) the tangent to \(t/\log t\) at \(e^a\)
is an upper bound on \(t\ge8\), by concavity there. Thus the
count on each cell is bounded by
\[
       2M\big((a-1)n_c+e^a\big)/a^2 .
\]
The constant term alone covers all smaller cells, including
singletons. Sum and divide by \(L\). Since the expected cell
count is at most \(2^B\), the result is **\(2M/a\)**.

| \(219000000-B\) | One guess upper | Three guesses upper |
|---:|---:|---:|
| 166,096,550 | .0000005943267145 | .000001782981 |
| 1,000,000 | .0000987156168352 | .000296146851 |
| 10,000 | .0098715616835157 | .029614685051 |
| 600 | .1645260280585951 | .493578084176 |
| 593 | .1664681565516983 | .499404469656 |
| 592 | .1667493527620897 | .500248058287 |

The final row marks a limit of this bound. A selector using new
information or fresh draws requires its own probability and cost
calculation. All ceilings grant immediate verification for free.

## Checks

The [rational replay](prime_norm_window_sampler_observe.py)
uses inherited interval endpoints, an atanh series for \(\log 2\)
and \(e^x\le1+x+x^2/(2(1-x/3))\) for the positive exponents.
It checks the support comparison on 400 small steps. Direct
enumeration of three miniature cubic families at each of three
sizes reproduced 943 progression cells, including 282 singletons,
513 with wraps and 667 with overlapping moduli. The replay checked
24,102 label occurrences, 695 nonunit counts, and 1,473 unit
counts on nonsingletons. A free advice bit improved selection
in all nine small populations. These controls test the partition
and arithmetic, with no extrapolation from toy prime rates.

Two low-priority offline M4 runs including the initial control
used 1.01 CPU seconds and 1.08 summed wall seconds, peak RSS
71,827,456 bytes. The checks used no GPU, Colab or physical labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_observe.py
~~~
