# A 109-bit lower bound for one weighted read at the sampling limit

At the [fixed sampling limit](grid_parallel_pelldiskmiddensedraw.md)
of **9,156,169** out of 15,202,085 eligible positions, one additive
answer needs at least **109 bits** to guarantee a 50% chance of
proposing a prime under the aggregate count model. With 104 bits
the support must include at least **9,185,725** positions, or
29,556 more. A [binary construction](grid_parallel_pelldiskmiddensefive.md)
attains the 109-bit limit. The cost of evaluating the weighted sum
remains open.

| Answer bits | Upper bound at 9,156,169 | Minimum positions from this bound |
|---:|---:|---:|
| 104 | 0.499557345103 | 9,185,725 |
| 105 | 0.499585212674 | 9,183,855 |
| 106 | 0.499640947817 | 9,180,118 |
| 107 | 0.499752418102 | 9,172,661 |
| 108 | 0.499975358672 | 9,157,806 |

The table rounds success bounds upward. The [exact replay](grid_parallel_pelldiskmiddensebits.py)
checks both sides of each numerical crossing using rational arithmetic.
The [four-class read](grid_parallel_pelldiskmiddenseprobe.md#four-classes-on-a-shorter-prefix)
uses additional assumptions about conditional counts within each
class. This bound uses only the [aggregate model](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse).

## Scope of the read

Let \(C=15\,202\,085\). The procedure chooses up to m labels and their
weights before receiving any information about which labels are marked.
Its single answer has at most L possible values. Each marked label
adds its weight. An arbitrary finite abelian group suffices, including
XOR, modular sums and products of unrelated alphabets. The proof only
needs the ability to compute the answer with one known present label
removed from the previous answer and that label.

The decoder may propose any one label, including one outside the
support or an unqueried fallback when an answer looks invalid. It can
also abstain. Freeze all independent random coins for the weights,
support and decoder, including the choice of fallback. Pad to exactly
m labels with zero weights. Reusing this frozen decoder on hypothetical
answers is a counting argument. Its inputs are the answer and public
data, with no further information on the marks. Adaptive follow-up
queries, and encodings where a known member cannot be removed,
fall outside this argument.

## An admissible distribution

Write X for the number of primes, F for extra marked composites
and \(T=X+F\). Use
\[
 \mu=110C/10^9,\qquad v=1.30\mu^2,\qquad e=7644C/10^{13},
 \qquad p_3=(3\mu-v)/3,\quad p_4=(v-2\mu)/4 .
\]
Choose \((X,T)\) with these probabilities.

| X | T | Probability |
|---:|---:|---:|
| 0 | 0 | \(1-p_3-p_4\) |
| 3 | 3 | \(p_3\) |
| 4 | 4 | \(p_4-e\) |
| 4 | 5 | \(e\) |

All masses are positive. This gives \(E X=\mu,\ E[X(X-1)]=v,\ E F=e\).
Choose the T marks uniformly, then the X primes uniformly among them.
This single input law suffices for an upper bound on worst-case success.

## Cost of a wrong proposal

For a uniform k-subset of the m padded positions let \(d_k\) be the
fraction of cases in which the decoder fails to name a member when
that subset generates the answer. Conditional on \(X=x,T=t\) and k
marks inside, the probability of a prime given a named inside mark is
\(x/t\). On a failure the best possible credit is at most
\((x/t)(t-k)/(C-m)\), attained by naming an outside label. This
also handles an answer equal to that of the empty set. For k zero,
allow the best outside guess.

Put \(R=C-m\ge5\) and let \(p_{xt}\) be the table entries. Write
\[
 g_t=1-\frac{\binom{R-1}{t}}{\binom Ct},\qquad
 I=\sum_{t>0,x}p_{xt}\frac xt g_t.
\]
Here I credits full knowledge of the sampled marks plus one guess
when none are seen. Conditional on t the hit probability with this
guess is \(g_t\). For \(1\le k\le5\) the loss coefficient is
\[
 \beta_k=\sum_{t\ge k,x}p_{xt}\frac xt
 \frac{\binom mk\binom R{t-k}}{\binom Ct}
 \left(1-\frac{t-k}{R}\right).
\]
The success probability is at most \(I-\sum_{k=1}^5\beta_k d_k\).
In particular \(\beta_5=(4e/5)\binom m5/\binom C5\).

## One good proposal can reveal a whole five-set

Start with a uniform five-set of marked positions inside the support.
Whenever the frozen decoder returns a member, subtract that member's
weight and run the same decoder again. If every nonempty subset of
the five-set decodes to a member, all five steps succeed. For a
uniform five-set the expected number of bad k-subsets it contains
is \(\binom5k d_k\), by double counting. A union bound gives
\[
 1-\sum_{k=1}^5\binom5k d_k
 \ \le\ \Pr(\text{all five recovered})\ \le\ \frac L{\binom m5}.
\]
For the upper bound, a given starting answer fixes the entire
sequence of proposed labels and subtractions. At most one five-set
can be successfully recovered from it.

At every m used in the replay the coefficients obey
\(\beta_k\ge\binom5k\beta_5\) for \(1\le k\le4\).
At 9,156,169 the four margins exceed 0.1378, 0.2150, 0.1176
and 0.0067, respectively. Substitution gives the bound
\[
 \Pr(\text{prime proposed})
 \ \le\ I-\beta_5\max\left(0,1-\frac L{\binom m5}\right).
\]
It holds for every frozen seed, hence also for random weights and
decoders. At 9,156,169 the minimum L required by this inequality is
342,452,858,609,367,544,746,923,592,975,065, above \(2^{108}\).
For each row of the table the replay substitutes \(L=2^{\text{bits}}\)
at one less than the stated minimum. Padding covers every smaller
support, so no monotonicity of the formula is needed.

## Independent small controls

The replay enumerates all placements of the marks on 13 labels with
eight sampled positions. It scores every possible proposal on each
answer directly, averaging over the uniform choice of prime labels.
The tests include a maximizing decoder, a forced outside fallback on
zero, a random lookup table and an outside-only proposal. They use
four-bit XOR, sums modulo 13 and 6, and a product modulo 5 and 7.
Random tags on zero, six or eight active positions include zero
padding and repeated weights. For each of the 48 frozen decoders
the replay subtracts tags on every five-set, checks that successful
paths have distinct initial answers and compares the directly scored
success against both inequalities. It also checks their uniform mixture.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensebits.py
~~~
