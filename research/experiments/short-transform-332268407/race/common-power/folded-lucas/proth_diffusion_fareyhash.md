# Finding one prime using 31 exact parity answers under a two-moment model

Use the [quadratic pool](proth_diffusion_fareypool.md) of \(T=2^{26}\)
candidates. A single question asks whether an interval in a
permutation of the labels contains an odd number of primes.
There is an exact arithmetic formula for each question.
The decoding procedure needs at most **31 answers**. If the
number \(H\) of primes has mean \(1.5\le\lambda\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\), success probability is at
least **51.914%** under that model. Full answers at the target
size are still computationally out of reach.
[Decoder, checks and finite prefix](proth_diffusion_fareyhash.py)

## A search using a permutation of the original labels

Draw \(a\) uniformly from odd residues modulo \(T\) and \(b\)
uniformly and independently from all residues. Use
\(p(t)=at+b\bmod T\). Query the eight consecutive buckets
of length \(T/8\) in order until finding an odd one. If all
are even, stop with no result. Otherwise query the left half
of the odd bucket. If even take the right half, which has
to be odd. Repeat for 23 bisections. At a singleton \(x\),
recover \(t=a^{-1}(x-b)\bmod T\) and prove the candidate by
the [base-three Proth criterion](proth_diffusion_fareypool.md).
Repeat the proof independently.

For two distinct labels let their difference have valuation
\(j\) at two. After multiplying by \(a\), their cyclic displacement
is uniform among odd multiples of \(2^j\bmod T\). Given that
displacement, let \(r\) be its smaller distance from zero.
The random translation gives collision probability
\(\max(0,1-r/(T/8))\). If \(2^j\ge T/8\) this is zero.
Otherwise put \(m=(T/8)/2^j\), an even power of two.
The two tails of the displacement distribution contribute
\[
       \frac{2\sum_{i=1,3,\ldots,m-1}(1-i/m)}{4m}=\frac18 .
\]
Thus each pair collides with probability at most one eighth.

Given any \(H>0\) and any fixed positions, an odd \(H\)
guarantees success. For even \(H\), choose one marked label.
Success is guaranteed if it sits alone among marks in its
bucket. The union bound gives success at least
\(\max(0,1-(H-1)/8)\). For every nonnegative integer \(H\)
these guarantees imply
\[
       \Pr(\text{success}\mid\text{positions})
          \ \ge\ \frac{37H-9H(H-1)}{64}.
\]
The polynomial is exact at 0, 2 and 4, below one at 1, 3 and 5,
and negative from 6 onward. Taking expectations gives
\((37\lambda-9.9\lambda^2)/64\), minimized at one endpoint of
the stipulated mean interval. The lower endpoint gives 0.519140625.
At \(\lambda=1.7882\) the bound is 0.53916521 rounded down.

The pool is fixed. These two moments are explicit assumptions
about the unknown primes. The separate guarantee for arbitrary
fixed positions depends only on the random permutation. For
example, if the pool has exactly two primes, the search finds
one with probability at least \(7/8\).

### Why compare the second moment with the squared mean?

In a local comparison model, for each prime \(q>2^{17}\) draw
one common uniform unit in place of \(2^u\bmod q\), independently
between primes. A label excludes zero or two units. Two
nonempty excluded pairs are disjoint unless \(s_i=\pm s_j\bmod q\).
At a disjoint prime the joint survival rate is at most the
product of the marginal rates. At a common pair the inflation
factor is \((q-1)/(q-3)\). The positive integers
\(|s_i-s_j|,s_i+s_j\) are each smaller than \(2^{34}\), so
each has at most one prime factor above the cutoff. Even
allowing both collisions, the joint factor is at most
\((131072/131070)^2<1.000031\). This is a motivation for a
pair-moment sensitivity test. The common powers are deterministic,
and correlations outside this random-unit model could violate
the assumed 10% allowance.

## Exact query using whole progressions

Each [positive form](proth_diffusion_fareypool.md) supplies
two possible residues of \(t\bmod d\). The smaller-divisor bound
leaves a progression \(t=t_0+d i\) of length \(l\) at each
residue. Write \(K=58\cdot4^u\) and \(s=s_{t_0}\).
The cofactor is
\[
             n_{t_0+d i}/d=n_{t_0}/d+12Ks\,i+36Kd\,i^2 .
\]
Since \(12Ks\) is a unit modulo \(d\), the divisor is unitary
exactly when \(\gcd(i-z,d)=1\), with
\(z=-(n_{t_0}/d)(12Ks)^{-1}\bmod d\). Only \(K\bmod d^2\)
is needed. For a singleton check the gcd directly. At length
greater than one use inclusion and exclusion over squarefree
\(e\mid d\), which is addition modulo two. Each choice gives
the subprogression \(i=z\bmod e\) inside the original range.
Only \(d<T\) can require factoring.

For a resulting progression \(t=f+jg,\ 0\le j<m\), its exact
contribution to a permuted interval \([l,r)\) is
\[
 \sum_{0\le j<m}
 \left(
 \left\lfloor\frac{agj+af+b-l}T\right\rfloor-
 \left\lfloor\frac{agj+af+b-r}T\right\rfloor
 \right)\bmod2 .
\]
The [existing Euclidean floor sum](proth_eta_columns.py) evaluates
each in logarithmically many operations. Include the trivial
divisor one once on the full interval of labels. This computes
the parity of unitary factor pairs and hence of actual primes.
In particular it excludes the imprimitive false positives of
the raw two-square test.

## Checks, cost and remaining gap

At exponents 8, 9 and 10 in place of \(u\) and start \(s=1\),
the complete evaluator agreed with independent FLINT primality
on 2,100 permuted interval queries. All nine small searches
located primes, independently verified by modular exponentiation.
The proof of the collision bound also passed exhaustive checks
on 644 label pairs at sizes 8, 16 and 32. All 16 individual
boundary-hit controls on the actual label range succeeded in
24–31 queries using supplied answers.

At the target, taking every form with \(1<d\le131\,072\)
gave 39,923 subprogressions. Their XOR is one over the whole
range and one over the first bucket with
\(a=3\,021\,373,\ b=41\,524\,101\). The cofactor test agreed
with independent modular powering on 688 checks. These are
partial contributions. The unknown part extends to
\(\lfloor\sqrt{58}\,2^u s_{T-1}\rfloor\).
Even the forms \(g=b=1,\ 1\le c\le2^{83\,048\,201}\)
satisfy the size and coprimality bounds at every label.
Enumerating them individually is infeasible. Their actual
residue hits and their total parity remain to be evaluated.

A 365-day year with a provisional 2,300,000 seconds each for
a proof and independent replay and 1,000 seconds for setup
leaves 26,935,000 seconds across all queries and other work.
An equal allocation is **868,871 seconds or 10.06 days per
answer** rounded, including its share of retries and overhead.
A one-year projection would require a fast evaluator, measured
target hardware costs and adequate support for the probability
model. The budget concerns computation. Priority, publication
and the other [award rules](https://www.eff.org/awards/coop/rules)
remain separate requirements.

The low-priority M4 replay used 0.7975 internal CPU seconds,
1.83 elapsed seconds and 46,727,168 peak resident bytes.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyhash.py
~~~
