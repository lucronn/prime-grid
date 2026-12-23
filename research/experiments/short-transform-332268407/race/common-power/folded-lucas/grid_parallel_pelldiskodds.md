# Chance of recovering a prime from three disk sums

If the disk sums can be computed exactly, **53.8842%** is a conditional
lower estimate for finding a prime with one final proof attempt. It uses
the aggregate assumptions below. The [trial sieve](grid_parallel_pelldisk.py)
determines the counts used in the model. It gives no unconditional lower
bound on the presence of a prime. The estimate excludes evaluation cost,
certificate time, publication and priority. [Replay](grid_parallel_pelldiskodds.py)

## Which marks matter

Take \(m=332192808,\ Q=2^m,\ N_t=K+(1+15t)Q\), and
\(0\le t<T=71582789\). The disk parity marks primes and also
\(p u^2\) with p prime, \(u>1\) and \(\nu_p(u)\) even.
There are \(C=8334407\) trial survivors through T. An enlarged list
of \(W=8774195\) labels has even valuation at every prime through T.
A marked label outside W would require a prime \(p\le T\) with
\(pN_t\) a square. The sieve excluded this by quadratic residues.

Divide each label in W by its full small-prime part, a square whose
primes are at most T. Every remaining cofactor exceeds one because
\(N_t=2\bmod3\) cannot be a square. Count the prime cofactors in C by
X and in all W by Z. In C the cofactor is the original number.
For a cofactor that is prime, the label is marked. For a cofactor that
is composite, a mark requires a square divisor \(p^2\) with \(p>T\).

Except on this last square event, \(X\ge1,\ Z\le3\) suffices. Decode all
marks, discard every position outside C and prove one of the remaining
labels. All remaining marks are primes on the stated event. More than
three marks can give ambiguous readings, so a proof remains essential.

## Sensitivity to the count model

Use the following assumptions for the fixed list.

* Write \(\mu=E X\) and \(\nu=E Z\). Assume \(\mu/C\) lies between
  110 and 180 per billion and \((\nu-\mu)/(W-C)\) is at most 180
  per billion. Thus \(0.91678477\le\mu\le1.50019326\) and
  \(\nu\le\mu+0.07916184\). The rough-number reference
  \(e^\gamma\log_2(T)/m\) is 139.90 per billion. At that rate the
  expected counts would be 1.166 primes and 0.0615 additional
  prime cofactors.
* With \((Y)_k=Y(Y-1)\cdots(Y-k+1)\), assume \(E[(X)_k]\) lies
  within a relative tolerance \(\epsilon\) of \(\mu^k\) for
  \(2\le k\le8\). Use the same tolerance around \(\nu^k\) for
  \(E[(Z)_k]\) at \(4\le k\le8\). These are aggregate moment
  assumptions. They require no independence between X and Z.
  The Poisson reference uses rare events among millions of survivors.
  At any prime \(p>T\) the t values are distinct modulo p and
  \(p\nmid15Q\), so each such prime can divide at most one label.
* For each of the W labels and prime \(p>T\), assume the probability
  of divisibility by \(p^2\) is at most \(1/(p(p-1))\), as in the
  [earlier shared-residue model](proth_eta.md#checking-the-whole-unmasked-interval).
  The construction fixes K. These probabilities model uncertainty
  about the unscreened arithmetic.

By inclusion-exclusion through order eight, a lower bound on
\(\Pr(X\ge1)\) and an upper bound on \(\Pr(Z\ge4)\) respectively are
\[
 A(\mu)=\mu-\sum_{k=2}^8 b_k\mu^k,\qquad
 B(\nu)=\sum_{k=4}^8\binom{k-1}{3} b_k\nu^k,\qquad
 b_k=\frac{(-1)^k+\epsilon}{k!}.
\]
Indeed the exact event polynomials use alternating binomial sums and
the next terms have signs positive and negative respectively. For a
fixed count n the truncation for at least four comes from integrating
the expansion of \(4\binom n4 t^3(1-t)^{n-4}\) from 0 to 1, keeping
powers through degree four in the last factor. The Taylor remainder
there is nonpositive. Counts below four give zero throughout.

The derivative of B is \(z^3/6\) times
\(\sum_{j=0}^4 ((-1)^j+\epsilon)z^j/j!\), which is nonnegative
for \(z\ge0\) by the degree-four Taylor upper bound on \(e^{-z}\).
Use \(\nu=\mu+0.07916184\) in the upper bound. Write
\(A(\mu)-B(\mu+0.07916184)\) in the degree-eight Bernstein basis
after mapping the interval of \(\mu\) to \([0,1]\). The smallest
coefficient lower-bounds the polynomial since the basis functions
are nonnegative and sum to one. For all tolerances below the minimum
is attained at an endpoint. The replay uses exact rational arithmetic.

## Large squares and the resulting estimate

For \(x=T,2T,4T,8T\), bound \(1/(p(p-1))\) on \((x,2x]\) by
the secant through the first and last possible integers. This is
valid by convexity. Sum the linear bounds with the [prime counts
and sums](sieve.py). In each later doubling interval beginning at
\(x\ge16T>2^{30}\), all primes divide \(\binom{2x}x<4^x\).
There are at most \(2x/30\) of them. The total remaining allowance
per label is at most \(4/(30\cdot16T)\). The union allowance for
all W labels is **0.008625196** rounded upward.

| Moment tolerance | Lower bound before charging squares | After charging squares |
|---:|---:|---:|
| 3% | 56.1035% | 55.2410% |
| 5% | 54.7467% | 53.8842% |
| 6% | 51.8313% | 50.9687% |
| 7% | 48.9158% | 48.0533% |

The table rounds down. A lower bound below 50% leaves that case
undecided.

## Reduced arithmetic check

At \(m=20,\ K=1+15\cdot2^{16}\) the replay counted positive pairs
\(x^2+y^2=N_t\) with x odd on \(2^{19}\) distinct labels. Each pair
has \(4\mid y\) and \(x^2=y^2=1\bmod15\). For each valid y it looked
up the unique root \(0<r<Q/4\) of \(r^2=K-y^2\bmod Q\), then checked
the positive lifts \(x=bQ/2\pm r\) inside the disk. The two signs
of each root modulo \(Q/2\) give every odd solution.

The parity marked all 68,644 FLINT primes and 4,449 composites.
In 58,254 consecutive groups of nine, leaving two labels unused,
42,257 groups contained a prime and 1,304 had four or more marks.
Exactly 40,953 groups had a prime and at most three marks.
The observed second factorial moment of the prime counts was
0.8523 times their squared mean, outside the assumed 5% range.
This short-grid experiment checks the counting logic. It provides
no validation of rare-event moments on the full grid.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskodds.py
~~~
