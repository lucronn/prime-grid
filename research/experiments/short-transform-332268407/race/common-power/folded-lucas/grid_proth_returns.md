# How far the diagonal exclusions can go

The [new screen](grid_proth_rising.md) removes **230,238** more
candidates with verified divisors. A full pass over the surviving
7,152,386 labels by separate common powers would use
**2,375,971,418,116,240** full-width squarings plus products.
The [shorter certificate](grid_proth_gap.md) cuts verification work if
a checkpoint is supplied. Its generation still takes the earlier
part of the same power. An [exact coefficient](proth_interval_carry.md)
encodes prime positions across the whole list. Fast extraction is open.

[Replay](grid_proth_returns.py) · [Grid spacing](grid_proth_neighborhood.md)

## Measuring an early return

On each of the [two diagonal segments](grid_proth_diagonal.md) remove
numbers \(n\) with \(\gcd(3^D-1,n)>1\), where
\(D=\operatorname{lcm}(1,\ldots,b)\). Each eligible prime has
\(2^{15}\mid\operatorname{ord}_n(3)\) and \(2^{15}\nmid D\).
Every exclusion is safe. For \(b=4\) the early return checks
\(3^{12}-1=2^4\cdot5\cdot7\cdot13\cdot73\).
Every full-size label already passes that particular check.

The table gives one run in CPU milliseconds, including filter setup,
the filter itself and individual Proth powers for all survivors.
Ten rotations put each method first once. All 558 primes on the grid
and 525 on the extension were retained and independently checked by FLINT.

| Bound | Grid survivors | Grid median ms | Extension survivors | Extension median ms |
|---|---:|---:|---:|---:|
| Direct | 3,636 | 1.988 | 3,643 | 2.282 |
| 4 | 2,269 | 1.711 | 2,277 | 1.930 |
| 5 | 1,951 | 1.796 | 1,959 | 1.998 |
| 10 | 1,561 | 2.067 | 1,564 | 2.312 |
| 64 | 823 | 7.974 | 826 | 8.381 |

The small inputs saved about 14–15% at the best tested setting.
The larger filter discarded more composites but cost more to run.
These timings pertain to numbers below \(2^{30}\).

## Modeled cost at prize size

Apply the [shared-residue model](proth_interval_budget.md) with
\(\lambda=1.20\cdot10^{-7}\), cutoff \(X=2^{30}\), and an allowance of
1,790,584 archive queries above it. The model draws a common square
residue for each prime across all labels and thins surviving labels
independently. Under the generalized Riemann hypothesis (GRH) the resulting
per-label rate is between \(1.40438\) and \(1.41446\) times \(10^{-7}\).
The chance over the whole remaining list lies between 63.37% and 63.64%.
These are model estimates for this Proth family. Its actual prime count
is unknown.

Under that model and GRH the necessary test count for 50% success
falls from 5,049,322 after the grid and archive to **4,900,445** after
extending both diagonals. With the old extrapolated T4 budget of
2,256,001 seconds per test, the new lower bound exceeds **350,564
T4-years**. Thirteen full tests in one year give at most **0.000184%**
modeled success. This timing is extrapolated from a Mersenne benchmark.
[Timing assumptions](proth_eta_gates.md)

## Giving the filter every reachable small factor for free

The rest of this note bounds a specific kind of shortcut. It can
adaptively reveal the shared local residue at each eligible prime,
eliminating labels by proper divisors. Each path of the algorithm,
including the simulated path on which every full test fails, must fit
the stated budgets. Whole-candidate congruences, nonlocal arithmetic
and the contents of residues modulo a candidate can carry extra
information outside this model.

| Free proper-divisor queries | 13-test upper %, no GRH | Necessary tests for 50%, no GRH | 13-test upper %, GRH | Necessary tests for 50%, GRH |
|---|---:|---:|---:|---:|
| Base 3, all exponents supported on primes through \(N\) | 0.025881 | 34,814 | 0.001381 | 652,584 |
| Same support, integer bases with total log budget \(2^{78}\) | 0.027802 | 32,407 | 0.001792 | 503,100 |
| Any \(2^{78}\) exponent primes and log budget \(2^{78}\) | 0.061545 | 14,637 | 0.008128 | 110,871 |
| Any \(2^{236}\) exponent primes and log budget \(2^{78}\) | 0.144026 | 6,252 | 0.023367 | 38,559 |

Each row grants all primes through an additional cutoff \(X=2^b\),
then all eligible returns above it. The first two use the
[smooth-order bounds](grid_proth_smooth.md) at \(b=224,288\) with
reciprocal mass \(0.00546,0.00988\). The other rows use \(b=1270,3670\)
and the estimates below. The last row even covers pairwise coincidences
among \(2^{78}\) stored pure powers using the same base in each pair,
including signs and inverses. From exponent 1, after \(2^{78}\)
additions or subtractions, a nonzero exponent sum or difference
has at most \(2^{78}+2\) bits. All pairwise sums and differences
together use fewer than \(2^{236}\) distinct exponent primes.
Trivial identities carry no factor information.

## An arbitrary set of exponent primes

Let \(S\) contain 2 and at most \(2^a\) primes in all. Allow any
positive exponents supported on \(S\), with any multiplicities.
Take positive rational bases \(u/v>1\) in lowest terms with
\(\sum\log_2 u\le C=2^c\). Reciprocals and signs are covered by
testing both \(+1\) and \(-1\). Count each prime \(q>X=2^b\)
witnessing either sign only once. If it divides a base limb, count
it separately. Otherwise assign it an order \(d\) supported on \(S\).

For fixed \(d\), each such \(q=1+jd\) divides one of the nonzero
integers \(u^d-v^d\), so their number is at most \(M=Cd/b\).
The reciprocal sum is largest at the first available \(j\)'s, starting
at \(\lceil X/d\rceil\). Convexity bounds \(1/j\) by the integral of
\(1/t\) over the centered unit interval. Its first lower endpoint
is at least \(X/(2d)\). Hence
\[
 \sum_{q\text{ assigned }d}\frac1{q-1}\le d^{-1}\log(1+2Md/X).
\]
For \(0<s<1/2\), split at \(t=1\) to get
\(\log(1+t)\le(\log 2+1/(es))t^s\), using
\(\max_{t\ge1}t^{-s}\log t=1/(es)\). Summing gives
\[
 W=\sum_q\frac1{q-1}\le
 (\log 2+1/(es))(2C/(bX))^s Z+2C/(bX),\qquad
 Z=\prod_{p\in S}(1-p^{-1+2s})^{-1}.
\]
The last term covers the prime divisors of all base limbs.

In the interval \((X,2X)\) use the count
\(\min(M,2X/d)\le M^s(2X/d)^{1-s}\).
There are at least \(X/(2(b+1))\) primes there by the elementary
large-\(x\) bounds on \(\pi(x)\) in [Dusart](https://arxiv.org/pdf/1002.0442).
This gives the upper fraction
\[
 2(b+1)\left(2^{1-s} Z(C/(bX))^s+2C/(bX)\right).
\]
For \(a=c=78\) this is below \(2^{-81}\) at \(b=4096\) and
\(2^{-327000}\) at \(b=10,000,000\). These are deterministic counts
among primes of those sizes. They do not assume a distribution of
factors of our particular labels.

## Bounding the product

Use \(y=2^{a+\operatorname{bitlength}(2a)}\), \(a\ge78\), so
\(\pi(y)\ge y/\log y>2^a\). The largest product takes the smallest
primes. Put \(\delta=2s=z/\log y\) and
\(D(t)=\sum_{p\le t}\log(p)/(p-1)\). Then
\(\log t-1\le D(t)\le\log t+3\).
For the lower bound use \(m=\lfloor t\rfloor\) and
\(mD(t)\ge\log(m!)\ge m\log m-m+1\).
The upper bound uses \(\theta(m)\le2m\log2\), the floors in the
factorial, and the [convergent correction](proth_cm58wrapcone.md)
\(\sum_{j\ge2}\log(j)/(j(j-1))\le\log 2+3/4\).

With \(w(l)=(\exp(\delta l)-1)/l\) increasing and
\(M(y)=\prod_{p\le y}p/(p-1)\), the log of each tilted factor adds
at most \((p^\delta-1)/(p-p^\delta)\). The ratio
\((p-1)/(p-p^\delta)\) decreases for \(p\ge2\). Partial summation gives
\[
 \log Z-\log M(y)\le
 \frac{\int_{1^-}^y w(\log t)\,dD(t)}{2-2^\delta}
 \le\frac{\sum_{j\ge1}z^j/(j\,j!)+4w(\log y)}{2-2^\delta}.
\]
The replay uses Arb arithmetic, Dusart's bound on \(M\), and 80 terms
plus a geometric upper bound for the remainder. For \(a=78,236\)
with \(c=78\) take \(z=2.85,3.15\). The respective \(W\)'s are below
0.024187 and 0.021688. An independent decimal calculation reproduced
the six displayed decimal places before rounding the bounds upwards.

## Converting reciprocal mass to a modeled success bound

Use the [earlier conditioning and dependence calculation](proth_interval_budget.md)
with \(N=50331647\), \(M(N)>31.5859\). Grant every prime through \(X\)
and any reachable ones beyond. With \(T\) the model's terminal cutoff,
a surviving label has conditional rate at most
\[
 \lambda\frac{M(X)}{M(N)}
 \exp\left(\frac1{N-2}+\frac{2WX}{X-2}\right) R(X).
\]
Indeed the forbidden probability \(f_q\le2/(q-1)\) gives
\(-\log(1-f_q)\le2/(q-3)\), and for \(q>X\) the ratio
\((q-1)/(q-3)\le X/(X-2)\). If \(T<X\), stop the main product
at \(T\) and bound by the displayed expression. Under GRH use
\(R(X)=\exp(\eta(X))\) from the earlier calculation.

Without GRH write \(H(x)=\prod_{p\le x}(1-\chi(p)/p)^{-1}\),
where \(\chi=(-8a_0/\cdot)\) for the squarefree kernel \(a_0\) of
the label offset. We need \(R(X)\) bounding
\(H(X)\exp(4/(X-2))/H(T)\) for \(T\ge X\). Put
\(\ell=\log X,\ t=1/(2\ell)\). The positive Euler product of
\(\zeta L\) and the bound on \(D\) give
\[
 M(X)H(X)\le(1+2\ell)L(1+t,\chi)\exp(1+3/\ell).
\]
The [interval character-sum and class-number checks](proth_interval_budget.md#a-bound-without-grh)
give \(U=300000\) for the interval sum and \(L(1,\chi)>0.155\).
For \(\sigma\ge1\), summing through \(U\) and using partial summation
on the decreasing tail gives
\(|L'(\sigma,\chi)|\le1+\log^2(U)/2+\log U<100\).
Consequently \(L(1+t,\chi)\le L(1,\chi)+100t\).
The earlier bound
\(M(T)H(T)\ge(1+\log(25T/N))L(1,\chi)\)
and the decreasing Dusart majorant for \(M(T)/(1+\log(25T/N))\)
give the ratio used by **character_ratio**.

For \(h\) tests and conditional upper rate \(p\), the program adds
\(4(hp)^2\exp(hp)/(536838145-1)\) to \(1-(1-p)^h\) for the dependence
error. The necessary counts use the last upper bound below one half.
Even taking \(a=c=88000\) gives less than 49.64% in 13 tests without
GRH, and \(a=c=440000\) gives less than 49.25% under GRH.
These estimates concern local residue screens within the stated model.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_returns.py
~~~
