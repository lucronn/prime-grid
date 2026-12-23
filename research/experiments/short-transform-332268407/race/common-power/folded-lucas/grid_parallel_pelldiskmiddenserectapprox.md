# A one-sided group test with two circles per label

An interval calculation at 80-bit precision certified absence of primes
in exactly **seven of 31** nonempty groups of five small labels. FLINT
verified that these were precisely the seven groups consisting only of
composites. One certificate included both reduced grid labels
15,553 and 248,833. It took about 2.18 CPU seconds to compute the
two pairs of averages for these labels.

The method gives a rigorous answer from a positive lower endpoint.
The averages each use n points for a label n. There is a serious
obstacle to replacing them by a few selected points, even with perfect
accuracy. At any survivor of the [screen through \(2^{28}\)](grid_parallel_pelldiskmiddenserectshear.md),
a successful one-sided filter of the type below needs more than
\(2^{9999935}\) exponential terms. This holds even for a single
coordinate of a group filter.

[One-thread replay](grid_parallel_pelldiskmiddenserectapprox.py) ·
[Earlier divisor-sum test](proth_eta_sigma.md) ·
[Different spectral construction](grid_parallel_pelldiskmiddenserectanalytic.md)

## A positive coefficient

Choose an integer \(1\le B\le2^{28}\) and set
\[
 F_B(q)=\sum_{d,e>B}d^3 q^{de}=\sum_{m\ge1}A_m q^m .
\]
If n has passed the sieve through B, \(A_n=\sigma_3(n)-1-n^3\).
A prime gives zero. Every composite gives a positive value since it
has a proper divisor pair with both members above B. For every m
\[
       0\le A_m/m^3\le\sum_{e>B}e^{-3}\le1/(2B^2).
\]
One can evaluate the function on the open disk using the weight-four
Eisenstein series and a finite correction. Write \(q=e^{2\pi i\tau}\)
and \(R(z)=z(1+4z+z^2)/(1-z)^4\). Then
\[
 F_B(q)=\frac{E_4(\tau)-1}{240}
       -\sum_{d=1}^B\left(R(q^d)+
               \frac{d^3q^{d(B+1)}}{1-q^d}\right).
\]
The first correction removes the pairs with \(e\le B\). The second
removes the remaining pairs with \(d\le B\). In the replay,
\(E_4=(\theta_2^8+\theta_3^8+\theta_4^8)/2\) at zero argument.

## The two circles

For \(0<a<1/2\) define
\[
 J_n(a)=\frac{1}{a n^4}\sum_{j=0}^{n-1}
       F_B\left(a^{1/n}e^{2\pi i j/n}\right)
      =\sum_{\ell\ge0}\frac{A_{(\ell+1)n}}{n^3}a^\ell .
\]
The circle average kills all terms outside multiples of n.
For a group of r labels use
\[
 L=(r+1)\prod_i J_{n_i}(a)
       -\sum_i J_{n_i}(2a)\prod_{j\ne i}J_{n_j}(a).
\]
At a tuple of indices \((\ell_i+1)n_i\), the weight multiplying
the product of normalized coefficients is
\[
        a^{\sum_i\ell_i}\left(r+1-\sum_i 2^{\ell_i}\right).
\]
At the target tuple this equals one. Everywhere else it is
nonpositive. Thus \(L\le\prod_i A_{n_i}/n_i^3\).
A **positive** L proves every label composite. All groups reuse
the same two scalar readings per label. A nonpositive result
leaves that group undecided.

For one label the nearest unwanted multiple cancels. At \(2a\le1/8\)
the remaining error is bounded by
\[
  0\le A_n/n^3-(2J_n(a)-J_n(2a))
  \le \tfrac12\sum_{\ell\ge2}(\ell+1)^3(2a)^\ell <80a^2 .
\]
The ratio of successive upper-bound terms is at most \(8/27\).
If the composite has a proper divisor at most \(2^h\), the normalized
coefficient is at least \(2^{-3h}\). Taking
\(a=2^{-\lceil3h/2\rceil-4}\) suffices in exact arithmetic. The
precision needed to evaluate the complete averages, including points
extremely close to the unit circle, is a separate cost.

## Reduced checks

The replay used \(a=2^{-20}\), \(B=1\) and complex balls, combining
conjugate terms. Exact integer enumeration independently checked
the single-label error bound. Times are from a single low-priority
CPU run.

| n | Lower estimate | Exact primality | CPU seconds for both circles |
|---:|---:|---|---:|
| 433 | \(-1.81904\cdot10^{-12}\) | prime | 0.004 |
| 1,729 | \(0.0035182303065\) | composite | 0.014 |
| 3,889 | \(-1.8190\cdot10^{-12}\) | prime | 0.030 |
| 15,553 | \(1.2055883538\cdot10^{-6}\) | composite | 0.125 |
| 248,833 | \(0.00045516613394\) | composite | 2.054 |

The last two form a group with
\(L=5.478297545\cdot10^{-10}\pm3.15\cdot10^{-20}\).
Repeating the 15,553 test at \(B=8\) also certified absence.
At prize scale even listing all the required points is prohibitive.

## Why a short one-sided filter fails

Fix one surviving label n. Consider any real weights W with
\(W(n)=1\) and \(W(m)\le0\) for every other m with \(A_m>0\).
Suppose the weighted sum of the \(A_m\) is positive. Then
\[
              \sum_{m\ne n} A_m|W(m)|< A_n .
\]
This last inequality alone suffices for the argument, including
methods that bound the off-target contribution term by term.
The weights can be tailored to the specific label. The same
inequality applies to a slice of a successful group test with
unit weight at the target tuple and nonpositive weights elsewhere.
Hold every other index fixed at its target and divide by their
positive coefficient product. Their off-target tuples could only
decrease the original sum.

### A set of composite neighbors

Write \(B_0=2^{28}\), \(P=2^{32}\), and take \(k=10000000\)
different primes between \(B_0\) and P avoiding n. There are enough,
since
\[
 \frac{P}{\log P}-\frac{1.25506 B_0}{\log B_0}
             -\frac{332277508}{28}>k
\]
by the prime-count bounds and the [label size bounds](grid_parallel_pelldiskmiddenserectangle.md).
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807)

Let Q be their product. Then \(Q<2^{320000000}<n/8\).
For every subset of exactly k/2 of these primes, choose the
representative \(s\in[0,Q)\) equal to n modulo members of the
subset and zero modulo all others. The resulting set S has size
\[
          |S|=\binom{k}{k/2}\ge 2^k/(k+1)>2^{k-24}.
\]
For any distinct s,t choose a prime in the subset for t and outside
the subset for s. Thus \(m=n+s-t\) is a multiple of that prime.
Both members of the divisor pair exceed \(B_0\) since \(m>7n/8\)
and the chosen prime is at most P. In particular, for **every**
\(1\le B\le B_0\)
\[
        A_{n+s-t}\ge(7n/(8P))^3,\qquad
        A_n\le n^3/(2 B_0^2).
\]
The second bound uses the full previous screen on n even if we
evaluate the series with smaller B. The ratio of the target to
each neighboring coefficient is below \(2^{40}\). The construction
therefore survives removing every summand with a small divisor
before probing the series.

The replay built two six-element examples for \(B=3\). For 15,553
the four auxiliary primes were 5, 7, 11, 13. For 248,833 they were
5, 7, 11, 17. Exact counts verified all 60 ordered differences.

### A trace bound

Form the square matrix \(T_{st}=W(n+s-t)\) indexed by S.
Each diagonal entry is one. Within any row the off-diagonal indices
are distinct, so the sum of their absolute weights is below
\(2^{40}\) by the preceding ratio. Every eigenvalue has magnitude
below \(2^{41}\). Since the trace is \(|S|\), and at most
\(\operatorname{rank}T\) eigenvalues counted with multiplicity
are nonzero,
\[
                    \operatorname{rank} T>2^{9999935}.
\]

Each exponential \(q^m\) contributes rank at most one, by separating
\(q^s\) and \(q^{n-t}\). A term \(p(m)q^m\) costs at most
\(1+\deg p\) by the binomial theorem, so the same bound on total
cost allows derivatives. Taking real parts can double the count of
complex terms. More generally a representation \(u^\top D^m v\)
needs a state dimension at least the rank since \(D^s D^{n-t}=D^m\).
No numerical precision assumption enters this bound. It concerns
the number of modes or the dimension of a linear recurrence.
An identity evaluating a long sum directly, or a bound exploiting
cancellation between different off-target coefficients, could
bypass these requirements.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectapprox.py
~~~
