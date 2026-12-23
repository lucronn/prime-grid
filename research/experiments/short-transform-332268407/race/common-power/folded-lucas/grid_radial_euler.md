# A 45-bit result from positive divisor sums

For the [4,788,964 screened Proth candidates](grid_radial.md), round one
ratio of positive-weight divisor sums to the nearest integer. The result
gives the exact number of primes and the first prime position whenever
there is one. It gives both positions for two hits. The denominator is
multiplicative. The numerator can be accumulated from the same local
sums with a constant number of running totals.

On seven small labels the [replay](grid_radial_euler.py) reduced the
[86-bit fixed-point calculation](grid_radial_trace.md) from 199.5 ms to
0.051 ms. Direct Proth tests took 0.0023 ms. With larger labels the
gap in favor of Proth increased. A practical producer for the ratio
remains open.

## The weight

Set \(m=332192807,\ X=2^m,\ L=\lfloor3m/4\rfloor=249144605\).
Rank the \(N=4788964\) survivors from zero in increasing order of
their grid addresses \(t_i\). Write \(n_i=1+(2+3t_i)X\).
The labels are pairwise coprime. A shared prime would divide
\(3(t_i-t_j)\), whose magnitude is below the verified sieve cutoff
18,005,071,521.

Choose any subset of these labels. Let \(P\) be its product, and
let \(\tau(b)\) count ordinary positive divisors. For \(a\mid P\)
use
\[
 W(a)=a\,\tau(P/a)^L,\qquad Z(P)=\sum_{a\mid P}W(a).
\]
The weight counts a choice among \(a\) objects and an ordered list of
\(L\) divisors of the cofactor, with repetition allowed. The choice
of a high power parallels the [idempotent counts](proth_cm58wrapbitlength.md)
and [equilibrium sampling](proth_cm58wraptemper.md). Here the readout
uses divisibility by whole labels under an ordinary divisor weight.

Consider the probability distribution \(W(a)/Z(P)\). Each selected
label contributes a separate divisor \(a_i\mid n_i\) to \(a\).
The weights multiply by coprimality, so these choices are independent.
Writing \(Z_i=Z(n_i)\), the probability of \(n_i\mid a\) is
\(n_i/Z_i\). There are two cases.

* For a prime, \(Z_i=n_i+2^L\). The omission probability is below
  \(2^{L-m-1}=2^{-83048203}\).
* For a composite, the term \(a_i=1\) alone gives \(Z_i\ge3^L\).
  As \(3^2>2^3\) and \(n_i<2^{m+28}\), the inclusion probability
  is below \(2^{m+28-3L/2}<2^{-41524072}\). This includes prime
  powers.

Therefore \(J(a)=\{i:n_i\mid a\}\) equals the set of prime ranks
except on a set of probability below \(2^{-41524049}\), since
\(N<2^{23}\). The union bound also applies to the empty product.

## Encoding a result

For \(r=|J|\), let \(i\) be the first rank when it exists and
\(j\) the second for a pair. Write \(B=N+\binom N2\) and use
\[
 C(J)=
 \begin{cases}
 0&r=0,\\
 1+i&r=1,\\
 N+1+\binom j2+i&r=2,\\
 B+1+(r-3)N+i&r\ge3 .
 \end{cases}
\]
The pair ranges are consecutive because \(0\le i<j\).
The last case decodes by one quotient and remainder. Every code
is at most \(B+(N-2)N=34401257106498<2^{45}\). Compute
\[
 Y=\frac{\sum_{a\mid P}W(a)C(J(a))}{Z(P)} .
\]
The absolute error from the true code is below
\(2^{45-41524049}\). Even independent relative errors up to
\(2^{-48}\) in each final sum change the ratio by at most
\(2^{45}\,2^{-47}/(1-2^{-48})<1/3\), leaving room to round.
Zero is exact for a zero numerator. This tolerance concerns the two
final sums. An implementation must account for its intermediate errors.

For arbitrary hit masks, any code reporting the count and both
members of pairs needs distinct outputs for the empty set, all
singletons and all pairs. For each \(r\ge3\), even a choice of
*any* one hit must be able to report at least \(N-r+1\) distinct
indices. Otherwise an \(r\)-set can avoid every reportable index.
This requires at least
\[
 1+N+\binom N2+\sum_{r=3}^N(N-r+1)=N(N-1)+2
 =22934171404334>2^{44}
\]
outputs. Thus 45 bits suffice and are necessary for this unrestricted
mask problem. The returned label goes through the independent
[base-3 Proth certificate](proth_eta.md).

## Computing both sums

At rank \(i\) the two masses are \(n_i\) for inclusion and
\(Z_i-n_i\) for omission. The denominator is \(\prod_i Z_i\).
Process ranks in increasing order, keeping masses for zero, one and
two inclusions and the total mass. To update the mass for exactly two,
multiply the previous pair mass by the omission weight and add the
previous singleton mass times the inclusion weight. The lower counts
update the same way.

Also accumulate three weighted sums. The hit count increases by one
on every inclusion. The first rank is set only on an inclusion from
the empty state. The pair term \(\binom j2\) is set on an inclusion
from the singleton state, retained on omissions and dropped on a third
inclusion. The formulas for \(C\) now give the numerator by addition
and subtraction. This replaces the Cartesian product of the divisor
lists by a pass over labels, once their individual \(Z_i\) are known.

The cost remains in those inputs. Indeed \(Z_i<2^{m+29}\) for a
prime, while \(Z_i>2^{m+41524100}\) for a composite. Even a coarse
estimate of each \(Z_i\) would already decide every label. The replay
scans through \(\lfloor\sqrt{n_i}\rfloor\), above \(2^{166096403}\)
trial positions per prize label. The exact global denominator is at
least \(P\), which takes over 198 TB to write for the current list.

## A restriction on using the earlier characters

For the [fixed-point formula](grid_radial_trace.md) let \(d=110730991\),
\(Q=2^{d+1}\), \(G=(\mathbb Z/Q\mathbb Z)^\times\) and
\(D=|G|=2^d\). If \(\delta(g)=[g=1]\), the existence signal is
\[
 F(P)\bmod3=\prod_{p\mid P}\big(1-\delta(p\bmod Q)\big),
\]
over distinct primes. Each label is already 1 modulo \(Q\).
Consequently every character of \(G\) evaluated on the whole product
returns 1 on every subset.

For the separate local terms, character orthogonality over the
algebraic closure of \(\mathbf F_3\) gives
\(\delta=D^{-1}\sum_\chi\chi\). Every frequency in \(1-\delta\)
survives, including the principal one since \(D=-1\bmod3\).
Even allowing arbitrary nonlinear decoding of a linear representation
of \(G\) over \(\mathbf F_3\), distinguishing 1 from every other
residue forces a trivial kernel. The image of 5 must have order
\(2^{d-1}\). Its eigenvalues have orders dividing this power of two
and one must have the full order, since the matrix is diagonalizable
over the algebraic closure. The Frobenius orbit of such an eigenvalue
has size \(2^{d-3}\), by \(v_2(3^{2^s}-1)=s+2\) for \(s\ge1\).
This forces dimension at least \(2^{110730988}\) for that universal
local representation. A specialized algorithm on the fixed labels or
a direct estimate of the weighted sums falls outside this bound.

## Replay

For small \(m\), the program allows replacing \(W\) by \(W^k\)
to magnify the separation. The inclusion weight then becomes \(n_i^k\).
It compares the two exact integer sums from the running totals with
the whole-product divisor enumeration on every subset. FLINT and
Proth checks supply the expected positions. At \(m=13\) the viewer's
primeProgression function and the earlier weighted fixed-point count
also agreed. The omitted address 5 in this example shares a divisor
with address 0.

| \(m\) | \(k\) | Addresses | Subsets with 0, 1, 2, 3+ hits | Maximum absolute error |
|---:|---:|---|---|---:|
| 13 | 8 | 0, 1, 2, 3, 4, 6, 7 | 4, 20, 40, 64 | 0.000033 |
| 31 | 1 | 0, 1, 5, 6, 11, 28, 36 | 16, 48, 48, 16 | 0.003014 |

The two full lists had 1,024 and 8,192 product divisors. The separate
label computations visited 22 and 34 divisor entries, respectively,
after the divisor search. Across all 256 subsets the whole-product
control visited 68,310 entries. A separate literal count at
\(P=41\cdot425\) checked a repeated prime in a composite. Another
10,003 supplied-position checks exercised the full-size decoder.

| \(m\) | Weighted pass (ms) | Seven Proth tests (ms) | Ratio |
|---:|---:|---:|---:|
| 13 | 0.05062 | 0.002282 | 22.2 |
| 31 | 32.994 | 0.010724 | 3,077 |

These are median CPU times for one seven-label list using one
low-priority thread, including divisor search in the weighted pass.
The old weighted trace took 199.497 ms in one run at \(m=13\).
The prize-size weighted sums remain unevaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_euler.py
~~~
