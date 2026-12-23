# How much work can a common modulus save?

Take **any 4,972,941 positions** in the [rectangle](grid_parallel_pelldiskmiddenserectangle.md).
This size is the [current model's 50% threshold](grid_parallel_pelldiskmiddenserectwheel.md#updated-cost-target).
Combining their moduli by least common multiple saves less than
**0.292%** of the sum of their logarithmic widths. One full residue
still needs over **205.89 TB** in decimal units.

At a sustained 320 GB/s, the writes alone in the dense calculation
below exceed **6,773 device-years**. Even one write per 4,096 steps
costs over **1.65 years**. The argument allows changes of group
between steps. These numbers concern explicit residues in the
specified algorithms. The probability model enters only in choosing
the number of positions.

[Integer bounds and reduced experiment](grid_parallel_pelldiskmiddenserecttraffic.py) ·
[Previous width estimate](grid_parallel_pelldiskmiddenserectangle.md#size-of-the-formal-modulus) ·
[T4 memory bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

## Count each displacement once

Write \(n_{ij}=1+D16^i81^j,\ D=2^{166096406}3^{104795165}\).
For a selection S let M be the product of its labels and L their
least common multiple. Put \(d=8191\) and take the displacements
\[
 0\le u\le d,\quad -d\le v\le d,\quad v>0\ \text{if }u=0 .
\]
Let \(\Delta(S)\) include each such displacement occurring between two
selected positions exactly once. Then
\[
 \frac{M}{L}\ \mid\
 \prod_{(u,v)\in\Delta(S)}
  \left|16^u81^{\max(v,0)}-81^{\max(-v,0)}\right|.
\]

For each prime power \(p^e\) dividing L take the lexicographically
first selected address divisible by that power. Draw one displacement
from that address to each of the other occurrences. All these
displacements are different at this level. Each indicated difference
is divisible by \(p^e\), by subtracting the label congruences and
cancelling factors of two and three. Thus each contributes at least
one copy of p at level e. Even if a displacement recurs at multiple
levels, it has at least as many copies of p as levels using it.
There are exactly \(v_p(M)-v_p(L)\) required copies over all levels.
This proves divisibility for every p.

Put \(\alpha=\log_2 3\). An upper bound on the log of each factor is
\[
 H(u,v)=4\max(u+\alpha\max(v,0),\alpha\max(-v,0)).
\]
The whole square therefore has log loss at most
\[
 4(1+\alpha)(d+1)\frac{d(d+1)}2+
 4\sum_{y=1}^d
 \left[\alpha y k_y+\frac{d(d+1)-k_y(k_y+1)}2\right],
 \qquad k_y=\min(d,\lfloor\alpha y\rfloor).
\]
Use \(1.584962500721156182\) as an upper bound on \(\alpha\) throughout
this increasing sum of maxima. Rounding up the sum gives
**4,815,237,408,603 bits**, an 11.27-fold reduction in the previous
allowance of 54,301,841,379,324 bits.

For a selection of size K a second bound is
\(4(1+\alpha)d\lfloor K^2/4\rfloor\). Indeed H is twice the sum of
the absolute coordinate differences for \(i,\alpha j,i+\alpha j\).
The sum of absolute differences over all unordered pairs on a line
of span R is at most \(R\lfloor K^2/4\rfloor\), by integrating
the number of pairs separated by each cut. The three spans total at
most \(2(1+\alpha)d\). Counting every pair covers all distinct shifts.

## Which calculations pay this cost?

The specific shared power in the [base-five calculation](grid_parallel_pelldiskmiddenserectangle.md#separating-two-order-coordinates)
is \(5^{D/6}\). Consider an explicit multiplication chain from 5 or
supplied powers with exponents of absolute value at most \(2^{32}\).
Give inversions for free. Exponents are tracked as integers, and the
target exponent is exactly \(D/6\) or a nonzero multiple. The largest
absolute exponent can at most double per multiplication. Since
\(\log_2(D/6)>332192810\), each component needs at least 332,192,779
multiplications. This also applies to the individual base-five exponents.

There is a similar limit for more general polynomial filters. For each
label n require, in each residue characteristic p dividing it, a set
of at most \(2^{64}\) nonzero univariate polynomials whose combined
zero sets contain every primitive \((n-1)\)-st root in the algebraic
closure of the field. The test \(X^{(n-1)/3}-X^{(n-1)/6}+1=0\)
is an example. Permit free input polynomials up to degree \(2^{32}\),
linear combinations and constants. At depth t in binary products the
sum of output degrees is at most \(2^{96+t}\). As p exceeds three,
the required roots are distinct and number
\[
 \varphi(n-1)=(n-1)/3\ge D/3>2^{332192811}.
\]
This gives depth at least 332,192,716. A test designed for the
numerical value five alone can bypass the formal coverage assumption.

Use the conservative common depth \(T=332192715\) for both calculations.
The model uses full precision at every step. For any component
\(p^e\parallel L\), consider a label containing that whole power.
Its chain is carried by modular products whose moduli are divisible
by \(p^e\), allowing arbitrary regrouping, projection and merging
of the components. Suppose at least \(\lfloor T/r\rfloor\) such
products each write a full result to memory for that component.
A write modulo m costs at least \(\log_2 m\) bits, which pays
\(e\log_2 p\) for every such component it carries simultaneously.
Adding over components gives the lower bound
\[
       \text{bits written}\ \ge\ \lfloor T/r\rfloor\log_2 L.
\]
Reads, arithmetic and regrouping are free in this accounting. The
model allows omission of most writes at large r. A compressed state,
a precision-changing computation, or a direct terminal statistic
would need different accounting.

## Numbers and checks

Interval arithmetic gives \(\log_2 D>332192812\). Subtracting the
displacement allowance from K times this lower bound gives
1,647,160,017,291,489 bits for the modeled selection and
1,987,623,101,539,041 bits for every survivor. A year uses 365.25
days. The following bounds are rounded down.

| Steps per write | 4,972,941 labels, years | 5,997,837 labels, years |
|---:|---:|---:|
| 1 | 6,773.01 | 8,172.97 |
| 64 | 105.82 | 127.70 |
| 1,024 | 6.61 | 7.98 |
| 4,096 | 1.65 | 1.99 |

With a write after every step, even 770 labels require more than
one year by the pair bound. A larger selection contains such a subset.
This gives a ceiling of 769 labels in this model. The independent
per-label rate \(1.39383744\cdot10^{-7}\) gives a modeled chance
below 0.01072% for that many labels.

The replay checked the displacement formula by direct summation
at every side from 2 through 40. It verified divisibility of the
actual product of distinct differences by M/L on all 511 nonempty
subsets of a 3 by 3 panel and 99 masks on three larger panels.
355 of the 610 masks had repeated divisors. Computing the common
power modulo L and finishing at each label agreed with separate
powers and FLINT on all **5,753 decisions**, including 735 prime
occurrences.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserecttraffic.py
~~~
