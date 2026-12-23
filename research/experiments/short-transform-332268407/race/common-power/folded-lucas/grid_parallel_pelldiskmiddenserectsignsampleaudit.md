# What changes if paired labels share the same arithmetic?

A second construction of the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md) and a count
of its [saved bits](grid_parallel_pelldiskmiddenserectsignsample.bits) give the same **3,566,711**
open labels. Both signs remain at 732,183 cells. Under the per-label
rates below, even after adding dependencies through the row and column
primes, the first modeled 50% crossing is **2,977,921 tests**.
The [interval replay](grid_parallel_pelldiskmiddenserectsignsampleaudit.py) uses no imports from the
original grid program.

This gives **10.60 seconds per full test** in 365.25 days. The direct
method still needs at least 332,197,066 squarings. At the T4 benchmark
of 320 GB/s, writing one full residue at each step of each test takes
over **4,067 GPU-years** on the modeled prefix. This is a conditional
traffic floor for this implementation. It assumes every test runs the
full power, counts only writes, and grants free arithmetic and reads.
The runtime of an actual proof on this family is unmeasured.

## The model being checked

Order the labels by increasing \(v=sq\) and assign each sign the same
assumed chance
\[
    r(v)=C/\log(3v),\qquad C=e^\gamma\,44\log(2)/(2D),
    \qquad D=3^{14}.
\]
The grid conditions and the screen through \(2^{44}\) are fixed.
For any finite set of further trial primes \(p=6Dk+1\), give each
prime factor used in the addresses an independent uniform element of
\(\mathbf F_p^\times\) at each p. Form B multiplicatively, so each
factor gets reused across the grid. The common coefficient 3 may
also be fixed. Variable powers of three in s use a common random
assignment at each p. An individual B is uniform by a row prime.
There are \(2D\) roots for each sign by the order calculation, giving
\(a_p=1/(3k)\) as the individual strike probability. Two signs at
the same cell cannot both be struck by this p.

Write \(S=\prod_p(1-a_p)\) and require \(S\ge\max r(v)\). Give every
surviving label an independent final success probability \(r(v)/S\).
This models local dependence while preserving all the assigned rates.
The marginal calibration and the independent final choices remain
assumptions. The full grid has modeled probability **56.342317%**
at these rates and **48.471376%** at 80% of these rates, to within
0.000001 percentage point in either case.

## Why most tuples stay independent

Treat a row \(q=ab\) as an edge between the two row primes. For any
tuple of distinct signed labels whose edges form a forest, condition
on all the column factors and remove a leaf. Its incident edge gets
an independent uniform multiplier from that leaf. Continuing gives
joint independence. Two uses of one edge count as a cycle of length
two.

For an arbitrary fixed subset of n signed labels, the number of ordered
m-tuples with a cycle is at most
\[
      (2^m-1-m)\,2902\,n^{m-1}.
\]
Choose a set of at least two tuple positions forming a cycle. After
fixing all entries except its last one, the odd-degree endpoints of
the remaining path force the missing row. There are at most
\(2\cdot1451=2902\) signed choices in that row.

For any two different columns in one row the ratio of B values is
uniform on the dth powers, with d the gcd of the exponent differences.
It is independent of the first value by the uniform row multiplier.
Here \(d\le3\). Otherwise the larger ratio would be \((a/b)^d\) for
odd coprime positive integers \(a>b\). Since \(a^d<50000\), we have
\(a\le13\) and the ratio is at least \((13/11)^4>50000/35000\).
Hence the probability of a joint strike is at most \(3a_p^2\).
The bound also covers two signs at one cell and pairs in different
rows.

For \(2\le m\le16,\ L=\binom m2\), the joint survival chance at p
and its independent counterpart are both between \(1-ma_p\) and
\(1-ma_p+3L a_p^2\). With \(K=\lfloor(2^{44}-1)/(6D)\rfloor=613014\),
the sum over p of the relative error bounds is at most
\[
       \sum_{k>K} \frac{3L}{9k^2(1-m/(3K))}
          \le \frac{L}{3K-m}.
\]
Expanding the product bounds the absolute departure of the joint
success ratio from one by \(\exp(L/(3K-m))-1\). The independent
residual probabilities cancel.

As in the [single-sign calculation](grid_parallel_pelldiskmiddenserectsignyield.md#why-the-initial-median-is-stable-inside-the-model),
use the alternating bounds of orders 15 and 16 for the probability
of at least one success. Put \(r_*=2.36\cdot10^{-7}\), above all
assigned rates. With \(n=3566711\) an upper bound on every subset
size, the probability change for **any fixed subset** is at most
\[
  \frac{(nr_*)^{16}}{16!}+
  \sum_{m=2}^{16}\frac{(nr_*)^m}{m!}
   \frac{(2^m-1-m)\,2902}{n}
   \left(\exp\left(\frac{\binom m2}{3K-m}\right)-1\right)
  <2.1\cdot10^{-9}.
\]
The first term is the width of the independent alternating bounds.
Every term is increasing in n. The high precision applies only to
the sensitivity within this model.

## Independent threshold check

The replay builds the columns by stripping primes below 193, enumerates
the rows by the smaller prime, and reads each sign bit separately.
Exactly 2,977,920 open labels have \(v<15884389367\) and one has
equality. For \(z=\log(3v)\) and \(f(v)=-\log(1-C/z)\),
\[
       0<f''(v)=\frac{C}{v^2 z(z-C)}
           \left(1+\frac1z+\frac1{z-C}\right)<1.1\cdot10^{-8}/v^2.
\]
Group the smaller v values into bins of width two million. At each
exact bin mean, first-order terms cancel. The interval calculation
bounds the total Taylor remainder below \(7.04\cdot10^{-10}\).
Allowing also for the dependence error, success probability just
before the pivot is below 0.49999994 and after it above 0.50000004.
The smaller prefix maximizes independent success among subsets of
that size, so the uniform error rules out a better fixed choice
reaching one half with fewer tests under these assumptions.

Finally \(N-1>10^{100001290}\) by the endpoint calculation.
The [proof exponent](grid_parallel_pelldiskmiddenserectsignsample.md#a-single-product-check) is
\((N-1)/P\) with \(P<2^{28}\). The floor of the binary logarithm
of the decimal lower bound is 332,197,094. Charging this many bits
per write at each of at least \(332197094-28\) steps gives the
traffic estimate above.
