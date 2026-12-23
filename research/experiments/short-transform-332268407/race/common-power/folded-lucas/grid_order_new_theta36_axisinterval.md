# Exact prime parity from two endpoints of one progression

A single bit can count the primes modulo two on an entire interval
of a reduced odd progression. At fixed even stride B the algorithm
below uses \(O_B(X^{3/7}\log^2 X)\) arithmetic operations and
\(O_B(X^{3/7})\) table entries up to endpoint X. A simpler native
version uses \(O_B(\sqrt X\log X)\) operations. Both avoid a separate
primality test at every position.

On 4,194,304 labels near \(2^{27}\), stride 24, the native calculation
gave **exact prime parity in 217 µs**. A direct sieve took 6,792 µs
to count the primes. Adaptive search took 4,790 µs to find a prime
on that line. A direct walk found a prime in **1 µs**. The endpoint
saving applies to the parity query. At stride 20,662 near \(2^{39}\),
even the parity query lost to the sieve. The prize-size stride and
endpoint are far outside the useful range.

[Python and interval tests](grid_order_new_theta36_axisinterval.py) ·
[Native comparison](grid_order_new_theta36_axisinterval.cpp) ·
[Original positive series](grid_order_new_theta36_axispositive.md)

The [common-prefix search](grid_order_new_theta36_axisprefix.md)
uses unweighted intervals on a much larger stride. Its success bound
allows the extra marks in the uncorrected parity.

## One sum per endpoint

Take \(\gcd(a,B)=1\), B even, and the class \(n=a\bmod B\).
Write \(f(n)\) for the parity of positive pairs \(u<v\) with \(uv=n\).
The positive-series mark is f plus the bit for \(n=u^2,\ u=3\bmod4\).
The latter can be counted in a prefix by the possible roots modulo
\({\rm lcm}(4,B)\). Write \(F_a(X)\) for the sum of f in the prefix.
All sums of bits below are modulo two. XOR the values at the last label
and one less than the first label to read an entire interval.

For each \(1\le c<B\) coprime to B put \(v_c=a/c\bmod B\) in
\([1,B)\). A smaller coordinate \(u=c+Bj\le\sqrt X\) contributes
\[
     \left\lfloor\frac{X/u-v_c}{B}\right\rfloor
     -\left\lfloor\frac{u-v_c}{B}\right\rfloor .
\]
This follows by counting \(v\equiv v_c\bmod B\) in \((u,X/u]\).
The second term sums as an arithmetic progression. The first term
admits exact grouping by a generalization of the
[ordinary hyperbola calculation](grid_reciprocal_divisor.md#computing-the-long-sums).

Start at \(u=h\) and take a block \(h+Bk\), \(0\le k<l\), with
\(XBl^3\le h^3\). Choose a continued-fraction convergent \(t/w\)
of \(X/h^2\) with \(1\le w\le l\) and \(|t-wX/h^2|\le1/l\).
The last convergent with denominator at most l suffices. Put
\(b=\lfloor w(X/h-v_c)/B\rfloor\). Then
\[
 \Delta_k=\frac{w}{B}\left(\frac X{h+Bk}-v_c\right)-(b-tk)
 =\left\{\frac wB(X/h-v_c)\right\}
   +(t-wX/h^2)k+\frac{wXBk^2}{h^2(h+Bk)}
 \in(-1,3).
\]
Use the Euclidean floor sum of \((b-tk+2)/w\). For \(e=0,1,2\),
on the interval where \(\Delta_k<e\), subtract the floor difference
between \((b-tk+e)/w\) and \((b-tk+e-1)/w\). This is exact by
telescoping. To locate that interval write
\(m=wv_c+B(b+e),\ C=B(m-ht),\ D=B^2t\). The test is
\[
 (2Dk-C)^2<C^2+4D(hm-wX).
\]
The integer square root of the right side minus one supplies the
closed bounds when the right side is positive.

Use direct terms up to \(6U\) for \(U=\lfloor(XB)^{1/3}\rfloor+1\),
then \(l=\lfloor h/U\rfloor\) clipped at the last member of the class.
Each full block advances h by at least \(Bh/(2U)\). For fixed B
the total operation count is \(O_B(X^{1/3}\log^2 X)\), allowing
\(O(\log X)\) for the Euclidean algorithms and one operation for each
integer square root. The cost model leaves integer bit widths explicit.
Here 512 individual blocks with 319,912 terms at 64–67 bit endpoints
agreed with direct summation. The blocks took 5.519 ms versus 39.710 ms.

## Removing composite marks

Let \(G_a(X)\) count prime powers of any positive exponent in the prefix
modulo two. With \(\mu^2\) the squarefree indicator,
\[
 G_a(X)=\bigoplus_{\substack{d\le\sqrt X\\(d,B)=1}}
       \mu^2(d) F_{a/d^2}(\lfloor X/d^2\rfloor).
\]
Indeed a strict pair at n enters once per squarefree d dividing both
members. The number of such d is odd exactly when the pair is coprime.
For \(n>1\), the number of coprime strict pairs is
\(2^{\omega(n)-1}\), by distributing the full prime powers between
the two sides before identifying swaps. For \(n=1\) it is zero.
Removing the diagonal of the positive series at the start handles
all square labels. This argument also covers even exponents.

The native code sums these terms directly and flips the proper
powers in the interval by a sieve of primes through the square root.
It reuses one modular inverse per unit class. For fixed B the total
row count is at most \(O(\sqrt X\sum_{d\le\sqrt X}1/d)\).
A separate sieve uses the same prime table construction and inverse
classes to strike composites on the original progression and count
the surviving labels.

## A shorter split for fixed B

Set \(D_0=\lfloor X^{2/7}\rfloor\), \(H=\lfloor X^{3/7}\rfloor\).
For \(d\le D_0\) use the grouped endpoint sums just proved. Their cost
is
\[
 O_B\left(X^{1/3}\log^2 X\sum_{d\le D_0}d^{-2/3}\right)
 =O_B(X^{3/7}\log^2 X).
\]
For \(d>D_0\) switch to \(n=d^2m\). Now \(m\le X/(D_0+1)^2\le H\).
Tabulate f through H using the positive series with its diagonal
removed. Tabulate \(\mu^2\) through H by sieving multiples of squares.
For each unit residue r construct prefix XORs
\(Q_r(y)=\bigoplus_{d\le y,\ d\equiv r\bmod B}\mu^2(d)\).
For each marked \(m\equiv a/r^2\bmod B\) add
\[
 Q_r(\lfloor\sqrt{X/m}\rfloor)\oplus Q_r(D_0).
\]
A query beyond H uses the identity
\[
 Q_r(y)=\bigoplus_{\substack{k\le\sqrt y\\(k,B)=1}}\mu^2(k)
       \left\lfloor\frac{y+B-(r/k^2\bmod B)}{B}\right\rfloor
       \pmod2.
\]
This counts squarefree integers since the number of squarefree k with
\(k^2\mid d\) is odd exactly on squarefree d. All needed k are at most
\(X^{1/4}\). Extra query work is
\(O_B(\sum_{m\le X/H^2}(X/m)^{1/4})=O_B(X^{5/14})\).
The two small tables take \(O(H\log H)\) operations.

Finally the exact prime parity is
\[
 \bigoplus_{1\le k\le\log_2 X}\mu^2(k)
 \bigoplus_{\substack{r\bmod B\\r^k\equiv a\bmod B}}
 G_r(\lfloor X^{1/k}\rfloor).
\]
A prime power of exponent e appears once per squarefree divisor of e,
which cancels it unless \(e=1\). The k=1 term is the main calculation.
Use the simpler direct squarefree sum for all \(k\ge2\), costing
\(O_B(X^{1/4}\log^2 X)\) altogether. The implementation also iterates
up to the bit length of X, which can add only zero terms.

## Checks and scope

All methods matched on 540 intervals of nine strides with 28,430 prime
appearances and 34,653 raw marks. An independent prime sieve and the
original positive-series array supplied the expected counts. The native
and grouped formulas agreed in both modes on another 42 endpoints
between \(2^{23}\) and \(2^{34}\).

CPU medians in microseconds over five shuffled orders on one low-priority
thread. The first label is \(B\lfloor 2^b/B\rfloor+a\), with \(a=13\)
for stride 24 and 1 otherwise. Native timings include table generation.

| b | B | Labels | Primes | Raw parity | Exact parity | Direct sieve |
|---:|---:|---:|---:|---:|---:|---:|
| 27 | 24 | 262,144 | 41,966 | 35 | 182 | 449 |
| 27 | 24 | 4,194,304 | 661,940 | 39 | 217 | 6,792 |
| 31 | 210 | 1,048,576 | 212,959 | 98 | 524 | 1,610 |
| 31 | 3,254 | 65,536 | 6,043 | 189 | 1,215 | 324 |
| 39 | 20,662 | 65,536 | 4,864 | 2,978 | 21,179 | 3,632 |

The grouped Python implementation took 3.71, 3.90 and 12.19 ms on the
first three rows. For the second row the full interval was even. The
first half was odd. Bisection then retained the odd child at each cut.
Including the initial reads and FLINT check, 23 parity calls located
184,193,461 in 4,790 µs. Walking from the first label found 134,217,757
on the second test in 1 µs. Both search timings are seven-run medians.
These are small dense examples with many primes per interval.

The reduced prefix query works on unweighted, consecutive indices.
The [50-bit locator](grid_order_new_theta36_axisfive.md) uses a scattered
sample and different weights. Even for a single unweighted prefix with
\(X\ge2^{332192810}\) the split table alone uses at least
\(2^{142368347}\) bytes. The native direct loop also has a square-root
range. The stride in the [certified construction](grid_order_new_theta36_stride.md)
contains q with over 110 million bits. The fixed-stride estimates give
no practical time for the prize search.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisinterval.py
~~~
