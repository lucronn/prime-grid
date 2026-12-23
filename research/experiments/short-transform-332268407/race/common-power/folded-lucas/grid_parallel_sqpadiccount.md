# Evaluating the signed prime bit by paired floor sums

For the [6,796,368-label snapshot](grid_parallel_sqrotate.md) a common
calculation evaluated the final \(76U\) terms of an exact sum at
**every position**. All were zero. This covers over \(10^{25000002}\)
terms per label in 0.15–0.20 CPU seconds altogether. They constitute
less than \(2^{-83048195}\) of each summation range.

On a 41-bit prime the complete paired calculation was **32–34 times
faster** than taking two ordinary divisor summatory values. Direct
base-five powering was more than 3,600 times faster again. The paired
method still starts with more than \(2^{110730937}\) indices at target
size. No new candidate was proven prime or composite by the zero interval.

[Single-thread replay](grid_parallel_sqpadiccount.py) ·
[Signed sum](grid_parallel_sqfactorial.md) ·
[Earlier summatory engine](grid_reciprocal_divisor.md)

## A finite difference using the smooth part of the label

Write \(U=2^v3^r,\ I=6U^2,\ N=1+I^2,\ C=I/12=U^2/2\).
Here \(v,r\ge1\), so C is an even integer. In the balanced family every
prime divisor of N equals one modulo twelve, and N lies strictly between
two squares. The [signed partition count](grid_parallel_sqfactorial.md)
modulo 7,983,360 equals one at a prime and zero at a composite.
We can get that exact residue by testing whether the following
nonnegative integer is zero.
\[
 L=\sum_{j=1}^{C-1}
 \left(\left\lfloor\frac{C^2+j^2}{12j+1}\right\rfloor
       -\left\lfloor\frac{C^2+j^2-1}{12j+1}\right\rfloor\right).
\]
Indeed the summand counts the appearance of an integer between adjacent
numerators. For \(d=12j+1\), \(144(C^2+j^2)=N\bmod d\).
The range includes every possible nontrivial smaller divisor once.
Keeping the whole nonnegative difference handles repeated powers
directly. For any ordinary or position-weighted sum of prime bits,
use the weight times \([L=0]\) per label.

The numerator \(C^2+j^2\) has the same parity as j, and d is odd.
Thus the same test results from subtracting \(jd\), dividing by two,
then differencing one step in the new numerator. Use
\[
 H_t(j)=\frac{C^2-j-11j^2-2t}{2d}
       =\frac{N/d-1-132j}{288}-\frac{t}{d},
 \qquad t=0,1.
\]
The summand is \(\lfloor H_0(j)\rfloor-\lfloor H_1(j)\rfloor\).
For affine corrections to \(N/(Qd)\), the denominator 288 is optimal
under the condition that \(dH_0(j)\) is integral for every j and
\(\gcd(Q,N)=1\). If \(H_0(j)=N/(Qd)+a+bj\) and \(z_j=dH_0(j)\),
take the second difference at \(j=0,1,2\) to get
\[
 Q(325z_0-50z_1+13z_2)=288N.
\]
Hence \(Q\mid288\).

## Computing the end of the range simultaneously

Use the original floors, put \(j=C-t\), and write \(A=C/6=U^2/12\).
The first argument becomes
\[
 A+\frac{t^2-A}{72A+1-12t}.
\]
A nonzero term requires the fraction to be an integer h. For
\(1\le t\le76U\) the fraction is above minus one and below 964 by
\(U\ge 2^{83048203}\). A necessary equality is
\[
             (t+6h)^2=(72h+1)A+h(36h+1).
\]
At \(h=0\), \(A=3(U/6)^2\) is nonsquare. For \(1\le h\le963\),
put \(b=h(36h+1)\). On all frozen positions \(v\ge18,\ r\ge9\),
so \(2^{34}3^{17}\mid A\). Both low valuations of b must be even.
After removing its power of two its odd part must be one modulo eight.
After removing its power of three the remainder must be one modulo
three. These requirements use fewer digits than the available
precision because \(0<b<\min(2^{31},3^{16})\). They leave **64** h values.

At each additional prime p, tabulate one 64-bit mask per \(A\bmod p\)
using all square residues including zero. For
\(p=5,7,11,13,17,19,31,37,41,61,73,181,241\),
\(p-1\mid720\), so \(A=4^v9^r/12\bmod p\) depends only on
\(v,r\bmod360\). Intersecting these masks leaves 2,908 of 129,600 cells.
Reading the cells at the frozen positions leaves 115,188 possible
position-layer pairs. Further primes through 139 outside the first set
eliminated all of them.

| Primes used | 13 | 15 | 20 | 25 | 30 | 34 |
|---|---:|---:|---:|---:|---:|---:|
| Remaining pairs | 115,188 | 35,165 | 2,341 | 85 | 5 | 0 |

An independent pass enumerated square residues modulo \(2^{15}\) and
\(3^9\), intersected the first thirteen tables in reverse order,
used the alternative rounded slope \(116282759/397573379\), and checked
the surviving pairs via Euler's criterion. It reproduced all 64 layers,
2,908 cells, 115,188 pairs and the final zero.

## Paired block evaluation

Take \(B=\lceil(N/2)^{1/3}\rceil\). Use direct differences for
\(d<6B\). Thereafter take blocks of length
\(\ell=\min(\lfloor d/B\rfloor,C-j)\), processing a singleton directly.
Then \(N\ell^3\le2d^3\). Choose a continued-fraction convergent u/w with
\[
 \alpha=\frac{N+11d^2}{24d^2},\quad
 1\le w\le\ell,\qquad |u-w\alpha|\le1/\ell .
\]
Such a convergent exists by the next-denominator error bound.
Since \(\alpha>1/2\), the first qualifying convergent at \(\ell\ge2\)
has \(2u\ge w\). Write \(b=\lfloor wH_0(j)\rfloor\). For
\(0\le k<\ell\) the exact remainder above the common linear part is
\[
 \delta_t=wH_t(j+k)-b+uk
 =\{wH_0(j)\}+(u-w\alpha)k+
 \frac{wNk^2}{2d^2(d+12k)}-\frac{wt}{d+12k}.
\]
Both remainders lie strictly between minus one and three, since
\(\ell^2<d\) and the curvature term is at most one. The common upper
floor cancels between the two evaluations. For each layer \(e=0,1,2\)
take the count for \(\delta_1<e\) minus that for \(\delta_0<e\),
restricting to \(uk=b+e\bmod w\). This congruence is precisely
where dropping the numerator of the linear floor by one changes it.

The replay evaluates each strict quadratic inequality as an integer
interval, then counts one arithmetic progression inside it. A block
takes one continued fraction, one inverse and at most six integer
square roots. The previous ordinary summatory calculation took two
continued fractions and up to fourteen Euclidean floor sums for the
same number of consecutive denominator slots. Here each step advances
the denominator by twelve. The doubled allowed cube of the block
length gives an asymptotic reduction in block count of
\(12\cdot2^{1/3}=15.119\) away from the initial and clipped blocks.
The overall arithmetic cost remains \(O(N^{1/3}\log^2 N)\).

## Checks and timings

Ten complete balanced labels including three primes agreed with the
ordinary divisor count and FLINT. The two smallest also agreed with
direct evaluation of the original signed summand. All 324 additional
blocks agreed with individual floor differences.

In two runs the following 32 sampled ranges per size used 512 blocks
of the previous method. Each measurement is a median of four rotated
trials in CPU milliseconds.

| Label bits | Denominator slots | Paired | Previous | Ratio |
|---:|---:|---:|---:|---:|
| 76 | 1,850,292 | 0.160–0.211 | 8.48–9.46 | 44.9–53.2 |
| 140 | 2,893,580,664 | 0.240–0.285 | 15.99–16.83 | 59.2–66.8 |

On the complete prime \(1,253,826,625,537\) the previous calculation
took 254–272 ms, the paired calculation 7.47–8.40 ms, and the direct
[fixed-witness test](grid_parallel_sqgenerate.md) 0.00206–0.00208 ms.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqpadiccount.py
~~~
