# What binary and ternary carries predict on the balanced grid

The ternary carry count ranked small labels for survival through a
trial-division interval, with **1.173×** and **1.192×** the average
survival rate in two disjoint samples. The corresponding prime advantage
failed to replicate. On the [prize-size holdout](grid_parallel_sqholdout.md),
granting the ranking the observed survival rate of every carry class
increased survival in the preferred quarter by at most **1.000106×**.
The true prime count of this grid remains unknown.

[Bounded replay](grid_parallel_sqcarry.py) · [Earlier exponent projections](grid_parallel_sqbalance.md)

## Computing both carry counts

Write \(x=2v+1,\ y=2r+1,\ N=1+4^x9^y\).
The [primitive screen](grid_parallel_sqprimitive.md) gives
\(\gcd(x,y)=1,\ x+y=0\bmod4\).
Kummer's theorem counts the carries on adding 2 to the upper
argument minus 2. Lifting the exponent gives
\[
 v_2\binom{9^y}{2}=2,\qquad
 v_3\binom{4^x}{2}=1+g,\qquad g=v_3(x).
\]
So both counts are available from the small coordinates alone.
Computing the g histogram on the [6,796,368-label snapshot](grid_parallel_sqrotate.md)
took 0.147 CPU seconds after reading the mask, including an independent
calculation of v using the [rational slope](grid_parallel_sqaudit.md).
The counts for \(g=0,\ldots,16\) were

~~~text
5102655 537981 774434 249677 88044 29075 9695 3174 1091
367 118 37 13 4 2 0 1
~~~

## How much of the low digits matters?

In the complete-period model below, the **joint** distribution of hits
by any finite trial prime set, conditional on
\[
         4^x\bmod 3^{t+1},\qquad 9^y\bmod 2^{c+4},
\]
depends only on \(\min(g,t)\). This includes any earlier screens
using the same divisibility data. The model takes uniform residue
pairs x,y modulo a common multiple L of \(4,3^t,2^{c+1}\) and all
needed multiplicative orders. Require x,y odd, \(x+y=0\bmod4\),
and \(\gcd(x,y,L)=1\). The actual finite strip samples just one
rounded line of exponent pairs. Its frequencies require measurement.

Indeed the two digit strings specify \(v\bmod3^t\) and \(r\bmod2^c\)
exactly by the orders of 16 and 81 in the respective rings. Equivalently
they specify \(x\bmod3^t,\ y\bmod2^{c+1}\). Between cells of the same
truncated g, choose a single unit u modulo L taking x to the other
x residue and y to the other y residue. This is possible by CRT since the
two moduli are coprime, the x valuations agree up to t, and both y values
are odd. The bijection \((x,y)\mapsto(ux,uy)\) preserves every hit
\(4^x9^y=-1\bmod p\) in both directions since u is odd and invertible.
Thus the entire vector of hit indicators has identical multiplicities.

Direct enumeration at \(v,r\bmod720\) used \(t=2,c=3\) and the six
primes \(13,37,61,73,181,577\). The 221,184 primitive admissible pairs
gave nine distinct hit masks. All 72 cells agreed with the distribution
for their truncated g and with the single-prime formula below. Direct
integer binomials checked both carry counts at 720 indices.

## A score computed before reading the outcomes

Put \(z=(x+y)/4\). A hit at trial prime \(p=1\bmod12\) means
\[
       (81/16)^r 256^z=-4/9\bmod p .
\]
Take D to be the least common multiple of the orders of \(81/16,256\).
A hit is possible precisely when the D-th power of the target is one.
For a compatible prime set
\[
 a=v_3(\operatorname{ord}_p16),\quad b=v_3(\operatorname{ord}_p81),
 \quad e=v_3(D)=\max(a,b),\quad
 J=\frac{D}{3^e}\prod_{\substack{q\mid D,\ q>3\\q\ \mathrm{prime}}}
                   \frac{q+1}{q}.
\]
The conditional hit probability in a complete period is \(f(g)/J\),
where
\[
 f(g)=\begin{cases}
     3^{-b} & g=0,\ a\le b,\\
     1 & g>0,\ b=0,\ g\ge a,\\
     1/(2\cdot3^{b-1}) & g>0,\ b>0,\ g=a-b,\\
     0 & \text{otherwise}.
 \end{cases}
\]

To see this, the unrestricted density is \(1/D\) from the image of
the map in r,z. At two the uniform density is preserved on conditioning
on the odd y residue by the unit bijection. At each odd \(q\mid D\)
the equation is homogeneous in x,y since minus one projects to the
identity. At least one coefficient is a unit. Among its solutions a
fraction \(1-1/q\) are primitive at q, versus \(1-1/q^2\) among
all inputs. This gives the factor \(q/(q+1)\) for \(q>3\).
At three fix x. Its contribution has order \(3^{\max(a-g,0)}\).
For \(g=0\), y is unrestricted, generating a uniform element in a
subgroup of order \(3^b\). For \(g>0\), y is a unit, generating
a uniform element of exact order \(3^b\). This gives the stated cases.

The ranking sums \(\log(1-f(g)/J)\) over the trial primes, skipping
incompatible primes. This step assumes independence between primes
and ignores dependencies with prior exclusions. An explicit enumeration
of all common residues grows quickly. The LCM of the compatible D values
has **4,920 bits** for \(100<p\le100,000\), and **97,848 bits** for
\(32,000,000<p\le33,000,000\). The latter forecast, including its LCM,
took 0.281 CPU seconds for 14,443 primes, 9,798 compatible.

## Independent controls

For each small odd height, keep the primitive labels passing trial
division through 100. Use the predicted survival through 100,000 to
select the highest quarter rounded down, averaging uniformly across
ties. Compute actual divisibility by a primorial gcd, and check prime
outcomes using FLINT and the [base-five certificate](grid_parallel_sqgenerate.md).
Reapply the ranking after removing the modeled divisors. All 179 primes
in these two samples survived the exact screening.

| Odd heights | Event | Pool | Selected | Hits averaged over ties | Uniform mean | Ratio |
|---|---|---:|---:|---:|---:|---:|
| 41–301 | Survives through 100,000 | 6,321 | 1,528 | 818.52 | 697.74 | 1.173 |
| 303–411 | Survives through 100,000 | 5,582 | 1,372 | 746.31 | 626.23 | 1.192 |
| 41–301 | Prime | 6,321 | 1,528 | 39.52 | 32.03 | 1.234 |
| 303–411 | Prime | 5,582 | 1,372 | 9.34 | 11.06 | 0.845 |
| 41–301 | Prime after screening | 2,884 | 667 | 32.06 | 30.12 | 1.065 |
| 303–411 | Prime after screening | 2,548 | 616 | 7.12 | 10.84 | 0.657 |

For a row of n items with h marks and inclusion weights \(w_i\), the
reference variance from permuting the marks uniformly is
\(h(n-h)\sum_i(w_i-\bar w)^2/(n(n-1))\). Sum these variances over
heights. The first prime result was 2.20 reference standard deviations
above the mean. In the disjoint replication it was 0.84 below.

On the [7,146,174 earlier survivors](grid_parallel_sqgaps.md), the
forecast through 33 million preferred all \(g\ge5\) plus a uniform
32.446% of \(g=0\). Of 1,786,543 choices, 1,783,309.07 survived in
tie average versus 1,783,277.25 expected, or **1.00001784×**.
Even sorting by each class's actual survival rate through 70 million
gave 1,708,904.34 versus 1,708,723.52 expected. This retrospective
upper bound applies to the measured survival outcome at this budget
using only g and uniform ties. It places no bound on true prime lift.

One replay used 4.13 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqcarry.py
~~~
