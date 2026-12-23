# A 108-bit multiplier excludes every prime through 2,168,455,168

One coefficient gives **8,388,608 distinct quartics** with 100,000,001
to 100,331,881 digits. All are automatically clear of factors below
2,168,455,169. Extending the screen through \(2^{32}\) leaves
**8,040,537** candidates. On one low-priority CPU thread the
coefficient search took 0.159 seconds and the extension took 0.207
seconds. Computing a prime certificate still requires large powers.
[Replay](grid_heritage_density.py) · [Full extension through \(2^{40}\)](grid_heritage_window.md)

## The construction

Use every integer \(41974809\le t<50363417\) and set
\[
\begin{aligned}
 P&=2^{19}-1=524287,\qquad D=2^{21},\\
 K&=4082811275488403473138415,\\
 W&=2^7PK=273992304024574539740328983693440,\\
 X&=Wt^2,\qquad F=X^{D/4},\qquad n=1+F^4=1+X^D.
\end{aligned}
\]
Every X has 159 bits and increases strictly. At the two endpoints,
\(D\log_{10}X\) is 100,000,000.002802859 and 100,331,880.391514378
to the displayed precision. Adding one changes these logarithms
by less than \(2^{-100}\).

The [older Mersenne family](grid_heritage_supply.md) uses a very
large known P. Here a small Mersenne prime occurs to high multiplicity
in \(n-1\). The construction combines a [high power](grid_gfn_alignment.md)
with the [binary sign system](grid_full_family.md).

Every prime divisor q is odd. The order of X modulo q must be \(2D\),
so \(q=1+2Dj\). Suppose \(q\nmid W\). Among all residues t the number
of roots of \(1+(Wt^2)^D\) modulo q is exactly
\[
 \begin{cases}
  2D & \text{if }\left(\frac Wq\right)=(-1)^j,\\
  0 & \text{otherwise}.
 \end{cases}
\]
Indeed \(t^{2D}=-W^{-D}\) requires the right side raised to j to
be one. This is also sufficient by cyclicity. Primes dividing W
never divide a label.

For the first 41 eligible primes require the opposite sign.
Since \(q=1\bmod8\), the factor \(2^7\) has positive sign.
Represent a negative Legendre symbol by one bit, and require
\[
 \sum_p [p\mid K]\,[ (p/q)=-1]
   = [j\ \mathrm{even}] + [(P/q)=-1]\pmod2 .
\]
Here \((p/q)\) denotes a Legendre symbol. The first 59 primes
starting at five give rank 41 and 18 free binary choices. Enumerating
all 262,144 choices and minimizing K yields the product of
5, 17, 19, 31, 59, 107, 149, 151, 167, 223, 239, 251 and 257.
The replay verifies every sign independently by modular powers.
The first possible q is the 42nd eligible prime.

## Extension and comparison

Through \(2^{32}\) there are 96 primes of the required form.
Only 30 have the active sign. For each, take 22 successive modular
square roots of \(-W^{-D}\) to obtain one solution r. At each step
both possible roots admit all remaining extractions, since \(-1\)
is a \(2^{21}\)-st power there. For a nonsquare b, \(b^j\) has
order \(2D\). The orbit \(r(b^j)^i\) enumerates all roots. Split
\(i=u+2048v\) so the products of two lists of 2,048 residues supply
all 4,194,304 values. Each product fits in 64 unsigned bits.

The first q struck 16,030 labels. All 30 together gave **355,150
incidences** and **348,071 distinct rejections**. A second computation
tested every 1,024th multiplier directly against all 96 primes via
21 squarings. The two masks agreed on all 8,192 checks.

Over a complete period the new screen from \(2^{27}\) to \(2^{32}\)
retains \(\prod_{\text{active }q}(1-2D/q)=0.9584085051\).
The older family has four excluded classes at each prime
\(1\bmod8\) in the same interval. Grouping those primes into bins
of 32,768 consecutive positions of \(8j+1\) and taking both
endpoint products bounds its retention between 0.8437259 and
0.8438075. The ratio is **1.13581 to 1.13593** in favor of the new
family. This measures how many labels reach the next test.

Beyond the fitted range, the 9,732 active primes between \(2^{32}\)
and \(2^{40}\) give retention **0.80209647** over a complete period.
Compare against a uniform integer with retention
\(\prod_{2^{32}<q\le2^{40}}(1-1/q)\) over all primes. The ratio is
between **1.00252 and 1.00272** by the [explicit Mertens product
bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening).
The larger gain is concentrated among the small primes. Extending
the product calculation to \(2^{40}\) uses the root counts only.

## A baseline certificate

Put \(B=W^{D/2}\) and supply \(z\bmod n\). Compute \(y=z^{W^{D/2-1}}\)
and require
\[
 y^W=1\bmod n,\qquad
 \gcd\left(n,\prod_{p\mid W,\ p\ \mathrm{prime}}(y^{W/p}-1)\right)=1.
\]
Then z has order B at every prime divisor. A proper split would be
\((1+aB)(1+bB)\) for positive a,b. Since \(n-1=B^2t^{2D}\),
\(B\mid a+b\) and
\[
 t^{2D}=ab+(a+b)/B\ \ge\ a+b\ \ge B .
\]
But \(W>t^4\) throughout, a contradiction.

At a prime take \(z=g^{(n-1)/B}\). For a uniform unit g, success
requires every prime dividing W to occur to full order in z, giving
probability \(\prod_{p\mid W}(1-1/p)=0.3242563062\). The production
exponent has between 219,202,628 and 220,305,111 bits, and the large
verification exponent has 112,990,075 bits before the short powers.
The replay checks sizes and small residues at prize scale. Primality
of the surviving large labels remains open.

## Reduced control

Set \(D=8,\ P=31,\ 4096\le t<8192\). Choose the power of two in W
to make W exactly 57 bits. The three choices below use the empty
screen, the sign equation at 17, and all ten eligible primes through
433. The replay screens each of the 4,096 labels per family, runs
FLINT probable primality on the survivors through 65,536 and obtains
an order certificate for every positive result. Squaring every
certificate made verification fail.

| K | Clear through 433 | Clear through 65,536 | Certified primes | Primes per final survivor |
|---:|---:|---:|---:|---:|
| 1 | 138 | 77 | 4 | 5.195% |
| 5 | 3,007 | 1,752 | 92 | 5.251% |
| 7,315 | 4,096 | 2,109 | 103 | 4.884% |

Compared with the one-equation control, all ten equations raised
the raw prime count from 92 to 103. The number of survivors needing a
test rose from 1,752 to 2,109. This gives no measured reduction in
tests per prime. The complete replay took 2.01 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_density.py
~~~
