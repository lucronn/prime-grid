# Short column tests for a surviving square

On a [strip](grid_reciprocal_strip_bounds.md) of \(T=5000\) columns, a single small residue class covers every required column for a fixed x and form. The two forms with coefficient \(+2\) and \(-2\) each need at most **625** columns. The coefficient 4 needs at most **2,500**. A lift at existing wheel primes and a set of reusable masks can then reduce the exact square checks.

In a reduced 5,000-column row, 2,908 eligible choices of x and coefficient consumed 4,889 exact square checks, with 4,811 actual matches. Divisor parity independently verified the final mark in every column. This is a calculation after obtaining eligible x values. Generating those values still dominates at prize scale. [Replay](grid_reciprocal_conic_columns.py)

## Choosing one form per odd residue

Use \(n=A+Rd\), \(1\le d\le T\), with A odd and \(R=2U\) for U odd and squarefree. Count solutions to \(x^2+c y^2=n\) with positive odd x as follows.

| \(n\bmod8\) | c | y | Additional condition |
|---:|---:|---|---|
| 1 or 5 | 4 | positive | Also include \(y=0\) exactly when \(x=3\bmod4\) |
| 3 | 2 | positive odd | |
| 7 | −2 | positive odd | \(x>2y\) |

The first row uses \(\chi_{-4}\), the second \(\chi_{-8}\), and the third \(\chi_8\). The [three representation counts](grid_reciprocal_strip_theta.md#a-parity-identity-including-squares) with positive y satisfy
\[
 2C_D(n)+[n\text{ square}]=\sum_{e\mid n}\chi_D(e).
\]
Every indicated character takes value 1 at n. Complementary divisors have equal signs, so the paired terms after halving contribute \(\lfloor\tau(n)/2\rfloor\bmod2\). On a square the additional term is \((\chi_{-4}(\sqrt n)-1)/2\). The axis rule adds \((1-\chi_{-4}(\sqrt n))/2\), canceling that term exactly.

Odd x has \(x^2=1\bmod8\). Hence for \(c=\pm2\) imposing odd y is equivalent to the indicated residue of n, and \(c=4\) always gives the first row. This proves that summing the restricted counts modulo two gives \(\lfloor\tau(n)/2\rfloor\bmod2\) on every odd input, including squares. The [binary locator](grid_reciprocal_binary.md) can use the same readings and the [same square-tail allowances](grid_reciprocal_strip_theta.md#what-the-read-would-give).

## Offsets and lifts

For \(c>0\) keep \(A+Rd\ge x^2+c\), except that c equal to 4 and \(x=3\bmod4\) allow \(A+Rd\ge x^2\). For \(c=-2\) keep
\[
             x^2/2<A+Rd\le x^2-2 .
\]
Intersect with \(1\le d\le T\). This handles the negative cone before taking any roots.

Put \(D=(A-x^2)/2\) and \(b=c/2\). The square equation is \(D+Ud=b y^2\). For c equal to 4 impose \(d=-D/U\bmod2\). For \(c=\pm2\) an odd square is 1 modulo eight, giving \(d=(b-D)/U\bmod8\). Let h be 2 or 8 accordingly. Starting at the first allowed \(d_0\) in the interval, write
\[
 d=d_0+h j,\qquad V=(D+Ud_0)/b,\qquad E=hU/b.
\]
The required square is \(V+Ej\), with \(j=0,1,\ldots\) up to the end of the interval.

At each odd \(p\mid R\) where the initial x filter sees \(x^2=A\bmod p\), the equation forces \(p\mid y\). Consequently \(p^2\mid V+Ej\). Collect the zero residues in \(g=\gcd(U,D)\). Since U is squarefree and \(E/U\) is a signed power of two, \(\gcd(E/g,g)=1\). For \(g>1\) impose the single class
\[
                 j=-(V/g)(E/g)^{-1}\pmod g .
\]
At \(g\ge625\) this leaves at most one j for \(c=\pm2\). At \(g\ge2500\) the same holds for all c. The toy uses a gcd. A generator that already knows the local residues can retain these zero tags and lift one prime at a time. As soon as a class leaves at most one candidate, the remaining tests can check it directly.

For c equal to 4, \(E=U\) is odd. Keep the bits j with \(j+V/U\) in the set of \(U^{-1} y^2\bmod8192\). A repeated bitset allows one shift and intersection. For \(c=\pm2\) every surviving value is already an odd square modulo eight and hence a square modulo any power of two.

## One table per additional odd prime

Take \(\ell\nmid R\) beyond the wheel. Set \(s=V E^{-1}\bmod\ell\). Then \(V+Ej=E(s+j)\bmod\ell\). The bit for j passes exactly when
\[
       s+j=0\bmod\ell\quad\text{or}\quad
       \left(\frac{s+j}{\ell}\right)=\left(\frac E\ell\right).
\]
Store one bitset of square residues including zero, shared across rows, x values and all three forms. The sign and inverse of E are fixed per form and prime. Read a slice beginning at s. For negative sign complement the bits and restore zero. Keeping just indices \(0,\ldots,\lfloor\ell/2\rfloor\) halves the allocation. The other half is a reversed slice with the sign changed when \(\ell=3\bmod4\). Split a read at the midpoint and wraparound as needed.

A packed 625-bit interval uses at most 79 source bytes when contiguous. The replay built a half-table at the first prime above the saved wheel cutoff \(153437741\), namely \(153437743\). It took 9,589,859 bytes and passed 80,000 checks against Euler's criterion at edges, midpoint and wraparound. The first twelve such tables would occupy 115,078,370 bytes excluding overhead. The replay built just the first full-size table. The timing comparison below uses twelve small tables from 5009 through 5101.

## Single-thread checks

For \(R=210\cdot29\cdot31,\ A=7193\), the replay took every positive odd x within the applicable bound that passed the square tests at \(3,5,7,29,31\). The final x and form count was 2,908. An additional six constructed cases used \(R=5003\prod_{p\le5000}p\), a 7,099-bit stride. These cases include one planted match per form and use \(g=1\) throughout.

| Remaining columns | Entire reduced row | Six large cases |
|---|---:|---:|
| Compressed residue classes | 1,835,343 | 3,860 |
| After zero lifts | 916,910 | 3,860 |
| After the deeper power of two | 332,438 | 1,504 |
| After four odd masks | 24,897 | 95 |
| After eight odd masks | 6,084 | 5 |
| After twelve odd masks | 4,889 | 3 |
| Exact matches | 4,811 | 3 |

| Measured CPU milliseconds | Entire reduced row | Six large cases |
|---|---:|---:|
| Masks, then integer roots | 86.78 | 1.75 |
| Python integer roots on each compressed class | 215.84 | 254.88 |
| FLINT square checks on each compressed class | 289.26 | 6.50 |

These measurements cover the column stage on one run, excluding x generation and reusable table setup. Python and FLINT implementations have different per-call overhead. The six constructed cases are a correctness check and a timing sample. A separate axis exercise included 40 and omitted 39 square roots according to the sign of \(\chi_{-4}\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_conic_columns.py
~~~
