# Recovering a prime bit from both ends of a repeating walk

A reflection reduces the [stopping probability](proth_cm58wrapthird_exact.md)
to overlap counts computed by Euclidean division. One set of
counts supplies both ordinary and 3-adic digits of a rational
number. Its denominator decides primality. The same data give
a shorter rejection test using a few counts around the middle.

Across 1,024 reduced quadratic inputs, **three overlap counts
rejected 1,009 of 1,011 composites and retained all 13 primes**.
The calculation of the central residue already took about as
long as Proth. The two batches together took about 26 times
the Proth time with Python floor sums and FLINT powers. Using
only the starting counts has an exponential cost bound below.
[Replay](proth_cm58wrapenergy.py)

## An exact autocorrelation

Let \(n=1+k2^m\equiv17\bmod24\) with \(m\ge3\) and odd
\(0<k<2^m\). Put \(T=\lfloor n/3\rfloor,\ h=(n-1)/4\).
Identify opposite nonzero residues modulo \(n\), representing
each pair by its member below \(n/2\). Let \(I=\{1,\ldots,T\}\)
and \(S\) be multiplication by three on these pairs. Define
\[
 U_j=|I\cap S^{-j}I|,\qquad
 C_x=\sum_{j\ge0}\frac{2[S^j(\pm x)\in I]}{3^{j+1}},\qquad
 E=\sum_{x=1}^{n-1} C_x^2 .
\]
Thus \(C_x\) is the probability of stopping in either outer
third. Each step continues with probability \(1/3\). Expanding
the square, collecting by the difference of the two times and
summing the geometric series gives
\[
 E=T+2\sum_{j\ge1}3^{-j}U_j .
\]
For \(a=3^j\bmod n\), the exact count is
\[
 U_j=\sum_{x=1}^T
  \left(\left\lfloor\frac{ax+T}{n}\right\rfloor-
        \left\lfloor\frac{ax-T-1}{n}\right\rfloor\right).
\]
The two floor sums use [Euclidean reduction](proth_cm58wrapmoveperiod.py).
Multiplication by \(a\) permutes pairs, giving \(U_{-j}=U_j\).

Write \(l\) for the first positive exponent with \(3^l=\pm1\bmod n\).
All pair cycles have lengths dividing \(l\). Consequently
\[
 E=T+\frac{2\sum_{j=1}^l 3^{l-j}U_j}{3^l-1},\qquad
 [n\text{ prime}]=[\nu_2(\operatorname{den}E)=m].
\]

For a prime, three is a nonsquare, \(l\mid 2h\),
\(\nu_2(l)=m-1\), and all cycles have length \(l\). Summed
over a period, \(U_j\) counts ordered pairs from the same cycle
in \(I\). Its parity is \(\sum_{\cal O}|{\cal O}\cap I|^2
\equiv T=1\bmod2\). Thus \(3^l-1\) has valuation \(m+1\)
and the numerator has valuation one.

For a composite, the [cofactor argument](proth_cm58wrapthird_exact.md)
bounds the two-part of the order by \(2^{m-1}\). If
\(\nu_2(l)\le m-2\), the conclusion follows from the factor two
in the numerator. Otherwise \(a=3^{l/2}\) has \(a^2=1\bmod n\),
since \(a^2=-1\) would give order \(2l\). Now \(g_\pm=\gcd(a\pm1,n)\)
are complementary because \(n\) is odd. The fixed pairs in \(I\)
of this involution are the multiples of \(n/g_+\) or \(n/g_-\).
Their count \(\lfloor g_+/3\rfloor+\lfloor g_-/3\rfloor\)
is odd, since exactly one factor is two modulo three. All
nonfixed contributions to \(U_{l/2}\) pair off. Thus
\(\sum_{j=1}^l U_j\equiv T+U_{l/2}=0\bmod2\) by reversal.
This removes an additional factor two from the denominator.

## One prefix supplies two approximations

In the 3-adic numbers the same fraction expands in reverse,
\(E=-T-2\sum_{j\ge1}3^j U_j\), by the symmetry of the lags.
For \(M_r=3^r\) define
\[
 H=T M_r+2\sum_{j=1}^r3^{r-j}U_j,\qquad
 R=-T-2\sum_{j=1}^r3^jU_j .
\]
Then \(H\le M_r E\le H+T\) and \(E=R\bmod 3M_r\).
A rational in this congruence has denominator prime to three.

The bound \(l\le 2h\) always holds. For powers of an odd
prime this follows from cyclicity of the unit group after
quotienting by sign. For at least two distinct primes the
lcm of the local group orders is at most half their product.
Set \(D=3^{2h}-1\). The reduced denominator of \(E\) is at
most \(D\). Thus \((E-R)/(3M_r)\) also has denominator at most
\(D\) and lies in an interval of length \(T/(3M_r^2)\).
Once this is below \(1/D^2\), take the nearest fraction to the
midpoint with denominator at most \(D\). Distinct such fractions
are at least \(1/D^2\) apart. The replay recovered every energy
for the 16 admissible inputs through 1,217 without using a period.

| \(n\) | Actual pair period | Counts used, excluding \(U_0\) | Denominator bits |
|---:|---:|---:|---:|
| 17 | 8 | 9 | 10 |
| 41 | 4 | 21 | 4 |
| 161 | 66 | 82 | 102 |
| 353 | 176 | 178 | 278 |
| 929 | 464 | 467 | 735 |
| 1,217 | 608 | 611 | 963 |

## Rejecting before rational recovery

On a prime \(l\mid2h\), so \(y=DE\) is an integer, with
\(y=2\bmod4\) by the valuation result. Test compatibility of
\[
 DH\le M_r y\le D(H+T),\qquad
 y=DR\bmod 3M_r,\qquad y=2\bmod 4 .
\]
Allowed \(M_r y\) form a progression of step \(12M_r^2\).
The smallest nonnegative offset from \(DH\) is
\[
       \big[D(M_r R-H)+6M_r^2\big]_{12M_r^2}.
\]
This test always passes if \(DT\ge 12M_r^2\). In particular
for \(T\ge13\) it cannot reject through \(r=h\). At prize
size \(h=29s_i^2 2^{332192805}>2^{332192833}\). This rules
out building the initial overlap list one lag at a time.

Across all 67 admissible moduli through 20,000 the test first
rejected 2, 4, 21 and 12 composites at \(r=h+1,h+2,h+3,h+4\),
respectively. All 28 primes survived through \(h+12\).

## Jumping to the middle

On a prime \(3^{2h}=-1\bmod n\). Thus \(S^h\) is a fixed-point-free
involution on pairs, so \(U_h\) is even. Also
\(U_{h-j}=U_{h+j}\) for every \(j\). These are necessary tests
available using just the central power and its neighbors.

In fact passing these tests through radius \(t<h\) implies
compatibility of the integer test at \(r=h+t\). Let \(a=h-t\),
\(C_0'=T,\ C_j'=2U_j\) for \(j>0\) and
\(P=\sum_{j=0}^{a-1}C'_j3^j\). Take \(y=3^a H+P\).
The high coefficients of the reversed list now match the
forward coefficients from \(a\) through \(r\), giving
\(y=DR\bmod3^{r+1}\). The two copies of \(T\) give two
modulo four, and the remaining terms cancel modulo four by
the paired counts and even center. The bounds
\(P\le T(3^a-2)\) and \(H+T\le 2T3^r\) give the interval.

The center alone rejected 20 of the 39 composites, the next
pair rejected 14 and the second pair rejected the final five.
In a broader test with \(3\le m\le20\), odd
\(k<\min(8192,2^m)\), and the same congruence, the successive
rejection counts were 5,220, 4,686, 394, 28 and 3 through
radius four. All 1,957 primes survived.

An additional search found a counterexample to treating those
four pairs and the center as sufficient. At
\(n=199091027969=1+47467\cdot 2^{22}=29\cdot6865207861\),
the center residue is 82382496519. Both sides agree at
radii zero through four, with values 44242450658, 44242450656,
44242450659, 44242450661 and 44242450658. Radius five gives
44242450659 versus 44242450660.

## Cost and independent controls

The two quadratic batches each have 512 labels and reuse the
[earlier power benchmarks](proth_cm58wrapfive.md). The screen
computes the center and, for an even result, checks radius one.
Timings are three-run CPU medians in milliseconds, broken out by
operation. Timed Proth and central powers use FLINT. Floor sums
use Python integer arithmetic.

| \(m\) | First index | Primes | Composite passes | Proth | Center power | Overlaps |
|---:|---:|---:|---:|---:|---:|---:|
| 607 | 700,109 | 11 | 1 | 39.779 | 39.991 | 1,016.590 |
| 659 | 64,500,391 | 2 | 1 | 58.418 | 56.916 | 1,443.057 |

From \(3^h\bmod n\) a single modular square gives the actual
Proth decision. In a multiplication chain starting from three,
exponents of magnitude at most \(2^d\) are reachable by depth
\(d\) with free inversions. Producing the unwrapped exponent
\(h\) needs at least 332,192,834 levels here. Substituting a
different algorithm for the overlaps would still leave the
central power to obtain. The timing ratio concerns these two
implementations at reduced sizes.

A second computation packed cycle indicators in 16-bit limbs,
multiplied by their reversals and evaluated the exact rational
energies. It traversed 455,896 nonzero residues on 1,273 cycles
and checked 990 cycles directly by squaring the rotated values.
All 67 energies agreed. Independent CRT enumeration reproduced
all 871 counts of compatible integers. SHA-256 covers one ASCII
line per modulus in ascending order with single spaces and LF.
The first uses n, numerator and denominator, the second uses
n and the 13 counts beginning at \(r=h\).

~~~text
5894fe0357263341f5ccb9a07a807fea1763eeab460f8fb611305dcb29bcf0c6
d3403243a36c34ce089f9ae42fbcbb7ca0b8a203b28d638ea6fe1e9e1155aac8
~~~

## Can a few weighted interval sums represent the whole walk?

Take a prime \(p=1+kN\), \(N=2^m,\ 1<k<2^{63}\) as on the
quadratic list. Let \(P(t)\) be the first-third stopping probability
from \(t\) and use \(V(t)=2^{m+1}P(t)\bmod 4N\). The
[stopping equations](proth_cm58wrapthird_exact.md) imply that
each \(V(t)\) is odd for \(t\ne0\), with \(V(3t)=3V(t)\).
Consider representing all these values with any common integer
template \(b\) of odd total mass on nonzero residues, including
the first-third interval. Use coefficients modulo \(4N\), allowing
rational numbers with odd denominators.

Suppose \(V(t)=c+\sum_{a\ne0}w_a b(at)\). Let \(H\) be the subgroup
of order \(k\) and sum over each coset \(3^jH\), \(0\le j<N\).
Three generates the quotient because its order has two-part \(N\).
With \(B_j=\sum_{a\in3^jH}b(a)\) and
\(W_j=\sum_{a\in3^jH}w_a\), projection gives
\[
 k c+\sum_{\ell=0}^{N-1}W_\ell B_{j+\ell}=3^j v,\qquad
 v=\sum_{t\in H}V(t)\text{ odd}.
\]
The circular convolution is invertible. Modulo two, the generating
polynomial of \(B\) is nonzero at one, the only root of
\(X^N-1\). The determinant therefore remains odd modulo \(4N\).
The unique solution has
\[
                W_\ell=\alpha 3^{-\ell}+\beta ,
\]
since substitution works with
\(\alpha=v/(\sum_j B_j3^{-j})\) and
\(\beta=-kc/(\sum_j B_j)\). Both denominators are odd,
and \(\alpha\) is odd. Three has order \(N\) modulo \(4N\).
All \(N\) values differ. At most one can vanish.

Even an implicit sum \(w_a=\sum_{i=1}^r\lambda_i f_i(a)\)
has a restriction. Each subset indicator \(f_i\) has a coset
sum in \(0,\ldots,k\). Each fractional part
\(f_i(a)=\{A_i a/p+\gamma_i\}\), with integral slope and
rational shift, has a coset sum in \([0,k)\) with fixed
fractional part \(\{k\gamma_i\}\). Indeed every coset sums to
zero modulo \(p\) since \(k>1\). In both cases a single
profile takes at most \(k+1\) distinct values. Thus
\[
             (k+1)^r\ge N,\qquad r\ge 5,272,902
\]
at the prize exponent. For raw floors the common extra
profile \(\sum_{a\in3^jH}a/p\) uses at most \(k+1\) values,
so the lower bound decreases by one. These bounds apply to
representing the full scaled vector at the stated precision.
The scalar parity alone could still admit a direct calculation.

The [projection replay](proth_cm58wrapdilation.py) computed
the geometric weights directly from the stopping formula.
It checked the projected identity against a sum over every
start in \(H\), and tested 16,968 fractional-part profiles
across 5,656 cosets, 40 cycles and 26 primes up to 20,000.
An independent calculation matched the counts. The replay
used 0.96 internal CPU seconds on one low-priority thread.

## Reproduction

The replay used 9.50 internal CPU seconds. The two independent
calculations used 1.49 and 1.02. Exploratory searches and
development checks were additional. Runs used low-priority CPU
threads with zero GPU or Colab use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapenergy.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdilation.py
~~~
