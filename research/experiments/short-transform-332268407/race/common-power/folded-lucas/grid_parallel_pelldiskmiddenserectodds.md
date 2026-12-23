# Can thousands of simultaneous bit tests concentrate primes?

I gave an optimizer the exact primes on 16 small candidate grids.
For each grid it tried all **697,004** distinct ways to impose two
independent parity equations with prescribed answers. Its selected
positions contained **603 primes against 329.79 expected** by size.
At the next even exponent, the same selections contained **351
against 349.46 expected**. Four nonlinear recodings gave similar
results.

At full width, even 4,096 arbitrarily chosen parity equations on
166,096,402 input bits, followed by trial screening through \(2^{28}\),
leave a prime fraction below **0.001203%**. This is a bound on actual
counts for the new Proth family below. It allows the equations to
overlap, involve every bit, and depend on an exact table of primes.
It also extends to nonlinear Boolean equations.

| Maximum bit degree | Equations allowed | Prime fraction below | Chance in 14 draws below |
|---:|---:|---:|---:|
| 1 | 4,096 | 0.001203% | 0.01684% |
| 2 | 768 | 0.01536% | 0.2150% |
| 3 | 256 | 0.06238% | 0.8733% |
| 4 | 64 | 0.2627% | 3.678% |
| 5 | 20 | 1.0192% | 14.269% |

Each draw is uniform among the trial survivors satisfying the chosen
equations. The system may change after each draw. The last column
uses a union bound, with a fresh uniform draw conditional on the
history. Picking an individual value using more information falls
outside this bound. The counts concern this family. The
[two-exponent grid](grid_parallel_pelldiskmiddenserectcatalog.md)
has a different sampling rule.

[One-thread replay](grid_parallel_pelldiskmiddenserectodds.py) ·
[Earlier parity training using sieve outcomes](proth_cm58wrapwalsh.md) ·
[Local probability model for polynomial families](grid_parallel_pelldiskmiddenserectboost.md)

## The candidates and the reduced test

Put \(M=166096402,\ a=M+4\) and
\[
 0\le x<2^M,\qquad k=6(2^M+x)+1,\qquad N(x)=1+2^a k .
\]
All labels have 100,000,001 digits, \(k<2^a\) is odd, and
\(N=5\bmod12\). Three is a nonsquare at a prime label. A pass of
\(3^{(N-1)/2}=-1\bmod N\) forces every prime divisor to be one
modulo \(2^a\). Two such divisors counted with multiplicity would
exceed N in product. This gives an exact proof.

For the smaller panels use \(M=10\), train at
\(a=14,18,\ldots,74\), and evaluate at \(a+2\). Each panel has
1,024 labels. Trial division through 31 left 7,529 training and
7,522 evaluation positions. FLINT and the base-three proof agreed
on all of them, including 1,388 and 1,379 primes respectively.

Write the bits of x from least significant upward. At degree one
take \(y=x\). At degrees \(d=2,3,4,5\) use the invertible recoding
\[
    y_i=x_i+\prod_{j=1}^d x_{i-j}\pmod2 ,
\]
taking missing bits as zero. Search for the largest prime fraction
among survivors subject to two parity equations on y. This tests a
subset of the nonlinear equations covered by the proof.

For each two-dimensional space of parity masks, choose the two
smallest nonzero members u and v. There are
\((1023)(1022)/6\) spaces and four pairs of prescribed signs
\(s,t\) each. For a count vector with unnormalized Walsh transform H,
the selected count is
\[
      (H(0)+sH(u)+tH(v)+stH(u\oplus v))/4 .
\]
Apply this to primes and to survivors, and verify each winning pair
by direct counting. Carry the equations and signs to the evaluation
panel without refitting.

| Degree | Training ratio | Selected survivors at evaluation | Primes there | Matched expectation | Ratio |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.828 | 1,902 | 351 | 349.46 | 1.004 |
| 2 | 1.851 | 1,912 | 348 | 351.03 | 0.991 |
| 3 | 1.829 | 1,900 | 368 | 347.09 | 1.060 |
| 4 | 1.834 | 1,862 | 317 | 338.18 | 0.937 |
| 5 | 1.823 | 1,865 | 340 | 340.62 | 0.998 |

The expectation sums the selected count times the prime fraction
separately at each exponent. Independent uniform subsets of the
same sizes within the panels have standard deviations between 14.24
and 14.42. Every evaluation count is within 1.5 of these reference
standard deviations. The five methods share the same evaluation data.

## Why many overlapping conditions still mix modulo odd integers

Fix any **nonempty** system of C polynomial equations over
\(\mathbb F_2\) on the input bits, of degree at most d. Write
\(R=dC\). Its indicator has binary degree at most R by multiplying
the individual indicators. It is one on at least a \(2^{-R}\)
fraction of the cube. Indeed, choose a highest-degree monomial of
the reduced multilinear indicator. After every assignment to its
complement the monomial remains, so at least one assignment of its
own variables works.

Let \(\Phi(t)=\mathbb E[e^{2\pi i tx}]\) for a uniform solution
before trial division. Expanding the indicator as the product of
the C factors \((1\pm(-1)^{P_i})/2\) bounds \(|\Phi(t)|\) by
\(2^R\) times the maximum of
\[
  \left|\mathbb E_{\text{full cube}}
     e^{2\pi i tx}(-1)^{P(x)}\right|,\qquad \deg P\le d .
\]
Only the common degree matters for the next estimate.

### An estimate from successive binary digits

For \(d\ge2\) put \(v=2^{d+1}\). The last display is bounded by
\[
 \prod_{j=0}^{M-1}\left(1-
         \frac{1-\cos(2\pi\,2^{j+d}t)}v\right)^{1/v}.
\]
Indeed repeated Cauchy–Schwarz bounds the mean by the
\(U^{d+1}\) Gowers norm on the binary cube. In its v-fold product,
the alternating sum of P vanishes because each binary difference
lowers its degree. The remaining phase factors over the input
bits. At a single bit it cancels unless all \(d+1\) increments
are one, an event of probability \(1/v\). In that case the two
starting bits give opposite phases with magnitude \(2^d\) times
the original angle. Averaging gives the displayed formula.

In a block of L consecutive factors starting at j, take the first
L binary digits of the fractional part of \(2^{j+d}t\). Each
transition between adjacent digits puts the corresponding fraction
in \([1/4,3/4]\), hence costs a factor at most \((1-1/v)^{1/v}\).
For a word with h transitions the block is bounded by \(2^{-h/b}\)
for the b in the table below.

For \(d=1\) a stronger estimate uses the explicit Walsh product.
At index j the magnitude is at most
\(\max(|\cos(\pi 2^jt)|,|\sin(\pi 2^jt)|)=\cos(\pi u/2)\)
with \(u=\|2^{j+1}t\|\), distance to the nearest integer.
A transition has \(u\ge1/4\). For \(u\ge5/16\) the factor is
at most \(\cos(5\pi/32)<2^{-1/6}\). Otherwise the next distance
is \(1-2u>3/8\). The two consecutive factors cost at most
\(\cos(\pi/8)\cos(3\pi/16)<2^{-2/6}\). Scan from left to right
using disjoint pairs in this case. The final transition always
has a following factor since only the first L digits are counted.
Thus the same block bound holds with \(b=6\).

### All denominators together

Let \(Z=2^J\). Write \(\omega(q)\) for the number of distinct
prime divisors and
\(F(q)=\sum_{0<h<q,\ (h,q)=1}|\Phi(h/q)|\). We bound
\[
      \mathcal D=\sum_{\substack{1<q\le Z^2\\q\ \mathrm{odd}}}
                         \frac{3^{\omega(q)}}q F(q).
\]
For denominators in the bin \(2^{r-1}\le q<2^r\), any two distinct
reduced fractions are separated by more than \(2^{-2r}\).
Multiplication by two modulo one permutes all these fractions
since q is odd. Hence the first \(2r\) digits identify a fraction,
also after any fixed number of binary shifts. Neither constant
word occurs.

Split the M factors into \(l=\lfloor M/(2r)\rfloor\) full blocks
and discard the remaining factors, each at most one. Apply Hölder
to the sum of the products over all fractions, using exponent l
for every block. Each sum of l-th powers is bounded using the same
word count. There are \(2\binom{2r-1}h\) words with h transitions.
Consequently, with \(z=2^{-l/b}\),
\[
          \sum_{q\text{ in bin}}F(q)
          \ \le\ 2^R\,2\big((1+z)^{2r-1}-1\big).
\]

Use \(3^{\omega(q)}/q\le2^H q^{-\alpha}\).
At degree one take \((H,\alpha)=(1160,5/6)\) since only primes
below 729 can cost more than their sixth root and \(3^{729}<2^{1160}\).
At the other degrees use \((7,1/2)\) since only four primes
are below nine.

| d | C | b | J | Split r₀ | Upper log₂ error, short bins | Upper log₂ error, long bins |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4,096 | 6 | 4,150,000 | 200,000 | −1,427 | −3,304 |
| 2 | 768 | 42 | 325,000 | 98,866 | −350 | −14,735 |
| 3 | 256 | 172 | 80,000 | 24,141 | −121 | −3,117 |
| 4 | 64 | 699 | 19,000 | 5,940 | −146 | −789 |
| 5 | 20 | 2,820 | 4,900 | 1,472 | −65 | −79 |

For \(r\le r_0\), \(2rz<1/2\), so the word sum after the \(2^R\)
factor is at most \(8rz\). Using \(8r_0<2^{21}\),
\(\alpha+1/b\le1\) and the arithmetic-geometric mean inequality
gives a log-base-two bound per bin
\[
     R+H+22-2\sqrt{\alpha M/(2b)}.
\]
For \(r>r_0\), take
\(c=2\log_2(1+2^{-\lfloor M/(4J)\rfloor/b})<\alpha\).
A bound per bin is
\[
                R+H+2-(\alpha-c)r_0 .
\]
The table adds \(\log_2(2J(1+\log Z)^3)\) to each bound, using
natural log inside the parentheses. Taking the larger per-bin bound
and allowing all \(2J\) bins gives
\[
                    (1+\log Z)^3\mathcal D<2^{-50}.
\]
The replay verified the inequalities with 160-bit interval
arithmetic. It also checked 104 exact distributions over three
overlapping parity bits and 13 odd moduli using a dynamic count
on all 768-bit inputs. For an individual odd modulus q with r
binary digits the same word argument works with block length r
on its nonzero fractions, since they are spaced by \(1/q\).

## Turning the error bound into an actual prime fraction

For \(m\) coprime to six the event \(m\mid N(x)\) is one residue
of x. Fourier inversion bounds the absolute difference between
its probability and \(1/m\) by
\[
             \delta_m=\frac1m\sum_{q\mid m,\ q>1}F(q).
\]
For squarefree u and v through Z coprime to six, write
\(g=(u,v),\ a=u/g,\ b'=v/g\). The three factors of
\([u,v]=gab'\) are pairwise coprime. In summing
\(\delta_{[u,v]}\), each prime of a contributing q can be assigned
to one of the three factors. Removing q leaves three harmonic
sums, each at most \(1+\log Z\). Thus
\[
       \sum_{u,v\le Z}\delta_{[u,v]}\le
               (1+\log Z)^3\mathcal D<2^{-50}
\]
with those support restrictions.

On the same squarefree support put
\(G=\sum_{u\le Z}1/\varphi(u)\). The
[Selberg square identity](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with local density \(1/u\) gives weights \(\lambda_1=1\),
\(|\lambda_u|\le1\), satisfying
\(\sum_{u,v}\lambda_u\lambda_v/[u,v]=1/G\).
At a prime label above Z the square
\((\sum_{u\mid N}\lambda_u)^2\) is one, and it is always nonnegative.
Taking expectations gives a prime fraction at most \(1/G+2^{-50}\).
Grouping the harmonic sum by the product of the distinct prime
divisors gives
\[
  G\ge\sum_{m\le Z,\ (m,6)=1}1/m>\tfrac13\log Z-1 .
\]
Indeed the complete harmonic contribution with squarefree support
u is \(1/\varphi(u)\), and each complete block of six integers
contributes two terms to the restricted harmonic sum.

Finally, set \(B=2^{28}\). Truncate inclusion-exclusion at 63 primes
for a lower bound on survival. The squarefree products involved
are below \(B^{64}<Z\), so the same error sum with \(v=1\)
applies. For independent residues the truncation loss is at most
\(4^{64}/64!<2^{-160}\), since the reciprocal prime sum through
B is below four. For this last estimate use
\[
 U=e^\gamma(\log B+0.2/\log B)<35,\qquad
 \prod_{p\le B}(1-1/p)^{-1}\le U .
\]
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

The actual survival fraction exceeds \(3/U-2^{-49}>0.08674124\)
because two and three cannot strike. Every prime label survives.
Dividing the prime bound by this lower bound gives the first table.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectodds.py
~~~
