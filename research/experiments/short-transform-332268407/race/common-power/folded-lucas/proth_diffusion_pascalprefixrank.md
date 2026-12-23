# A rank bound on the first requested coefficient

Consider the eight-line [prefix experiment](proth_diffusion_pascalprefix.md)
at \(H=30,\ T=2^{22}\). Suppose that after the common residue e and slope
v are supplied, a linear algorithm reads the low 79,566,405 bits of an
ordinary coefficient address, then the remaining high bits. It may
precompute different transitions for each e, v and bit position. It
only has to work on valid first questions for that fixed e and v as y varies.

Under Dirichlet GRH, except for a fraction at most \(2^{-2693}\) of e
and then a fraction below \(2^{-1999887}\) of v, this requires dimension
at least **\(2^{1999929}\)** over the binary field. The bound concerns
the true answer after cancellations. It also holds in reverse order.
A uniform exact table of ordinary discrete states needs at least that
many states, which is a lower bound of 1,999,929 **bits** on the state
identifier. This distinction matters for nonlinear algorithms that
compute transitions as needed. An algorithm specialized to a single
input or permitted an error rate has a different requirement.

[Replay](proth_diffusion_pascalprefixrank.py) ·
[Coefficient and probability calculations](proth_diffusion_pascalprefix.md#one-exact-series)

## Starting density without a slope assumption

Keep the [same parameters](proth_diffusion_pascalprefix.md#sampling-and-verification).
For an integer \(y\ge0\) define
\[
 N(y)=1+F(1+3e+3Ay),\quad p(y)=p_H(N(y)),\qquad
 S_v(y)=\bigoplus_{0\le i<T}p(y+i(J+v)).
\]
The first question is \(S_v(y)\) at \(J/2\le y<J\).
First we need many genuine ones in p on that interval. At \(i=0\)
the mean prime deficit below \(p_-\) is at most \(2^{-3693}\)
by the [single-position estimate](proth_diffusion_pascalprefix.md#shared-slope-probability).
A deficit above \(2^{-1000}\) therefore occurs on a fraction at most
\(2^{-2693}\) of e. This step
uses GRH only on classes with the same interval.

To bound omitted points uniformly in e, put \(Y=3FU,\ R=\sqrt Y\).
The chosen progression has exactly \(J/2\) terms in \([Y/2,Y)\)
since \(0<1+F(1+3e)<3FA\). Apply the
[signed rectangle calculation](proth_diffusion_pascalsharedodds.md#omitted-points-on-every-fixed-progression)
to \([-R,R)\times[0,R)\), with \(m_0=2^{H+2}\),
\(L_0=2^{86530002},\ D_0=Q/(2L_0)=2^{86530000}\),
\(T_0=R/(3WL_0)\). The calculation allows real interval endpoints.
There are \(L_0/m_0\) permitted lower parts of the even coordinate
and \(4W\rho\) odd-modulus classes, where \(\rho<.955\).
Here \(2^{55369261}<T_0<2^{55369263}\). The mean Fourier error
per class is below \(2^{60}\) against \(2T_0^2/D_0>2^{24000000}\).
After dividing by \(J/2\), the omitted fraction is bounded by
\[
 \frac{(L_0/m_0)4W\rho(2T_0^2/D_0)}{J/2}+2^{-1000}
 =\frac{8\rho}{3\cdot2^H}+2^{-1000}.
\]
At every retained prime there is exactly one positive square pair with
odd first coordinate. Thus the mark density exceeds
\(p_- -8\cdot.955/(3\cdot2^{30})-2^{-999}>2^{-23}\)
for each good e. This density for p is independent of v.

## A large identity submatrix from disjoint congruences

Write \(y=x+2^\ell z\), with x and z in consecutive integer intervals
of lengths \(B_x,B_z\). Let \(\delta\) be the density of ones in the
matrix \(p(x+2^\ell z)\). Choose k distinct primes \(q=3\bmod4\)
in \((2^{24},2^{27})\), k even. There are 3,262,823 such primes by
a segmented sieve. The coefficient \(3FA\) of y and the power of two
are units at every chosen prime.

Independently at each q draw a uniform \(X_q\bmod q^2\) and solve
\[
 N(X_q+2^\ell Z_q)=q\bmod q^2 .
\]
The resulting \(Z_q\) is uniform because the relation is a bijection.
For every subset c of exactly half the primes choose a row \(x_c\)
uniformly among the x satisfying \(x=X_q\bmod q^2\) for \(q\in c\).
Choose a column \(z_c\) independently among the z satisfying
\(z=Z_q\bmod q^2\) for \(q\notin c\). The same residue pairs are used
for all c.

Each coordinate has modulus below \(2^{27k}\). Assume both interval
lengths exceed this bound. For a particular c, each individual x has
probability at least \(1/(2B_x)\) since the assigned residue is uniform
and there are at most \(\lceil B_x/M_x\rceil\) possible lifts for
modulus \(M_x\). Likewise for z. On this diagonal the two constraints
use disjoint primes and are independent. Consequently the expected
number of marked diagonal entries is at least
\(\delta\binom{k}{k/2}/4\). There is no assumption of independence
between different diagonals.

If \(c\ne c'\), take a prime in \(c\setminus c'\). Then
\(N(x_c+2^\ell z_{c'})\) is divisible by q exactly once. As \(-1\)
is a nonsquare modulo q, a sum of two squares divisible by q would
have both coordinates divisible by q. Hence every off-diagonal is zero
even with the restricted valuations. The marked diagonal rows and
columns are automatically distinct. Some choice therefore has an
identity minor of size at least
\[
                 \frac{\delta\,2^k}{4(k+1)}.                    \tag{1}
\]
This avoids using a prime asymptotic in any of the individual thin
progressions.

## Transferring the rank to the first prefix

Keep the same rectangle. Suppose its starting matrix has binary rank
at least \(2^r\). For T distinct slopes \(v_0<\cdots<v_{T-1}\) define
\[
\begin{split}
 \Delta_0(X)&=\prod_{a<b}(1+X^{v_b-v_a}),\\
 W_j(X)&=X^{\sum_{m>j}(v_m-v_j)}
          \prod_{\substack{a<b\\a,b\ne j}}(1+X^{v_b-v_a}),\\
 d&=\sum_{a<b}(v_b-v_a).
\end{split}
\]
All polynomials have degree at most d and \(\Delta_0(0)=1\).
Lagrange interpolation of \(Z^i\) at \(Z=X^{v_j}\), evaluated at zero
over the rational function field, gives
\(\sum_jW_j(X) X^{iv_j}=1_{i=0}\Delta_0(X)\) for \(0\le i<T\).
The displayed monomial in \(W_j\) comes from extracting the smaller
power of X in each difference. The cleared identity is polynomial.

Let E shift y forward by one. Applying these polynomial identities to
the separate sequences \(p(y+iJ)\) gives
\[
                \Delta_0(E)p=\sum_j W_j(E)S_{v_j}.                \tag{2}
\]
Restrict both sides to the first \(B_x-d\) rows. Each polynomial in E
now acts by one matrix on the left, never crossing an x boundary.
The matrix for \(\Delta_0\) has nullity d because of its constant term.
Therefore \(\sum_j\operatorname{rank}S_{v_j}\ge2^r-d\).

Partition the V slopes into blocks of \(2^{r-44}\) consecutive values.
This divides V at our parameters. Within a block,
\(d<\binom T2 2^{r-44}<2^{r-1}\). If T slopes there had ranks below
\(2^{r-23}\), their sum would be below \(2^{r-1}\), contradicting (2).
Thus the fraction of such low-rank slopes is below \(2^{66-r}\).
This is an estimate for each good e separately.

## Two address conventions

* For the digits of y take \(\ell=67467833\). Both interval lengths
  equal \(2^{67467833}\). Use \(k=2400000\) in (1) and density above
  \(2^{-23}\). This gives \(r=2399953\), hence opening rank at least
  \(2^{2399930}\) except on less than \(2^{-2399887}\) of slopes.
* For the actual first address \(n=a+3Wy+(T-1)D\) put
  \(\ell=79566405,\ c=3W\). Split x into intervals of fixed carry
  \(\lfloor(a+cx)/2^\ell\rfloor\). Discard the two end intervals,
  of combined fraction at most \(2/c+2/2^\ell<2^{-24}\).
  Some interior rectangle has density above \(2^{-24}\). Its x length
  is at least \(\lfloor2^\ell/c\rfloor>2^{55369262}\);
  the z length is \(2^{55369261}\). With \(k=2000000\), (1) gives
  \(r=1999953\). Thus the rank of the opening matrix there is at least
  \(2^{1999930}\) outside a fraction below \(2^{-1999887}\) of v.
  Adding \((T-1)D\) splits those rows into at most two sets according
  to one more carry. One set retains at least half the rank. On it
  the low digits are an injective function of x alone and the high
  digits an injective function of z alone. Their Cartesian product
  consists entirely of permitted opening addresses. This gives
  **rank at least \(2^{1999929}\)** on the requested coefficient bits.

A linear table crossing the cut once factors the matrix through its
intermediate vector space. A deterministic discrete table has at most
one distinct row per state at the cut. More generally, with b handoffs
between the two sides a width-w linear program has rank at most \(w^b\)
by expanding over the b intermediate indices. For a deterministic
program, each transcript specifies a rectangle, giving the same bound.
For instance, r complete low-to-high passes have \(2r-1\) handoffs.
These bounds concern uniform exact computation on a whole family.
They leave open nonlinear computations on demand, other digit schedules
and approximate selection followed by a rigorous primality certificate.

## Independent checks

The segmented counts by octave were 492,936, 947,272 and 1,822,615.
On reduced square counts all 400 off-diagonal entries vanished, 79
of 304 diagonal entries were one, and seven minors were full identities.
The polynomial checks covered 924 identities at nonconsecutive nodes,
48 rank tests and 1,776 interior equations. Of 1,080 carry rectangles
456 split further, with a strict rank loss in 141 cases and the half-rank
bound valid throughout. All 10,368 address comparisons matched.
The [replay](proth_diffusion_pascalprefixrank.py) used 0.533320 Python
CPU seconds, 0.97 elapsed seconds and 66,633,728 peak resident bytes.

A separate implementation checked 3,324 interpolation identities, 5,334
off-diagonal zeros and 483 carry rectangles. The independent sieve gave
the same three counts. These checks validate the reduced identities
and constants. No prize-size matrix was constructed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalprefixrank.py
~~~
