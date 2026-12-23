# A shorter finite input and the cost of compressing the harmonic tail

Each of the [4,788,525 screened Proth positions](grid_parallel_pellnormsingle.md)
can be read from one coefficient of a new finite norm. It has exactly
\(2^{332192799}\) nonzero input coefficients, \(2^{34}\) times fewer
than the [triangular norm](grid_parallel_pellnormread.md). Its cutoff
is 256 times smaller than the [finite scan](proth_cm58wraplogscan.md).
The ambient degree still grows exponentially. The [replay](grid_parallel_pellfastnorm.py)
checked 56 reduced decisions with 33 prime occurrences. Computing an
individual prize-size coefficient affordably remains open.

## Complementary coefficient

Use \(M=332192807,\ Q=2^M,\ A=2^{28},\ d=Q/4,\ n=Ad,\ f=8n\).
Select \(r=2\bmod3,\ 1\le r<3A/4\), with \(N=1+rQ\) passing all
trial primes through \(B=2^{34}\). Put
\[
 K=\frac{3AQ}{4B}=3\cdot2^{332192799},\qquad
 F(X)=\sum_{\substack{1\le a\le K\\(a,6)=1}}a^{-56}X^{i(a)}
 \pmod{X^n+1},\qquad 3^{i(a)}=\pm a\bmod f .
\]
The powers of three and their negatives cover the units.
Since \(K<f/4\), distinct terms retain distinct positions after signed
folding. Exactly \(K/3\) inputs occur. Take the relative norm H down
to \(Y=X^d,\ Y^A=-1\) by iterating \(E(Y)^2-YO(Y)^2\) on even and
odd parts. Let \(t=146812181\) be the [lift](grid_parallel_pellnormread.md#reading-prime-powers-at-signed-indices)
giving \(3^{dt}=1+Q\bmod f\). With anti-periodic indices,
\[
 [N\text{ prime}]=
 \operatorname{round}\left(1+\frac{N^{56}}d[Y^{tr}]H(Y)\right).
\]
The error is below **0.023**. The integer one is essential. On a
smaller grid admitting \(N\le K\), replace it by \([N>K]\).

### Derivation and error

Write \(b(a)\) for the formal Dirichlet logarithm coefficients of
the coprime-to-six input through K, with weight \(a^{-56}\) stripped
off. In the algebra \([a][b]=[ab]\), the infinite input has inverse
given by the Möbius function on integers coprime to six. Its logarithm
has coefficient \(1/e\) on prime powers \(p^e\) for \(p>3\) and zero
elsewhere. In the log of the finite-to-infinite ratio, the omitted
terms start above K. Through \(K^2\) only the linear term survives.
As in the [Mellin correction](proth_cm58wraplogmellin.md), for
\((a,6)=1,\ a\le K^2\),
\[
 b(a)=\sum_{p^e=a}\frac1e-\sum_{\substack{c\mid a\\a/c>K}}\mu(c).
\]
For \(N<KB<K^2\) the correction is just \([N>K]\), since N passes
the B screen. Also \(N=2\bmod3\) excludes squares, and an odd power
equal to one modulo Q has base one modulo Q, too large on cubing.
For \(3\mid a\) the whole coefficient is zero.

Let R be the sum of the logarithms over lifts at each output root.
The logarithms use the convergent expansion around one.
Character orthogonality gives
\[
 H=\exp R,\qquad
 R=d\sum_{k\ne0}b(|1+kQ|)|1+kQ|^{-56}Y^{tk}.
\]
The coefficient at tr has \(k=r+iA\) with sign \((-1)^i\).
The term \(i=-1\) vanishes by divisibility by three. For the other
aliases with \(a=|1+kQ|\le K^2\), use
\(|b(a)|\le1+a/K\le 2a/K\). Put \(x=N/(AQ)<3/4\). Maximizing
\(N/a=x/|x+i|\) at \(3/4\) gives the ratios \(3/7,3/11,\ldots\)
for \(i>0\) and \(3/5,3/9,\ldots\) for \(i\le-2\). The combined
scaled error is at most
\[
 2 B\sum_{j\ge0}\left(\frac3{5+2j}\right)^{55}
 \le 2 B(3/5)^{55}(1+5/108)<0.022596 .
\]

At exponent two the absolute mass of nonconstant input terms is below
\(\sum_{a\ge5}1/a^2<1/4\), so \(\sum_a|b(a)|a^{-2}<1\).
The entire part beyond \(K^2\) costs at most
\(N^{56}K^{-108}< B^{56}K^{-52}\) after scaling. Also the coefficient
one-norm of R is below \(d(Q-1)^{-54}<Q^{-53}\).
Replacing R by \(H-1\) thus costs below \(4A^{56}Q^{-51}\).
The replay checks the last two errors with integer exponent bounds.
The grid readout concerns a mathematical coefficient. Its numerical
extraction would require additional precision.

### Reduced controls

Each row uses \(K=3AQ/(4B)\). Arb computes the norm of the explicitly
grouped finite input. FLINT and a separate Proth test agree on every
surviving decision. Rows can contain overlapping labels.

| M | A | B | Composites | Primes |
|---:|---:|---:|---:|---:|
| 7 | 64 | 16 | 4 | 5 |
| 9 | 64 | 32 | 2 | 4 |
| 11 | 64 | 32 | 4 | 4 |
| 9 | 256 | 32 | 12 | 18 |
| 13 | 16 | 32 | 1 | 2 |

The largest observed error was below \(1.61\cdot10^{-15}\). All five
runs together with the singular-value checks took 1.27 CPU seconds
on one low-priority thread.

## Can the original triangle be compressed across its middle bits?

Here \(n=2h^2,\ h=2^{166096416}\). Reshape the original triangular
coefficient array, normalized by \(f/4\), using \(i=u+hv\) with
\(0\le u<h,\ 0\le v<2h\). Define
\[
 C_\ell(u,v)=\cos(2\pi\ell\,3^{u+hv}/f),\qquad
 P=\frac8{\pi^2}\sum_{\ell>0\ {\rm odd}}\frac{C_\ell}{\ell^2}.
\]
This is the Fourier series of \(1-4\operatorname{dist}(x,\mathbb Z)\).
For every odd \(\ell\), \(C_\ell C_\ell^{\mathsf T}=h I\).
Indeed \(3^h=1+4h\sigma\) with odd \(\sigma\), so
\(3^{hv}=1+4h\sigma v\bmod16h^2\). The row frequencies in v are
\(\ell\sigma3^u\bmod4h\), all odd and distinct up to sign since
three has order h and its powers omit minus one. The product-to-sum
formula gives the exact orthogonality, regardless of row phases.

The first harmonic therefore gives a lower bound
\((16/\pi^2-1)\sqrt h\) on every singular value of P after subtracting
the operator norms of the remaining harmonics. An upper bound is
\(\sqrt h\). The observed extreme values divided by \(\sqrt h\)
were 0.7191 and 0.9215 at \(h=32\), and 0.7147 and 0.9282 at \(h=128\)
with the last pair rounded outward.

Even giving the first \(L=2^{80}\) harmonics for free, the residual
matrix R has operator norm at most \(\sqrt h/L\) and Frobenius norm
at least \(h/(8L^{3/2})\). To see the latter, all odd harmonics below
\(f/4\) are mutually orthogonal as flattened vectors, each with norm h.
Averaging a product of cosines over the powers of three here is the
same as averaging over all odd residues, by invariance under sign
and adding \(f/2\). Retain the \(L/2\) harmonics from L to \(2L\),
then subtract the norms above \(f/4\) by the triangle inequality.
The resulting lower bound is
\[
 \frac{8h}{\pi^2\sqrt{32L^3}}-\frac{h}{f/4-1}
 \ge \frac{h}{8L^{3/2}}.
\]
A rank-r approximation halving the residual Frobenius error must
capture at least three quarters of its squared norm, so
\(r\ge3h/(256L)=3\cdot2^{166096328}\). For a cutoff of eight the
measured necessary ranks at \(h=32,64,128\) were 15, 32 and 64.

## A separate rank check for the finite input

The finite input F is very concentrated, so a constant relative
approximation is easy. At uniform absolute error \(Q^{-56}\) in the
same split, rank at least \(2^{40000000}\) is necessary. Adapt the
[matching argument](proth_cm58wraplogdigit.md) with marks at primes
\(3<p\le Z=2^{164000000}<h\). Each row has at most one mark since
a common row implies congruence up to sign modulo \(4h\). None
occupies row zero. In a common column all unordered pairs of marked
primes including repeats have distinct products below \(h^2\),
hence distinct exponent sums modulo n. Fewer than \(2h\) sums are
available, so fewer than \(2\sqrt h\) marks occur per column.
The elementary binomial bound \(\pi(Z)-2\ge Z/(4\log_2 Z)\)
permits a matching of \(m=2^{80000000}\) marked rows and columns.

For opposite off-diagonal cells with nonzero inputs a and b we have
\(ab=\pm p_i p_j\bmod f/2\). Equality to \(p_i p_j\) over the integers
would require either the two marked primes themselves or a factor one.
Both are excluded by distinct cells and avoidance of row zero.
Thus \(ab\ge f/2-h^2=7h^2>Q\). For any approximation L with the
specified entrywise error, on this matched submatrix
\[
 |L_{ij}L_{ji}|\le 4 Q^{-56}\quad(i\ne j),\qquad
 |L_{ii}|^2\ge Z^{-112}/4 .
\]
Since \(16mQ^{-56}< Z^{-112}\), the entrywise product of L with
its transpose is strictly diagonally dominant and has rank m.
Its rank is at most the square of the rank of L. These rank bounds
concern explicit split representations of whole arrays. They leave
open a shortcut for one selected output.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellfastnorm.py
~~~
