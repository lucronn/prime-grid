# Additive sweeps at a shared Proth endpoint

A grid of **4,194,304** Proth candidates uses a common proof exponent
only **41,090 bits** longer than the shortest possible exponent of
this dyadic depth. That is 0.0124% extra binary length. The exact
fractional residue at each position has a denominator component
absent from every other position. Consequently an integer-linear
recurrence modulo one cannot advance even one new position from the
previous fractions. This holds in any order, including on a subset.

On a reduced 32-label grid the common power in groups of eight took
33.67 ms, versus 6.03 ms for individual Proth tests. On four separate
512-label controls, two one-bit projections had minimum binary recurrence
orders **253–257**. The exact denominator proof concerns rational
fractions. The bit results are measurements at reduced sizes.
[Replay](grid_inspector_proth_progression.py) ·
[Earlier power prefixes](grid_prefix_bands.md) ·
[Earlier product grid](grid_parallel_regroup.md)

## A short common exponent

Use \(m=332192810,\ B=2^m\), so \(B>10^{100000000}\).
For \(0\le i<2048\) put \(a_i=6i+1\). Let \(b_j\) run over the
first 2,048 primes greater than 12,283 and congruent to 1 modulo 6.
The replay found \(b_{2047}=54721\). Set
\[
 h_{ij}=a_i b_j,\qquad n_{ij}=1+B h_{ij},\qquad
 H=\operatorname{lcm}_i(a_i)\prod_j b_j,\qquad X=3^{BH/2}.
\]
The column prime is larger than every row multiplier, making the
products distinct. Their maximum is 672,138,043. The lcm of all
\(h_{ij}\) is H, which has 41,091 bits by direct calculation.
The common exponent has 332,233,900 bits.

For any family of odd \(h<B\) with \(h\equiv1\bmod6\) and odd
common multiple H, each \(n=1+Bh\) is 17 modulo 24. At a prime n,
three is a nonsquare, so \(X=-1\bmod n\) by Euler's criterion since
\(H/h\) is odd. If a prime \(q\mid n\) divides \(X+1\), the order of
three modulo q is divisible by B. Thus q and its cofactor are both
one modulo B. The inequality \(n<B^2\) forces \(q=n\). Hence
\[
 u_n=\{X/n\},\qquad v_n=\{(X+1)/n\}
\]
have exact reduced denominator n for every u and for every composite
v. The braces denote fractional part. A zero v is exactly a prime.

## Denominators in the actual endpoint

For each label n let \(L_n\) be the lcm of all other labels and put
\(D_n=n/\gcd(n,L_n)\). At every prime the exponent in \(D_n\)
is the excess, if positive, over the largest exponent in any other
label. Thus the \(D_n\) are pairwise coprime. Any shared divisor of
two labels divides the difference of their multipliers, since B is a
unit modulo the labels. On the product grid this gives
\[
 D_n>2^{m-30(2048^2-1)}=2^{206363720}.
\]

A longer alternative uses \(K=2^{26}\) consecutive multipliers
\(h_i=6i+1\), replacing H by their lcm. Now every gcd divides the
index difference, because the labels are prime to six. With
\(L=\operatorname{lcm}(1,\ldots,K)\), each \(\gcd(n,L_n)\) divides
L. Also \(L<4^K\). For \(K=2s\) the lcm increases from s by a
divisor of \(\binom{2s}s\), since at most one power of any given
prime lies in \((s,2s]\) and each such power contributes a valuation
to the binomial. Iterate at powers of two. Thus every
\(D_n>2^{197975082}\).

A stronger collective estimate holds on this progression. Each
prime power \(p^e\le K\) divides at most \(1+\lfloor(K-1)/p^e\rfloor\)
labels, by invertibility of the slope whenever a solution exists.
Counting valuations gives
\(\prod_n\gcd(n,L_n)\mid L(K-1)!\).
For any set S of labels it follows that
\[
 \log_2\prod_{n\in S}D_n > m|S|-28K.
\]

## Consequences for addition and linear recurrences

Take any ordering of any subset of s labels. Write \(w_j=u_{n_j}\)
or use \(w_j=v_{n_j}\) throughout. For an integer relation
\(\sum_j c_j w_j=0\bmod1\), multiply by \(L_{n_i}\). All terms
except position i are integral. If \(w_i\) has full denominator,
this forces \(D_{n_i}\mid c_i\). In particular a monic relation,
including one obtained from finite differences of any degree, cannot
predict a new u. For v the same statement holds whenever the new
position is composite.

Even a fixed integer matrix with an arbitrary initial state in
\((\mathbb R/\mathbb Z)^r\) and a fixed integer-linear readout needs
\(r\ge s\) for the full u sequence. Cayley–Hamilton would otherwise
supply the forbidden monic recurrence. An affine update adds just
one coordinate.

For a nonmonic recurrence \(\sum_{i=0}^d c_i u_{n_{j+i}}=0\bmod1\)
valid in every window, each nonzero \(c_i\) must contain the product
of the \(s-d\) different \(D_{n_{j+i}}\) at its positions. At
\(s=3840000,\ d=64\) on the longer progression, **one such coefficient**
occupies more than 159.44 decimal TB as a dense binary integer.
For v the same product bound includes only the composite positions.

There is a separate bound without modular carries even with arbitrary
real recurrence coefficients. Choose any representatives obtained by
adding integers to the fractions. In a square Hankel matrix
\((w_{i+j})_{0\le i,j<r}\), choose a prime dividing the central
position's \(D_{n_{r-1}}\). If that position has full denominator,
its entries on the antidiagonal have strictly lower valuation than
every other entry. The antidiagonal permutation uniquely minimizes
valuation in the determinant, so the determinant is nonzero. Taking
\(r=\lceil s/2\rceil\) rules out an exact ordinary homogeneous linear
recurrence of smaller order for u.

## Controls

On 32 consecutive labels at \(m=80\), the replay computed X modulo
their 2,707-bit lcm P. It formed all forward differences of \(P/n_i\)
at the initial position, multiplied them by X modulo P and advanced
the table by modular additions. Division of the leading entry by P
gave the exact u at every position. All 16 tested Hankel determinants
were nonzero. The smallest \(D_n\) had 78 bits.

For each control below the separate calculation uses
\(3^{(n-1)/2}\bmod n\). The pooled calculation uses the common
exponent over the whole control and takes powers modulo products of
eight labels at a time. The timings are one low-priority CPU run,
excluding multiplier preparation and independent verification. FLINT,
individual powers and pooled results agreed for all 2,080 labels.
The grid row uses the first four rows and eight columns from above.

| m | Labels | Exponent bits | Primes | Separate ms | Pooled ms |
|---:|---:|---:|---:|---:|---:|
| 20 | 512 | 2,642 | 81 | 0.186 | 4.918 |
| 42 | 512 | 2,664 | 30 | 0.167 | 9.335 |
| 96 | 512 | 2,718 | 20 | 0.969 | 25.045 |
| 160 | 512 | 2,782 | 13 | 2.030 | 55.872 |
| 1,024 | 32 | 1,143 | 1 | 6.029 | 33.672 |

Both \(\lfloor 2v_n\rfloor\) and \((nv_n)\bmod2\) must vanish at a
prime. For the four consecutive progressions the replay used
Berlekamp–Massey and independent elimination of the binary recurrence
equations at the reported order and one lower. The last nonzero
forward difference at the initial position gives the Newton degree.

| m | Leading bit order | Leading bit degree | Low bit order | Low bit degree |
|---:|---:|---:|---:|---:|
| 20 | 256 | 511 | 257 | 510 |
| 42 | 253 | 511 | 255 | 510 |
| 96 | 257 | 511 | 256 | 503 |
| 160 | 257 | 511 | 255 | 511 |

A calculation specialized to rounded values, variable transition
matrices or the final zero decision alone remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_proth_progression.py
~~~
