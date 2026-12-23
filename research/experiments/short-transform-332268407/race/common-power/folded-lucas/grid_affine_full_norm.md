# Sampling all 128 coefficients of an order-256 norm

Varying all coefficients gives at least \(2^{332190320}\) **distinct**
100,000,001-digit integers with a known order-256 root and no prime
divisor through \(2^{28}\). A uniform draw of accepted coefficient
vectors still has prime probability below **one in 2,948,579**. Even
with free construction, screening and detection, 50% success requires
at least **2,043,799 draws**. In 731 draws the probability stays below
0.024789%.

The [single-variable generator](grid_affine_distinct.md) gives a Proth
proof path and fewer than \(2^{1297618}\) inputs. The full norm loses
that Proth structure. A prime claim would require a separate proof.
The calculation below measures
uniform accepted vectors. The [uniform distinct-label result](grid_affine_root_mass.md)
uses a different population and a different law.

[Interval arithmetic and reduced checks](grid_affine_full_norm.py)

| Screen through \(2^b\), b | Reciprocal prime probability above | Chance in 14 draws below | Necessary draws for 50% |
|---:|---:|---:|---:|
| 28 | 2,948,579 | 0.000475% | 2,043,799 |
| 76 | 1,118,115 | 0.001253% | 775,018 |
| 256 | 339,899 | 0.004119% | 235,601 |
| 4,096 | 21,419 | 0.065342% | 14,847 |
| 14,600 | 6,009 | 0.232721% | 4,165 |
| 1,000,000 | 85.141 | 15.246% | 59 |
| 3,760,000 | 20.703 | 49.997% | 15 |

## Construction and root

Use \(R=\mathbf Z[z]/(z^{128}+1)\), the ring of integers of the
256th cyclotomic field. Set
\[
 N=332192810=128w+42,\quad H=2^{w-18},\quad c=323\cdot2^{w-8}.
\]
Choose 128 independent uniform integer coordinates \(0\le h_i<H\).
Let \(r\in[0,6)\) make \(c+r=1\bmod 6\), and set
\[
 \alpha=c+r+6h_0+(6H+4+6h_1)z+\sum_{i=2}^{127}6h_i z^i,\qquad
 n=\operatorname{Norm}(\alpha).
\]
There are \(H^{128}=2^{332190464}\) inputs. In every complex embedding,
\(|\alpha-c|<1024H=2^{w-8}\). Multiplying the bounds on the absolute
values gives \(2^N<n<3\cdot2^N\), since
\(322^{128}>2^{1066}\) and \(324^{128}<3\cdot2^{1066}\). The replay
checks the decimal length with interval logs. The norm is odd and
equals 2 modulo 3 by reducing \(\alpha\) to \(1+z\) there. At odd
p, the irreducible factors of \(z^{128}+1\) all have degree
\(f=\operatorname{ord}_{256}(p)\), so every prime ideal above p has
norm \(p^f=1\bmod256\). Thus \(n=1\bmod256\) and \(n=5\bmod12\).

Put \(\beta=\prod_{\sigma\ne1}\sigma(\alpha)=\sum\beta_i z^i\).
Keep the vector if n survives the stated screen and
\(\gcd(n,\beta_0)=1\). Then
\[
                 x=-\beta_{127}/\beta_0\bmod n,\qquad x^{128}=-1\bmod n .
\]
Indeed the constant coefficient of \(t\beta\) modulo n gives an additive
map on \(R/(\alpha)\) because \(\alpha\beta=n\). The image of 1 is
invertible, so the map is onto. The quotient has size n, hence 1 generates
it additively and z represents x. The map into \(\mathbf Z/n\) obtained
by dividing by \(\beta_0\) is therefore a ring isomorphism.

At any odd \(p\mid n\), evaluate at the 128 distinct roots of
\(z^{128}+1\) over an algebraic closure. The Galois group permutes
them simply transitively. If \(\alpha\) vanishes at two or more,
\(\beta\) vanishes at every root. If exactly one vanishes, \(\beta\)
is nonzero only there, and its constant term is the average of these
128 evaluations, hence nonzero. This proves the gcd criterion. A
single vanishing root must be rational over \(\mathbf F_p\) by
Frobenius, so every prime of an accepted n is \(1\bmod256\). Every
prime norm passes the criterion. The norm and cofactor can be computed
recursively by multiplying \(\alpha(z)\alpha(-z)\), taking a norm
in the variable \(z^2\), then lifting the cofactor back up the tower.

## Which duplicates are possible?

The pair \((n,x)\) specifies \((\alpha)\) as the kernel of evaluation
at x. Two generators of one ideal differ by a unit. This also holds
when one vector is first transformed by any Galois automorphism. In
every embedding the quotient of these two generators differs from 1 by
less than \(2/322\), so it equals 1 by the integral norm of the
difference. The coefficient of z has strictly larger absolute value
than any other nonconstant coefficient and is positive. Among
\(z\mapsto z^k\) for odd k only the identity preserves this property.
Thus two accepted vectors with the same n and roots related by odd
powers coincide.

For any accepted n there are \(128^{\omega(n)}\) roots, by the local
cyclic groups and CRT, where \(\omega(n)\) counts distinct prime
divisors. Each orbit under odd powers has size 128. The multiplicity
of the label n is at most \(128^{\omega(n)-1}\), and every prime
label occurs at most once.

## Why the finite sieve reaches nearly the square root

Write \(Z=2^{166070000}\). An ideal of index d coprime to 6 imposes
one lattice coset on the h coordinates, since their common step is 6.
For \(d\le Z^2\), the fraction in this coset is
\[
                    (1\pm 2^{-350})/d .
\]
Indeed, in the integer cube with coordinates from 0 through
\(\lfloor d^{1/128}\rfloor\), two vectors have the same residue.
Their nonzero difference v belongs to the ideal and has Euclidean
length at most \(\sqrt{128}d^{1/128}\). The 128 rotations \(z^i v\)
are linearly independent since multiplication by v in the field is
invertible. Each has the same length. Rounding coordinates in that
basis gives covering radius at most \(\rho=128^{3/2}d^{1/128}\)
for the ideal. Its Voronoi cells have volume d. Cells centered in
the sampling box lie in the box expanded by \(\rho\) at each face
and cover the box contracted by that amount. Thus the relative
error is at most \((1+2\rho/H)^{128}-1\le 256(2\rho/H)<2^{-350}\).
The scale \(d^{1/128}\) lets this bound use the entire box.

Call \(p=1\bmod256\) split. Use these prime ideals in the sieve

- All 128 ideals above each split prime through Z.
- All ideals above nonsplit primes \(5\le p\le 2^{256}\).

Write Q for a prime ideal's norm. The small set uses the same
nonsplit ideals and the split primes through \(B=2^b\). Let
\(V=\prod_{\rm small}(1-1/Q)\) and \(\lambda=\sum_{\rm small}1/Q\).
The [explicit estimates for split primes](grid_affine_distinct.md#a-selberg-bound-at-the-finite-prize-size)
give through \(2^{33}\) a reciprocal sum below \(1.27+0.406\).
For \(L=33\log2,\ t\ge L\), the additional reciprocal sum is bounded by
\[
 \log(t/L)+(128/840)(1/L+2/L^2),
\]
through \(e^t\), and the additional log-weighted sum by
\(t-L+(128/840)(\log(t/L)+2/L)\).
The nonsplit contribution is below 0.2. Degree two occurs only at
\(127,129,255\bmod256\) and the other nonsplit degrees are at
least four. A bound is
\[
 64\sum_{a=127,129,255}\big(a^{-2}+(256a)^{-1}\big)
       +32\int_4^\infty t^{-4}dt .
\]
Consequently the total reciprocal sum is below 18, the small one below
14, and below 2 for b=28. As \(Q\ge25\), \(V\ge e^{-25\lambda/24}\)
gives \(V>2^{-22}\) and \(V>1/9\) at b=28.

The [Selberg square](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
applies to squarefree ideal products with the norm as size and
\(\alpha(\mathfrak d)=1/\operatorname{Norm}(\mathfrak d)\) as local
density. It uses only unique factorization of ideals, multiplicative
norms and the divisor lattice. With
\[
 G(Z)=\sum_{\operatorname{Norm}(\mathfrak d)\le Z}
                 \prod_{\mathfrak p\mid\mathfrak d}(Q-1)^{-1}
\]
over these products, the fraction of prime norms is at most
\(1/G(Z)+2^{-270}\). Each pair of sieve weights has absolute value
at most one, and the intersection index is the norm of their ideal
lcm, at most \(Z^2\). Summing absolute errors over pairs costs at most
\(2^{-350}\prod(1+3/Q)\le2^{-350}e^{54}<2^{-270}\).

## Survivor denominator and cyclicity

Bonferroni through orders 65 and 66 places the fraction avoiding
the small set within \(V(1\pm2^{-32})\). The ideal remainder is at
most \(14^{66}/66!<2^{-56}\), and the lattice rounding costs at most
\(2^{-350}e^{14}\). Products of 66 small norms fit below \(Z^2\).
Avoiding all small ideals is required by the screen and cyclicity.

For split \(B<p\le2^{256}\), failing cyclicity requires at least two
different prime ideals above p. The fraction lost is bounded by
\[
 {128\choose2}(1+2^{-350})(B^{-2}+1/(256B))
\]
by the lattice estimate at index \(p^2\) and the spacing 256.
For every \(p>2^{256}\) fix all coefficients except the constant.
Two vanishing evaluations force p to divide the discriminant of
the conjugates of the nonconstant part. These conjugates are
distinct by the unique largest nonconstant coefficient. Their
discriminant is a nonzero integer of fewer than
\(128\cdot127(w+2)<2^{36}\) bits. Hence fewer than \(2^{28}\)
such p can occur. Each permits at most 128 residues of \(h_0\),
costing at most \(2^{28}128(2^{-256}+1/H)<2^{-220}\) in total.
For \(b>256\), a single vanishing root at a split prime through B
is already excluded by the small set. Thus the accepted fraction
is at least
\[
 V(1-2^{-32})-2^{-220}
 -8128(1+2^{-350})(B^{-2}+1/(256B))>0.999998 V .
\]

For b=28, condition on acceptance. For each split prime ideal with
\(B<p\le Z\), imposing its divisibility together with small-ideal
avoidance has probability at most \(V(1+2^{-32})/p\) by the same
Bonferroni calculation. The additional factor p still fits since
\(66\cdot64\cdot256<\log_2 Z\). At most two prime divisors exceed Z.
Thus the mean of \(\omega(n)\) among accepted vectors is below
\(2+18(1+2^{-32})/0.999998<21\). Summing reciprocal multiplicities
and using Jensen on \(128^{1-\omega}\) gives more than
\(H^{128}2^{-4}128^{-20}=2^{332190320}\) distinct labels.

## Lower-bounding the sieve sum

The total mass of the small products in G before truncation is \(1/V\).
After normalization each ideal is included independently with probability
\(1/Q\). The nonsplit part has norm at most \(2^{1024}\) except for
a mass fraction below \(2^{-160}\). Its norm to the power \(1/4\)
has expectation at most
\(\exp(64\sum_{n\ge5}n^{-3/2})\le e^{64}\), so use Markov.

At b=28 keep split products of at most 100 prime ideals, with
norm at most \(2^{100b}\). The retained fraction is at least
\(R=1-2^{-430}\) by \(2^{101}/101!\). For \(b\ge76\) keep norm
at most \(2^{6b}\). The log norm divided by \(\log B\) is a sum
of independent variables in \([0,1]\) of total mean at most
\(\mu=1+8/\log B\) by the split log-weighted estimate. The exponential
moment at \(\log(6/\mu)\) gives
\(R=1-\exp(6-\mu-6\log(6/\mu))\) as a lower bound.

Define \(T=(166070000-1024-kb)\log2\), using k=100 at b=28 and
k=6 otherwise. For each rational squarefree product d of split primes
above B with \(d\le e^T\), take one of 128 ideals at each p.
The summed weight is at least \(128^{\omega(d)}/d\), so
\[
        G(Z)\ge (1-2^{-160})R F(T)/V
\]
using the [finite lower bound for F](grid_affine_distinct.md#lower-bound-for-the-large-split-prime-mass)
at this larger T. The replay checks its initial moments and log gap.
Dividing the Selberg upper bound by the survivor lower bound gives the
table. The replay inflates each probability by \(1+2^{-100}\) to
cover earlier removals in uniform sampling without replacement. The
smallest pool exceeds \(2^{332190440}\) and the table uses fewer than
three million draws. For an upper conditional probability v, success
by draw j is at most \(1-(1-v)^j\). The same argument allows changing
the cutoff up to the listed depth when each draw is uniform over
remaining eligible vectors, since the deepest pool is smallest.

## Checks

All 4,096 vectors at degree four and width 21 gave 3,365 cyclic
pairs and 346 proven primes. All 256 vectors at degree eight and
width 19 gave 205 cyclic pairs and eight proven primes. Each decision
agreed with a separate Smith normal form computation. At degree 128
and width 21, 26 of 32 seeded draws were cyclic. Two explicit controls
gave opposite decisions for \(2+z\) and \(2+z^2\). FLINT resultants
verified every norm, and substitution verified each recovered root.
These are reduced arithmetic checks. The prize-size bounds above
come from interval calculations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_full_norm.py
~~~
