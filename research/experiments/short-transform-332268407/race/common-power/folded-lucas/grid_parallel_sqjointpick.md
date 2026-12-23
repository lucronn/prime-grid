# Controlling the square multiplier on a certifiable sphere strip

On the sphere \(T=2\cdot3^{209592651}\), take any specified signed
cell \(t=r\bmod M\) with \(M=2^b3^h\le2^{1000000},\ b,h\ge1\),
r odd and \(r=1\bmod3\). For example,
[the complete cell at 1 modulo 162 is odd](grid_parallel_sqbranch.md).
The random construction below gives **134,217,728 positions** in the
chosen cell, sharing a deterministic primality proof procedure.
[Offline checks](grid_parallel_sqjointpick.py)

* The probability of issuing even one raw mark \(T-t^2=p s^2\) with
  \(s>2^{128}\) is below \(2^{-92}\). Outside this event all marked
  prime cores have **at least 100,001,032 decimal digits**.
* After removing positions with any prime factor through four million,
  the probability of issuing any composite raw mark on the whole strip
  is below **0.000737**. This uses the original mark directly.
* These are error probabilities per fresh attempt. A failed factor
  draw aborts the attempt. The bounds do not condition on success
  or estimate the abort probability. Nor do they guarantee a mark on
  the strip. The full cell's odd parity need not survive restriction.

## Draw and certificate

Put \(K=216697\). For each of K slots draw independently and uniformly
from the \(2^{509}\) integers of exactly 512 bits congruent to three
modulo four. Take the first certified prime \(\ell\) different from all
previous ones for which \(T-1\) is a nonzero quadratic residue. Abort
if a slot fails in \(2^{16}\) draws. Write F for the product of the
accepted primes. Join the prescribed cell to
\[
 t=(T-1)^{(\ell+1)/4}\bmod\ell
\]
at every accepted prime by CRT. Take a uniform start A in this
progression inside \([-\sqrt T/4,\sqrt T/4]\). Use
\[
 t_j=A+MFj,\quad n_j=T-t_j^2,\qquad 0\le j<2^{27}.
\]
There are more than \(H=2^{54149000}\) possible starts for every
accepted F. Indeed
\[
 2^{332196493}<T<2^{332196494}<2^{3\cdot511K}<F^3,\qquad
 F<2^{512K}.
\]
The full strip stays within \(|t_j|<\sqrt T/2\), so
\(3T/4<n_j<T\). Its labels are distinct since simultaneous opposite
coordinates would contradict \(t_j=1\bmod3\). All satisfy
\(n_j=5\bmod24\) and \(F\mid n_j-1\).

For a supplied base a check \(a^{n-1}=1\bmod n\) and
\(\gcd(a^{(n-1)/\ell}-1,n)=1\) at every accepted prime. Every prime
divisor is then 1 modulo F. As \(n<F^3\), a composite would be
\((uF+1)(vF+1)\) for positive u and v. Thus
\(uv<F,\ 1\le u+v\le F\), so \((n-1)/F\bmod F\) determines the sum
using F for zero. Subtract it and divide by F to obtain the product.
An integer quadratic discriminant check excludes the split. At a prime
a primitive root supplies a valid base. The
[four-way order tree](grid_radial_order_tree.md) gives a ceiling of
1,510,887,014 modular products for one base after changing the input
width. Efficiently obtaining the parity on these selected coordinates
remains open.

## Medium and large square multipliers

For the [raw circle mark](grid_parallel_sqfamily.md), Gaussian
factorization gives \(n=p s^2\) with p prime and \(v_p(s)\) even.
It suffices to bound all \(p s^2\) regardless of this last condition.
For each prime p there is at most one signed t on the sphere with
\(t^2+p s^2=T\), \(t=1\bmod3,\ s>0\). In the ring of integers of
\(\mathbf Q(\sqrt{-p})\), two ramifies and three splits because
\(p=5\bmod24\). The ideal of \(t+s\sqrt{-p}\) has the prime over two
and the full exponent at one of the two primes over three, since t
is a unit there. Conjugation and sign account for the choices.
[Class-order details](grid_parallel_sqjointmarks.md#removing-inherited-primes)

Let \(D=2^{20000000}\). For \(2^{128}<s\le D\), conditional on any F,
the probability that \(s^2\mid n_j\) is at most
\(\tau(s)(1/s^2+1/H)\). It is zero if s shares a prime with \(6F\).
Otherwise each prime power in the square modulus has at most two
roots, and the step is a unit. The elementary estimates
\[
 \sum_{s\le X}\tau(s)\le X(1+\log X),\qquad
 \sum_{s>X}\frac{\tau(s)}{s^2}\le\frac{2(2+\log X)}X
\]
follow by counting divisor pairs and partial summation. They give
a total below \(2^{-93}\) for the main term over the full strip.
The rounding cost \(2^{27}D(1+\log D)/H\) is below \(2^{-1000000}\).

For \(D<s\le U=2^{111000000}\) count t on the **entire** sphere,
before choosing the progression. The same root count gives at most
\[
 2\sqrt T\,\frac{2(2+\log D)}D+U(1+\log U)
\]
possible t. For \(s>U\) uniqueness contributes at most \(T/U^2\)
more since the core p is smaller than this. Their sum is below
\(2^{146098300}\).

Fix one such t and position j. Its \(n-1\) has fewer than \(2^{20}\)
distinct 512-bit prime divisors by size. Each slot must draw one of
these, an event of probability at most \(2^{16+20-509}\) even after
earlier slots. Then at most one start gives the chosen t. Thus its
probability at j is bounded by
\[
 2^{-473K}/H=2^{-156646681}.
\]
Summing this over t and j leaves a margin of 10,548,354 bits. This
step uses varying F across attempts. The conclusion for \(s>2^{128}\)
now follows, including the digit threshold from \(p>3T/(4\cdot2^{256})\).

## Small square multipliers after screening

Let \(C=4000000,\ Z=2^{200000},\ 1<s\le2^{128}\).
For an unremoved mark, all prime factors of s exceed C and
\(p>3T/(4\cdot2^{256})>Z\). Thus in addition to \(s^2\mid n_j\),
every prime through Z outside \(6Fs\) must miss the label.

For a prime \(\ell>3\) the number of roots of \(T-t^2\bmod\ell\) is
\(1+\chi(\ell)\) with \(\chi=(6/\cdot)\) of period 24. The product
of the miss fractions, omitting primes dividing \(6Fs\), has the
following explicit bound. Put \(\sigma=1+1/\log Z\).
For \(\ell>3,\ u=\ell^{-\sigma}\), the local miss fraction is at most
\[
 \frac{(1-u)(1-\chi(\ell)u)}{1-u^2}.
\]
This is one at an inert prime and at least \(1-2/\ell\) at a split
prime. Extend the product to all primes. Restoring the primes two
and three costs at most two. The inverse tail contributes at most
\(\exp(2.001\sum_{\ell>Z}\ell^{-\sigma})\). Using
\(\pi(x)\le1.25506 x/\log x\) by Rosser–Schoenfeld and partial
summation gives
\[
 \sum_{\ell>Z}\ell^{-\sigma}
 \le 1.25506\sigma\int_{\log Z}^\infty e^{-v/\log Z}\frac{dv}v
 \le 1.25506\sigma/e<0.462 .
\]
The first 120 terms give \(L(\sigma,\chi)>0.9\) after subtracting
\(2/120\) for the tail, since the periodic partial sums have absolute
value at most two. Also \(\zeta(\sigma)>\log Z\) by integration.
Omitting the primes of F and at most six distinct primes of s costs
at most \(\exp(2K/(2^{511}-2)+12/(C-2))<1.000004\).
The resulting density is bounded by
\[
 \frac{2\zeta(2)\exp(2.001\cdot0.462)}{0.9\log Z}\cdot1.000004 .
\]

To transfer this product to the interval of possible starts, use even
Bonferroni truncation through 200 and the actual product for the tail
comparison. The sum of strike fractions is below
\(2(2+\log(1+\log Z))<28\) by the
[elementary reciprocal estimate](grid_parallel_sqfamily.md#size-even-with-arbitrary-trial-primes).
The truncation therefore adds at most \(28^{201}/201!\). Each subset
of at most 200 trial primes has the predicted joint density with the
\(s^2\)-condition by CRT. Its rounding error is at most the number
of root classes divided by H. Summing all such errors over s and j
costs at most
\(2^{27+256}\cdot201(2Z)^{200}/H<2^{-1000000}\).
Here one factor of \(2^{128}\) bounds the number of s and the other
bounds the number of roots modulo \(s^2\).

The product plus the truncation is below 0.000068. For the main term,
with \(\omega(s)\) counting distinct prime factors, sum
\[
 \sum_{\substack{s>1\\\ell\mid s\Rightarrow \ell>C}}
 \frac{2^{\omega(s)}}{s^2}
 =\prod_{\ell>C}\left(1+\frac2{\ell^2-1}\right)-1
 \le \exp\left(\frac{4\cdot1.25506}{(C-1)\log C}\right)-1 .
\]
This last inequality follows by partial summation of \(1/\ell^2\).
Using the unrounded factors, charging every position and adding
\(2^{-92}\) for the other errors gives 0.000736041 as an upper bound.
No independence among positions is used.

## Checks

The replay counted all 12,047 marks on seven complete smaller spheres
at odd exponents 9 through 21, including 1,739 composite marks. It
checked uniqueness of the core location directly and counted circle
points for labels up to one million. Joining both roots at two
eligible small primes produced 1,604 visits to restricted labels.
There were 268 raw marked visits, of which 233 passed deterministic
order proofs. These counts include repeated visits under different
products F.

At the actual exponent and cell \(1\bmod162\), the first eight accepted
512-bit primes took 3,417 seeded attempts. Their product had 4,091
bits. A second modular expansion verified the required congruence at
three positions. The full K-factor product, the full strip and its
parity were not computed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointpick.py
~~~
