# Exact group counts from one finite-field series

One 30-bit residue gives the **number** of Mersenne primes in
any selected group of odd exponents from 3 through 536,903,677.
The same series serves every group. The construction uses 29
squarings and two products with multiplicative indexing, or a
single inversion and product. Generating the series explicitly
remains exponential in the largest exponent. The direct tests
won on the small inputs.

This gives an alternative to the [group parity](grid_inspector_mersenne_packet.md)
readout. On its 2,328,329 labels, use the same 22-query tree,
asking if each count is positive. Continue into a queried half
when it is nonempty and the other half otherwise. This succeeds
whenever a prime exists in those labels, including groups with
a positive even count. The independent model in that calculation
gives 54.15889098% for this event. The twenty-two answers can
be thresholded to bits if a count evaluator is available.
[Replay](grid_inspector_mersenne_foldsum.py)

## A weight that works throughout the exponent interval

Use the prime
\[
        Q=2^{29}+2^{15}+1=536903681,\qquad
        \lambda(n)=\frac{n^{Q-1}-1}{Q}\bmod Q \quad(Q\nmid n).
\]
The division is exact, and multiplication modulo \(Q^2\) proves
\(\lambda(ab)=\lambda(a)+\lambda(b)\). The replay checks Q by
trial division. The order of two modulo Q is 116, since
\(2^{58}=-1\) and \(2^4\ne1\) there. Further,
\(2^{116}=1+131072Q\bmod Q^2\).

For \(p=116k+r\) with r odd between 1 and 115, put \(a=2^r-1\).
Then \(M_p=2^p-1\) is a unit modulo Q and
\[
     \lambda(M_p)=\lambda(a)-131072\,k(a+1)/a \pmod Q.
\]
Indeed \(\lambda(a+Qb)=\lambda(a)-b/a\bmod Q\).
Each of these 58 affine functions vanishes at exactly one k
modulo Q. Taking its least nonnegative solution and converting
back to p, the smallest five values are
\[
  1,\quad536903679,\quad536920065,\quad1519575259,\quad2572158797 .
\]
The replay checks the formula and all 58 zeros directly. This proves
nonvanishing throughout the stated interval using only small powers.
For instance the weights at 332,237,683 and 449,999,947 are
137,126,037 and 84,266,122 respectively.

## Two products after squaring

For ordinary series with zero constant coefficient, use Dirichlet
convolution
\[
       [z^n](F\star G)=\sum_{ij=n}F_iG_j .
\]
Its unit is z. Write \(Z_n=1\) on odd integers coprime to Q,
zero elsewhere, and \(A_n=\lambda(n)Z_n\), defining the product
to be zero off the support. Both inputs have rational ordinary
generating functions. In particular
\[
 Z=\frac{z}{1-z^2}-\frac{z^Q}{1-z^{2Q}},\qquad
 A=\sum_{\substack{1\le j<2Q\\ j\ {\rm odd},\ j\ne Q}}
 z^j\left(\frac{\lambda(j)}{1-z^{2Q}}
          -\frac{2z^{2Q}}{j(1-z^{2Q})^2}\right).
\]
The latter formula follows by stepping by \(2Q\) in the weight.

Set \(X=Z^{\star 2^{29}}\), \(Y=Z^{\star 2^{15}}\) and
\[
                   B=(X\star Y)\star A.
\]
All powers here are for Dirichlet convolution. Saving Y on
the way to X gives the claimed operation count. Over the field
of Q elements the Qth power of Z has support on the Qth powers
of its support indices, by Frobenius. Thus at indices below
\(3^Q\), \(Z^{\star Q}=z\) and \(X\star Y\) is the inverse of Z.
Each target \(M_p\) is below that cutoff.

Let \(L_{\ell^j}=\lambda(\ell)\) for odd primes \(\ell\ne Q\)
and \(j\ge1\), and zero elsewhere. Complete additivity gives
\(Z\star L=A\): each prime of multiplicity e contributes its
weight e times. Consequently \(B=L\) through the cutoff.

A Mersenne number here is seven modulo eight, excluding an even
power. For odd \(j>1\), writing \(M_p=b^j\) would give an odd
divisor \((b^j+1)/(b+1)>1\) of \(2^p\). Thus the only possible
prime powers are primes. For a set S of allowed exponents,
\[
 \boxed{\quad
  [z^0]\ B(z)\left(\sum_{p\in S}\lambda(M_p)^{-1}z^{-M_p}\right)
       =\#\{p\in S:M_p\text{ prime}\}\pmod Q.\quad}
\]
This final extraction uses ordinary multiplication. Since the
whole exponent interval contains fewer than Q odd integers,
the least nonnegative residue gives the integer count exactly.

One can restrict Z and A to indices \(1,7\bmod8\). At every
prime dividing an odd-exponent Mersenne number, two has odd
order and is therefore a quadratic residue. Every divisor is
then \(1,7\bmod8\), so none of the inputs contributing to the
requested indices change. Other coefficients can change.

## Acquisition cost and controls

The input weight has an inexpensive target formula, but recovering
the prime-power series from it still needs the inversion. On a
dense prefix through N, a literal product visits \(O(N\log N)\)
index pairs and uses \(O(N)\) field elements. At the first eligible
exponent 332,192,831 the unrestricted odd-index array alone has
\(2^{332192830}\) slots. The restriction to two classes modulo eight
halves that count. The small number of products measures algebraic
depth and gives no practical runtime bound for sparse extraction.

The replay compared every coefficient at indices 1 through 131,071
with a sieve and independent prime-power expansion, including 12,353
odd prime powers. A second calculation inverted Z by forward
substitution and made just the final product. It agreed at all
indices. Both the full and restricted folds gave the correct
integer counts for all 256 subsets of the eight odd exponents
3 through 17. The independent labels used trial division of the
exponents followed by Lucas–Lehmer.

| Reduced computation | CPU ms |
|---|---:|
| Shared table of odd weights | 161.886 |
| Full fold after table construction | 34.367 |
| Restricted fold after table construction | 21.846 |
| Forward substitution and final product after table construction | 15.995 |
| Ordinary prime sieve through 131,071 | 0.244 |
| Eight direct Mersenne decisions, average of 1,000 runs | 0.00618 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_foldsum.py
~~~
