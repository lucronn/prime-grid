# A single coefficient for a group of prime-grid labels

Both first queries of the [power-of-two family](grid_translate_family.md)
use the same product of linear forms. Each reads **one coefficient**,
with a different final shift. The first two terms in each nonconstant
column have an explicit formula in terms of binary runs. The needed
term lies much farther out. Expanding the product in either order
gives an exponential number of nonzero coefficients. [Replay](grid_igusa_code.py)

The [binary halving circuit](grid_code_resultant.md) and
[lifted trace calculation](grid_code_inverse.md) both eliminate the
auxiliary variable. At the target index, the [carry calculation](grid_carry_window.md)
proves that an entire range of input weight pairs cancels in
the first product with sufficient degree.

## The coefficient

Take odd \(D=2m+1\ge3,\ q=2^D,\ N=q-1,\ K=(q-2)/3\).
Write \(L=2^r\) with \(2\le r\le D-2\). Use
\(T(x)=x+x^2+\cdots+x^{2^{D-1}}\), the absolute trace on the binary
field of size \(q\). Reduce powers of \(X\) modulo \(X^N-1\). Define
\[
 P(X,Y)=\prod_{T(u)=1}\big(1+Y\,T(X/u)\big).
\]
Frobenius permutes the inverse columns, so the coefficients are binary.
For \(c=1,3\) the initial parity on \(z=1+cL\bmod 4L\) equals
\[
 \boxed{ [X^K Y^{L-1}](1+Y)^{cL/4-1}P(X,Y). }
\]
The \(X\)-index has a simple pattern. Its set bits are exactly
\(1,3,\ldots,2m-1\). At prize size \(m=166096419,\ r=166096393\).
Alternatively \(P\) is the resultant in \(U\) of the sparse pair
\[
 1+T(U),\qquad U^{q/2}+Y\sum_{i=0}^{D-1}X^{2^i}U^{q/2-2^i}.
\]
The first polynomial is separable, and its roots have product one.

For \(a\ne0\), the number
\[
 w(a)=\#\{u:T(u)=T(a/u)=1\}
\]
is the weight of a length-\(q/2\) binary linear codeword with
coordinates \(T(a/u)\) indexed by \(T(u)=1\). Thus \(P(a,Y)=(1+Y)^{w(a)}\).
The binary Kloosterman sum at \(a\) equals \(4w(a)-q-1\) by expanding
the product of two signs \(1-2T(\cdot)\). Its negative is the trace
\(z_a\) of \(y^2+xy=x^3+a\). For \(x\ne0\) count solutions via
\(T(x+a/x^2)=T(x+\sqrt a/x)\), and use invariance under squaring.
Consequently the required residue is exactly
\(w(a)=-cL/4\bmod L\). The top binary binomial coefficient at
\(L-1\) detects this after the indicated shift.

By the [ordinary class-number and 3-torsion identities](grid_igusa_witt.md#from-class-numbers-to-the-filter),
the desired answer counts those parameters with \(3\nmid z_a\),
equivalently \(T(a^{1/3})=1\), modulo two. In this sum one can use
\(a^{1/3}\) itself since all its conjugate sums agree and \(D\) is
odd. Now \(a^{1/3}=a^{-K}\). Summing over the multiplicative group
selects exactly the coefficient \(X^K\), since \(N\) is odd.

## First and second terms in every column

For \(0<k<N\) let \(s\) be the number of ones in the \(D\)-bit
expansion of \(k\) and \(b\) the number of cyclic runs of ones. Then
\[
             [X^k]P=Y^s+(b\bmod2)Y^{s+1}+O(Y^{s+2}).
\]
In particular the alternating target starts with
\(Y^m+(m\bmod2)Y^{m+1}\). The column \(k=0\) has constant one
and its first positive term is \(Y^D\).

To prove this, write \(B=\{1/u:T(u)=1\}\). Its elementary symmetric
functions are given by
\(\prod_{\beta\in B}(1+\beta t)=1+T(t)\).
The logarithmic derivative times \(t\) gives the power sums
\[
 \sum_{j\ge1}t^j\sum_{\beta\in B}\beta^j
       =\frac{t}{1+T(t)}=\sum_{i\ge0} t^{2^i}\pmod{t^q}.
\]
Indeed \(T(t)(1+T(t))=t+t^q\). In the range 1 through \(N\)
a power sum is one exactly at powers of two. Extend the rule
cyclically modulo \(N\) with power sum zero at zero.

Each selection of \(s'\) columns gives an exponent that is a sum of
\(s'\) powers of two. Carrying cyclically reduces the number of terms
by one per carry. With a positive number of selections a carry never
leaves the empty multiset. The final set of bits therefore has size
\(s\) for nonzero \(k\) or \(D\) for zero. At the minimal size, use the
matrix with rows indexed by these bits \(i\) and entries
\(\beta^{2^i}\) over \(\beta\in B\). Its row Gram matrix is the identity
by the power-sum rule. The required sum is the sum of maximal minors
because a permanent equals a determinant in characteristic two.
Squaring that sum and applying Cauchy–Binet gives one.

At size \(s+1\) undo one carry, splitting a selected bit into two
copies of the preceding bit. Rotate indices so that bit 1 splits
into two copies of bit 0. There are now \(t=2\) copies if bit 0
was absent or \(t=3\) if present. All other bits form a set
\(I\subseteq\{2,\ldots,D-1\}\). For each \(\beta\) put
\[
   A_\beta=\beta(1+\sum_{i\in I}\beta^{2^i}),\qquad
   B_{i,\beta}=\beta^{1+2^i}.
\]
Write \(e_j\) for elementary symmetric sums over columns and
\(p_j\) for power sums. Products of column vectors below are entrywise.
For a fixed set of \(t\) columns for the repeated bit, the remaining
sum of minors squares to the determinant of \(I_{\rm id}+VV^t\),
where \(V\) consists of the removed columns on the remaining bit
rows. Compute instead \(\det(I_{\rm id}+V^tV)\).
In this symmetric matrix the non-involutive permutations cancel in
inverse pairs. Taking the square root and multiplying by the repeated
columns' \(\beta\)'s gives a factor \(A_\beta\) for a singleton and
\(\sum_i B_{i,\beta}B_{i,\gamma}\) for a transposition.

In the two-copy case the total is
\(e_2(A)+\sum_i e_2(B_i)=1\). Indeed \(e_2((\beta)_\beta)=1\),
\(p_1(B_i)=0\), and mixed contributions vanish by the power-sum
rule applied to \(2+2^i\) and \(2+2^i+2^j\) for distinct \(i,j\in I\).
In the three-copy case the total is
\[
 e_3(A)+\sum_i (e_2(B_i)+p_1(B_i^2 A)).
\]
This follows by selecting the singleton outside the transposed pair,
using \(p_1(A)=1,\ p_1(B_i)=0\). Newton's identity gives
\(e_3(A)=e_2(A)+1+p_3(A)\). The answer simplifies to
\(p_1((\beta^2)_\beta A)=0\), by the power-sum rule at \(3\) and
\(3+2^i\). Thus exactly the starts of runs contribute.

## Why explicit expansion fails at both ends

At degree \(m\) in \(Y\) the first-term rule alone gives at least
\(\binom{D}{m}\ge2^D/(D+1)>2^{332192810}\) nonzero \(X\) terms.
The same bound holds after either final shift since lower \(Y\)
degrees miss every column with \(m\) set bits.

Suppose instead that the \(Y\)-selection is performed first. Let
\(G_c(X)=[Y^{L-1}](1+Y)^{cL/4-1}P(X,Y)\) of degree below \(N\).
It evaluates to the weight-class indicator before the filter at three.
It is nonzero by ordinary Deuring existence, since \(z=1+cL\)
lies in the Hasse interval at the prize size.

There are fewer than \(2^{27}\) possible integer traces in this
class. For each trace put \(n=4q-z^2,\ x=\lfloor\sqrt{n/3}\rfloor\).
The sum of ordinary class numbers counts reduced forms of discriminant
\(-n\), allowing nonprimitive forms by multiplying up the coefficients.
Each leading coefficient \(a\le x\) permits at most
\[
       \sum_{t^2\mid\gcd(a,n)} t\,d(a/t^2)
\]
middle coefficients, where \(d\) is the divisor count. Indeed these
are roots of \(b^2=-n\bmod4a\) represented by \(-a<b\le a\).
For odd \(p^v\parallel a\), divisibility of \(n\) by \(p^v\)
gives \(p^{\lfloor v/2\rfloor}\) roots. A smaller valuation must
be even, say \(2j\), and gives at most \(2p^j\) by simple lifting.
For even \(a\) there are at most two choices at its 2-part after
projecting to \(2a\). Multiplying the local bounds gives the sum.

With \(H_t\) the harmonic sum through \(\lfloor t\rfloor\), summing
over \(a\) gives at most \(x H_x H_{\sqrt x}\) parameters, since
\(\sum_{b\le y} d(b)\le y H_y\). Now \(x<2^{m+1}\),
\(H_x<2^{27}\) and \(H_{\sqrt x}<2^{26}\). Thus \(G_c\) has fewer
than \(2^{m+81}\) nonzero evaluations. The number of nonzero
coefficients times the number of nonzero evaluations is at least
\(N\). To see this, take the span of all cyclic shifts of its
coefficient vector. The dimension is the number of nonzero
evaluations since \(X^N-1\) splits with distinct roots. A basis of
shifts covers all coordinates. Therefore even the folded indicator
has **more than \(2^{166096339}\) nonzero coefficients**. These
bounds concern explicit expansion. The isolated coefficient at \(K\)
remains the computational target.

## Replay

The literal product verified the two leading terms across all
676 columns for \(D=3,5,7,9\) (only the first term after the
constant at index zero). The full product for degrees through 7
also read 12 shifted answers. Cyclic convolution independently
matched 84 answers against direct factorization through \(D=15\),
including 19 ones. The folded polynomials at \(D=15,r=7\) had
16,148 and 16,556 nonzero coefficients among 32,767 possible
positions. One low-priority thread took about 0.16 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_igusa_code.py
~~~
