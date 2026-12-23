# Rank of the signed Dirichlet logarithm under binary splits

For the first [signed comparison](proth_cm58wraplogtrace.md), fix
the two elementary sign characters and vary the odd cyclic frequency.
Arrange the values in a matrix by separating the high and low bits
of the frequency index as evenly as possible. Any approximation to
this matrix with entrywise absolute error at most \(Q^{-s}\) has
complex rank greater than

* \(2^{27682679}\) for \(1+1/M\le s\le28\),
* \(2^{33219226}\) for \(2\le s\le28\).

Here \(M=332192807\) and \(Q=2^M\). After Fourier transformation,
**every balanced split of the coefficient bits**, including
interleaved ones, requires rank greater than \(2^{11419107}\)
even at twice the error. The bounds apply to each fixed twist by
a character of 3-power modulus, including the trivial twist.
They concern uniform approximation of the whole vector.
The cost of computing only the desired comparison remains open.
[Replay](proth_cm58wraplogdigit.py)

## The two frequency lengths

The parent modulus is \(D=3Q\). The units modulo \(2D\) have
coordinates given by the sign modulo three, the sign modulo four,
and the exponent x of 5 in the dyadic component. Explicitly put
\[
 \tau(n)=[n=2\bmod3],\qquad \sigma(n)=[n=3\bmod4],\qquad
 n=(-1)^{\sigma(n)}5^{x(n)}\bmod 2Q .
\]
Write \(N=Q/4\). The exponent x ranges from zero to \(2N-1\)
because \(v_2(5^{2^j}-1)=j+2\). The element \(1+D\) has both
sign bits zero and \(x=N\). Fix \(\alpha,\beta\) in \(\{0,1\}\).
All characters with those bits and \(\psi(1+D)=-1\) are
\[
 \psi_j(n)=(-1)^{\alpha\sigma(n)+\beta\tau(n)}
             \exp\!\left(\frac{2\pi i(2j+1)x(n)}{2N}\right),
                 \qquad 0\le j<N .
\]
In this first comparison the phase from \(u=1+2Q\) is constant
as j varies.

Take \(F_j=\log L(s,\chi\psi_j)\) on the Euler branch and define
the normalized Fourier coefficients
\[
 C_v=\frac1N\sum_{j=0}^{N-1}F_j e^{-2\pi i jv/N}
 =e^{\pi i v/N}
 \sum_{\substack{n=p^a,\ (n,6)=1\\x(n)=v\bmod N}}
 \frac{(-1)^{\alpha\sigma(n)+\beta\tau(n)+\lfloor x(n)/N\rfloor}
       \chi(n)}{a n^s}.
\]
The second equality follows by summing the geometric progression
in j. The condition is \(n=\pm5^v\bmod Q\).

Let \(u_v\) be the unique integer in \((0,Q/2)\) representing that
pair of residues. The map from v to \(u_v\) is bijective onto
the odd integers in this interval. Retain the single term at
\(n=u_v\) if present and call it \(b_v\), otherwise set \(b_v=0\).
The other possible n are \(\ell Q\pm u_v,\ \ell\ge1\), so
\[
 |C_v-b_v|\le Q^{-s}\sum_{\ell\ge1}
          ((\ell-1/2)^{-s}+\ell^{-s})
       = 2^s\zeta(s)Q^{-s}.
\]
In particular \(|b_v|=u_v^{-s}\) for primes above three.

## Matching primes across an arbitrary bit split

Split the \(M-2\) bits of v into two sets whose sizes differ by
at most one. Use the first for the row and the other for the
column. View their images as integers with zeros in the omitted
positions, so the full index is their sum.

Choose \(Y=2^B\) with \(Y^2<Q/2\). Mark the cell of each prime
\(3<p\le Y\). For any fixed row or column containing t marked
cells, their \(t(t+1)/2\) unordered pair products are distinct,
including the squares, by unique factorization. All are below
\(Q/2\), so their exponents modulo N are also distinct. Each
exponent is the sum of the two corresponding cell indices.
With k bits free there are at most \(3^k\) sums, since every bit
contributes zero, one or two times its place value before carries.
As \(k\le M/2\), this gives \(t<2\cdot3^{M/4}\).

For the contiguous split the free bits form a single run on
each side. Now there are fewer than \(2^{k+1}\) sums since the
varying part is an integer in \([0,2^k-1]\) times one fixed
power of two. Hence \(t<2\cdot2^{M/4}\).
In both cases write the bound as \(t<2\cdot2^c\), using
\[
 c=\lceil317M/800\rceil\quad\text{for arbitrary cuts},\qquad
 c=\lceil M/4\rceil\quad\text{for contiguous cuts}.
\]
The first uses \(3^{200}<2^{317}\).

There are at least \(2^{B-2}/B\) marked cells at the sizes below.
Indeed \(\binom{Y}{Y/2}\ge2^Y/(Y+1)\) and its prime-power
contribution at each prime is at most Y by the factorial valuation
formula. Thus \(\pi(Y)\ge(Y-\log_2(Y+1))/B\), sufficient after
discarding 2 and 3. Greedily taking a cell and deleting its row
and column removes fewer than \(4\cdot2^c\) cells at each step.
A matching of size \(m=2^h\) exists if
\[
                  h\le B-4-\operatorname{bitlength}(B)-c .
\]

## Why the cross entries enforce high rank

Use the matched rows and columns in matching order, with primes
\(p_i\) on the diagonal. Let A be the restriction of an arbitrary
approximation with entrywise error at most \(2Q^{-s}\). Then
\[
 |A_{ij}-b_{ij}|\le\nu,\qquad \nu=(M+2)(2/Q)^s ,
\]
by \(\zeta(s)\le1+1/(s-1)\le1+M\).

For \(i\ne j\), adding the two cross indices gives exactly the
sum of the diagonal indices. Thus
\(u_{ij}u_{ji}=\pm p_i p_j\bmod Q\).
If both cross leading terms are nonzero, the two representatives
are prime powers greater than one. Equality over the integers
to \(p_i p_j\) would force the representatives to be those
same two primes, impossible since all four cells are distinct.
Consequently \(u_{ij}u_{ji}\ge Q-p_i p_j>Q/2\), giving
\[
 |A_{ij}A_{ji}|\le (2/Q)^s+2\nu+\nu^2\le4\nu .
\]
This bound also covers a vanishing leading term. Meanwhile
\(|A_{ii}|\ge Y^{-s}-\nu\).

If \(16m\nu Y^{2s}<1\), then \(|A_{ii}|^2>Y^{-2s}/4\)
exceeds the sum of the cross bounds in every row. The entrywise
product \(A\circ A^{\mathsf T}\) is strictly diagonally dominant
and has rank m. Expanding a rank-r decomposition of A twice gives
at most \(r^2\) rank-one terms in this product, so \(r\ge2^{h/2}\).
Since \(M+2<2^{29}\), the sufficient condition is
\[
                      s(M-2B-1)>h+33 .
\]

The replay checked both integer inequalities. The supply margin
is the right side minus h in the matching condition. The last
column uses s equal to the stated lower bound, rounding down
\(1+1/M\) to one.

| Cut | Lower s | B | h | Supply margin | Dominance margin |
|---|---:|---:|---:|---:|---:|
| Arbitrary | \(1+1/M\) | \(\lfloor9M/20\rfloor\) | \(\lceil M/20\rceil\) | 1,245,690 | 16,609,606 |
| Arbitrary | \(1+1/M\) | \(\lfloor93M/200\rfloor\) | \(\lfloor11M/160\rfloor-40\) | 8 | 415,248 |
| Contiguous | \(1+1/M\) | \(\lfloor5M/12\rfloor\) | \(\lfloor M/6\rfloor-40\) | 8 | 8 |
| Contiguous | 2 | \(\lfloor9M/20\rfloor\) | \(\lfloor M/5\rfloor-40\) | 8 | 6 |

## Transfer to the original character values

Write \(N=UV\), with U and V the balanced powers of two.
Take \(j=j_0+Vj_1\) and \(v=v_0+Uv_1\), where
\(0\le j_0,v_1<V\) and \(0\le j_1,v_0<U\). The Fourier phase is
\[
 e^{-2\pi i jv/N}
 =e^{-2\pi i j_1v_0/U}\,
  e^{-2\pi i j_0v_0/N}\,
  e^{-2\pi i j_0v_1/V}.
\]
Start with a rank-r approximation to the matrix of \(F_j\)
on axes \(j_1,j_0\), with error at most \(Q^{-s}\).
The outer factors perform normalized axis transforms, which
preserve rank bounds and cannot increase maximum entry error.
Between them the middle factor multiplies entrywise.

Replace this middle factor by the first
\(t=\lceil sM\rceil+6\) terms of its Taylor expansion. Its matrix
rank is at most t because each term separates in \(j_0,v_0\).
The remainder is at most \((2\pi)^t/t!\le2^{-t}\) by the real
integral remainder along the imaginary axis and
\(t!\ge(t/e)^t\). The input after one normalized axis transform
has entries of magnitude at most
\(\log\zeta(s)+Q^{-s}<64\).
Thus replacing the phase adds at most \(Q^{-s}\) error. The
result approximates the contiguous coefficient matrix to
\(2Q^{-s}\) and has rank at most rt. It follows that
\(r\ge 2^{h/2}/t\). For \(s\le28\) we have \(t<2^{34}\),
giving the stated bounds.

## Reduced checks

* At exponents 10 through 16 the replay considered every balanced
  split up to transposition. All 4,643 splits passed integer
  diagonal-dominance checks at \(s=2\), covering 79,155 rows.
  It used \(B=\lfloor9M/20\rfloor\) at each reduced M. Scaling
  by \(Q^2\), the tail plus allowed error is less than nine.
  Each diagonal lower bound was \(\lfloor Q^2/p^2\rfloor-9\).
  Cross upper bounds were nine plus \(\lceil Q^2/u^2\rceil\)
  if a leading term existed. At exponent 16 matching sizes
  ranged from 21 to 29.
* Direct FLINT character evaluations agreed with 64 FFT log
  values within \(1.95\cdot10^{-16}\). The replay checked
  51,264 coefficients against their individual prime-power terms,
  including a twist modulo nine. The largest scaled tail was
  4.728 or less against the bound \(2\pi^2/3\).
* A separate two-axis transform with 40 Taylor terms agreed with
  the direct transform within \(1.44\cdot10^{-17}\) at all
  tested splits. These numerical controls used \(s=2\).
  The rank argument uses exact inequalities.

The replay used 0.4557 internal CPU seconds, 1.37 seconds elapsed
and 80,232,448 peak resident bytes on one low-priority CPU thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogdigit.py
~~~
