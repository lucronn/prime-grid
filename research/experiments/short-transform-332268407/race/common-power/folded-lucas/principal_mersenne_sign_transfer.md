# Exact Mersenne flip counts by a three-state transfer

For an odd prime p at least five and \(M=2^p-1\), let \(w\) count binary ones.
In the [linear sign calculation](principal_mersenne_sign_linear.py) orient by
odd weight and keep x when \(w(x)\) and \(w([3x]_M)\) have different parity.
Rotations and complementation preserve this flip. The exact number of
retained orbits on \(1\le x<M\) is
\[
 \boxed{N_p=\frac{M-a_p}{4p},\qquad
    a_0=2,\quad a_1=1,\quad a_n=a_{n-1}-2a_{n-2}.}
\]
It is always odd. Computation uses \(O(\log p)\) arithmetic operations
on integers of \(O(p)\) bits, or on \(O(b+\log p)\) bits for the lowest
b output bits. The full total agrees with the prime prediction for every
candidate. The compositeness information lies in the extra restriction
to nonunits. [Replay](principal_mersenne_sign_transfer.py)

## Cyclic carry

Use all p-bit words including both 0 and M. For an odd positive
multiplier v coprime to M, carry c and input bit b, set
\(vb+c=2c'+y\) with y a bit and \(0\le c,c'<v\). Add
\((-1)^{b+y}z^b\) to entry \((c,c')\) of \(T_v(z)\).
Following the bits from low to high and closing the carry makes the
output \(vx-c_0M\). This is unique for each x, with endpoints
\(0\mapsto0,\ M\mapsto M\). For other x it is the ordinary residue.
The two endpoint words have positive sign. Therefore
\[
 S_p(z)=\operatorname{tr}\prod_{i=0}^{p-1}T_v(z^{2^i})
     =\sum_{x=0}^M (-1)^{w(x)+w(y(x))} z^x .
\]
There are \((2^p-S_p(1))/2\) flipped words. Every nonzero proper
word has \(2p\) signed rotations, since its rotation period divides
p and no odd-length word is a rotation of its complement. For v equal
to three,
\[
 T_3(z)=\begin{pmatrix}1&z&0\\-1&0&-z\\0&1&z\end{pmatrix}.
\]
At one its characteristic polynomial is \((X-1)(X^2-X+2)\).
The conjugate roots \(\alpha,\bar\alpha=(1\pm i\sqrt7)/2\) of the
quadratic give \(a_p=\alpha^p+\bar\alpha^p\) and the displayed formula.
The recurrence modulo eight alternates between three and one from
index three. Thus \(M-a_p=4\bmod8\) for odd p at least five.
The prime prediction is the negative Jacobi bit of 3, also one since
\(M=7\bmod12\).

As \(|a_p|\le2^{1+p/2}\), the retained fraction among the
\((M-1)/(2p)\) orbits differs from one half by at most
\((1+2^{1+p/2})/(2(M-1))\).
At p equal to 23 there are 91,237 flip orbits. Of those 1,931 have
a nontrivial gcd. The total and the nonunit count are both odd.

## Uniform cancellation on progressions

For \(v=3\), every \(|z|=1\) satisfies
\[
 |S_p(z)|<6\cdot 2^{3p/4}.
\]
The same bound applies to the signed total on **any** residue class
modulo any positive integer, by averaging against roots of unity.

For the proof put \(A(z)=T_3(z)T_3(z^2)\cdots T_3(z^{16})\).
The squared Frobenius norm is \(c_0+2\sum_{j=1}^{10}c_j\cos(j\theta)\)
for \(z=e^{i\theta}\), with coefficients
\[
 (96,-9,-10,9,-4,-1,10,-3,-8,-5,6).
\]
They follow by grouping the 32 five-bit inputs at each of three
starting carries by ending carry, then adding autocorrelations of the
signs within each of the nine entries. Substitute \(2t-1=\cos\theta\)
and use the Chebyshev recurrence. The degree-ten Bernstein coefficients
of this polynomial on the four equal subintervals of \([0,1]\) have
maximum \(10549/60<176\). The replay checks this with integer arithmetic.
The Bernstein basis is nonnegative and sums to one. This bounds
\(\|A(z)\|_2\) by \(\sqrt{176}<2^{15/4}\).
One step has operator norm at most two from its row and column
absolute sums. For \(p=5b+r,\ 0\le r<5\), the trace is bounded by
\(3\cdot 2^r\cdot176^{b/2}\), as claimed.

For all screened inputs \(335544235\le p\le500000000\), write k for the
number of distinct prime divisors. Every prime divisor exceeds \(2^{29}\)
since it equals \(1\bmod 2p\), so \(k<p/29\). On unit words the
signed total is at most \(6\cdot2^{3p/4+k}\) by inclusion-exclusion on
the k primes. Since \(\varphi(M)\ge M(1-k/(2p+1))>2^{p-1}\),
the flip density on units differs from one half by less than
\(2^{3-25p/116}\).

For a composite let q be the smallest prime divisor. If \(q\le2^{p/5}\),
the density on nonzero nonunit words differs from one half by less than
\(2^{9-p/20}\). Indeed inclusion-exclusion using the nonempty subsets
gives the same signed bound plus two for the endpoints. There are at
least \(M/q-1\) such words. Write \(x=\log_2 q\); then \(k<p/x\), and
convexity on \([29,p/5]\) gives \(x+p/x\le p/5+5\).
Thus selecting the flip words in this regime gives exponentially
little change to the chance of finding a nonunit by uniform sampling.
Deterministic orderings can behave differently.

## A distinction between total and restricted transfers

Consider the actual mask
\[
 D(x)=[\gcd(x,M)>1]\,[w(x)+w([3x]_M)\text{ odd}]
 \qquad(0<x<M)
\]
with zero at both endpoints. Suppose M is composite with smallest
prime divisor \(q\le2^{p/5}\), in the same screened range.
Group the low \(h=\lceil\log_2 q\rceil\) bits as row indices and the
remaining bits as column indices. Over every field this matrix has
rank at least \(\lfloor p/32\rfloor\). In particular any pointwise
linear word transfer reading bits in order must have at least
10,485,757 states at this cut, or 3,239 states for a cyclic trace.
For an open transfer the low and high parts contract through a vector
of the cut dimension. For a closed transfer the trace contracts two
matrix indices, so its rank bound is the square of the state count.
Direct computation of just the final parity remains open.

**A carry-isolated toggle.** Take \(a=q\) if \(q=3\bmod4\), otherwise
\(a=3q\), and write \(3a=2^t+r,\ 0<r<2^t\). Then \(r=1\bmod4\),
\(a<2^t,\ t\le h+3\). Set \(K=a(2^t+1)\). Its weight is even.
The three disjoint pieces of
\(3K=2^{2t}+(r+1)2^t+r\) have total odd weight because \(w(r+1)=w(r)\).
Thus K is a multiple of q toggling the flip when concatenated without
overlap in either word. Both K and \(3K\) fit within \(2h+7\) bits.

**An identity minor.** Let \(L=\lfloor p/32\rfloor\),
\(w_0=2\lceil\log_2 p\rceil,\ T=2^{w_0}\).
For column j with \(0\le j<L\) set \(b_j=[-j2^{-h}]_q\).
Choose an index \(0\le u<T\) and optional toggle \(\epsilon\in\{0,1\}\).
The word in row i of this column is
\[
 x_i=i+2^h(b_j+qu)+\epsilon\,2^{2h+w_0+2}K,\qquad 0\le i<L .
\]
The two parts and their triples do not overlap, and
\(4h+w_0+9<p\), so there is no end-around carry. Only row j
is divisible by q. For a prime divisor \(s>q\), fixed row \(i\ne j\)
and toggle choice, at most \(T/s+1\) indices u give a multiple of s.
Exclude these for both toggle choices. The excluded fraction is below
\[
 2L\left(\sum_{\substack{s\mid M\\s>q,\ s\ \mathrm{prime}}}1/s+k/T\right)
 \ \le\ 2L\left((1+\log k)/(2p)+1/(29p)\right)<1 ,
\]
using the separation of prime divisors in the progression \(1\bmod2p\).
Choose a surviving u, then choose the toggle to make row j flip.
Every other row is a unit. These L columns give the required identity.

## Checks

The replay compared the transfer with rotation enumeration at multipliers
3, 5, 7 and 11 for each prime exponent from 5 through 23.
It also checked 1,434 progression sums, every odd toggle input from 3
through 16,383, and literal identity minors of size 439, 167 and 300 at
exponents 73, 83 and 113. Independent scalar trace doubling and FLINT
matrix powers modulo \(4p\,2^{128}\) gave these low 128 bits of \(N_p\).

| p | Hexadecimal |
|---:|---|
| 335545417 | 322630d657e48944d9ba6f84b480a239 |
| 335546531 | 42a16c3db28dc8b5df6f6c48432f159d |
| 335550647 | 369e071b3454e47457ad32d8b8c5cca5 |
| 335564927 | ffe292c250e351cca7b03b1cf147c0f5 |
| 337223773 | 7a76d4fe3d10038367509aa3698b5ec1 |

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_sign_transfer.py
~~~
