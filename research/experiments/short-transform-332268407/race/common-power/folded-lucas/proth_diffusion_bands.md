# Which requests disappear against the actual first row?

At multiplier 29, **one entire class contributes one** for every
odd exponent \(m\ge9\), including 332,192,807. This is the class
with gap nine defined below. Its sole contributing path needs
a digit \(2^{m-3}-1\). Omitting large digits can therefore change
the result even after all other paths in the same class have
been included. There are up to 77 remaining pairs of indices to
evaluate. Each pair still stands for a sum of many terms.
[Replay](proth_diffusion_bands.py)

Across the full archive the initial band of upper costs contributes
zero on every interval, apart from the separately evaluated empty
path. This removes a submatrix of rank \(2^{166096398}+1\) from
the calculation. Its rank is a size measure of that representation.
The cost of finding a prime depends on the other bands.

## Exact response of every upper path

Use \(b=m-3\) even, \(M=2^{b-1}\), height limit \(H<3M\) and the
[exact section recurrence](proth_diffusion_sections.md).
At the split after the first level, name the upper digits \(d_j\)
starting at level two. Define
\[
 x=\sum_{j\ge0}2^j d_j,\qquad A=\sum_{j\ge0}4^j d_j,\qquad
 x_j=d_j+2x_{j+1},\quad d_j\subseteq 2x_j+1 .
\]
The subset denotes inclusion of binary set bits. The number of
such paths modulo two is \([T^A]D_x(T)\) in the
[upper polynomial](proth_eta_split.md). Here \(x\le A\).
These are all digits, including the nonbinary choices omitted
from the [binary upper calculation](proth_diffusion_binary_cut.md).

At transformed index \(u\le H\) the first row receives column
\(EM-2x\) and height \(p=uM-4A+x\). Take a power of two \(E>H\).
Equivalently in the [inverse series](proth_eta_paths.md), the
last digit has to be \(2y\) with
\[
 y=uM-4A+x-\sigma,\qquad
 z=y+2x=uM-4A+3x-\sigma,\qquad \sigma=4^a,\ a\ge0 .
\]
Its Lucas condition is \(y\subseteq 2y+2x=y+z\).
This holds exactly when \(y\ge0\) and \(y\,\&\,z=0\), since
the first carry would erase a set bit of \(y\). Here both are
less than \(EM\), so when disjoint their sum is also below \(EM\).
Thus the upper test is sufficient even at the finite column.
Only \(4A-x\le HM\) can matter, hence \(A\le HM/3<M^2\).

For \(x=0\) the only path gives the already computed
[square labels](proth_diffusion_sections.md).
Otherwise put \(k=\nu_2(x),\ x=2^k n\). At each of the first
\(k\) positions write \(x_j=2^{k-j} n_j\). The subset condition
and evenness force
\[
 d_j=2^{k-j+1}a_j,\quad a_j\subseteq n_j,\quad
 n_{j+1}=n_j-2a_j>0 \text{ odd}.
\]
Hence \(A\ge4^k,\ 2^k\mid A,\ 2^k<M\). For disjointness
\(\sigma=2^k\) is forced. Otherwise the lowest bit of \(y\)
also occurs in \(z\). Odd \(k\) therefore contributes nothing.

For even \(k\) form the two bands and their low residues
\[
 d=\left\lceil(4A-x+\sigma)/M\right\rceil,\qquad
 e=\left\lceil(4A-3x+\sigma)/M\right\rceil,\qquad
 y_0=y\bmod M,\quad z_0=z\bmod M.
\]
The low residues are independent of \(u\). If they share a one
the whole response vanishes. Otherwise \(1\le e\le d\le3e\),
where the last inequality follows from \(A\ge x\).
The remaining test is
\[
 u\ge d,\qquad (u-d)\,\&\,(u-e)=0.                               \tag{1}
\]
Write \(\delta=d-e\) for the gap. With
\(C(T)=\sum_{l\ge0} T^{2^l-1}=1+TC(T)^2\), the entire response
in the transformed variable is
\[
 T^d C(T)^{\delta}=T^e L(T)^{\delta},\qquad
 L(T)=T C(T),\quad L^2=L+T.                                     \tag{2}
\]
Indeed the coefficient at \(u=d+v\) is
\(\binom{2v+\delta}{v}\bmod2\) by the Catalan expansion.
Over the integers the coefficient for positive \(\delta\)
is this binomial minus twice
\(\binom{2v+\delta-1}{v-1}\), and at \(\delta=0\) the
central binomial is even for \(v>0\). Lucas gives (1).
One can therefore add responses as two polynomials multiplying
\(1,L\), then substitute \(T=\Delta(q)\).

### The entire low-cost band

If \(0<4A-x<M\), its valuation is \(k\), so adding \(\sigma\)
leaves it at most \(M\). This forces \(d=e=1\).
The result is either zero or \(T\). The latter becomes the sum
of positive odd squares under substitution, with **no** coefficients
at \(h=2+3i\). Thus the whole band vanishes on every interval of
the archive before any sieving.

## One explicit large rank inside that zero band

At fixed \(k\ge2\) put \(n=2r+1,\ 0\le r<2^{k-1}\) and restrict
to \(A=4^k+2^{k+1}w,\ 0\le w<2^{k-1}\).
After the first \(k\) choices above, the remaining radix-four
weight must equal one because it is positive and \(A<2\cdot4^k\).
Thus \(n_k=1\) and \(w=\sum_{j<k}2^j a_j\). The parity matrix is
\[
 [T^{4^k+2^{k+1}w}]D_{2^k(2r+1)}(T)=[X^w]H_r(X).
\]
Here \(H_r\) is the [merged Catalan basis](../tower-rank/merged.md)
since each step subtracts \(a_j\) from the current \(r\)
with \(a_j\subseteq2r+1\). A nonzero choice at a later step
would exceed the precision. The product formula there changes
the rows by a unit triangular operation to series with strictly
increasing leading orders \(2r-\operatorname{popcount}(r)\).
The last one below \(2^{k-1}\) occurs at \(r=2^{k-2}\). Hence
the exact binary rank is \(2^{k-2}+1\).

At \(k=b/2-2=166096400\) we have
\(4A-x<8\cdot4^k=M\). All these terms vanish after the actual
first row and projection. This gives an explicit example of why
rank before evaluation can overstate the work required for a
specific answer.

### A direct minimum-path proof

There is also a combinatorial reason for the leading term of
each original row, independent of the product formula. For odd
\(n\) let \(P(n)\) sum \(2^j-1\) over the top positions \(j\) of
runs of ones, indexing from zero. For any admissible
\(n'=n-2a>0,\ a\subseteq n\),
\[
 2(a+2P(n')-P(n))=\sum_{j\in E}(2^j-2),                         \tag{3}
\]
where \(E\) consists of the transition positions in the binary
expansion of \(n'\) beyond the mandatory run starts of \(n\).
Count transitions from a zero below position zero and through
the final transition to zero.

To see this, view \(a\) as the set of negative signs on the
powers in \(n\). The borrow entering each bit equals the sign
flag of the preceding occupied bit, initially zero. The bit
written is the input bit XOR this borrow. A transition immediately
following a zero is therefore forced exactly at every run start
of \(n\). After an occupied position its sign chooses the next
transition freely, subject to final borrow zero, or equivalently
an even total number of transitions. If \(B(n)\) denotes the
run starts, \(2P(n)=n+\sum_{j\in B(n)}(2^j-2)\) by summing each
run. Also \(2P(n')+\sum_{j\in B(n')}(2^j-2)\) sums the transition
weights at both ends of its runs. This gives (3).

All extra positions cost strictly except position one, which
costs zero and uniquely fixes the parity. The minimizing step
reduces the number of runs to half rounded up and sends a single
run to one. Iterating proves that the minimum \(w=P(n)\) is
unique whenever it fits, and gives the corresponding path.

## Evaluating the large-gap edge at multiplier 29

The [singleton mask](proth_diffusion_scalar.md) adds the responses
at \(u=5,21,29\). There are 309 formal pairs with
\(1\le e\le d\le29,\ d\le3e\). Their high tests alone give

| Passing indices | Pairs |
|---|---:|
| None | 186 |
| 5 | 7 |
| 21 | 29 |
| 21 and 29 | 26 |
| 29 | 61 |

Thus 97 pairs could change the output, before testing the
upper paths. For \(M\ge32\), gaps 10, 11 and every gap above
16 vanish, and gap 9 has **exactly one** contributing path.

First \(x\le29M/3\). At \(x\ge8M\) the first digit
\(d_0\le2(x-8M)+1\), since \(d_0\le x<16M\) must be a submask
of \(2x+1\). Hence \(A\ge2x-d_0\ge16M-1\), impossible.
Also \(\delta\) is either the floor or the ceiling of \(2x/M\).
For gaps 9 through 11 only \(4M<x<6M\) requires analysis.

Set \(x=4M+r\) and \(d_0=2r+1-g,\ g\ge0\) by the subset
condition. Let \(A_1\) be the radix-four sum after removing the
first digit, with the remaining digits reindexed from zero.
Then \(x_1=(x-d_0)/2\) and
\[
 A=8M-1+g+4B,\qquad B=A_1-x_1\ge0.
\]
If \(g\ge r\), then \(A\ge8M+r-1\).
Otherwise \(l=(r+1-g)/2\) lies between 1 and \(M\).
Now \(x_1=2M-l\), and \(d_1\subseteq2x_1+1\) with
\(d_1<2M\) gives \(d_1\le2M-2l+1\).
So \(B\ge 2x_2=x_1-d_1\ge l-1\).
In either case \(A\ge8M+r-2\), and
\[
                  4A-3x+\sigma\ge20M+r+\sigma-8.
\]
Thus \(e\ge20,\ d\le29\), forcing any such gap to equal nine,
with \((d,e)=(29,20)\) and \(r\le7\).
Then \(4g+16B+\sigma-4\le3r\) requires \(g<r\), since
\(g=r\) is impossible by parity, and \(B=0\), since positive
\(B\) is at least two. Therefore \(d_1=x_1\) and all later
digits vanish.

Testing the seven offsets, including the low disjointness
condition, leaves \(r=7,g=6\). These small checks are independent
of \(M\ge32\): the two low residues are
\(M+r-L,3r-L\) with \(L=4g+\sigma-4,\ r<L\le3r\).
Only the low five bits of the first can overlap the second.
The test \(d_1=x_1\subseteq2x_1+1\) requires \(x_1\) all ones,
hence \(x_1=2M-1\) in this range. The surviving data are
\[
 (d_0,d_1)=(9,2M-1),\quad x=4M+7,\quad A=8M+5,\quad
 \sigma=1,\quad (y,z)=(M-14,9M)
\]
at \(u=29\). They give one at the desired coefficient.
The other gaps can still cancel it.

### What a bounded digit calculation misses

If all upper digits are bounded by \(K\), expanding the square
gives \(x^2\le3KA\) since the lower binary sum below \(j\) is
at most \(K(2^j-1)\). For \(\delta\ge2\) one needs \(x>M/2\).
Using \(4A\le HM+x\) therefore requires
\[
                 K\ge\frac{4x^2}{3(HM+x)}
                    >\frac M{3H+1.5}.
\]
At \(H=29\) this excludes every cap through \(2^{332192796}\)
from reaching these gaps. Of the remaining 77 formal pairs, 14
have gap zero or one and 63 have larger gaps. This rules out any
small digit cap as a termwise complete enumeration and motivates
summing entire groups of large digits by their shared binary prefixes.

## Checks

The replay compares every response with the original low Lucas
test over 28,945 upper pairs, then checks all 86 small intervals
against direct integer counts. It also compares 340 individual
entries of the rank slice, its full ranks through \(k=9\), and
19,683 signed choices against (3). The following counts are
surviving upper pairs after reducing multiplicities modulo two
at each \((x,A)\). The final column agrees with direct enumeration.

| \(m\) | Gaps 0–1 | 2–8 | 9 | 12–16 | Raw bit |
|---:|---:|---:|---:|---:|---:|
| 9 | 12 | 99 | 1 | 32 | 0 |
| 11 | 142 | 945 | 1 | 147 | 1 |
| 13 | 2,030 | 8,665 | 1 | 1,404 | 0 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_bands.py
~~~

The low-priority Apple M4 replay used 1.1629 internal CPU seconds,
1.41 elapsed seconds and 39,567,360 bytes peak resident memory.
GPU and Colab use was zero.
