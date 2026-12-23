# One independent-set polynomial for the shared prime calculation

A single weighted count of independent sets on a cycle gives the prime
product for any subset of the **700,755,298** labels. The ratio of two
consecutive integers evaluates this count up to a unit. On a reduced
test with 304 inputs it returned exactly the five primes. It used about
eight times the CPU time of separate primality tests. Dropping the
smooth correction in the common exponent missed all five.

The low-degree side of an individual count has a rapidly converging
algebraic expression after reduction at a prime label. A prefix on the
smooth grid approaches the real value to within \(2^{-8245916}\), yet
every nonempty selection from that prefix and the matching upper end
fails the required modular zero test. The result allows signs and
gaps. [Replay](grid_parallel_dirproj.py)

## Exact transfer

Use the [smooth multipliers](grid_parallel_smoothcount.md) and
[Gaussian multipliers](grid_parallel_transfer.md) with
\(R=2^{160044210}\), \(L=P L_0\). Write
\[
 U=R L^2,\quad a=144U,\quad b=1+a,\quad C=Ub,\quad
 t=ab=144C,\quad j=q/d,\quad N=1+Cj^2.
\]
On the smooth grid \(d=1\), \(289\le q<2^{33}\). On the Gaussian grid
\(1\le d<2^{27}\), \(q=(6d+1)^2<2^{60}\), and \(49\le j<2^{33}\).
Every prime divisor of \(qdL\) is at most two million and each such
prime divides \(N-1\). Also \(r=L_0^2/j\) is an odd integer.
Take either index
\[
 K_j=(N-1)/4,\qquad K=C L_0^4/4=r^2 K_j.
\]
The second index is the same on every label and has 332,763,771 bits.

The weight enumerator of independent vertex subsets of a cycle of
length k is
\[
 I_k(X)=\operatorname{tr}\begin{pmatrix}1&X\\1&0\end{pmatrix}^{k}
 =\sum_{i=0}^{\lfloor k/2\rfloor}c_i(k) X^i,\qquad
 c_i(k)=\binom{k-i}i+\binom{k-i-1}{i-1},
\]
where \(c_0=1\). Indeed each transition into the occupied state
contributes X and that state must be followed by an empty one.
Conditioning on a specified vertex gives the two binomial counts.
At \(X=t\) the eigenvalues are b and \(-a\), so for either even
index \(I_k(t)=b^k+a^k\). At each N one can also substitute
\(x=-144d^2/q^2\) for t modulo N.

For any batch with least common multiple M, the result is
\[
 \boxed{\displaystyle
 \gcd(M,I_K(t))=\gcd(M,1+(a/b)^K)=\prod_{N\text{ prime in batch}}N.}
\]
Here \(a,b\) are units modulo M and the ratio is modular. At a prime
label p, \(y=-12Uj\) is a nonsquare. Indeed \((3/p)=-1\) since
\(p=17\bmod24\), U is a square, and quadratic reciprocity gives
\((q/p)=(d/p)=1\). As \(y^2=-a/b\bmod N\), we get
\((a/b)^K=y^{2K}=-1\bmod p\). Conversely if a prime dividing N
divides the count, then \(y^{2K}=-1\) there, so the order of y has
two-part R. The prime is 1 modulo R and thus must equal N by the
linked discriminant proofs. This also excludes any overlap with a
composite label. The same argument works with \(K_j\) individually.

## What a short projection can retain

At any prime label consider a sum of the first and last \(H+1\)
weighted coefficients. In each column the two ends can be chosen
independently. At least one weight must be nonzero.

| Index | Labels | Terms available per end | Allowed integer weights | Result modulo that prime |
|---|---|---:|---|---|
| \(K_j\) | Smooth | 1,177,989 | \(-1,0,1\) | nonzero |
| \(K_j\) | Gaussian | 667,054 | \(-1,0,1\) | nonzero |
| \(K\) | Both | 146 | absolute value at most \(2^{64}\) | nonzero |

This rules out replacing the zero recognition by these signed
truncations. Other uses of nonzero residues, central terms and
calculations accounting for omitted coefficients remain open.

Put \(v=1\) for \(K_j\) and \(v=r^2\) for K. Thus \(k=v(p-1)/4\)
and \(z=x^{k/2}\) satisfies \(z^2=-1\bmod p\), because
\((12d/q\mid p)=-1\) and k is even. For the top terms use
\[
 d_i(k)=c_{k/2-i}(k)
       =\binom{k/2+i}{2i}+\binom{k/2+i-1}{2i}.
\]
The displayed low and high coefficients are polynomials in k
with power-of-two and small factorial denominators, all invertible
modulo p. Substituting \(-v/4\) for k gives the exact modular
reduction \(A+zB\), where A and B are the chosen integer combinations
of the following rationals respectively:
\[
 A_i=c_i(-v/4)x^i,\qquad B_i=d_i(-v/4)x^{-i}.
\]
The initial values are 1 and 2. With \(u=144/j^2=-x\) the ratios are
\[
 \frac{A_{i+1}}{A_i}=
 \frac{(v+8i)(v+8i+4)}{4(i+1)(v+4i+4)}u,\qquad
 \frac{B_{i+1}}{B_i}=
 \frac{v^2/64-i^2}{(2i+2)(2i+1)x}.
\]
Vanishing modulo p would imply \(A^2+B^2=0\bmod p\).

### Preventing exact cancellation

For \(v=1\) the first ratio is positive and below
\(4u\le576/49^2<1/4\). The first nonzero signed term dominates all
later ones. On the upper end the two-adic valuations
\(1-10i-v_2((2i)!)\) decrease strictly, since q and d are odd and
each \(1-64i^2\) is odd. Hence the last nonzero signed term has a
unique least valuation. This proves that at least one of A and B
is nonzero over the rationals.

For \(v=r^2\), the bit length of \(L_0\) is 142,744. Therefore
\(2^{570906}<v<2^{570976}\). Both ratios have magnitude above
\(2^{128}\) for \(0\le i<145\), by the displayed formulas and
\(2^{-59}<u<1\). The final nonzero term in each combination dominates
even after all previous terms are multiplied by \(2^{64}\).

### Keeping the numerator below p

For any odd prime, a binomial polynomial \(\binom{s/2^b}{n}\) with
integer s is integral at that prime. For every odd prime power
the n numerator terms in arithmetic progression include at least
as many multiples as in \(n!\). The powers of two in the denominator
divide \(2^{(b+1)n}\). In particular the denominators of the low
and high coefficient polynomials at \(-v/4\) divide \(2^{3i}\)
and \(2^{8i}\), respectively. After the x powers the integer
\[
             D=(q^2d^2\,2^{12}\,9)^H
\]
clears all denominators. We have \(D<2^{hH}\), with \(h=82\) for
the smooth labels and \(h=190\) for the Gaussian labels.

For \(v=1\), \(|A|<2\), \(|d_i(-1/4)|\le1\) for \(i\ge1\), and
\(|B|<2^{59H+1}\) for \(H\ge1\). Therefore
\[
 0<D^2(A^2+B^2)<2^{(2h+118)H+3}<2^{332192810}<p
\]
at the two stated cutoff values. A shorter window uses that same
bound by assigning zero weight to additional terms.

For \(v=r^2\) use
\[
 |c_i(-v/4)|=
 \frac{v\prod_{s=i+1}^{2i-1}(v+4s)}{4^i i!}\quad(i\ge1),\qquad
 |d_i(-v/4)|=\frac{2\prod_{s=0}^{i-1}(v^2/64-s^2)}{(2i)!}
\]
through \(i=145\). The absolute values of A and B are below
\(2^{74+1142005H}\) including the allowed weights. The bound on the
positive integer is now \(2^{149+2(1142005+h)H}<2^{332192810}\).
The numerical inequalities in both cases are checked in the replay.

## The real series and the missing middle

For the individual index the infinite sum of the low rational
coefficients is
\[
 \sum_{i\ge0} A_i=
 \left(\frac{1+\sqrt{1+4x}}2\right)^{-1/4}.
\]
To see this, at positive integer k greater than \(2i\), the i-th
coefficient of the k-th power of this root is \(c_i(k)\). The other
root starts at degree one, so it contributes nothing. Both sides are
polynomials in k for fixed i, giving the result by substitution. On
the smooth grid the ratio is below \(4u<1/128\). The omitted terms
after \(H=1177988\) sum to less than \(2^{-7H}\). That accuracy still
leaves a nonzero modular partial sum whenever the full answer is zero.

## Small controls

The script enumerated every subset on cycles of lengths 4, 8, 12 and
16, then checked the integer evaluations at 16 consecutive a values.
For larger inputs use \(L_0=5\cdot7\cdot17\cdot19\cdot31\cdot43\),
\(L=35L_0(6i+1)\), \(m=4\operatorname{bitlength}(L)+36\),
\(0\le i<16\). In each batch use the 16 integers from 289 to 1,057
dividing \(L_0^2\), plus \(d=1,5,7\) for the Gaussian grid. FLINT,
the base-three common power, the two eigenvalues, the single ratio,
and individual Euler tests agreed on all 304 labels. The prime
locations in \((i,q,d)\) were
\[
       (0,961,5),(4,301,1),(6,961,5),(11,527,1),(13,475,1).
\]
Using \(C/4\) in place of K missed every prime.

For each prime and both indices I checked the two coefficient formulas
directly at the original positive k through \(i=5\). Two sets of
\(3^6\) signed sums met only at zero, with all elements in each set
distinct. This checks \(10(3^{12}-1)=5,314,400\) nontrivial signed
projections. On the first run the ratio took 0.0922 CPU seconds,
the earlier common power 0.0906, and the separate powers 0.0112.
The second run took 0.2072, 0.2100 and 0.0245, respectively. Timings
exclude constructing the common modulus, assembling the labels and
independently verifying the answers. Direct modular powers remain
the computational obstacle in this route.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_dirproj.py
~~~
