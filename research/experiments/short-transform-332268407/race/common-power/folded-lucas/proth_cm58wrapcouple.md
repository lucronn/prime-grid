# One anti-diagonal contraction for many prime flags

A characteristic-two contraction of the [zero-product
kernel](proth_cm58wrapkernel.md) gives every prime flag as
one bit of a single scalar. If there are at most twelve primes
in the 11,186,716-label pool, a **288-bit scalar** suffices to
recover their ranks. The cancellation makes every other
coordinate contribute an odd multiplicity to each flag.

On 73 reduced Proth labels, a direct norm scan took 43.675 CPU ms.
The anti-diagonal reduced this to 20.754 ms. A divisor calculation
of the same scalar took 0.1081 ms, compared with 0.03914 ms for
separate Proth tests. The divisor calculation still visits indices
out to the square root. [Replay](proth_cm58wrapcouple.py)

## The coupled sum

Take pairwise coprime odd \(n_i>1\), \(1\le i\le r\), and
\(H=\prod_i n_i\). Under CRT the integer matrix
\[
        J_H(x,y)=\sqrt H\,K_H(x,y)=[H\mid xy]
\]
is the tensor product of the local \(J_{n_i}\). Use its entries
at \(y=1-x\bmod H\). Write \(x_i\) for the least residue of
\(x\bmod n_i\) and use weights \(w_i\) in any binary vector
space. In the following sum addition is XOR, including the
outer sum over \(x\).
\[
 \boxed{\quad A=\sum_{x\bmod H} J_H(x,1-x)
       [x_i\ne0\ \text{for all }i]\,
       \sum_{i=1}^r w_i[2x_i<n_i]
       =\sum_{i:\ \omega(n_i)=1} w_i .\quad}
\]
Here \(\omega(n)\) is the number of distinct prime divisors.
Choosing \(w_i=2^{i-1}\) in an \(r\)-bit word returns the full
bit mask with no sparsity assumption.

Indeed \(x_i\) must be an idempotent. Modulo each prime power
it must be either zero or one, so there are \(2^{\omega(n_i)}\)
choices, with repetitions of prime factors handled automatically.
The local involution \(e\mapsto1-e\bmod n_i\) pairs zero and
one. Each other pair is \(e,n_i+1-e\). The fixed residue
\((n_i+1)/2\) is never idempotent since its product with its
complement is \(1/4\bmod n_i\). Thus the positive residues below
\(n_i/2\) include exactly one member of each pair.

In the contribution of \(w_i\), the \(i\)-th coordinate has
\(2^{\omega(n_i)-1}\) choices. Every other coordinate \(j\)
has \(2^{\omega(n_j)}-1\) choices because zero was removed.
Those numbers are odd. The surviving bit of the first count
is one precisely for a prime power. Keeping the zero residues
would instead give even spectator counts and erase every flag
as soon as \(r>1\).

For \(n_i=1+k_i2^M\equiv17\bmod24\), with \(k_i\) positive,
odd and below \(2^M\), a prime power must be prime. The input
is two modulo three and hence nonsquare. For an odd exponent
\(a\ge3\), the quotient \((p^a-1)/(p-1)\) is odd and exceeds
\(\sqrt{n_i}>k_i\), contradicting divisibility by \(k_i\).
These hypotheses hold on the incoming prize list.

## From twelve odd moments to the indices

Number the candidates by their positive rank in the chosen
ordered list. Since the incoming list has fewer than \(2^{24}\)
members, represent each rank by a distinct nonzero element
\(\alpha_i\) of \(\mathbf F_{2^{24}}\) using its binary coefficients
in a polynomial basis. Use the concatenated weight
\[
     w_i=(\alpha_i,\alpha_i^3,\alpha_i^5,\ldots,\alpha_i^{23}).
\]
The scalar is twelve 24-bit fields. Let \(s_j\) denote the sum of
the \(j\)-th powers over hits. All \(s_1,\ldots,s_{24}\) follow
from the output by \(s_{2j}=s_j^2\).

Assume at most twelve hits. For trial sizes \(b=12,\ldots,1\),
form the Hankel matrix \((s_{a+c+1})_{0\le a,c<b}\). It factors
as \(V\operatorname{diag}(\alpha_i)V^\top\), with one column
of \(V\) per hit and exponents 0 through \(b-1\). Above the
true count it is singular. At a positive true count the square
Vandermonde and diagonal factors are invertible. For the first
invertible size solve
\[
       \sum_{c=0}^{b-1} d_c s_{a+c+1}=s_{a+b+1},
                  \qquad 0\le a<b.
\]
The monic polynomial \(X^b+\sum_{c<b}d_c X^c\) has the hit
elements as its roots. Reading their coefficients as binary
integers gives the ranks. A zero support gives only singular
matrices and a zero scalar. This adapts the [four-moment
decoder](proth_divisor_cycles.py). Above twelve hits the compressed
encoding can alias. The full bit mask remains exact.

## Evaluating the contraction

Locally one may start with bit one for the pair \(0,1\) and
toggle at each \(e=2,\ldots,(n_i-1)/2\) satisfying
\(n_i\mid e(e-1)\). There is also a shorter sweep. Each
idempotent corresponds to a factorization \(n_i=ab\) into
coprime positive integers by taking \(a=\gcd(n_i,e)\) and
\(b=\gcd(n_i,e-1)\). Conversely the two congruences on \(e\)
determine it by CRT. The involution interchanges \(a,b\).
Thus the bit is the parity of the number of divisors
\(a\le\sqrt{n_i}\) with \(\gcd(a,n_i/a)=1\). This contraction
uses \(O(\sum_i\sqrt{n_i})\) ordinary divisibility checks even
when the joint dimension \(H\) is much larger.

All five direct tests visited every \(x\bmod H\), applying the
global relation before the CRT filters and using both choices of
weight in one word. The bit masks below are in decimal with
the first input at bit zero. The third row deliberately includes
proper powers outside the Proth hypotheses.

| Inputs | \(H\) | Retained entries | Bit mask |
|---|---:|---:|---:|
| 17, 41, 65 | 45,305 | 3 | 3 |
| 65, 161, 17 | 177,905 | 9 | 4 |
| 9, 25, 49 | 11,025 | 1 | 7 |
| 15, 77, 13 | 15,015 | 9 | 4 |
| 105, 11, 13 | 15,015 | 7 | 6 |

The compressed decoder also recovered all 53 planted sets of
zero through twelve ranks, including both endpoints of the
prize list. For timing, the replay grouped the 73 earlier
controls into fourteen coprime batches of at most twelve.
All methods recovered the same words, covering 29 primes.
Each timing is the median of three CPU samples for all batches
including the final weighted XOR, with prebuilt labels and
weights. The two fast methods average 50 repetitions per
sample. Decoding and independent FLINT checks ran separately.

## Bounds on shortcuts

**Product expansions.** View a nonzero binary weight as a
nonzero scalar in a field of characteristic two by taking a
polynomial basis of matching width. The coefficient function
before applying \(J_H\) in the boxed formula has exact tensor
rank \(r\) over this field. That is, a representation as a sum
of products of one function per coordinate needs \(r\) terms.
Expanding the inner sum gives the upper bound. Restrict each
coordinate to \(1,n_i-1\), giving the function
\(c+\sum_{i=1}^r w_i z_i\) of binary variables with \(c=0\).
It takes rank at least \(r\) even for an arbitrary \(c\).

For the lower bound extend every one-coordinate factor on
\(\{0,1\}\) to its unique affine polynomial. The multilinear
identity on the cube is then a polynomial identity. In any
product expansion some term varies with the first coordinate.
Set that coordinate to a root of its affine factor to eliminate
the term. The remaining expression has one fewer nonzero
variable coefficient and an adjusted constant. Induction from
one variable proves the claim. After including \(J_H\), the
same lower bound holds with \(r\) replaced by the number of
non-prime-power inputs. Each such coordinate has both a low
and a high nonzero idempotent. Fix all other coordinates at
one. The bound concerns exact sums of separated products.
The replay exhaustively checked both choices of the constant
over \(\mathbf F_2\) for up to four variables.

**Entry queries.** Consider an abstract oracle with local sets
containing \(0,1\), closed under \(e\mapsto1-e\), of cardinality
a power of two. A query asks if all chosen coordinates belong
to their local sets. Compare the all-\(\{0,1\}\) input to one
with one unknown extra complementary pair on one coordinate.
There are \(P=\sum_i(n_i-3)/2\) alternatives. Each query on
the first transcript can distinguish at most one. Exact
deterministic recovery needs \(P\) queries, attained by the
local half sweep with every other coordinate set to one.
With error at most \(\delta\) on each input, couple the runs
on the same coins. Each alternative needs a distinguishing
query with probability at least \(1-2\delta\), so the first
input costs at least \((1-2\delta)P\) expected queries. This
is a black-box bound. The arithmetic relation on actual
idempotents supplies more structure, as the shorter divisor
sweep demonstrates.

**Uniform sampling.** On the actual list \(N=11186716\),
all factors exceed \(2^{29}\) and each label lies strictly
between \(2^{M+28}\) and \(2^{M+63}\). Hence
\[
 \Pr_{x\bmod H}[\text{retained}]
 =\frac{\prod_i(2^{\omega(n_i)}-1)}{H}
 <2^{-N(M+28-\lfloor(M+63)/29\rfloor)}
 =2^{-3588003898416844}.
\]
The direct joint sampling approach thus encounters an extreme
support cost. The local divisor sweep runs past \(2^{166096417}\)
and tests more than \(2^{166096416}\) odd indices per label.

The replay used 0.695 internal CPU seconds on one low-priority
thread, 1.35 seconds elapsed and 62,242,816 peak resident bytes.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcouple.py
~~~
