# An exact depth-one test from a parity of units

For every modulus in the [Proth list](paired_band.md), including those
with square multipliers,
\[
 n\ \text{is prime}\quad\Longleftrightarrow\quad
 \#\{x:n/6<x<n/3,\ \gcd(x,n)=1\}\ \text{is odd}.
\]
The test has no probabilistic, factor-density or GRH assumption.
Its direct evaluation takes over \(2^{332192749}\) coprimality tests.
Finding a compressed evaluation of the parity is the open step.
[Independent counts, sign tables and subset checks](proth_unit.py)

## The sign that would settle every candidate

Take odd \(n\equiv17\bmod24\) and let \(\chi\) be the Jacobi character.
Use the positive representative \(x<n/2\) of each pair of opposite
units. For \(0<z<n\) define \(c_z(x)=+1\) if the canonical residue
\(zx\bmod n\) is below \(n/2\), and \(-1\) otherwise. Put
\[
                   F(z)=\prod_{0<x<n/2,\ \chi(x)=-1} c_z(x).
\]
For any unit \(s\) and any nonzero \(z\), including a nonunit, this
particular sign has the following [walk response](proth_walk.md).
\[
 F(s^2 z) F(z)=
 \begin{cases}
 \chi(s), & n\text{ is a prime power},\\
 1, & n\text{ has at least two distinct prime divisors}.
 \end{cases}                                                       \tag{1}
\]

Write \(r_s(x)\) for the positive representative of \(\pm sx\).
Then \(c_{zs}(x)=c_s(x)c_z(r_s(x))\). Since \(\chi(-1)=1\),
\(r_{s^2}\) permutes the negative Jacobi representatives.
Consequently the left side of (1) equals \(F(s^2)\). Multiplication
by \(s\) itself preserves the set if \(\chi(s)=1\), so \(F(s^2)=1\)
in that case. If \(\chi(s)=-1\) it swaps the two halves, and
\(F(s^2)\) is the product of \(c_s(x)\) over **all** positive unit
representatives. This equals the permutation sign of multiplication
by \(s\) on the unit group. Permuting pairs has positive sign, and
the two members of each pair are interchanged exactly on a negative
orientation.

If \(s\) has order \(d\), the permutation consists of \(\varphi(n)/d\)
cycles of length \(d\). At two or more distinct primes the local
unit groups all have even order. Their product order divided by the
lcm of the local orders is even, giving positive permutation sign.
At an odd prime power the unit group is cyclic and the permutation
sign is its unique quadratic character. The exponent of this prime
power must be odd because \(n\equiv2\bmod3\). The sign is therefore
the Jacobi symbol, proving (1).

Here \(\chi(3)=-1\), \(F(1)=1\), and \(c_3(x)\) is negative precisely
for \(n/6<x<n/3\). Thus \(F(9)\) equals \((-1)\) raised to the count
in the test. For \(n=1+k2^m\), \(k<2^m\), an odd power \(q^a=n\)
with \(a>1\) would force \(2^m\mid q-1\) since
\((q^a-1)/(q-1)\) is odd. This contradicts \(q\le\sqrt n<2^m+1\).
So prime powers here are primes. In particular this sign does more
on composites than a generic sign hypothesis, which admits exceptions
on the [depth-one structural list](proth_rough.md).

## A count when the factors are given

Let \(C\) denote the interval count and \(\lambda\) the character
modulo three. For \(v\) coprime to six,
\(6(\lfloor v/3\rfloor-\lfloor v/6\rfloor)=v-\lambda(v)\).
By inclusion-exclusion and \(\lambda(n)=-1\),
\[
                 6C=\varphi(n)+\prod_{q\mid n}(1-\lambda(q)),
\]
where \(q\) ranges over distinct primes. This makes an independent
check cheap on factored controls. Using it on unseen candidates still
requires information about their factors.

## Why an exact product cannot use just a few representatives

At a prime \(p=1+k2^m\) in the list, any product of centered signs
\(c_z(x)\) with a fixed choice of nonzero multipliers \(x\), satisfying
\(F(s^2z)F(z)=\chi(s)\) for **every** unit \(s,z\), requires at least
\(2^{m-2}\) factors. This permits an arbitrary constant sign.
It does not constrain an approximate predictor or a different way
to evaluate a large product.

Let \(g\) be a generator and \(N=(p-1)/2=kM\) with
\(M=2^{m-1}\), \(k\) odd. Encode the sign of \(g^i\) by a bit \(b_i\)
equal to one on negative representatives. Then \(b_{i+N}=1+b_i\)
in \(\mathbb F_2\). The first difference \(d_i=b_i+b_{i+1}\) has
period \(N\) and \(\sum_{i=0}^{N-1}d_i=1\). Each factor uses a shift
of \(b_i\), with shifts reduced modulo \(N\) at the cost of a constant.
Let \(S(X)\) record shift multiplicities modulo two, with exponent the
negative shift modulo \(N\). Set \(D(X)=\sum_{i<N}d_iX^i\).

Changing \(z=g^i\) to \(g^{i+2}\) must always flip the product since
\(\chi(g)=-1\). In the cyclic ring modulo \(X^N-1\) this gives
\[
      S(X)(1+X^{-1})D(X)=1+X+\cdots+X^{N-1}.
\]
Reduce modulo \(X^M-1=(1+X)^M\). The right side becomes
\((1+X)^{M-1}\) since \(k\) is odd. As \(D(1)=1\), this forces
\(S\) to be divisible by exactly \((1+X)^{M-2}\) in this ring.
The two possible projections are \((1+X)^{M-2}\) and its shift by
one, with coefficients on all even or all odd positions. Each has
weight \(M/2\), proving the bound.

## Approximate signs from shorter products

For a prime at the target size, even a product of **5,500,000** fixed
centered signs has negligible alignment at depth one. Extend each
factor to zero by the positive sign. Its normalized additive Fourier
absolute sum is at most \(1+2(2+\ln p)<2^{30}\), by the geometric
sum bound for one interval. The product therefore costs at most
\(2^{165000000}\). Each nonprincipal multiplicative character
extended by zero has additive Fourier coefficients of absolute value
at most \(1/\sqrt p\) by the Gauss sum identity. Hence the correlation
on the units with any one such character has magnitude at most
\[
             \frac{p}{p-1}\frac{2^{165000000}}{\sqrt p}.
\]
The best orientation of the [reference sign](proth_walk.md) on
the two cosets lies in the span of two order-four characters with
total weight at most \(\sqrt 2\). Using \(p>2^{332192752}\), the
mean alignment over the two cosets is less than
\(1/2+2^{-1096374}\). This applies even to a separately chosen set
of multipliers at each candidate. The pointwise parity at 9 alone
has a different requirement and could still admit a shortcut.

## Replacing the Jacobi subset by intervals

An interval of exponentially many factors has a short **recurrence**.
For example the prefix product through \(L\) is
\((-1)^{A(L,2z,n)}\) with
\[
               A(L,a,n)=\sum_{x=1}^L \lfloor ax/n\rfloor.
\]
On primes divide \(a\) by \(n\) and pull out the quotient times
\(L(L+1)/2\). For the remaining \(0<a<n\) let \(v=\lfloor La/n\rfloor\).
Then \(A(L,a,n)=Lv-A(v,n,a)\) by counting the rectangle below and above
the diagonal, as \(L<n\) and \(\gcd(a,n)=1\). This follows the Euclidean
algorithm. The bit cost of a prize-size calculation is a separate issue.

I tested all rules on six such bits, with \(L=\lfloor p/d\rfloor\)
for \(d=4,6,8,12,16,24\). The eight-bit version adds bits one and two
of the inversion number of multiplication by \(z\) on
\(1,\ldots,p-1\), numbering from bit zero. The replay uses the
inversion reciprocity
\[
 4zI(z,p)+4pI(p\bmod z,z)=(z-1)(p-1)(z+p-1).
\]
For each depth-one coset independently, grant the classifier the
majority reference sign at **each** observed bit pattern, using the
entire evaluation set to choose it. This gives an upper bound for
every classifier with just those inputs on each indicated field.

| Prime | Higher of the two coset ceilings, six bits | Eight bits |
|---:|---:|---:|
| 45,569 | 52.35% | 54.14% |
| 80,897 | 51.89% | 53.37% |
| 120,833 | 51.47% | 52.58% |
| 176,129 | 51.38% | 52.53% |

All four fell short of the 60% model even with this access to the
answers. These are exhaustive small cases. Extending that particular
ceiling to the prize sizes would require another argument.
The [interval replay](proth_fold.py) also checked 11,442 prefix
products against direct multiplication and 174 inversion numbers
against explicit permutations.

## Checks

Direct gcd counts, separate unit permutations, the factor formula
and the sign product agreed for all 416 inputs \(17\bmod24\) below
10,000. There were 152 primes, one proper prime power and 263 other
composites. All 46 inputs in Proth range also agreed with trial
division and the base-three Proth congruence. Enumeration verified
740,256 ratios in (1), of which 58,416 had nonunit starting labels.
An independent calculation compared 413,440 triples on another small
set including \(125=5^3\), where (1) returns the prime-power answer.

Enumeration of all subsets at primes 5, 13, 17, 29, 37 and 41 gave
minimum exact support sizes 1, 3, 4, 7, 9 and 10. Each successful
subset projected to one of the two required alternating patterns.

    rtk proxy nice -n 19 python3 -B proth_unit.py
    rtk proxy nice -n 19 python3 -B proth_fold.py
