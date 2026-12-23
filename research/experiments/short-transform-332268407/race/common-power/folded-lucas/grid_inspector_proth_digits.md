# A common base-nine polynomial for 67,108,864 Proth candidates

A single binary polynomial tests any group of the
[26-factor family](proth_divisor_order.md#encoding-a-candidate).
After one polynomial gcd, **27 coefficients** give the exact prime
count. An alternative 82-bit residue of the scaled degree gives the
count and identifies the positions when at most two are prime.
These are deterministic statements. The calculation that produces
the gcd is still too large.

In a separate one-bit test, complementing all the digits made the
central coefficient vanish for every prime. A one rejected 24 of
43 reduced composites. I proved that the natural method of
summing this test one digit at a time requires at least
\(2^{332192816}\) binary coordinates at the middle of the computation
in **every digit order**, even for a single candidate.
[Replay](grid_inspector_proth_digits.py)

## Digit symmetry

Let \(B=2^m,\ m=332192816\). Let w be the product of the 26
specified 125-bit primes and \(N_h=1+Bh\) for \(h\mid w\).
We need only that w is odd, \(h<B\), and every \(N_h=5\bmod12\).
Put \(T=Bw/4\) and work over the binary field. Define
\[
 F(X)=X\prod_{j=0}^{T-1}(1+X^{8\cdot9^j}),
 \qquad L=1+9^T,\qquad J_n=1+X+\cdots+X^{n-1}.
\]
Its exponents are \(1+8\sum_j e_j9^j\) with \(e_j\in\{0,1\}\).
Complementation sends each exponent d to \(L-d\), so
\(F(X)=X^L F(1/X)\).

At a prime \(N_h\), three is a nonsquare. Since \(w/h\) is odd,
Euler's criterion gives \(9^T=3^{Bw/2}=-1\bmod N_h\).
Conversely, any prime q dividing L has the order of three divisible
by B. Thus \(q=1\bmod B\). If q divides \(N_h\), the cofactor
is also one modulo B and less than B, forcing \(q=N_h\).
In particular \(\gcd(L,N_h)=1\) at every composite.

For any nontrivial \(N_h\)-th root z in the algebraic closure,
\(F(z)\ne0\) since every \(8\cdot9^j\) is a unit modulo \(N_h\).
Therefore \(F(z)=F(1/z)\) at all such roots for a prime and
at none for a composite. This proves the reflection test on
the coefficient row modulo \(X^{N_h}+1\). At a prime the words
landing at residue zero pair off under complementation, so the
zero-address coefficient vanishes. At \(N=65,\ m=6,\ w=1\)
it vanishes for a composite too.

## Exact results for any chosen group

For a subset S of the labels use the polynomial modulus
\(P=\prod_{h\in S}J_{N_h}\). The constant coefficient of P
is one, so inversion of X is defined. Form
\[
     D=\gcd\big(P,\ F(X)+F(1/X)\bmod P\big)
      =\prod_{\substack{h\in S\\N_h\text{ prime}}}J_{N_h}.
\]
Each marker is squarefree since its index is odd. Different
composite labels may have common roots. No prime label shares
a root with any other label because no \(N_h\) properly divides
another, by the same cofactor bound. This proves the product identity
including multiplicities.

For c prime labels, \(D=(1+X)^{-c}\bmod X^{2^{27}}\).
In this truncation \((1+X)^{2^{27}}=1\).
Factoring the power with exponent \(-c\bmod2^{27}\) into
\(1+X^{2^i}\) factors gives
\[
       c=-\sum_{i=0}^{26} 2^i [X^{2^i}]D\bmod 2^{27}.
\]
This is exact since \(0\le c\le2^{26}\). If positive,
at most 26 further counts locate one prime by bisection.

Alternatively let \(q=134217773\).
The integer \(A=\deg(D)/B\) is the sum of the winning multipliers.
At position j, \(h_j=(1+q)^j\bmod q^3\) as a congruence by the
construction of the 26 factors. Hence the three base-q digits
of \(A\bmod q^3\) are
\[
        c,\qquad s=\sum j\bmod q,\qquad
        v=\sum\binom j2\bmod q
\]
when \(c\le2\). No carry enters v because \(2\cdot 2^{26}<q\).
The first digit works for arbitrary c. With one hit s is its
position. With two, \(4v+2s-s^2=(j_1-j_2)^2\bmod q\).
Taking either square root and the two half-sums recovers both
positions. This is an additive version of the earlier product tag.

In an ordinary calculation the gcd can instead use
\(1+X^L\), since \(F(1/X)\) is a unit modulo P.
This makes the dependence on the original Proth power explicit.
The marker for the largest label alone has degree
\(2^{332196040}\) or greater. Truncating the two gcd arguments
before taking their gcd would lose the root information.

## Exact size of a digit-by-digit sum

For the cheaper one-bit attempt take any nonempty S. Over the
binary field the per-word function to sum is
\[
       f(e)=\bigoplus_{h\in S}
        [\,N_h\mid 1+8\sum_{j<T} e_j9^j\,].
\]
Consider any digit order and a matrix with row assignments to
the first half and column assignments to the second. Its rank is
**exactly** d, the number of roots occurring an odd number of times
among the \(X^{N_h}+1\), including the root one if appropriate.
A linear computation processing one bit at a time, with arbitrary
position-dependent transitions, needs at least d coordinates there
to represent f. Indeed its state and the remaining output maps
factor this matrix. This bound applies to representing the summand.
An algorithm evaluating only the final sum can use other identities.

To prove the rank, extend the field to its algebraic closure.
Since \(N_h\) is odd the indicator at exponent a is
\(\sum_{z^{N_h}=1} z^a\). Keep only the surviving roots.
The matrix therefore factors through d columns, one for each z,
whose entries on either side are
\(z^{8\sum e_j9^j}\) using the positions on that side.
The additional z factor from the constant exponent gives an
invertible diagonal between the two matrices.

Each half starts with the all-ones vector. Adding a digit j
adds to the span its image under the diagonal with entries
\(z^{8\cdot9^j}\). Those entries are distinct because the exponent
is coprime to the order of every z. Hence a proper span always
grows by at least one. Otherwise the all-ones vector and its
successive diagonal images would be contained in that span,
contradicting the Vandermonde determinant.

Write \(N_*=1+Bw=4T+1\). All smaller labels together have
\[
  \sum_{h\mid w,\ h<w}N_h
  = 2^{26}-1+B\left(\prod_{\ell\mid w,\ \ell\text{ prime}}(1+\ell)-w\right)
    < N_* /2^{99}.
\]
The two integer sizes checked by the replay are 3,225 bits for w
and 3,105 bits for the difference in parentheses. If the largest
label is absent, simple growth proves both halves have rank d.
Otherwise the next argument gives full rank on the surviving
\(N_*\)-th roots after only \(\lceil N_*/10\rceil\) digits on
each side. The remaining digits more than suffice for simple
growth through the smaller labels.

### Coverage on the largest label

Take any \(\lceil N_*/10\rceil\) of the T positions. Their
binary subset sums with weights \(8\cdot9^j\) cover every residue
modulo \(N_*\). Suppose they fail. Quotient by the stabilizer
of the sumset, giving a cyclic group of order \(r>1\) where the
final sumset has trivial stabilizer. Kneser's addition theorem
bounds its size below by one plus the sum over any grouping of
the positions of the group subset-sum sizes minus one each.
Indeed every intermediate stabilizer persists to the full sum.
Using singletons first gives \(r>N_*/10\) because the weights
are units.

The order of nine modulo r is greater than \(10^8\) since
\(9^{10^8}<2^{320000000}<r\). Among all T positions a weight
can therefore occur at most \(1+T/10^8\) times modulo r.
Greedily build groups of seven with all 128 subset sums distinct.
For the next choice after i positions at most \(3^i\) residues
are forbidden by a difference of two earlier sums.
With \(i\le6\), even \(729(1+T/10^8)+6\) accounts for under
one percent of the chosen positions. Thus at least 99 percent
can be grouped. Kneser's lower bound now exceeds
\(127\cdot0.99N_*/70>N_*\), impossible.

Full coverage gives a Vandermonde matrix on the surviving
\(N_*\)-th roots. Both halves consequently have full column
rank, as required. Field extension preserves the original rank.
A single label has \(d=N_h\). For several labels all primitive
roots of each label survive, since none divides another.
At least one h exceeds \(2^{124}\), so even
\(\varphi(N_h)\ge N_h/(1+\log_2 N_h)>2^m\).
The totient inequality follows by bounding the ith distinct
prime divisor below by \(i+1\) and telescoping.

## Can diffusion approximate the bit?

Give every digit an independent fair choice. For every candidate n,
prime or composite, the probability of reaching any fixed residue b
satisfies
\[
  0<\left|\Pr\left[1+8\sum e_j9^j=b\bmod n\right]-1/n\right|
       <2^{-2^{332196007}}.
\]
The lower inequality follows because n is odd and the probability
has denominator dividing \(2^T\). To prove the upper inequality
take any frequency \(0<r<n\). Its Fourier magnitude is
\[
                 \prod_{j<T}|\cos(\pi\,8r9^j/n)|.
\]
Every block of \(k=2^{27}\) consecutive positions contains an
argument before multiplication by \(\pi\) at distance at least
\(1/10\) from an integer. Otherwise all distances in the block
are smaller than \(1/10\). Each step then multiplies the distance
by nine, since nine times the previous distance is less than
\(9/10\). The starting distance is at least \(1/n\), and
\(9^{k-1}>n\), a contradiction.

Each block contributes at most
\(\cos(\pi/10)<2^{-1/16}\) by squaring and using
\((5+\sqrt5)/8<29/32\). All T positions form complete blocks.
Fourier inversion bounds the error by \(2^{-T/2^{31}}\).
The stated exponent follows from \(w\ge2^{3224}\).
Thus a uniform answer already meets any coarser absolute precision
for the normalized probabilities. Recovering parity by rounding
the probability times \(2^T\) would require an error below half
a count. Direct modular methods can bypass this precision issue.

The replay propagated exact integer counts over 1,024 steps
and checked every parity against the binary rolls. For moduli
17, 65, 113 and 209 the largest absolute errors over all residues
were below \(2^{-1024},2^{-318},2^{-1020},2^{-1021}\), respectively.

## Independent checks

The [replay](grid_inspector_proth_digits.py) expanded 8,190 short
words through length 12 and checked their folded rows. Across
71 numbers through 24,576, the reflection rule agreed with direct
base-three testing and FLINT primality on all 28 primes and
43 composites. The zero-address bit alone rejected 24 composites.

In 21 group calculations the two digit products were evaluated
directly modulo the product of the markers. The resulting gcd
matched the independently selected markers in all eight empty,
eleven one-hit and two two-hit cases. One test included 65 and
1,985 sharing the divisor five. The 516 synthetic checks on the
actual 26 factors recovered every supplied count and, for all
260 cases with at most two hits, every position.

At \(m=4,\ w=7\), the labels 17 and 113 have only the root one
in common. The binary rank was 128 in all 32 tested orders of
the 28 digits. The calculation formed bases on both sides of
the cut and evaluated the bilinear pairing on those bases.
Individual rows and shared products took 0.140 and 1.284 CPU
seconds respectively in a low-priority single-thread M4 run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_proth_digits.py
~~~
