# Repeating the zero-residue section of the combined products

Let \(F\) be either of the two [binary products](proth_diffusion_fareyternary.md)
\[
 \psi(q)\sum_{a>0}q^{a^2},\qquad E(q^2)O(q).
\]
Set \(G(q)=\sum_{z\ge0}[q^{29z}]F(q)\,q^z\) and
\(U_4\sum c_z q^z=\sum c_{4z}q^z\). Write \(f_j(z)=[q^z]U_4^j G\).
For \(R=166\,096\,402\), the wanted raw bits are \(f_R(s_i^2)\)
with \(s_i=3073+6i\), \(0\le i<2^{26}\).

* The first **83,048,104 consecutive fourth sections** have an
  identity minor at heights \(z\equiv1\bmod24\), using only
  coefficients of \(F\) below the smallest prize index.
* Over the full series, the \(U_4^j G\) are linearly independent
  even over \(\mathbb F_2(q)\), including modulo any polynomial
  remainder. This rules out combining finitely many earlier sections
  with rational functions to make a later one.
* On the [15,875,415-label snapshot](proth_diffusion_fareysharing.md)
  itself, any affine formula for \(f_R(s_i^2)\) in the **28** bits
  \(f_j(s_i^2),\ 0\le j<28\), valid for every label, must have all
  coefficients zero. The test uses 29 fresh factor witnesses in the
  next sieve band. They count once in that band.

[Checks and witness pairs](proth_diffusion_fareysectionpair.py)

## Full identity minor in the available precision

For \(z=1\bmod24\), put \(m_j=1+232\cdot4^j z\). Since
\(29\cdot4^j z=2\bmod3\), either series gives
\[
           f_j(z)=\tau(m_j)/2\bmod2.
\]
An odd bit requires \(m_j\) to be a prime times a square, by
multiplying the local divisor counts. That prime must be 17 modulo
24 and a square modulo 29. Thus a prime \(p\) violating either
condition and dividing \(m_j\) exactly once proves a zero.

For the column targeting row \(i\), choose an odd \(a\) with
\[
             z_i=\frac{233a^2-1}{232\cdot4^i}\equiv1\bmod24,
             \qquad \gcd(a,233)=1 .
\]
Then row \(i\) has bit one. At row \(j\) with \(d=j-i\), the
corresponding number is
\[
             m_j=1+4^d(233a^2-1).                                \tag{1}
\]
Negative powers here and below are reduced by inverses modulo odd
prime powers. We arrange an obstructing prime with valuation one
for every nonzero \(d\) in the range.

Start \(B\) as listed. For each prime \(p\) in the chain,
\(p\parallel4^B-1\). Impose \(a=0\bmod p\), then replace \(B\)
by \(pB\). These are [lifting chains](proth_diffusion_fareysection.md)
with five starting steps.

| Initial \(B\) | Primes | Final \(B\) |
|---:|---|---:|
| 2 | 5, 11, 23, 41, 89, 277 | 2,557,255,690 |
| 3 | 7, 43, 337, 431, 863 | 113,189,389,383 |
| 13 | 8,191, 2,731 | 290,805,073 |
| 17 | 131,071, 43,691 | 97,352,592,037 |
| 241 | 2,411, 1,393,559 | 809,728,850,509 |

If \(d\) is a nonzero multiple of an initial step with
\(|d|\le R\), take the first prime where \(B\mid d\) but
\(pB\nmid d\). Raising \(4^B\) to \(d/B\) modulo \(p^2\) proves
\(p\parallel4^d-1\). Equation (1) gives the required obstruction.

The following three congruences cover the remaining offsets.

| Prime \(p\) | Period \(b\) | Class \(d\bmod b\) | \(r\) | \(a\bmod p^2\) |
|---:|---:|---:|---:|---:|
| 13 | 6 | 1 | 13 | 10 |
| 17 | 4 | 1 | 17 | 89 |
| 241 | 12 | 11 | 2,651 | 3,682 |

Each row has \(p\parallel4^b-1\), \(p\mid r\), and
\(233a^2=1-4^{-r}\bmod p^2\). For its indicated offsets
\(b\mid d-r\). The first chains already covered \(p\mid d\),
so \(p\nmid d-r\). Thus
\(m_j=1-4^{d-r}\bmod p^2\) has valuation one. The residues of
\(d\) coprime to six are \(1,5,7,11\bmod12\), covered respectively
by the first, second, first and third rows. Every prime used in
both tables violates at least one necessary condition above.

### Height

Add \(a=1\bmod3\cdot29\cdot233\). The combined odd modulus \(P\)
has 200 bits. Impose
\[
       233a^2=1+232\cdot4^i\bmod 2^{2i+6}.
\]
The required square is one modulo eight. A root lifts one bit at
a time by adding half the preceding modulus when necessary.
Together the congruences give integral \(z_i=1\bmod24\) and
allow \(0<a<P2^{2i+6}\). Consequently
\[
 29\cdot4^j z_i
 < \frac{233}{8}P^2 2^{2i+2j+12}
 <2^{417+2i+2j}.
\]
At \(i,j\le83\,048\,103\) this is less than
\(2^{2R+28}<29\cdot3073^2\,4^R\). The table fits inside the
needed precision. The heights pass the square test at every
power of two and three. The construction uses multiples of five
in \(a\), so \(z_i\) is a nonsquare modulo five. It gives a
full-series barrier and leaves room for exact-square shortcuts.

## Rational functions of the series variable

Any proposed finite linear relation over \(\mathbb F_2(q)\) can
be cleared of denominators. Discard a finite polynomial remainder
by looking at arbitrarily high coefficients. Combining like terms
would require a nonempty finite list of distinct pairs \((j,b)\)
whose sum of \(f_j(z-b)\) vanishes eventually.

Pick a target pair \((i,c)\). The associated forms
\[
             M_{j,b}(z)=1+232\cdot4^j(z-b)
\]
have distinct rational roots \(b-1/(232\cdot4^j)\). For each
other pair, assign a different sufficiently large prime
\(\ell=23\bmod24\). Avoid the finitely many divisors of the
slopes and of the cross determinants with the target. Impose
\(M_{j,b}(z)=\ell\bmod\ell^2\). This is possible independently
for each prime, and the target remains a unit there.

At every such off-target form the bit vanishes even if
\(z-b\ne1\bmod3\). For the first product any contribution requires
\(M_{j,b}=x^2+2y^2\). For the second, the triple product identity
gives \(E(q^2)O(q)=\psi(q)\sum_{a>0}(q^{a^2}+q^{3a^2})\)
over the binary field, so it also allows \(x^2+6y^2\).
Both \(-2\) and \(-6\) are nonsquares at \(\ell\), forcing even
valuations in either representation.

Finally require \(z-c=1\bmod24\). Along the combined progression,
\(M_{i,c}(z)\) is in a reduced residue class. Dirichlet's theorem
gives arbitrarily large primes there, with coefficient one. This
contradicts the relation. The same argument gives independence
for the prime indicator series \(\sum_{z\ge0}[1+232z\text{ prime}]q^z\)
and its repeated fourth sections.

For a target \(i=R\) and any particular surviving label \(s\), one
may instead require \(z-c=s^2\bmod24W\) for **any fixed** \(W\)
coprime to \(1+232\cdot4^R s^2\). Choose the auxiliary primes
away from \(W\). The target progression is still reduced.
For instance all the sieved primes at that label can be included.
This conclusion about infinite progressions does not certify an
actual prime in the finite interval of square labels.

## Finite test on exact label squares

The replay stores 29 pairs \((i,p)\) in the first 65,536 labels
of the snapshot. It reconstructs that prefix by checking the
21-bit sieve, the thin set, the short-exponent probes and the
upper-edge scan. The two prior singleton labels lie outside it.
The prefix has 15,443 survivors. Each chosen \(p\) is prime,
lies between \(2^{21}\) and \(2^{22}\), and satisfies
\[
      \gcd(1+29s_i^2\cdot2^{332\,192\,807},p^2)=p.
\]
Each \(p\) fails the necessary residue test, proving a final zero.
For each row construct the word
\((1,f_0(s_i^2),\ldots,f_{27}(s_i^2))\) by 28 small factorizations.
The script checks all prime factors and reconstructs each integer.
Binary elimination gave rank 29. The only affine predictor of
the specified form matching these zeros is identically zero.
Consequently, if any prime exists on the snapshot, such a predictor
cannot match all final bits there. These witnesses are eliminated
by the following sieve band.

The low-priority single-thread run checked the lifting chains and
1,098 off-diagonal values in 0.00218 CPU seconds. Prefix verification
and 812 small factorizations took 1.0820 CPU seconds. Elapsed time
was 1.88 seconds and peak resident size 53,886,976 bytes. Exploratory
factor selection and smaller rank trials took additional CPU time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_fareysectionpair.py
~~~
