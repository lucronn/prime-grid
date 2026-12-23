# Residue classes of the short GFN unit count

## Protocol · December 21, 2026

Let \(J=4^k,\ L=J/2,\ N=B^L+1\) satisfy the
[unit-prefix assumptions](gfn_third_prefix.md). Consider
the polynomial \(C_N(X)=\sum_{1\le a<N,\ (a,N)=1} X^a\)
over the binary field. Multiplication by \(3J\) on
the integers in the short prefix identifies its parity
with the coefficient at zero after reduction modulo
\(X^{3J}-1\). Does a **shifted** residue class give
the prime bit using still fewer terms?

* Determine the entire folded polynomial at \(3J\),
  including all nonzero positions. Check the compressed
  logarithmic derivative at the cube roots, including
  the full local ring modulo \((X^2+X+1)^J\).
  Predict that every coefficient vanishes on composites
  at \(3J\) and the remaining vector is explicit at a
  prime. Prove or refute even with repeated prime factors.
* At modulus \(6J\), impose \(N=1\bmod 4J,\ N=2\bmod3\)
  and only the prime-divisor progression as a first
  test. Expand by squarefree divisors. Compare signed
  combinations over formal supports with two or three
  distinct primes, including exponents beyond one,
  through \(J=256\). If no single coefficient that
  is one on primes always vanishes on composites, seek
  a short proof explaining the failure. If any works,
  test every support size analytically, including the
  unseen physical \(J=2^{24}\). Compare with the first
  unshifted class and count all required terms.
* Check literal gcd masks on the reduced inputs through
  \(B=256,L=2\), \(B=2,4,L=8\), and verify the local
  polynomial formula by constructing small cyclotomic
  polynomials directly. Matched prime and composite
  classes are controls on the congruence argument only.
  No time credit for folding a sum without computing it.

### Narrowing the half-length test

The first probe found complementary composite masks
at all four sizes, hence no single coordinate settles
the progression family. The coordinate one remained
correct for squarefree supports with up to seven prime
factors at J=16. Compare it to the exact bit. Predict
that its only false positives on the grids are
\(N=q^{2a}r^{2b+1}\), q and r distinct primes, with
\(q\equiv1+J\bmod2J\). Check this by a low-degree
formula in the eight residue classes, direct gcds at
the small inputs, and all distinct support-class sets
with multiplicities reduced modulo four. Allow different
primes to occupy the same class. Test complementary
masks at a prime and two composite comparison classes,
then see whether the actual GFN boundary case 1025
also exhibits the exception.

### Additional projection check

For \(h=2^r\), fold instead at \(3Jh\). Index the
classes one modulo J by powers of \(1+J\) modulo
\(2Jh\) and one mod-three bit. Translating the exponent
by h toggles every output bit. Predict vanishing of the
full folded vector for \(\omega(N)>h\). On small J test
every mixed finite difference of order \(h+1\) in
the two generating directions. Also check the surviving
directions of order h. Include \((J,h)=(4,32)\) so
the extra precision exceeds the original power of two.
Use integer products and column parity, independent of
the proposed degree argument.

## The full vector at the exact length

Use the binary field. Write \(O_R=1+X+\cdots+X^{R-1}\),
and write \(C_N\bmod (X^R-1)\) for the vector of
residue parities. Let \(\omega\) denote the number of
distinct prime divisors of N. Here \(N=B^L+1\) with
\(L=J/2,\ J=4^k,\ k\ge1\), even positive B prime to
three and \(2J\mid B^L\). Consequently \(N=2\bmod3\),
each prime divisor is one modulo J, and \(\omega=1\)
holds exactly for primes by the
[prime-power argument](gfn_third_prefix.md).

At length \(3J\) the **entire** vector equals
\[
 C_N\bmod(X^{3J}-1)
  =[N\text{ prime}]\,X^{J+1}(X+1)^{2J-1}\pmod{X^{3J}-1}.
\]
To see this use inclusion-exclusion over the squarefree
divisors d of N. The contribution in characteristic two
is \(\sum_{j=1}^{N/d}X^{jd}\), including the endpoint
N which cancels overall. Full cycles contribute copies
of \(O_{3J}\). Their total parity is the exact
unit-prefix bit. For \(d=1\bmod3\) the remaining
tail is \(\sum_{j=1}^{1+J}X^j\). For \(d=2\bmod3\)
it is just \(X^{1+J}\). There are \(2^{\omega-1}\)
of each kind, by toggling one prime congruent to two
modulo three. At a prime the vector has ones at zero
and J+1 through 3J−1. A composite has only zeros.
The polynomial expression uses \(2J\) a power of two.

### What survives at cube roots

Let \(\Psi=X^2+X+1\). In the local ring modulo
\(\Psi^J\) we have \(X^{3J}=1\). Both \(1-X\)
and \(1-X^{1+J}\) are invertible there. In the
cyclotomic product for \(\Phi_N\), terms indexed
by \(N/d\) with squarefree d thus take just two
values. Retaining the **integer** Möbius exponents,
\[
 \Phi_N\equiv
 \left(\frac{1-X^{1+J}}{1-X}\right)^t
 \pmod{\Psi^J},\qquad
 t=\begin{cases}
 0 & \exists q\mid N\text{ prime},\ q=1\bmod3,\\
 2^{\omega-1}&\text{otherwise}.
 \end{cases}
\]
Indeed \(t=\sum_{d\mid N,\ d=1\bmod3}\mu(d)\).
When every prime is two modulo three the qualifying
subsets all have even size. Otherwise toggle a prime
one modulo three to cancel the signs. At \(t=1\)
the derivative of \(1+X+\cdots+X^J\) is nonzero at
a cube root because it is \((1+X)^{J-2}\) in the
binary field. Every other possible t is even. Thus
\(\Phi_N'\bmod\Psi\) is nonzero exactly at a prime.
This also follows by differentiating the product to get
\(C_N=(1-X^N)X\Phi_N'/\Phi_N\) in characteristic two.
Computing the local polynomial from the displayed
exponent would already require the hidden information.

## Twice the resolution

Now also assume \(4J\mid N-1\), as on the physical
lists. Put \(R=6J\), so \(N=1+4J\bmod2R\). For
\(d=1+iJ\bmod2R\) take \(V_i\) to be the contribution
above, folded at R. It depends only on this residue of
d, since adding \(2R\) to the word length changes no
parity. The possible i are 0,1,3,4,6,7,9,10.
Replacing i by \(i+6\bmod12\) keeps the step and
changes \(N/d\bmod2R\) by R. Hence
\(V_{i+6}=V_i+O_R\). Put
\[
 P=\sum_{j=1}^{4J}X^j,\qquad
 G=V_0+V_1+V_3+V_4+O_R.
\]
Then \(P=V_0+V_4\) is the prime vector.
For a divisor d, the three bits
\(\nu=i\bmod2,\ \delta=[d=2\bmod3],\
\lambda=\lfloor i/2\rfloor\bmod2\) determine its
class. The first two add on multiplication. For the
third, multiplying two divisors adds their bits and
the carry \(\nu_1\nu_2\), since \(4\mid J\).
Thus \(V_i\) equals a vector-valued function of the
first two bits plus \(\lambda O_R\). The coefficient
of \(\nu\delta\) in that function is G, obtained by
summing its four values.

As a function of inclusion bits of the prime divisors,
the vector has binary degree at most two. XOR over
all subsets selects its top multilinear coefficient.
This gives the full classification.

* With at least three distinct prime divisors the
  vector vanishes. With two distinct primes q,r it is
  \[
   \nu_q\nu_r O_R+
       (\nu_q\delta_r+\nu_r\delta_q)G .
  \]
* If both exponents are odd, \(\nu_q=\nu_r\)
  and \(\delta_q+\delta_r=1\bmod2\). The answer
  is \(\nu_q(G+O_R)\).
* If \(N=q^{2a}r^{2b+1}\) with \(a\ge1,\ b\ge0\),
  then \(\nu_r=0,\delta_r=1\), giving \(\nu_qG\).
  Both exponents cannot be even.

In particular \(G_0=G_1=1\), as is seen by counting
the contributions at zero and one in its definition.
\(P_0=0,\ P_1=1\). **Class one alone** keeps every
prime and gives false positives exactly in the last
case with \(q\equiv1+J\bmod2J\). Class one alone
takes about half as many unit queries as the original
prefix. XOR of classes zero and one gives the exact bit
at essentially the original number of queries.

No single position can give an exact answer uniformly
from these congruences alone. Choose two distinct primes
in classes \(i=7,9\), each with exponent one. Their
product is in the required class of N and gives
\(G+O_R\). Instead use classes 9,10 with exponents
two and one, giving G. Dirichlet's theorem allows all
primes above any given finite cutoff. These two vectors
are complements, so every individual bit of P occurs
in one of them. This is a comparison with inputs obeying
the congruences. It does not establish examples of the
required GFN form at physical size.

## Arbitrary additional binary precision

For \(h=2^r,\ R=3Jh\), the whole folded mask vanishes
if **\(\omega>h\)**. This includes arbitrarily large
r. Consider the group of classes one modulo J and
coprime to three, taken modulo \(2R\). Use coordinates
\((z,\delta)\) from the power of \(1+J\bmod 2Jh\)
and the residue \((-1)^\delta\bmod3\). Repeated
squaring shows
\(v_2((1+J)^{2^a}-1)=v_2(J)+a\),
so z ranges modulo \(2h\).
Let U shift z by one, and V toggle \(\delta\).
For the contribution function F, translating by h
in z changes d and its inverse by R modulo \(2R\).
Thus
\[
 (1+U)^hF=(1+U^h)F=O_R,\qquad (1+V)^2=0.
\]
Every product of \(h+1\) first differences annihilates
F. In fact a difference in any group direction is in
the ideal generated by \(1+U,1+V\). A term containing
h factors \(1+U\) is constant before the final difference,
and a term with two \(1+V\) factors is zero. The
inclusion-exclusion sum is just the product of the
prime-direction differences applied at the identity.

There is a sharper test when some prime directions
have higher two-adic valuation. Put
\(w_i=\min(2^{v_2(q_i-1)-v_2(J)},2h)\).
The folded vector vanishes if
\[
 \sum_i w_i>h,\qquad
 \sum_{j\ne i}w_j\ge h
    \quad\text{for every }i\text{ with }q_i=2\bmod3.
\]
Indeed the i-th difference equals \(1+U^{z_i}\)
plus \(\delta_i U^{z_i}(1+V)\). The first term is
divisible by \((1+U)^{w_i}\) by the valuation formula
above and binary powering, with zero term at \(w_i=2h\).
The hypotheses kill the term with no V difference and
every term with just one. Two such differences always
vanish. This describes a property of the folded mask
given the prime directions. It does not supply those
directions cheaply.

At \(\omega=h\), only the linear part of each
difference contributes, namely
\(\nu_i(1+U)+\delta_i(1+V)\), since the exponent
coordinate of \(q_i\) has parity \(\nu_i\).
Consequently the vector equals
\[
 \left(\prod_i\nu_i\right)O_R+
 \left(\sum_i\delta_i\prod_{j\ne i}\nu_j\right)G_h,
 \qquad G_h=(1+U)^{h-1}(1+V)F.
\]

### The same mixed pattern at every finer length

An independent calculation gives the following closed
form when \(h\ge2\) and \(N=1\bmod2Jh\), with
\(N=2\bmod3\). For \(0\le c<R\) take a=c for odd
c, and \(a=N-c\) for even c. Then
\[
 G_h(c)=1+\lfloor a/(3J)\rfloor+
             \lfloor a(1+J)/(3J)\rfloor\bmod2 .
\]
The expression has period \(3J\) since \(J+2\)
is even. In particular the pattern at h=2 repeats.

To verify it, put \(D=d^{-1}\bmod2R\). Counting
indices congruent to cD gives the c-th entry of F as
\[
 \lfloor (N-c)D/R\rfloor+\lfloor cD/R\rfloor+[c\ne0]
 \pmod2 .
\]
All coefficients of \((1+U)^{h-1}\) through degree
\(h-1\) are odd. Sum over \(0\le z<h\) and both
orientations, cancelling the indicator. Replace the
resulting inverses by the lifts
\(D=1+J(3k+e),\ 0\le k<h,\ e=0,1\), which give the
same classes modulo R. This changes the high R bit
an odd number of times, adding \(O_R\). Indeed the
new sum of \((D-1)/J\) is \(3h^2-2h\). In the old
sum the two orientations agree modulo \(2h\)
and the h residues modulo h form a permutation, giving
\(h(h-1)\bmod2h\). The difference is h modulo \(2h\).

For either integer \(a=c,N-c\) put \(g=\gcd(a,h)\).
The fractional parts of \(ak/h\) run g times over
the \(h/g\) equally spaced values. Consequently the
sum of the two floor families over k is congruent to
\[
 g\big(\lfloor a/(3Jg)\rfloor+
             \lfloor a(1+J)/(3Jg)\rfloor\big)\pmod2 ,
\]
because the two copies of \(\sum_k\lfloor ak/h\rfloor\)
cancel. Only the odd a contributes. This proves the
formula.

## Checks and limits

The [checker](gfn_third_fold.py) tested 576,192 gcd
positions across 24 actual reduced GFNs, including ten
primes. All local polynomials, derivatives and residue
classes matched. The half-length exceptions were exactly
\(1025=5^2\cdot41\) and \(53825=5^2\cdot2153\).
For each J=4,16,64,256 there were 852 admissible
two- and three-prime class and exponent cases, including
16 exceptional cases. All 256 sets of distinct support
classes were checked at each size. Both generator
difference tests and the repeated pattern matched at
18 pairs of J and h through h=32. The weighted test
predicted zero for 6,720 support multisets of size two
or three. Direct differences gave zero in every case.

For the physical J, folding the whole mask at
\(3J\) takes just 6 MiB in binary. The direct list
of terms is still exponential, even for class one at
twice the resolution. This is a bound on the output
size only. No target prime, search-speed credit or
new proof schedule follows. The next question is
whether the character at a cube root can be accumulated
directly using the known base relation \(B^L=-1\)
without evaluating the unit mask.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_third_fold.py
~~~

The full replay with weighted differences took .33 CPU /
.37 wall seconds on one low-priority M4 thread, peak
RSS 32,129,024 bytes. Earlier controls and full runs
used .80 CPU seconds. No cloud or GPU work.
