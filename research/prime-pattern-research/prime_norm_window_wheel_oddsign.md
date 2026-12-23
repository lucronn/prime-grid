# Can signs at the odd-order midpoint skip the remaining Euler work?

## Protocol · December 20, 2026

Take the [direct candidates](prime_norm_window_queueprice.md)
with \(r=166096404,\ L=2^r,\ M=L+u,\ N=1+LM\).
The midpoint \(x=-3^{L/2}\) has \(x^M=1\) at every
prime candidate. In principle a rejection there could
avoid close to half a proof. Test the prime-researcher
agent's sign-change argument for this **odd** order,
complementing the [dyadic signs](prime_norm_window_wheel_jointsign.md).

1. Remove all monomial signs and expand each plus
   binomial by \(1+X^j=(1-X^{2j})/(1-X^j)\).
   Account separately for nonunits and true zeros.
   Test whether every joint nonzero pattern on at most
   \(2^{57}\) reduced indices through \(2^{r-1460}\)
   occurs among auxiliary primes with the selected
   midpoint and formal quarter-shift conditions. Require
   a proof for arbitrary sparse subsets, including
   repeated frequencies and nonprimitive indices.
   Check the exact open-interval constants and the
   determinant of the exponent sign changes. Bound
   savings for monomial chains with free differences.
2. On small odd orders \(M\le399\) coprime to three,
   test the isolated-jump count directly: at multipliers
   3 and 5 coprime to the chosen order and reduced maxima
   \(J=1,\ldots,16\) with \(aJ<M\), compare direct nearest
   lower jumps with the residue bound for test gaps
   1, 2 and 4. Check actual sign changes when the
   surrounding intervals have coprime samples. Include
   a deliberately invalid multiplier or gap and a
   composite passing a weaker order condition.
3. At the toy midpoint orders \(M=2^j+u,\ j=5,\ldots,9\),
   \(u=3,9,15,21\), generate up to 56 complete
   trial-proven comparison primes per order. Set
   \(p=1+2^j M k\), odd \(k<8192\), \(p=17\bmod24\).
   Keep \(x=-3^{(p-1)/(2M)}\) of exact order \(M\).
   Check the identity and all signs independently.
   Measure binary rank on minus indices 1 through 12
   and both signs through 6 after tautologies. Report
   all rank losses and the smallest dependence, including
   those outside the sufficient bound. Use real direct
   labels \(5\le r\le14,\ u=3,9,\ldots,27\) to verify
   the full endpoint equivalence by trial division,
   ordinary powering and the odd-order route. Check
   for primes with nonprimitive \(x\) before inferring
   any support restriction.
4. Charge the cost of passing from the midpoint to
   the full exponent, including the change in multiplier
   size. No production labels, ranking holdout, GPU or
   cloud. Aim under three CPU seconds on one M4 thread.

### Follow-up control

The initial search found no nonidentity integer below
1,000 whose \(M\)-th power is one on a composite
toy input. Keep that failure. Use the same toy inputs
and their trial factors to construct such a control
directly: at a simple prime divisor \(p\) with
\(\gcd(p-1,M)>1\) take a nonidentity root there
and one on the complementary factor. Check both
residues and the true base-three midpoint independently.

## Result

At the halfway point, all joint nonzero patterns of the
reduced signs are possible under the auxiliary conditions
below. Even granting free signs and differences, this leaves
at most 1,460 squares of potential savings in the covered
monomial model. The exact integer equality defining a search
slot supplies additional data outside this argument.

### Odd order and the comparison field

Here \(3\le u<2^{2078},\ u=3\bmod6\), so \(M\) is odd
and coprime to three. At the actual candidate,
\[
 x^M=-3^{(N-1)/2}\pmod N .
\]
Thus testing \(x^M=1\) is exactly the [Euler
certificate](prime_norm_window_reciprocal.md). At a prime
\(x\) has odd order, possibly a proper divisor of \(M\).
It is a square, and so is minus one. Remove monomials,
reverse negative indices and expand plus signs as in the
protocol. A proper gcd proves compositeness. A zero modulo
the whole candidate requires separate handling, including
when expansion would divide by zero.

The prime-researcher agent proposed the following argument.
Write \(\zeta=\zeta_M\) and
\(K=\mathbb Q(\mu_{2^\infty},\zeta)\). Let \(C\) be
the normal closure of the [quarter-shift
field](prime_norm_window_wheel_quarterroot.md). Its roots
are \(i^j\theta^{\pm1}\), so \(C=\mathbb Q(\theta,i)\)
has degree dividing 16. It is unramified at three since
\(Z^8+uZ^4+1\) is separable there. Normalize by
\[
 r_j=i\zeta^{-j/2}(1-\zeta^j),
\]
where the half uses the inverse of two modulo \(M\).
The normalizing factors are squares in \(K\). Under the
embedding raising \(\zeta\) to its odd unit power \(t\)
and fixing the dyadic tower, this real number becomes
\(2(-1)^j\sin(\pi jt/M)\).

Take any nonempty set of \(h\le2^{57}\) distinct positive
indices with maximum \(J\le2^{r-1460}\), and let
\(\alpha\) be the product of their \(r_j\).
Set \(a=3^{16}\), and let \(\sigma\) raise \(\zeta\)
to power \(a\) while fixing the dyadic levels. It is
the sixteenth power of the cubing automorphism on the
odd part. Thus it fixes \(K\cap C\) and extends by
identity on \(C\). This extension commutes with every
automorphism of \(CK/K\), as seen on both generating fields.

Suppose \(\beta^2=3^\epsilon\alpha\) in \(CK\), with
\(\epsilon=0,1\). Automorphisms over \(K\) take \(\beta\)
to \(\pm\beta\), hence fix \(\sigma(\beta)/\beta\).
It follows that \(\sigma(\alpha)/\alpha\) is a square
in \(K\). A nonzero real square in this abelian CM tower
has one sign across all embeddings. Indeed conjugation
fixes a square root or negates it, and commutes with all
embeddings on a sufficiently large finite cyclotomic level.

### Finding an isolated sign change

The quotient's sign involves the frequencies \(j,aj\)
for every selected \(j\). The top frequency \(B=aJ\)
occurs once, even if lower ones coincide. Consider jumps
at \(\ell M/B\), for \(1\le\ell<B\) coprime to \(B\).
A lower frequency \(k<B\) has a jump within distance
\(G\) only if the distance of \(\ell k\) from a multiple
of \(B\) is at most \(GBk/M\). The distance is nonzero.
The residues have step \(\gcd(k,B)\) with at most that
many preimages each. Counting both directions excludes
at most \(2GBk/M\) choices of \(\ell\). Hence a top jump
is isolated on both sides if
\[
 GB<M,\qquad \frac{2G}{M}\sum_{k<B}k<\frac{\varphi(B)}{B}.
\]
The sum may count repetitions. The first inequality also
separates successive top jumps and keeps the chosen
intervals inside \((0,M)\).

Take \(G=2^{1346}\). For \(w=\omega(2M)<2^{28}\),
the unit density is at least \(1/(w+1)\ge2^{-28}\)
using \(p_i\ge i+1\) for the ordered prime divisors.
Using \(p_i\ge2i-1\) after two, the sum of their
reciprocals is at most
\(1/2+\log(2w-1)/2<10.56\). Odd Bonferroni truncation
through order 47 gives a lower density bound with
error at most
\(10.56^{48}/48!<1.102\cdot10^{-12}<2^{-34}\).
Counting multiples in any open interval introduces at
most one rounding error per term, at most
\((w+1)^{47}\le2^{1316}\) in total. This is less than
\(G(2^{-28}-2^{-34})\), so each side has an odd
integer coprime to \(M\). Also \(B<M\) gives
\(\varphi(B)/B\ge2^{-28}\). Since \(a<2^{26}\),
\[
  \frac{2G}{M}\sum_{k<B} k \le \frac{4GhB}{M}
      <2^{-29}.
\]
Exactly one sign changes between the two embeddings.
This contradicts the square assumption for both twists.

### Prescribing the base and all signs

Work at the finite level \(E=C\mathbb Q(\mu_{2^r},\zeta)\).
The next dyadic level is still quadratic over \(E\).
Its top involution on the cyclotomic field, fixing the odd
part, is a sixteenth power in the dyadic Galois group
at this \(r\), hence fixes the intersection with \(C\).
Adjoining \(\sqrt3\) is independent by unramifiedness
at three. The sign classes just proved independent retain
that property after both adjunctions, by the two choices
of twist and the infinite dyadic tower. Finally \(X^M-3\)
is Eisenstein at a place above three over \(E\). Its
splitting field over \(E\) is cyclic of odd degree \(M\),
disjoint from these multiquadratic extensions.

Specify nontrivial Frobenius on the next dyadic level
and on \(\sqrt3\), send \(3^{1/M}\) to
\(\zeta^2 3^{1/M}\), and choose the signs arbitrarily.
Chebotarev over \(E\) supplies degree-one primes with
these automorphisms, avoiding all bad reductions.
For their rational primes \(p\) we have
\(v_2(p-1)=r,\ (3/p)=-1,\ 3^{(p-1)/M}=\zeta^2\)
in the residue field. The selected
\(-3^{(p-1)/(2M)}\) has \(M\)-th power one, so it is
the unique square root of \(\zeta^2\) of odd order,
namely \(\zeta\). The signs therefore belong to the
specified midpoint. This proves the claim for auxiliary
primes, including splitting in \(C\). These primes may
have \((p-1)/(LM)\ne1\). The proof gives no distribution
theorem for the finite search panel.

### Computation and cost

The [replay](prime_norm_window_wheel_oddsign.py) checked
2,842,248 distances, 2,176 sufficient-bound cases, 27
invalid multipliers and 2,221 isolated sign changes.
All 20 toy orders from 35 to 533 reached rank 12 in
56 primitive rows each. There were 13,440 minus and 6,720
plus checks, with 134 nonprimitive rows set aside.
Full binary rank tests linear constraints only. The toy
comparison omits the extra splitting in \(C\).

The direct test matched all 50 labels, 15 prime. At
\(r=14,u=21,M=16405,N=268779521\), the prime gives
\(x=18202469\) of proper order. The initial arbitrary-root
search below 1,000 found no example. The follow-up
constructed \(x'=65416\) at \(r=8,u=3,N=66305,M=259\)
using order 37 modulo 149 and one modulo 445.
Here \(x'^M=1\) on a composite but the prescribed
base-three midpoint fails, as required.

Starting with exponents zero and one, each monomial
product or quotient increases their diameter by at most
a factor two. After \(g\) gates, free pair differences
and plus expansion therefore need indices at most
\(2^{g+1}\), and at most \((g+2)(g+1)<2^{57}\) of
them for \(g\le r\). Up through \(g=r-1461\), even a
Boolean or adaptive decision using those nonzero signs
cannot reject a pattern solely from the stated auxiliary
conditions. The earliest uncovered step leaves at most
1,460 squares of the \(2r-1\) ladder, a gross ceiling
of .00043951% or 217.77 T4-days on 1,926,362 ideal
primaries at .0066899224 seconds per square. Continuing
from \(x\) may require full-width products for the bits
of \(M\), whereas the ordinary base-three proof uses
cheap corrections. No net saving is established.
The [full calendar](prime_norm_window_queueprice.md)
includes the CPU sieve, release and shortage charges,
base-six replay and 75 reserve days. It stays near
138,000 years at modeled probability .50.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_oddsign.py
~~~

The initial experiment and separate follow-up used .76 CPU
and 1.16 summed wall seconds on one M4 thread, peak RSS
21,659,648 bytes. No GPU, cloud or production labels.
