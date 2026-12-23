# A regular block and one polynomial image

## Protocol · 2026-12-17

The [previous construction](coded_sigma.md) used an irregular list
of offsets and 48 primes. Return to one regular progression. Test
whether a single count in a ring of small characteristic can locate
the prime positions without factoring. Put \(q=2^{107}-1\),
\(h=\lfloor\sqrt2/p_-\rfloor\) from the [TF25 price](summatory_price.py),
\(A=h^2\), \(B=2^{25}\), \(P\) the odd primorial through \(B\),
\(s=112000000,\ K=2^{332192807-s},\ C=33554527\).
Choose \(0<t<q,\ 2^sPt=2\bmod q\). Choose the least
\(k_0\ge K\) with \(2^s k_0-1=C\bmod P\) and
\(2^s k_0-1=1+2qA\bmod q^2\). Use the positions
\[
 N_i=2^s(k_0+Pq(qb+ti))-1,\quad 1\le i\le h,\qquad M=\prod_i N_i .
\]
Sample \(b\) uniformly over full nonnegative blocks with every
multiplier below \(2K\). Check injectivity across blocks, sieve,
digit and Lucas proof conditions, shared factors from the
extra stride and supply. Use the earlier 20-moment hypothesis,
adjusting for additional local coincidences. Bound the chance of
any prime divisor congruent to either sign of one modulo \(q\)
in any composite. The primary success criterion is a modeled 50%
chance of a first proof and replay, charging every case with
more than two primes or a contaminated composite to failure.
Include 76 days of reserves, one ms per original raw slot, setup,
recovery, memory and retry sensitivity. Actual credit requires
an affordable evaluator.

1. Compute the squared-digit sum over \(x^q=1\bmod M\) from
   the ledger. Compare to the divisor sum of a \((q-1)\)-st
   power, the weighted variant with exponents
   \((q-1)(1+A+i)\), the order-\(q\) orbits on residues and
   the distinct outputs of \(g(x/g)^q\bmod M,\ g=\gcd(x,M)\).
   Derive repeated-factor and nonunit rules. With \(q=3,5,7,11\)
   exhaust odd \(n\le511\), comparing literal roots and images
   against local factor formulas. Include three marked factors,
   divisible exponents and \(q^2\mid n\) as edge cases.
2. Replace all gcd strata by the one integral Dickson polynomial
   \(D_q(z+z^{-1})=z^q+z^{-q}\). For every prime outside
   \(0,\pm1\bmod q\), test that it permutes every prime power.
   At primes \(1\bmod q\) predict image size \(1+(q+1)(p-1)/(2q)\).
   Check the two exceptional fibers and the full second collision
   moment. Try to recover both labels from a single image size
   modulo \(q\), and separately from the count of ordered pairs
   with equal images modulo \(q^4\). Test each decoder on all
   one- and two-position supports of the first 32 and last
   two labels at actual field size. Try to falsify the prime
   formulas on repeated or opposite-sign factors. Test the
   same odd moduli through 511 and prime powers through 4096.
   Include a direct polynomial recurrence independent of the
   binary ladder.
3. Compare uniform testing in fixed order, extra TF97,
   a direct Dickson collision screen, and a factor-assisted
   diagnostic through proof and replay. Use \(q=7,11,23,47\),
   \(s=7,8,9\), and \(N=2^s k-1=2\bmod5,\ N=1\bmod q\).
   In this small census keep the first eight eligible positive
   multipliers per pair with \(4(N+1)<2^{3s},\ N\le150000\).
   Deduplicate in the stated order. Partition by parameter
   pair, use no labels in selection and compare to exact trial
   division. For a literal implementation stop at the first
   image collision. Count output probes, misses, false passes,
   setup costs and verification. Retain all ranking holdouts.
4. Challenge direct evaluation by truncating to cheap inputs.
   Bound both random collisions and the chance that a fixed
   table of deliberately chosen short rational expressions
   produces any useful collision on a prime position. Allow
   the progression variable in the expressions and account
   for formally identical rational outputs. Investigate
   translation rank of the root sum and the collision matrix.
   Separate results for these access models from any claim
   about a nonlinear scalar computation.

Keep work to small arithmetic with one low-priority core.
Use no GPU, target powers, large sieve or Colab.

### Extra hypothesis before running

Challenge the power-sum permutation test over the input ring.
Compare \(\sum_x f(D_q(x))-\sum_x f(x)\bmod n\) for monomials
and for the Dickson basis \(f=D_k\). Prove the first possible
degree at a marked prime and derive an explicit test with
\(k=(n-1)/q\) on this family. Check the exact local formula
for repeated factors, both signs of a marked prime, primes
dividing the characteristic and the special inputs \(\pm2\).
Compare direct summation, a small monic polynomial expansion,
and prime-field traces. Count all degrees \(0\le k\le 36\)
on odd \(n\le127\) and the proposed degree on eligible
\(n\le511\). Bound any saving from evaluating a compact
composition by its degree alone. Try a single block moment,
including the cost of constructing its index and recovering
the individual hit.

For the block test set \(a_i=(N_i-1)/q\) and \(k=\prod_i a_i\).
Check whether a single difference of two Dickson moments
identifies the full product of hits by a gcd with \(M\).
Bound the total bit length of **any** list of Dickson indices
that could expose every candidate under this prime-input
criterion, allowing indices to be shared across positions.
Check the lcm inequality on short APs and the aggregate
moment by literal summation on small coprime pairs with
one or two principal primes. Distinguish a lower bound
on expanded indices from a bound on evaluation time.

### Higher precision before the controls

The ordered collision count suggests a triangular decoder.
For \(r\) hits, \(D=N_0,\ E=N_1-N_0,\ U=(q+1)D-q(q-1)\),
write the ratio \(R=2^r C(M)/M\) as a quotient of two
products of affine functions of \(i\). Cross-multiply to obtain
a linear combination of the elementary symmetric functions of
the hit labels. Try to recover one further symmetric function
per additional digit. Infer the number of hits independently
from \(R\)'s unnormalized counterpart modulo \(q^2\) using
\(2^m=q+1\). Test both the original \(m=107\) case and
a larger version with \(m=521\), \(h=2^{25}\), regular step
\(E=2^sPq\), consecutive blocks and only the fixed congruence
\(N_0=1\bmod q\). Try to recover up to 20 hits with
\(C(M)\bmod q^{22}\), using exact integer polynomial recovery.
Use \(r=0,\ldots,20\) with clustered consecutive, endpoint
and mixed labels, plus 21 and 107 as overflow controls.
Test separation of clustered roots, injective count extraction,
nonunit inputs and corrupted leading digits. Check both Mersenne
moduli by Lucas–Lehmer. Compare the 20-moment estimate at
capacity 20 to a single query at capacity two, accounting for
all setup, decoding, proof and verification costs.

### Combined challenge for approximate selection

On the uniform slab distribution permit arbitrary computation on
the observed residues of the input, or its products, with adaptive
moduli whose lcm has at most 150 million bits along a no-hit path.
Also permit product gcd tests of the monic divided difference
\(F_q(X,Y)=(D_q(X)-D_q(Y))/(X-Y)\), including at \(X=Y\).
Allow integer arithmetic expressions in the slab index of binary
depth ten million with constants up to \(2^{30}\) bits, and as
many as \(2^{128}\) such pairs, even evaluated together. Replies
are gcds with products of whole positions. Price up to five
candidate guesses including a successful proof and replay.
Bound the chance of **any** prime in those guesses, even with
unlimited nonlinear processing of the visible residues. Check
whether all clean composites give exactly the same replies, so
the first nontrivial gcd can be charged via a height bound at
each possible prime. Compare to an ideal random collision search.
Check the identity and derivative on every pair of residues for
odd primes through 61 with \(q=7,11\). No training on labels.

### A smaller polynomial before measuring its risk

Try \(q=2^{32}-5,\ h=2^{24}\), stride \(E=2^sPq^{16}\),
consecutive blocks and \(N_0=1\bmod q\). Spend sixteen
digits per elementary coefficient, at most 337 digits
total. Check count extraction using \(2^{q-1}\bmod q^2\).
Repeat the 20-hit recovery test with the two extreme
clusters and one seeded mixed support, and check zero,
one, two and overflow. Compare the lower price of a
single polynomial evaluation to the whole selection
budget. A point evaluation alone earns no search gain.

The earlier harmonic bound becomes useless at this
size. For each sign count actual primes through
\(T=2^{166096405}\) via Brun–Titchmarsh above \(64q\),
counting possible even multipliers trivially below.
For larger primes sieve the complementary divisor
against all trial primes, then use Brun–Titchmarsh on
its complementary prime over the remaining progression.
Use the full uniform block distribution. Target a
combined loss below 0.39 on the entire block and a
conditional lower chance above 50%. Check an actual
prime certificate and the required free interval.
Reject a claim that this suffices for an annual search
unless an affordable evaluator is demonstrated.

### Additional end-to-end check

Use every pair of odd numbers between 3 and 97 in
the residue one modulo \(q=7,11,13,17,19,23,31\).
Require slope of valuation one and an invertible
count digit. Generate the actual full-product image
histogram, give only its ordered coincidence count
and the AP to the decoder, and compare to trial
factorization on every clean pair. Check the full
matrix including the two endpoint inputs. This is
an arithmetic test with no extrapolation of timings.

## Results and exact identities

### Regular inputs

Use \(D=N_0,\ E=N_1-N_0,\ N_i=D+Ei\), labels starting
at one. The [integer checks](torsion_image.py) prove the
107- and 521-bit Mersenne primes by Lucas–Lehmer. The
[32-bit check](torsion_word.py) proves \(4294967291\) by
trial division. For the latter two families take the least
\(k_0\ge K\) satisfying the fixed residues modulo \(P,q\)
and use \(N_i=2^s(k_0+Pq^w(hb+i))-1\) at \(w=1,16\)
respectively. The initial version has \(w=1,\ E=2^sPqt\).
Here and below the phrases 107, 521 and 32 bits refer to
\(q\), not the bit length of a candidate.

All fixed congruences are compatible by CRT. In the first
case the residues of \(ti\bmod q\) distinguish positions
across all blocks. The other two cases use ordinary consecutive
blocks. Bound \(P<2^{49323715}\) as in the [previous sieve](word_sigma.md).
Dropping partial endpoints, the numbers \(W\) of full blocks
satisfy the following bounds. In the first case subtract
at most \(h+2\) steps from \(K/(Pq^2)\), since \(t<q\).
In the other cases subtract at most two from \(K/(Pq^wh)\).

| Bits | \(h\) | \(\log_2 W\) exceeds | \(v_q(E)\) |
| ---: | ---: | ---: | ---: |
| 107 | 10,550,757 | 170,868,877 | 1 |
| 521 | 33,554,432 | 170,868,545 | 1 |
| 32 | 16,777,216 | 170,868,555 | 16 |

Every multiplier is strictly between \(K\) and \(2K\).
The [digit bounds](word_sigma.py) give exactly 100 million
digits. All candidates are odd, \(C\bmod P\), coprime to
every prime through \(2^{25}\), and \(1\bmod q\).
They have \(N_i=2\bmod5\) and \(4(N_i+1)<2^{3s}\) for the
[parameter-three proof and Fibonacci replay](inverse_block.md).
Above the sieve bound any shared prime would divide \(t\)
in the first family, hence every position, and is smaller
than \(q\). In the other families all positions are coprime.
Any prime position always exceeds half the largest position.

Call a block clean when no composite position has a prime
factor \(p=\pm1\bmod q\). The clean condition is used for
recovery. Every proposed hit must be proved independently.
Let \(T=2^{166096405}\). For either sign, a composite
with such a prime divisor has a proper divisor \(d\le T\)
of the same sign, by complementing if necessary. The
slope in \(b\) is a unit modulo any possible \(d\).
The uniform-block loss is at most
\(2h[(1+\log T)/(q-1)+T/W]\), below \(1.498\cdot10^{-17}\)
and \(1.126\cdot10^{-141}\) for 107 and 521 bits. The
last family needs the improved estimate below.

### Four routes from the local factors

First suppose \(q\nmid n\). The group of solutions to
\(x^q=1\bmod n\) has one independent factor of size \(q\)
for each distinct prime \(p=1\bmod q\) dividing \(n\),
by cyclicity and simple lifting. Writing \(p^e\parallel n\),
a nonidentity local root contributes the full \(p^e\)
to \(d_x=n/\gcd(x-1,n)\). Put
\(u_p=e(p-1)/q\bmod q\). Then
\[
 \sum_{x^q=1}\left((d_x-1)/q\right)^2
 =\sum_{J}(-1)^{|J|}\Big(\sum_{p\in J}u_p\Big)^2\bmod q.
\]
Each chosen component has \(q-1\) options. The result is
\(-u_1^2\) for one component, \(2u_1u_2\) for two and
zero otherwise. A zero digit still counts as a component.
For \(q\parallel n\) the additional local root is trivial.
If \(q^2\mid n\), the \(q-1\) new nonidentity roots at
that power contribute a ratio \(q\), making the digit
undefined. Replacing it with \(\lfloor d_x/q\rfloor\)
adds \(-1\bmod q\) only when there are no other marked
components. In the 107-bit design \(u_i=2(A+i)\).
Divide the sum by four. Singletons are negative squares,
pairs positive twice-products. The bounds
\(8(A+h+1)^2<q\) separate signs without wrap.

For \(w_i>0\), the local geometric sum in
\(\sigma(\prod_i N_i^{(q-1)w_i})\bmod q\) equals one
at any prime outside \(1\bmod q\) and equals
\(1-\sum_i w_i v_p(N_i)\) on those primes.
Setting \(w_i=1+A+i\) gives exactly the product of
negative tags \(-(A+i)\) on a clean block. Constant
weight one detects a first power, while repeated
factors can change that test. The literal index has
at least \((q-1)(A+2)\) times the log size of \(M\).

Next let the root group act by multiplication on residues.
Burnside gives the orbit count as the average of
\(\gcd(x-1,n)\) over the roots. It is also the distinct
image size of \(a\mapsto g(a/g)^q\bmod n\),
\(g=\gcd(a,n)\). Each gcd stratum is preserved and the
roots on \(n/g\) lift from the roots on \(n\).
For \(p^e\parallel n\) the local count is \(p^e\) on
unmarked factors and \(1+(p^e-1)/q\) on marked ones.
Their product modulo \(q\) is \(\prod_{i\in H}(1+2(A+i))\)
in the first clean family, with \(H\) the hit labels.
The ordinary power image loses the gcd strata on
repeated prime factors. For the equivalent cycle-square
calculation on arbitrary \(n\) coprime to \(q\), the
sum of \(((n-\gcd(x-1,n))/q)^2\) is \(n^2\) times
the displayed sum modulo \(q\), since \(d_x=1\bmod q\).
This prefactor matters away from the proposed progression.

### A polynomial with no gcd adjustment

Write \(D_0=2,\ D_1=X,\ D_{k+1}=XD_k-D_{k-1}\).
At an odd prime \(p\), write \(x=z+z^{-1}\). The two
groups are the split and norm-one tori of orders \(p-1\)
and \(p+1\), with \(z,z^{-1}\) identified and the two
points \(\pm1\) shared. On each torus \(D_q\) raises
\(z\) to \(q\). For \(p\ne q,\ p\ne\pm1\bmod q\)
both power maps permute. The derivative is
\(q(z^q-z^{-q})/(z-z^{-1})\), with limiting value
\(q^2\) at both endpoints for odd \(q\). It is a unit,
so the permutation lifts to every prime power. At
\(p=q\) the reduction is \(X^q\), with derivative zero.
The candidates exclude this factor.

For \(p=\varepsilon\bmod q,\ \varepsilon=\pm1\),
there are \((p-\varepsilon)/(2q)-1\) fibers of
size \(q\), two of size \((q+1)/2\) over \(\pm2\),
and the remaining nonempty fibers have size one.
The image size and ordered coincidence count are
\[
 I(p)=p-(q-1)(p-\varepsilon)/(2q),\qquad
 C(p)=p+(q-1)(p+1-\varepsilon-q)/2 .
\]
On clean inputs only the positive sign can occur.
CRT makes both counts multiplicative. Thus
\(I(M)=\prod_{i\in H}(1+A+i)\bmod q\) on the first
family. All four scalar decoders through two hits
use the same recovery step. For the product
\((L+ci)(L+cj)\), subtract \(L^2\) and divide by
\(cL\), getting quotient \(i+j\) and remainder
\(c^2ij\) because \(cij<L\) for these distinct
labels. Solve the quadratic over the integers.
Explicit listing of \(M\) image entries is infeasible.

For the repeated-factor control write
\(F_q(X,Y)=(D_q(X)-D_q(Y))/(X-Y)\).
It factors into the \((q-1)/2\) conics
\(X^2+Y^2-aXY+a^2-4\), where \(a=\zeta+\zeta^{-1}\)
for the nontrivial inverse pairs of \(q\)-th roots.
Substitution \(X=z+z^{-1},Y=\zeta z+(\zeta z)^{-1}\)
gives the factors, and degree and leading coefficient
give equality. At either marked sign these conics
are defined over the prime field. Each meets the
diagonal in two points. Two different conics meet
in four points by \((X\pm Y)^2=(a\pm2)(b\pm2)\).
The products on the right are nonzero squares since
the roots have square roots in their odd-order
group and Frobenius acts by a common sign on the
corresponding differences. There are no triple
intersections since the equation is quadratic in
\(a\) and the diagonal intersection specifies
\(a=X^2-2\). All intersections are transverse
by these factorizations. This gives
\(\kappa=(q-1)^2/2\) nodes. A smooth solution lifts
in \(p^{e-1}\) ways. A node has local coordinates
\(uv=0\) with \(u,v=0\bmod p\), giving
\(p^{e-1}[1+(e-1)(p-1)]\) lifts by valuation.
Consequently
\[
 C(p^e)=p^{e-1}\left[C(p)+(e-1)(p-1)\kappa\right].
\]
In general it differs from \(C(p)^e\).

## Recovering up to twenty positions from one count

Use \(Z=C(M)/M\) modulo a power of \(q\).
All nuisance factors cancel. If \(r=|H|\), then
\[
 Z=\prod_{i\in H}\frac{(q+1)N_i-q(q-1)}{2N_i}
   \equiv ((1+2q)/2)^r\bmod q^2 .
\]
For \(q=2^m-1\), \(Z^m=1+(2m-1)qr\bmod q^2\).
For the 32-bit prime use \(m=q-1\) and replace
\(2m-1\) with \(2m-(2^m-1)/q\bmod q\), which is
2025966838. These are units and \(h<q\), so every
clean support size is read exactly, including overflow.

Set \(R=2^rZ,\ U=(q+1)D-q(q-1)\).
Writing \(e_j\) for the elementary symmetric functions
of the **indices**, \(e_0=1\), cross-multiplication gives
\[
 \sum_{j=0}^r W_j e_j=0,\qquad
 W_j=E^j\big[U^{r-j}(q+1)^j-RD^{r-j}\big].
\]
Since \(U/D=1+2q\bmod q^2,\ R=1+2rq\bmod q^2\),
for \(1\le j\le r\) the bracket is \(-jq\bmod q^2\).
Thus \(v_q(W_j)=wj+1\). After subtracting all earlier
terms, divide by \(q^{wj+1}\) and solve for \(e_j\bmod q^w\).
Every later term vanishes at this precision. For capacity
\(c\) the single modulus \(q^{w(c+1)+1}\) suffices.
All \(e_j\le\binom cj h^j<q^w\) in each design, so
there are no unknown carries. For example at 521 bits
the maximum bound is \(2^{500}\). Recover the roots
of \(\sum_{j=0}^r(-1)^j e_j X^{r-j}\) by bisection.
Its real-rooted promise makes the sign variations
of coefficients after shifting by \(t\) exactly the
number of roots above \(t\), by Descartes' rule
applied to both signs. Exclude zero coefficients.
The [decoder](torsion_image.py) verifies each returned
integer root, all ranges and the original congruence.
A corrupted count can still produce a wrong proposal.

The ordinary factor \(M\bmod q^{w(c+1)+1}\) needed
for normalization is a regular rising product. The
[monic tree](summatory_blocks.py) handles it in
\(\widetilde O(\sqrt h)\) ring operations with fast
polynomial arithmetic. The ordered count \(C(M)\)
remains the central missing input.

## The 32-bit risk bound

Here \(q=4294967291,\ h=2^{24}\). Write \(G=2^sPq^{16}h\)
for the step in \(b\), and
\(\rho=\prod_{p\le B}(1-1/p)>0.031\) by the
[odd-sieve bound](cf_sieve.md). Then
\(G/\varphi(G)=q/((q-1)\rho)\). Work at a fixed
position and a fixed sign. Count all possible
contamination **before** conditioning on prime supply.

For marked primes \(p\le T\), the multiples occupy
at most \(1/p+1/W\) of the blocks per prime. Until
\(64q\) the only possible primes have even multiplier
in \(p=aq\pm1\). Above this threshold use the
Brun–Titchmarsh inequality \(\pi(x;q,\pm1)
\le2x/((q-1)\log(x/q))\) and partial summation.
The contribution per sign is bounded by
\[
 \sum_{j=1}^{32}\frac1{2jq-1}
 +\frac2{q-1}\left(\frac1{\log(T/q)}
     +\log\frac{\log(T/q)}{\log64}\right)+T/W
 <36.310/q .
\]

If \(p>T\) divides a composite, \(d=N_i/p>1\) is
at most \(T\) and has the same sign modulo \(q\).
The positions divisible by \(d\) give a primitive
progression of cofactors of step \(G\) with at most
\(\lceil W/d\rceil\) terms. Applying the interval
Brun–Titchmarsh inequality to this progression bounds
the probability per \(d\) by
\[
 \frac{2q(1+2^{-128})}{(q-1)\rho}\,
 f(d),\qquad f(x)=\frac1{x\log(W/x)} .
\]
Indeed \(T/W<2^{-128}\). Through \(X_0=q2^{550}\)
bound the sum of \(f\) by
\((1+550\log2)/((q-1)\log(W/X_0))\).
For \(x\ge X_0\), the number of admissible \(d\le x\)
of either **specified** sign is at most
\((\rho+10^{-8})x/q\). Use upper inclusion-exclusion
through order 20 on the forbidden classes at all
trial primes including two. The reciprocal sum is
below \(-\log(0.031)<3.5\). The next term costs
at most \(3.5^{21}/21!\), and the number of endpoint
errors is below \(\sum_{j=0}^{20}B^j<2^{501}\).
After dividing by \(x/q\) this adds at most \(2^{-49}\).
The bound includes the small-class endpoint by
counting the whole positive residue class.

Since \(f\) decreases here, partial summation above
\(X_0\) bounds the tail by
\[
 \frac{\rho+10^{-8}}q
 \left(\frac1{\log(W/X_0)}+
       \log\frac{\log(W/X_0)}{\log(W/T)}\right).
\]
After the interval sieve multiplier the contribution
from all larger primes is below \(7.201/q\) per sign.
The [rational audit](torsion_word.py) uses
\(\log_2 W>170868555\) and bounds the logarithmic
ratios from above by 17.14 and 3.60. Summing both
signs and all positions gives **0.339917634** rounded
up. This is a worst-case union bound over random starts.
It is deliberately conservative about nuisance factors
that might leave the selected label correct.

## Can we get the count or a witness cheaply?

### Moment test

Work over odd \(n\) and put
\(L_k(n)=\sum_{x\bmod n}(D_{qk}(x)-D_k(x))\).
By composition this tests the power sums of the
Dickson image with multiplicities. For a prime \(p\),
\[
 \sum_x D_j(x)=
 (p-1)[p-1\mid j]+(p+1)[p+1\mid j]\pmod p .
\]
Sum \(z^j+z^{-j}\) over both groups and divide by two,
including the endpoint contributions. The factor of
two from the two powers cancels that division.
For a polynomial the sum over \(p^e\) is \(p^{e-1}\)
times the sum over \(p\) modulo \(p^e\). Lift a residue
one digit at a time and sum the Taylor expansion, using
odd \(p\) in the linear term. CRT gives
\[
 L_k(n)=\sum_{p\mid n}\frac np
 \sum_{\delta=\pm1}\delta
 \big([p+\delta\mid qk]-[p+\delta\mid k]\big)\pmod n .
\]
For a marked prime position \(p=1\bmod q\) the
first nonzero degree is \(a=(p-1)/q\) and \(L_a=-1\).
Every test polynomial of degree below \(a\) fails
to distinguish this case, since its composition
has degree below \(p-1\). The monomial of degree \(a\)
also gives \(-1\) by its leading coefficient. The
[controls](torsion_moment.py) tested both bases.

In the first family \(q\nmid a_i=(N_i-1)/q\).
Set \(k=\prod_i a_i\). On a clean block the formula
gives \(M/\gcd(M,L_k(M))=\prod_{i\in H}N_i\).
Nonprincipal factors never contribute. Recover a
position by gcd bisection on the AP product or, for
one or two hits, by solving for the factors of this
product. For a pair the exact identity
\((2D+E(i+j))^2-4N_iN_j=E^2(i-j)^2\)
and the spacing of the possible sums determine
\(i+j\) by rounding \((2\sqrt{N_iN_j}-2D)/E\)
upward, since \(E h^2\ll D\). Then solve for \(ij\).
A single factor lies in the original interval,
a pair in its square. In the 521-bit family exclude
any slot with \(q\mid a_i\) first, with union cost
at most \(h(1/q+1/W)\), or use separate valuations.
For example \(L_2(7)=-1\) at \(q=3\), whereas
\(L_6(7)=0\). For the 32-bit family one can fix
\(N_0=1+q\bmod q^2\) for this particular moment,
again with ample supply. The collision decoder
itself needs no such restriction.

Any collection of positive Dickson indices able to
trigger every possible prime position by this identity
must have product divisible by \(\mathrm{lcm}_i a_i\).
For a progression with common gcd \(g\), each prime
power coprime to the reduced stride has at most one
root in each full period. Hence the product divided
by the lcm of the reduced terms divides \((h-1)!\).
In the first two designs \(g\le2(C-1)t\), taking
\(t=1\) in the second, since \(v_2(N_i-1)=1\)
and the odd primorial part divides \(C-1\). Thus
\[
 \log_2\operatorname{lcm}_i a_i\ge
 \sum_i\log_2 a_i-(h-1)\log_2 g-\log_2((h-1)!).
\]
The expanded positive indices alone cost over 438 TB
or 1.393 PB respectively, even if shared. A product
formula can describe \(k\) much more compactly.
No cost saving follows for the moment evaluation.

### Random, compressed and adaptive probes

For a single marked prime \(p\) the probability of
a collision between independent **distinct** uniform
inputs is \((C(p)-p)/(p(p-1))<q/(2(p-1))\).
A birthday search with \(l\) draws succeeds with
probability at most \(\binom l2 q/(2(p-1))\).
Thus even on a known prime, at least about
\(2^{166096142}\) random probes are needed to get
to half probability at 521 bits. Deliberate probe
choices require a separate argument.

On each clean composite the divided difference
\(F_q(x,y)\) is always a unit. This uses both the
permutation and its derivative when \(x=y\bmod p\).
It makes **every** gcd of a product of these tests
with any subproduct of positions one until some
prime position is hit. A probe can be evaluated
by a two-variable polynomial recurrence even at
\(x=y\), without testing a separate denominator.

Now consider the uniform block index \(b\). Fix all
independent random coins. On a path reporting only
unit gcds and failed guesses, allow adaptive residues
of \(b\) modulo integers of combined lcm \(L\)
with \(\log_2 L\le150000000\). This includes arbitrary
processing of the corresponding input and product
residues. For analysis refine each transcript by the
full residue \(b\bmod L\). The path is fixed on that
class by induction, and classes partition the start
interval. There remain \(V>2^{20000000}\) choices
on each. Allow at most \(2^{128}\) pairs of integer
expressions in \(b\) built with addition, subtraction
and multiplication to depth ten million from signed
constants of at most \(2^{30}\) bits chosen on this
path. Each can feed a divided difference, and arbitrary
products of those probes can feed the gcds.

At a prime position \(p=N_i=A_i+Gb\) substitute
\(b=-A_i/G\) in the rationals. Since \((p,G)=1\)
the specialized value reduces to the same answer
at \(p\). The two rational inputs have numerators
and denominators of log height at most
\(H=2^{10000000+31}\) by the binary height recurrence.
The specialized divided difference is **never
rationally zero**. Its conic factorization would
give \(\zeta+\zeta^{-1}\) satisfying a quadratic
over the rationals, impossible since its degree is
\((q-1)/2>2\). This includes the diagonal.
Clearing both denominators gives a nonzero integer
of log magnitude below \(q\,2^{10000000+35}\)
by the recurrence for \(D_q\) or the conic factors.
This argument also applies to a fixed menu of
rational specializations with the same height bound
and well-defined reductions. Branches on extra
denominator information require a separate analysis.

Each possible prime value for a fixed position
occurs at most once in the class, and divides that
integer on a successful probe. Even allowing one
prime divisor per bit, union over all pairs and
positions costs below \(2^{-9999000}\) after dividing
by \(V\). The bound is on the **first** exceptional
gcd along the default path, so adaptive ordering
does not change it. Charge all contaminated blocks
separately against the uniform distribution.

A proposed label fixed on that path is prime with
probability at most \(2GL/(\varphi(GL)\log V)\)
by interval Brun–Titchmarsh in a primitive class,
and zero in a nonprimitive class since \(GL<N_i\).
The slope ratio is below 39.283. All primes through
\(B\) were already charged, \(q\) is also charged,
and \(L\) adds at most \(150000000/25\) larger
primes. The [finite check](torsion_moment.py)
bounds five guesses by \(2.834\cdot10^{-5}\)
before contamination. Adding both exceptional events
still leaves **less than 0.00284%** at 107 or 521 bits.
At 32 bits use \(q/(q-1)\) for that conductor,
giving the same rounded bound before contamination
and **less than 34.00%** after it. This last
calculation uses the 32-bit guard above.
These are upper bounds for this access model without
any assumed prime occurrence rate. More general
arithmetic, disclosure of full modular results,
or a different distribution of starts remain open.

### Representation limits

For a clean one- or two-hit block the nonzero
function of \(x\) in the squared-digit sum has
support at most \(q^2-1\). Over the algebraic closure
of \(\mathbb F_q\), its translates span a space of
dimension equal to its additive Fourier support
since \(q\nmid M\). A basis of translates must cover
all \(M\) inputs. Hence at least \(M/(q^2-1)\)
frequencies are needed for reconstruction.

The off-diagonal collision matrix is a direct sum
of \(J_k-I_k\) on each fiber of size \(k\).
For one or two hits every nonsingleton fiber has
size \(q^a((q+1)/2)^b\) with \(1\le a+b\le2\),
never one modulo \(q>3\). Each such block is
invertible over \(\mathbb F_q\). Thus the rank is
\(M-(M/\prod_{i\in H} N_i)\prod_{i\in H}(N_i-1)/2^{|H|}\),
strictly above \(M/2\). This only rules out low-rank
reconstruction of the table. An individual scalar
could be easier to evaluate.

A corresponding local conic trace on the real
cyclotomic field is \((q-1)/2\) times the indicator
of \(p=\pm1\bmod q\), by the regular Galois action.
It can be evaluated locally when the prime is given.
Replacing all local Frobenius actions by the action
of \(M\) gives the identity for every block.
Recovering this trace by a linear combination of
characters on \(\mathbb F_q^\times/\{\pm1\}\)
requires all \((q-1)/2\) modes by Fourier inversion.
Neither restriction applies to arbitrary nonlinear
algorithms.

## Further test before evaluation · reciprocal at a branch point

Can one replace the enormous Dickson moment index by a
single reciprocal with a specified value at poles?
For \(n\) coprime to \(6q\), let \(I_n(y)\) equal
\(y^{-1}\) at every prime power where \(y\) is a unit
and zero at the other prime powers. Test
\[
 R(n)=24q\sum_{x\bmod n} I_n(D_q(x)-2)\bmod n .
\]
The proposed local result is \(q^2-1\) at either
marked sign, zero otherwise, with each prime power
contributing the prime result times \(n/p\).
If correct, check a direct factor-free implementation
against the predicted squarefree marked part on all
eligible \(n\le511\) at \(q=5,7,11\), including
repeated factors, and at every coprime pair below
50 for \(q=7\). Test the invalid shortcut of
returning zero at every global nonunit. Try to
telescope the summand as a rational difference.
Require an explicit evaluation cost before credit.

### The reciprocal removes the moment index

For \(m\) prime to \(p>3\), logarithmically
differentiate \((X^m-1)/(X-1)\) twice at one
to get
\[
 \sum_{\xi\in\mu_m,\ \xi\ne1}\frac{\xi}{(\xi-1)^2}
   =-\frac{m^2-1}{12}.
\]
The terms with \(\xi=1\) are omitted. In the two-torus
parametrization a torus of order \(m=p\pm1\) maps
\(g=\gcd(m,q)\) to one onto its subgroup of size
\(m/g\) under \(z\mapsto z^q\). The reciprocal
kernel at \(z^q+z^{-q}-2\) is the displayed one
and takes zero at the omitted point. Average the
two torus sums, including the endpoints. At \(p\)
an unmarked torus contributes zero since
\(m^2=1\bmod p\). A marked one contributes
\(-q((m/q)^2-1)/24=(q-q^{-1})/24\bmod p\)
after averaging. Hence the single sum satisfies
\[
 R(n)=(q^2-1)\sum_{\substack{p\mid n\\p=\pm1\bmod q}}n/p
   \pmod n,\qquad
 \frac n{\gcd(n,R(n))}=\prod_{\substack{p\mid n\\p=\pm1\bmod q}}p .
\]
For lifting, on nonpole classes apply the same
one-digit Taylor sum as for polynomials. Pole classes
are zero at every lift by definition. A marked odd
prime exceeds \(q+1\) since the multipliers of \(q\)
are even, so \(q^2-1\) is a unit there. This proves
the squarefree-part statement even with repeats.
On clean blocks it gives precisely the product of
prime positions, with no bound on the number of hits.
It also supplies a local test at \(n=N_i\) with a
known residue \(q^2-1\) on primes.

The [direct implementation](torsion_reciprocal.py)
starts with \(g=\gcd(y,n)\), replacing \(g\) by
\(\gcd(g^2,n)\) until stable. It then returns
\(g((gy)^{-1}\bmod(n/g))\). The factor \(g\)
contains exactly the full offending prime powers.
This takes at most logarithmically many doublings
in the bit length of \(n\), plus the inverse.
It avoids prior factorization but requires \(n\)
evaluations in the literal sum. The 439 eligible
individual and 77 product tests used 165,148 summands.
All agreed. Treating every global nonunit as zero
gave 94 wrong sums and two wrong marked parts.

A fixed rational forward difference over characteristic
zero cannot telescope this summand. It has a simple
pole at 2 and double poles at the nontrivial traces
\(\zeta+\zeta^{-1}\), by
\(D_q(X)-2=(X-2)\prod_a(X-a)^2\).
No two traces differ by a nonzero integer since
they are conjugates with equal absolute field trace.
None is a translate of 2 since the degree exceeds
one. In \(H(X+1)-H(X)\), the principal coefficients
of each order must sum to zero along each integer
translation orbit. Even subtracting the simple
endpoint term leaves isolated double poles. This
argument leaves open finite modular identities and
transformations other than translation.

## Prices, measurements and decision

The statistical assumption for each new population
is the [20 binomial moments after TF25](word_sigma.md),
with \(p_-=1.7810724\cdot25/332192809\) and
\(p_+=p_-(332192809/332192807)q/(q-1)\).
In the first family large offset collisions can occur
only at primes dividing \(t\), since \(i-j\) is
smaller than \(B\). Their total log bit length is
below 107. Use the [earlier product bound](coded_sigma.md)
with 107 in place of 6816, and combine the alternating
bounds for one and two hits. In the other families
all larger varying residues are distinct. Lower-bound
at least one hit through order 20 and subtract
\(\binom h{20}p_+^{20}/21\) for more than 20 hits.
For 521 bits the existing slightly larger upper rate
in the at-least-one function is conservative.
Subtract the unconditional composite allowance and
a \(2^{-128}\) failure cap for drawing a uniform start.

| Bits | Hits handled | Count bytes | Prior to contamination, approx. | After allowances | Max seconds per slot |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 107 | 2 | 54 | 58.6935% | 58.6935% | 1.665 |
| 521 | 20 | 1,433 | 98.8846% | 98.8846% | 0.524 |
| 32 | 20 | 1,348 | 89.4474% | 55.4556% | 1.047 |

These are projections **conditional on obtaining the count
within budget**. For 521 bits the over-20 allowance is
\(2.246\cdot10^{-7}\). Independent common-rate mixtures
at ±25%, ±50% and ±100% give 98.11%, 94.66% and 49.97%
after losses. For 107 bits these figures are 56.53%,
49.80% and 20.18%. This sensitivity comes from uncertainty
in the incidence of primes within a block. It is not a
confidence interval. The actual risk of missing primes
on an unsolved target block is unknown.

The starting interval can be sampled with about 21.4 MB
per draw, retaining one draw at a time. A single input
requires about 41.5 MB and \(P\) at most 6.17 MB.
The literal products have upper storage costs of 438.12 TB,
1.394 PB and 696.66 TB respectively. Use a product tree
on the 2,063,688 odd sieve primes to form \(P\), followed
by CRT, random sampling, individual reconstruction or
modular product evaluation, the count, elementary recovery,
integer root isolation, logging and any retries. All must
fit within the setup and selection allocation. Only one
decoded candidate is sent through proof and replay.
The historical price is 6.6899224 ms per large product,
42.771 days per proof path, with 76 days plus one ms per
original raw position reserved. This leaves 203.32 days
for selection. At double and triple product cost the
allowance becomes 117.78 and 32.24 days. A second count
after a failed proof allows 80.27 or 16.12 days per count
at the first two rates. At triple price there is no room
for that retry.

At 32 bits even one point of \(D_q\) evaluated at every
position with a 62-product binary ladder would cost
80.54 T4-days at parity. Two points leave about 42 days
and a negligible random collision probability. Building
the full image or summing all reciprocals is vastly more
expensive. The direct TF25 price is 5,171,233 trials plus
one replay or 605,555 T4-years for 50% before operating
overhead. The earlier TF28 estimate of about 325,000
T4-years remains the better direct strategy.

### Reproduction

~~~sh
/usr/bin/time -l nice -n 15 python3 -B torsion_image.py
/usr/bin/time -l nice -n 15 python3 -B torsion_controls.py
/usr/bin/time -l nice -n 15 python3 -B torsion_moment.py
/usr/bin/time -l nice -n 15 python3 -B torsion_word.py
/usr/bin/time -l nice -n 15 python3 -B torsion_reciprocal.py
~~~

The full-product decoder used 70,931 inputs summed across
27 small histograms. It recovered all five empty, 15 singleton
and seven double supports. The 107-bit tests covered 595
singletons and pairs. The 521-bit tests checked 72 synthetic
supports through 521 hits, including overflow, taking 7.39 s
for all decodes in the final run. At 32 bits seven synthetic
supports took 0.72 s. The synthetic rows use the exact prime
formula and a nuisance unit, without assigning labels to
actual large positions.

The [local checks](torsion_controls.py) matched 1,032 root
and 3,096 divisor-sum tests. The unweighted divisor sum
and root count differed 44 times. There were 833 normalized
images and 126 ordinary power-image discrepancies. The
Dickson checks covered 1,020 independent binary ladders,
2,905 collision totals, 1,473 permutations, 564 split and
573 nonsplit primes, and 51 ramified cases. All 51 repeated
active cases broke the naive prime-power substitution.
The [moment checks](torsion_moment.py) matched 9,324
degree pairs, 195 candidate degrees, 87 two-input blocks,
1,280 lcm checks and 40,946 divided differences. There were
28 nonzero candidate moments on composites.

On the nine small blocks, 11 of 40 positions were prime
in six positive blocks. Each method screened the whole
pool and stopped proving within each block at the first
success. All found six and retained all 11 primes.

| Method | Kept | False passes | Proofs attempted | ms through replay |
| --- | ---: | ---: | ---: | ---: |
| Uniform order | 40 | 29 | 17 | 0.73 |
| TF97 | 13 | 2 | 7 | 1.10 |
| First Dickson collision | 20 | 9 | 11 | 2,556.61 |
| Same condition from factors | 20 | 9 | 11 | 0.74 |

The direct screen used 1,522,272 probes. Its small-grid
yield lift was 2× versus 3.08× for TF97. The counts
are exhaustive within the stated tiny census, with no
out-of-sample performance claim. The available algorithms
do not meet the target evaluation cost.
