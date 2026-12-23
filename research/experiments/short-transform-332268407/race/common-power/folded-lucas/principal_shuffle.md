# Direct parity tests for the exponent window

For \(n=1+5\cdot 2^m\) with odd \(m\ge3\), a single coefficient of a permutation determinant gives the primality bit. Equivalently, the same bit occurs at position five of one integer determinant. An independent representation count provides the parity of an interval through two coefficients of a binary series.

I checked both methods against the [batch gcd](principal_window.md) on all 127 nonempty subsets of seven consecutive candidates. The direct implementations are slower than Proth testing. The first matrix elimination below produces an object with exponentially large rank in either of two natural digit orders. A separate finite-window result rules out certain short linear recurrences across the exponents.

[Determinant replay](principal_shuffle.py) · [Representation counts, batch comparisons and recurrence bounds](principal_shuffle_theta.py)

## One permutation and one interval

On indices \(1\le x<n\), let \(P\) have its row x entry 1 at \(3x\bmod n\), with all other entries zero. Put \(D_{xx}=[3x<n]\) on a diagonal matrix, and form
\[
 F_n(z)=\det(I-P+zD).
\]
Since \(3K=n+1\), the permutation is just the transpose of a three-row array with K columns, dropping the two fixed endpoints. The marked indices form its first row with zero removed. Then
\[
 [n\text{ prime}]=[z^5]F_n(z)\bmod2
                =\left\lfloor F_n(2)/32\right\rfloor\bmod2.
\]
This refines the [signed-cycle formulation](proth_divisor_signed.md) for multiplier five. To obtain the one-bit query for any subset, XOR these bits over its indices. The answers are exact even when candidate labels share factors.

### Proof

For each cycle C, let \(w_C\) count its members in the first third. Factoring by cycles gives
\[
 F_n(z)=\prod_C ((1+z)^{w_C}-1).
\]
Put \(b(x)=\lfloor 3x/n\rfloor\in\{0,1,2\}\). Since n is odd, the parity of x changes under the permutation exactly at digit 1. Negation \(x\mapsto n-x\) exchanges digits 0 and 2 and preserves digit 1.

At a prime, 3 is a nonsquare since \(n\equiv5\bmod12\). Its order is \(2^m\) or \(5\cdot 2^m\). There are five cycles or one cycle, and negation is exactly half a turn on each. Opposite points have opposite parity. The digit 1 occurs an odd number of times in the first half and equally often in the second, hence \(2\bmod4\) times overall. The other two digits occur equally often, so each has odd count. In the five-cycle case the coefficient of \(z^5\) is odd and \(F_n(2)=32\bmod64\).

With one cycle the count \(w=(n-2)/3\) is \(5\bmod8\), giving odd \(\binom w5\) by Lucas's theorem. The case \(m=3\) has five cycles, since 3 has order 8 modulo 41. For odd \(m\ge5\) one has \(n=17\bmod48\), so \(w=5\bmod16\) and \(3^w-1=50\bmod64\).

A composite n has at least two distinct prime factors. Its residue \(2\bmod3\) excludes a square. If \(n=q^d\) for d odd and at least three, the odd factor \(1+q+\cdots+q^{d-1}>5\) divides \(n-1\), impossible. Choose two prime factors p and q. Let r and s be the local orders of 3, with \(a=(p-1)/r,\ b=(q-1)/s\). The elements of additive orders p, q and pq alone contribute
\[
 a+b+ab\gcd(r,s)
\]
cycles. If \(a=b=1\), both orders are even and this sum is even and at least four. Otherwise it is at least five. The total cycle count is odd by Zolotarev's sign formula, since \((3/n)=-1\) and the nonzero set has even size. If \(n>pq\), at least two further nontrivial divisors contribute additional cycles. Therefore there are at least five cycles, and equality requires \(n=pq,\ \{a,b\}=\{1,2\},\ \gcd(r,s)=1\).

In this equality case some cycle C has odd length, so its negative is a different cycle. The count of digit 1 on C is even by parity around a full cycle. Hence \(w_C+w_{-C}\) is odd. At least one factor has even linear coefficient and contributes a multiple of four at \(z=2\). This kills the fifth coefficient modulo 2 and the determinant modulo 64. Six or more cycles automatically do the same. For example, 161 has five cycles with first-third counts \(25,19,5,2,2\).

## Numerical checks and cost

I compared integer determinants of the full matrices at 41, 161 and 641 with the cycle calculation. I also performed sparse substitution modulo \(2,z^6\) through \(m=15\). The cycle calculation agreed with FLINT primality and scalar Proth on every odd m from 3 through 19. In one low-priority run at the prime 163,841, scanning the cycles took 10.7 ms versus 0.344 microseconds per direct test. Even when six cycles allow early termination on composites, confirming a prime this way reads \(n-1\) positions.

### Eliminating the unmarked positions

If any cycle misses the marked set, the determinant vanishes. Otherwise eliminating all unmarked vertices gives \((1+z)I-R\) on the first third, with R sending each point to its first return. This smaller permutation has very high matrix rank when split into high and low digits as follows.

Choose \(k\ge1\), and radix \(W\ge3^k\) coprime to n with \(n>3^{k+1}W\). For every k-digit ternary word starting with 0 and followed only by 1 or 2, let d be its value. Pick a multiple x of W in
\[
       dn/3^k < x < (d+1/3)n/3^k .
\]
Such a multiple exists by the width. Its itinerary gives the first return \(y=3^kx-dn\) at time k. Reshape the array \(R_{xy}\) to rows \((\lfloor x/W\rfloor,\lfloor y/W\rfloor)\) and columns \((x\bmod W,y\bmod W)\). Our chosen columns are \((0,-dn\bmod W)\), all distinct. Each selected high row fixes x once its low digit is zero. There is just one return for that x, giving an identity minor of size \(2^{k-1}\) up to ordering.

The replay checked 20 digit splits by following the trajectories. For the first prize exponent, interval arithmetic permits \(k=104795163\) with either \(W=3^k\) or \(W=2^{166096404}\). An exact representation of the full return array as a sum of high-digit times low-digit terms requires at least **\(2^{104795162}\)** terms. This bound concerns that intermediate array. Direct extraction of a determinant bit could bypass it.

## Independent arithmetic using representations

Write \(j=(m-3)/2\) and \(n=1+40\cdot4^j\). Every prime factor splits in \(\mathbb Q(\sqrt{-10})\) since \(-10\) is a square modulo that factor. The order of discriminant \(-40\) is maximal and has two reduced primitive forms, \((1,0,10)\) and \((2,0,5)\). Conjugate ideals therefore have the same class. All integral ideals of norm n have one common class, which is principal because \(1+2^{j+1}\sqrt{-10}\) has this norm. Each split prime power of exponent e gives \(e+1\) independent choices of allocation between the two prime ideals. Primitive representations require allocating each full power to one side.

In \(x^2+10y^2=n\), choose \(x=10k+1\) by sign and take \(y=2Y>0\), forced even by reduction modulo 8. Both coordinates are nonzero. The only units are \(\pm1\), and conjugation pairs the ideals since n is nonsquare. Consequently
\[
 \#\{(k,Y): k\in\mathbb Z,\ Y>0,\ k(5k+1)/2+Y^2=4^j\}
     =\tau(n)/2 .
\]
Requiring \(\gcd(10k+1,Y)=1\) changes the count to \(2^{\omega(n)-1}\), giving prime status by parity. Dropping that restriction can fail even on this family. At \(j=25\), \(n=7^2\cdot919101964769489\) with the latter factor prime. The unrestricted count is three and the primitive count is two.

Over the binary field define
\[
 C(q)=\sum_{\substack{k\in\mathbb Z,\ Y>0\\\gcd(10k+1,Y)=1}}
       q^{k(5k+1)/2+Y^2},\qquad H(q)=\sum_{i\ge0} C(q^{4^i}).
\]
Then \(H+H^4=C\) and \([q^{4^r}]H\) gives the parity through index r. An interval takes a difference of two prefix coefficients. I checked the counts through \(j=18\) and built H directly through degree \(4^8\). All 127 nonempty subsets of \(j=2,\ldots,8\) agreed between the determinant, prefix differences and the batch gcd quotient. Extracting the required coefficients quickly remains open.

## A bound on linear recurrences in the exponent

Suppose a binary linear state of dimension D outputs \(uM^jv\) on the entire target window, \(j=(332192807-3)/2\) through the next 332,192,806 positions. Even if only those outputs are required to match, **a nonzero prime bit anywhere in the window requires \(D>3{,}732{,}503\)**. For the shorter interval the corresponding number is 1,866,251. This includes a fixed linear transition for repeatedly taking the fourth section of C. A prefix transition for H gives a transition of the same dimension for adjacent prefix differences.

Here is the finite-window argument. The [script](principal_shuffle_theta.py) lists 13 triples of period, prime divisor and excluded residue. Each has period at most 89, and direct powering verifies that the indicated trial prime divides every label in that residue class. All these primes are proper divisors throughout the target window. If \(D\le\lfloor L/89\rfloor\) for the window length L, each excluded subsequence contains at least D consecutive zeros in its own indexing. The nilpotent part of M has expired by the window start. On the invertible part, Cayley–Hamilton extends each such zero subsequence in both directions.

For the resulting doubly infinite sequence, call a nonzero eigenvalue active when its generalized exponential term contributes to the scalar output. Over the algebraic closure, terms have the form \(\lambda^i\sum_j c_j\binom ij\). Two observations give the dimension bound.

* On an excluded residue modulo an odd d, every active rate \(\lambda\) needs a different active rate with the same d-th power. Indeed odd-step sampling preserves the highest binomial degree and scales its coefficient by \(\lambda^r\) at offset r. This follows by expanding \((1+X)^{di+r}\) in \((1+X)^d-1\). Different sampled rates are linearly independent as generalized exponential sequences.
* For distinct prime periods one can move to a partner to add that prime to the order of a rate if missing. Multiplication by a primitive root of this prime order preserves all other prime parts. If we then project rates by raising to a power coprime to the retained primes, the projected set has at least the least common multiple of the orders of 2 modulo those primes, by Frobenius conjugacy. Additional independent partner directions killed by the projection multiply this count inside each fiber.

For the even slice \(j=2i\), retain periods \(11,23,29,83,13\), giving degree 189,420. Project by \(3\cdot5\cdot43\cdot89\). The independent canceled directions 3, 43 and 89 each double the fiber. Period 5 excludes two distinct residues, so a pair of rates alone cannot cancel at both offsets. Their ratio would be a nontrivial fifth root and its power at the offset difference would have to be one. The factor at 5 is thus at least three. A nonzero even slice needs at least \(189420\cdot2\cdot3\cdot2\cdot2=4546080\) dimensions.

If that slice is zero, the exclusions at periods 3 and 6 leave only \(j=6i+5\). The slice here retains \(11,23,29,83,17\), giving degree 126,280, where 17 comes from the period-51 restriction. Project by \(25\cdot89\). Every fiber has at least two choices along 89 and at least three along 25. A lone pair along 25 must already be partners for period 5 and cannot cancel at the period-25 offset, which differs modulo 5. The six shifts are supported on disjoint residue classes, multiplying the dimension of the slice by six. This gives \(6\cdot126280\cdot3\cdot2=4546080\) dimensions again. Both bounds contradict the assumed D.

A simpler limit applies to a uniform finite-state generator that must work for all j. Any periodic tail containing a prime at j with value p would repeat at \(j+\text{period}\cdot\operatorname{ord}_p(4)\). The new label would be a strictly larger multiple of p. Thus all prime outputs must precede the periodic tail.

## Memory comparison for the gcd method

The [earlier 2.52 PB estimate](principal_window.md) is for one dense residue on the full set of survivors. The shorter interval used for the 28-query calculation has 15,167,584 survivors. Its sum of exponents is 7,557,801,051,586,842, so one dense residue for **all** those labels takes about **944.73 decimal TB**. A random half-sample averages about 472.36 TB. Subsequent bisections shrink that width. The calculations in this report used small examples and compact size formulas.
