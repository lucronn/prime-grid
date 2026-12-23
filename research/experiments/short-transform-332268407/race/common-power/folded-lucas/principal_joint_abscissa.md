# Can projections cancel two-square points across the Proth list?

There is a discrete obstruction to pairing solutions before recovering the other coordinate. At two distinct labels, even allowing rational points on both circles, a shared absolute first coordinate of denominator at most \(2^{55365452}\) must be **one**. This happens precisely on pairs among the 6,689 square-multiplier labels. They are all outside the [current selection](principal_onenorm.md).

In particular, independently rotating the points by rational rotations of that height cannot make any two different eligible labels cancel in one abscissa bin. There is even a common family of more than \(2^{55365445}\) rotations on which the abscissa determines the label, the original positive odd-first point and the rotation, including for imprimitive points. This is a lower bound on the size of a table explicitly retaining all such occupied entries if at least one point exists. A calculation seeking only the final parity can still use coarser bins, cancellations after summation or a different operation.

[Exact constants and controls](principal_joint_abscissa.py) · [Earlier obstruction for identities on whole circles](proth_diffusion_fareybypass.md) · [Primitive parity criterion](principal_orbit_sampler.md)

## A single possible collision at each scale

Put
\[
 m=332192807,\quad K=3\cdot2^{26}-1,\quad
 n_k=1+k2^m,\quad k=2\bmod3,\quad 0<k\le K,\quad
 H=221461870 .
\]
Consider any fixed positive integer \(D\le 2^{110730904}\) with \(4\nmid D\). For every label consider all the integer solutions of \(P^2+V^2=D n_k\). Both coordinates are strictly smaller in absolute value than \(2^H\), since \(n_k<2^{m+28}\).

Suppose the same absolute P occurs on distinct labels k and l, with respective other coordinates V and U. Then
\[
               (V-U)(V+U)=D\,2^m(k-l).
\]
Neither factor vanishes and both have absolute value strictly below \(2^{H+1}\). Each therefore has 2-adic valuation at most H and at least \(m-H\). Hence \(2^{m-H-1}\mid V\). Substituting into the norm equation gives
\[
                 P^2=D\bmod 2^{\min(m,2m-2H-2)}
                    =D\bmod 2^{H+2}.
\]
This is impossible for even D or \(D=5\bmod8\). For odd D any two such P have squares congruent modulo \(2^{H+2}\), so either their difference or their sum is divisible by \(2^{H+1}\). The size bound forces equality up to sign. Thus across all labels there is **at most one absolute P** where any collision is possible. This argument covers the projection \(P=ax+by\) of integral points with \(V=bx-ay\), even if the direction varies from point to point among all primitive integer pairs with \(a^2+b^2=D\).

For \(D=C^2\) with C odd, the unique possible absolute P is C, since C itself satisfies the congruence. Thus \(V^2=C^2 k2^m\), which requires \(k=2r^2\) because m is odd. Conversely each such k has \(P=C,\ V=C r2^{(m+1)/2}\). Here \(1\le r\le10033,\ 3\nmid r\), giving exactly 6,689 choices. Their other known high-valuation points were [classified independently](principal_orbit_tail.md).

## Arbitrary rational abscissas

If \(X^2+Y^2=n_k\) with rational coordinates, X and Y have equal reduced denominators. Indeed, if a prime occurs in one denominator, cancellation of the negative valuation in the sum of squares requires equal negative valuations of X and Y. Their common denominator C is odd, since otherwise two odd squares would sum to zero modulo four after clearing denominators.

At a shared absolute X, both labels consequently use the same C. Taking \(P=CX\), \(V=CY\) and \(D=C^2\) proves the claim for \(C\le2^{55365452}\). This works even for rotations chosen separately for each point, since only the reduced denominator of the resulting X matters. The height restriction has content. At \(m=7\), \(25^2+4^2=1+5\cdot2^7\) and \(25^2+28^2=1+11\cdot2^7\) already collide outside the stated inequality.

## Injectivity within each label

Write \(z=x+iy\) for a point with x positive odd and y positive even. Take rational units \(\lambda,\mu\in\mathbb Q(i)\) of complex absolute value one whose denominators are coprime to \(n_k\). For two points z,w of norm \(n_k\), equality of the real parts of \(\lambda z,\mu w\) implies that these products are equal or conjugate. Accordingly \(z/w\) or \(z/\bar w\) is a rational unit of denominator coprime to \(n_k\). Its denominator also divides \(n_k\) by rationalizing this last quotient of integral points. Thus it is a Gaussian integer of norm one. The units \(\pm i\) swap the coordinate parities. Positive signs preclude the conjugated case and negation. Hence \(z=w\) and \(\lambda=\mu\). For absolute real parts one can also have \(\lambda=-\mu\), which is excluded by taking all rotations in the open upper half-plane.

Combined with the preceding result, this proves injectivity on all triples of eligible label, point and rotation under these height, denominator and sign conditions. No information about other coordinates or a common formula for different labels was used.

## A common large set of rotations

Let \(L=11\cdot2^{27682722},\ M=L/2\). Use odd \(1\le u\le L\) and even \(1\le v\le L\). For coprime u,v put
\[
                    \lambda=(u+iv)/(u-iv).
\]
These are distinct upper half-plane rotations and have denominator at most \(u^2+v^2\le 2L^2<2^{55365452}\). Write A for the product of all 4,798,529 eligible inputs. It suffices to impose \(\gcd(u^2+v^2,A)=1\). The [34-bit sieve](proth_eta_band34.md) ensures every prime dividing A is greater than \(2^{34}\), and there are fewer than \(48\cdot10^{12}\) distinct such primes by the total binary length.

The following elementary count proves existence of many rotations simultaneously. It does not require building A or knowing its prime divisors. Put \(B=2^{52}\). At each odd prime \(q\le B\) forbid \(q\mid u,v\), and when \(q>2^{34}\) also forbid \(q\mid u^2+v^2\), even if q does not divide A. The forbidden fraction \(a_q\) on complete residue pairs is \(1/q^2\) in the first range and at most \(2/q\) in the second, by the quadratic equation. All \(a_q\le1/9\). Every prime between \(2^d\) and \(2^{d+1}\) divides \(\binom{2^{d+1}}{2^d}<2^{2^{d+1}}\). Consequently
\[
       \sum_q a_q\le \frac19+\frac16+\sum_{d=34}^{51}\frac4d<2 .
\]
The first two terms bound the sum of inverse squares over odd integers starting at three by the first term and an integral.

For independent uniform residues the surviving fraction is \(\prod_q(1-a_q)>e^{-9/4}>1/10\), since \(-\log(1-a)\le9a/8\) here. The Bonferroni lower estimate through intersections of seven forbidden events is within \(2^8/8!<1/150\) of this product, by bounding the eighth elementary symmetric function. In the actual box, each intersection of up to seven events has period \(Q\le B^7\) in each parameter index because q is odd. The Chinese remainder theorem gives the independent density on complete periods. Boundary rows and columns change it by at most \(4Q/M\). There are at most \(8B^7\) terms in the lower estimate, making the total error less than \(2^{-90}\).

For primes \(q>B\) dividing both parameters the lost fraction is at most \(\sum_{a>B}4/a^2\le4/B\). For each \(q>B\) dividing A, fixing u leaves at most two residues for v, costing at most \(2/q+2/M\) of the box. The total of \(2/q\) over these primes is below \(1/45\) by their number, and the total of \(2/M\) is below \(2^{-90}\). The retained fraction exceeds
\[
           1/10-1/150-1/45-2^{-46}>1/15.
\]
Finally \(M^2/15>2^{55365445}\). The argument counts a common family. It assigns no lower bound on the work of an algorithm avoiding the explicit rotation table.

## Numerical checks

The replay checked Gaussian generation against direct square enumeration on all nonsquares below 10,000 that are odd or twice odd. At exponents 53, 59, 61 and 65, with \(k\le128\), it examined 2,322 scaled norms and 11,244 ordered rational point occurrences from square scales. All 22 repeated absolute-coordinate bins met the congruence and the square-scale bins recovered exactly the expected exceptional labels. It separately checked 1,908 rotated abscissas on nonspecial labels, allowing both signs of each test rotation. Every abscissa was distinct. The run used 0.46 user CPU seconds and 29.5 MB peak resident memory with Python 3.12 and python-flint 0.9.0.
