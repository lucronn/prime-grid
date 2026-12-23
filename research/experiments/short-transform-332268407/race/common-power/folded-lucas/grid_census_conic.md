# Testing the Pell orbit with shared products

For odd prime p let \(M=2^p-1\). I tested two ways to check necessary conditions for the [three-position Pell overlap](grid_census_invert.md). First, two power maps on the conic must be permutations. Second, signed square tests from random draws can eliminate composites with a provable error bound. Both admit a common polynomial calculation across candidates.

**The combined random calculation took 198.6 ms for 13 small candidates, versus 0.0298 ms for individual Lucas–Lehmer tests.** It needs exponentially many positions as p grows. A separate [conditional verification bound](grid_census_lift.md#prime-exponents-and-the-condition-modulo-eight) shortens the Lucas suffix by 18.64% if the first permutation is independently certified. The cost of producing that evidence rules out this implementation as a discovery shortcut.

[Replay](grid_census_conic.py) · [Census and timing model](grid_census.md)

## The permutation conditions

In the group \(x^2-3y^2=1\bmod M\) use multiplication of \(x+y\sqrt3\). At a prime M the order is \(M+1=2^p\), so cubing and raising to p both permute the group. A failed permutation rules out primality and therefore the overlap.

At a prime power \(q^e\parallel M\) the order is \(q^{e-1}(q-(3/q))\). At a split prime the two factors of the norm are inverses. At an inert prime use the kernel of the finite-field norm. Each point has q lifts per additional power by the nonzero gradient. Every q has \(\operatorname{ord}_q 2=p\), so \(q=1\bmod p\) and \(q=\pm1\bmod8\). An exponent permutes a finite abelian group exactly when it is coprime to its order. Consequently

* Cubing permutes the group exactly when every q is 7 modulo 8. Use \((3/q)=(-1/q)(q/3)\).
* Raising to p permutes it exactly when every q has \((3/q)=-1\).
* Both hold exactly when every q is 7 modulo 24.

At \(p=349\) the three prime divisors are all 7 modulo 24 with \(v_2(q+1)=5,5,6\). Thus the two maps both permute the group at this composite.

## Exact product without supplied factors

For a unit d put
\[
 B_d(M)=\prod_{x=1}^{(M-1)/2}(1-dx^2)\pmod M .
\]
Modulo each \(q^e\parallel M\), this is zero if \((d/q)=1\) and two otherwise. In the first case a square root of \(1/d\) lifts, and one of the two signs occurs in the range. In the second case the half product at q is \(1-d^{(q-1)/2}=2\bmod q\), since the nonzero squares form a cyclic group of size \((q-1)/2\).

To lift the nonsquare case, a full product modulo \(q^j\) reduces to the q-th power of the preceding full product modulo \(q^j\). Expand over the q lifts of each argument. Linear terms cancel since q is odd, and the quadratic terms vanish modulo \(q^j\) for \(j\ge2\). Thus the full product is \(4^{q^{e-1}}=4\bmod q^e\) by \(2^p=1\bmod q^e\) and \(q=1\bmod p\). Extending to M repeats the full period \(M/q^e=1\bmod p\) times. The full product is the square of the desired half product. Modulo q the half product is \(2^{M/q}=2\), selecting the positive sign throughout the lift.

The first condition is \(B_{-1}=2\). The joint condition is \(B_{-1} B_3=4\). One block polynomial can evaluate the joint condition across several p. Include x=0 for free. A block of width w pairs opposite offsets a about a half-integer center, with Y the square of twice the center. The pair contributes
\[
 (1-d(Y+a^2)/4)^2-d^2a^2Y/4.
\]
The replay multiplies these quadratics in a tree and evaluates at all centers modulo the product of the candidate moduli. At each requested endpoint it reads one residue and divides out the completed modulus. On exponents 17, 19, 23, 29, 31 the residues were 4, 4, 0, 0, 4. The computation took 530 ms versus 0.0102 ms for the five individual tests.

## What the published records reveal

I read the odd prime exponents through 1,499 in Cunningham Table 2−. For the 203 completely listed composites the p map passed 16, cubing passed 13 and both passed four. Those four are 349, 577, 631 and 647. FLINT independently proved primality of their twelve listed factors. The other table checks used the published classifications, exact divisibility and probable-prime checks. Lucas–Lehmer confirmed all 14 prime cases. Another 21 entries had an unresolved composite component. [Cunningham table](https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt)

I chose 23 after examining the four exceptions. For \(p\ne11\) take \(d=23(M/23)\) where the parentheses denote the Legendre symbol. Its Jacobi symbol modulo M is −1 by reciprocity. There are only two choices of d, determined by p modulo 11. For \(q=7\bmod24\) the required sign is equivalent to \((q/23)=(M/23)\). Thus comparison uses only p modulo 11 and q modulo 552. The exceptional exponent 11 is already composite. In the same table the third condition rejects the four exceptions and the three remaining partial records at 1,237, 1,423 and 1,493. These are selection results on the development data.

I then checked the fixed rule against the separate [archive of prize-size composites](orbit_product.md). Each eligible published q passed FLINT primality and \(2^p=1\bmod q\). The counts are distinct exponents with at least one disqualifying published factor, credited at the first failed condition.

| Included factors | Inputs | Cubing | Further p map | Further signed 23 | Inconclusive |
|---|---:|---:|---:|---:|---:|
| All | 3,212 | 1,681 | 818 | 351 | 362 |
| Above 76 bits | 169 | 93 | 41 | 18 | 17 |
| Above 84 bits | 53 | 35 | 9 | 3 | 6 |

These are previously rejected candidates. Their factors supplied the local signs. The live census would require a way to compute the checks directly.

## Shortening and combining 26 random tests

Take a batch with largest exponent P. Each draw D uses \(P+64\) independent uniform bits shared by the batch. For each M, a proper nontrivial gcd with D rejects it. Ignore a zero residue. Otherwise select \(d=-(D/M)D\) by Jacobi so \((d/M)=-1\). Keep M only if
\[
 \gcd\left(M,\prod_{0\le x<2^{(P-1)/2}}(1-dx^2)\right)=1.
\]
A prime always passes. Sharing the random draw needs no independence across labels.

At a composite M choose \(q\mid M\) with \(q\le\sqrt M\) such that another prime divisor has odd multiplicity. This is possible because M cannot be a prime power. An even power is impossible modulo 8, and an odd power \(u^a\) with \(a>1\) would make the odd integer \((u^a+1)/(u+1)>1\) divide \(2^p\). If two primes have odd multiplicity choose the smaller. If only one does, choose any other prime, whose multiplicity is even.

For uniform D among units, its local signs are independent fair bits. If \((-1/q)=1\), the sign of d at q equals the sign of D. Otherwise it equals that sign times the negative Jacobi symbol of D modulo M. The other odd-multiplicity component keeps the resulting sign fair. A square d at q gives a zero factor at an x at most \((q-1)/2\), within the stated range. The per-draw survival probability is at most \(1/2+2^{-63}\) on the census, allowing for the zero residue and reduction bias of less than \(2^{-64}\).

For 2,328,349 positions the union bound after 26 independent draws is **0.034696** rounded up for any composite surviving. Under the [census model](grid_census.md), subtracting this from 54.159% gives over 50.68% probability of a nonempty list containing only primes if the products can all be computed. The estimate gives no runtime guarantee. The proof step is still necessary for any selected candidate.

To combine all tests, the Chinese remainder theorem sets d to the desired signed draw at each candidate. The moduli are coprime because the labels are distinct primes. Multiply all 26 sets of quadratics before multipoint evaluation and check one gcd per label. Equivalently, after each draw discard failures and repeat with the shorter list. The replay used a fixed random seed for reproducibility. Literal calculations agreed on 288 small comparisons. Each timing includes generating the products on one low-priority CPU thread, with the same supplied random draws.

| Prime exponents through | Inputs | After one draw | After two | After 26 | Separate draws, ms | Combined, ms | Lucas–Lehmer, ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| 31 | 10 | 7 | 7 | 7 | 24.170 | 9.467 | 0.0158 |
| 43 | 13 | 11 | 8 | 7 | 343.544 | 198.604 | 0.0298 |

Even at the first eligible exponent, one block dimension must be at least \(2^{83048202}\) using the power-of-two split. Reserving two 450-million-step calculations at the extrapolated T4 rate leaves 10.96 seconds per census position in one year. The block method misses this budget by an exponential margin.

## Conditional verification

For prime p, proving \(B_{-1}=2\) would meet the additional hypothesis of the [shorter suffix proof](grid_census_lift.md#prime-exponents-and-the-condition-modulo-eight). The random shortened test alone cannot certify that hypothesis. At \(p=332268407\) a supplied checkpoint would need 67,580,022 Lucas updates after that proof, versus 83,067,100 under the existing quarter-length rule. Producing that checkpoint from seed four requires 264,688,383 updates. The replay also verifies the auxiliary rational identities used in the bound at 432 sets of parameters.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_conic.py
~~~

The replay reads the existing local factor archive and fetches the pinned Cunningham table, checking its digest.
