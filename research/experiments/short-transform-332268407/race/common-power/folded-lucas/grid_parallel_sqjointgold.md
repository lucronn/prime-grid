# A spacing rule for paired positions in Prime Grid

The grouping rule below guarantees an odd number of marked pairs in every specified group. The mark allows a prime times a square on each side. Sampling the paths that prove the rule gives **exactly the same chance of two primes** as sampling a position uniformly. At the largest tested size the path method also gave a smaller chance of finding at least one prime.

[Replay](grid_parallel_sqjointgold.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## What was tested

Set \(N=2^{j+3}\) and pair two positions at complementary distances in value,

\[
 n=8t+3,\qquad m=N-n=8(2^j-1-t)+5,\qquad 0\le t<2^j.
\]

This reverses the second progression against the first. The two physical halves of the viewer repeat the same values. Count a position once. Let \(R_3(n)\) count positive odd \(a,b\) with \(n=a^2+2b^2\), and \(R_5(m)\) count positive odd \(c,d\) with \(m=c^2+4d^2\). Mark t when the product of the counts is odd.

For **every** integer \(j\ge0\), group t by the bitwise AND of t and j. Each of the \(2^{\operatorname{popcount}(j)}\) possible groups contains an odd number of marks. This computes one parity per group from j alone. A group still has \(2^{j-\operatorname{popcount}(j)}\) possible positions.

The installed viewer's JavaScript progression sieve and an independent odd-only sieve agreed on all 16,777,216 entries. The two lines contained 989,565 and 989,578 primes. The replay independently computed the representation counts and reconstructed their parities from prime times square labels, with agreement on every entry. It checked the group theorem for \(3\le \log_2 N\le26\) and the entire signed tree against representation multiplicities through \(j=16\).

| \(\log_2 N\) | Positions | Marks | Both prime | Both composite among marks | Odd groups |
|---:|---:|---:|---:|---:|---:|
| 6 | 8 | 4 | 3 | 0 | 4 |
| 10 | 128 | 28 | 11 | 3 | 8 |
| 18 | 32,768 | 1,612 | 645 | 123 | 16 |
| 22 | 524,288 | 15,530 | 6,926 | 1,009 | 8 |
| 25 | 4,194,304 | 90,966 | 41,722 | 5,606 | 8 |
| 26 | 8,388,608 | 166,198 | 76,726 | 10,116 | 16 |

At \(N=64\), the group \(t\mathbin{\&}3=2\) contains \(19+45\) and \(51+13\). Its only mark is \(19+45\), where \(45=5\cdot3^2\). At \(N=1024\), the mark \(99+925=11\cdot3^2+37\cdot5^2\) has two composite entries.

## A binary tree proves the spacing rule

The form \(Q=a^2+2b^2+c^2+4d^2\) has exactly one positive odd representation of 8, namely \((1,1,1,1)\). From a signed odd representation make two children

\[
 T_\pm(a,b,c,d)=(a\pm2d,\ c,\ a\mp2d,\ b).
\]

Each doubles Q. Keeping signs through successive generations gives exactly the same two absolute children as taking absolute values first, possibly interchanged. For the inverse, suppose \((A,B,C,D)\) is a positive odd representation with Q divisible by 16. Then \(A^2+C^2=10\bmod16\), so one of their squares is 1 and the other 9 modulo 16. Of \((A+C)/2,(A-C)/2\), one is odd and the other is twice an odd integer. Their absolute values determine a and \(2d\) respectively, and \(b=D,\ c=B\). This recovers one positive parent. Its children differ because \(|a+2d|\ne|a-2d|\). Thus the \(2^j\) paths give all positive odd representations of N exactly once. At t their multiplicity is \(R_3(n)R_5(m)\).

Encode the j choices by bits \(s_i\) using signs \(1-2s_i\). Retain signed coordinates. In each final coordinate the coefficient of any product of k distinct choice bits is a multiple of \(4^k\), since each new bit enters with coefficient \(\pm4\) times a previous coordinate. In the final a, each linear coefficient is 4 modulo 8. It starts as \(-4\) times an odd constant and later steps add only multiples of 8 to that coefficient.

Write \(t=(a^2+2b^2-3)/8\) as a multilinear polynomial on the bits, reducing \(s_i^2=s_i\). Every linear coefficient is odd. For a set S of \(k\ge2\) bits its coefficient \(c_S\) is divisible by \(2^{2k-2}\). Indeed, the cross terms in a square have an extra factor two and involve monomials with total degree at least k. Squaring a single degree-k monomial contributes a multiple of \(2^{4k}\) before division by eight.

Work over the binary field in formal power series in u. For each bit vector,

\[
 (1+u)^t=(1+u)^{c_\varnothing}
 \prod_{S\ne\varnothing}\left(1+\left(\prod_{i\in S}s_i\right)
                  ((1+u)^{c_S}-1)\right).
\]

Negative exponents are allowed because the constant term is one. For \(c\ne0\) the first nonzero power of u in \((1+u)^c-1\) is \(2^{\nu_2(c)}\), by repeated squaring. A singleton therefore costs one power of u, and each larger set costs strictly more than its size. A zero coefficient contributes nothing.

Summing over all bit vectors kills every term whose chosen sets fail to cover all j bits. The unique way to attain degree j is to take every singleton. The constant prefactor starts at one. Consequently

\[
 \sum_{t\ \mathrm{marked}}(1+u)^t=u^j\bmod u^{j+1}.
\]

The coefficient at index r on the left counts, modulo two, marked positions whose t contains every set bit of r. For each proper submask r of j it is zero, and for j itself it is one. Summing these conditions over all submasks between r and j isolates the exact group \(t\mathbin{\&}j=r\), since any strictly larger group appears an even number of times. This proves the rule.

## What the marks guarantee

In \(\mathbf Z[\sqrt{-2}]\) for n and \(\mathbf Z[i]\) for m, unique factorization counts the representations. An inert prime to odd exponent precludes a representation. Otherwise the positive counts are half the product of \(e+1\) over split primes to exponent e. For n the congruence forces both coordinates odd. For m it forces the even coordinate to be twice an odd integer, and choosing the odd real coordinate accounts for the extra Gaussian units. Neither norm can be a square.

An odd count means one split exponent is 1 modulo 4 and all remaining exponents are even. Equivalently,

\[
 n=p h^2,\qquad m=q s^2,\qquad p=3\bmod8,\quad q=5\bmod8,
 \qquad \nu_p(h),\nu_q(s)\ \text{even},
\]

where p and q are primes. The congruences force these primes to split in the respective rings.

Even the ordered prime pairs \((p,q)\) underlying different marks are distinct for fixed j. In the ring of integers of \(\mathbf Q(\sqrt{-pq})\), the element \((ph+s\sqrt{-pq})/2\) has norm \(p2^{j+1}\). The prime p ramifies and 2 splits. Since s is odd, the element is indivisible by 2, so the factor at 2 uses only one of the two conjugate prime ideals. Thus its ideal is determined up to conjugation. The only units are \(\pm1\), giving at most one positive h,s for each p,q.

## Search cost

The larger entry is the one guaranteed to clear a digit threshold when \(N/2\) clears it. At \(j=23\) this entry was prime at 947,182 of 8,388,608 positions (11.29%). Restricting to the 166,198 individually marked positions raised the fraction to 117,151 of 166,198 (70.49%). This retained 12.37% of the original larger primes. The 6.24-fold increase in hit rate required computing individual marks across the grid. A group parity alone gives no address for a marked position. Sampling a uniform tree path instead gave 887,927 successes in 8,388,608 (10.58%).

For a two-prime pair the multiplicity is exactly one. There are equally many paths and positions, so a uniform path and a uniform t have **identical two-prime success probabilities** for every j. For at least one prime, the exhaustive counts at \(j=23\) were 1,779,062 successful paths versus 1,902,417 successful positions, out of 8,388,608 each. That is 21.21% versus 22.68%. The measured difference applies to this size.

For \(\log_2 N=332398594\), the larger entry of every pair has 100,061,948 digits. The theorem gives **33,554,432 disjoint groups**, each with odd parity. Each group has \(2^{332398566}\) positions. The theorem does not locate a mark or bound its square multipliers tightly enough to qualify the prime factors for the prize. Even an individual marked position would require extracting and certifying a sufficiently large prime. This family is separate from the [random square shifts](grid_parallel_sqjointtail.md).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgold.py
~~~
