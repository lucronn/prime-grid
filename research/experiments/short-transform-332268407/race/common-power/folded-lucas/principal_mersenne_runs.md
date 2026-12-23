# A Mersenne screen from parity of binary runs

For prime \(p\ge23\) and \(M=2^p-1\), a single uniformly random unit gives a **one-sided composite rejection probability of at least 1/2** using one modular square per orbit and a parity calculation. Every prime passes. The bound handles repeated prime divisors. The parity can also be projected to one bit with rejection probability at least 1/4. Final survivors still need a deterministic proof such as Lucas–Lehmer.

This tests the same property as [primitive triangular parity](principal_triangular.md) using a different sum. At \(p=23\), grouping rotations reduced 4,194,303 terms to 182,361. Processing 17 multipliers took 0.209 CPU seconds including setup, against 0.220 seconds for direct counting and about 0.84 microseconds for a single Lucas–Lehmer test. Explicit enumeration is exponential. A [rank calculation](#a-limit-on-precomputing-the-summands) also rules out short exact separable tables for the individual summands. A fast method for the final XOR remains open.

[Three-way comparison](principal_mersenne_runs.py) · [Prize-size checks](principal_mersenne_run_witnesses.py) · [Rank replay](principal_mersenne_run_rank.py) · [Separate recurrence analysis](principal_mersenne_lambert.md)

## Test

Use \(s=\lceil(6p+42)/29\rceil\). Write \([a]_n\) for the least nonnegative residue and \(\lambda_n(u)\) for the bit indicating a negative Jacobi symbol. For an odd modulus n and a unit u define bits \(1\le j<s\) by
\[
 A_j(n,u)=\bigoplus_{x=1}^{(n-1)/2}
 \left([0<[x^2]_n<n/2^j]\ \oplus\
       [0<[ux^2]_n<n/2^j]\right).
\]
Use the same u at every j. Reject M when any \(A_j(M,u)\ne\lambda_M(u)\). A uniform draw from \(1,\ldots,M-1\) can first be checked by gcd, with any nonunit immediately proving compositeness.

For each x the nonzero residue y contributes a prefix of ones through \(j=\min(s-1,p-\operatorname{bitlength}(y))\). One can request just a single random linear projection of the discrepancy by choosing \(s-1\) independent unbiased weights and using their prefix XORs. Each nonzero discrepancy is detected with probability 1/2 under that projection. Over the [7,499,997 current inputs](principal_triangular.md), 87 independent full-word tests per survivor or 210 independent one-bit trials per survivor would give a union bound below \(2^{-64}\) for any surviving composite. This counts repetitions of a hypothetical fast evaluator.

### CRT calculation

Let \(q^e\parallel n\) run over prime powers, let \(\operatorname{bit}_j\) start from bit zero, and use \(V(q,e)=q\oplus q^2\oplus\cdots\oplus q^e\). Then
\[
 A_j(n,u)=\bigoplus_{q^e\parallel n}\lambda_q(u)\operatorname{bit}_j V(q,e). \tag{1}
\]
For a positive residue y count solutions \(x^2=y\bmod n\), then divide by two for the opposite pair. At a prime power where y vanishes the root count is \(q^{\lfloor e/2\rfloor}\), odd. At a nonzero component with valuation i there are no roots unless i is even and the unit part is a square. In the latter case there are \(2q^{i/2}\) roots by lifting the two roots of the unit. If at least two components are nonzero, the half-count is even or zero for both y and \(y/u\). With only one nonzero component and i even, the two square conditions differ exactly for a nonsquare multiplier at q.

For that component write \(y=(n/q^{e-i})b\), \(q\nmid b\). The count below the threshold is
\[
 \lfloor q^{e-i}/2^j\rfloor-\lfloor q^{e-i-1}/2^j\rfloor.
\]
As i runs over \(0,2,\ldots<e\), parity uses each positive exponent through e exactly once. This proves (1). For coprime odd moduli the words combine by XOR on their product, verified in five controls. The combination alone can cancel evidence from different labels.

At prime M every bit through \(p-1\) is \(\lambda_M(u)\). For a composite the discrepancy is the image of the independent fair bits \(\lambda_q(u)\) under a binary matrix with columns
\[
 C(q,e)_j=\operatorname{bit}_j V(q,e)\oplus(e\bmod2).
\]
Independence follows from the CRT for uniform units. The exact pass probability is \(2^{-\operatorname{rank} C}\).

## Why the discrepancy matrix is nonzero

Suppose all columns vanish. Every prime divisor q of M is 1 or 7 modulo 8, since the order of two is odd. A divisor q congruent to 1 modulo 8 must have even exponent, by bit 1. For q congruent to 7 modulo 8 with odd e, bit 1 forces \(e=1\bmod4\). Put \(w=v_2(q+1)\). Every odd power of q is \(2^w-1\bmod2^{w+1}\), and every even power is 1 there. Thus bit w is zero for every power. Vanishing of this odd-exponent column requires \(w\ge s\).

Set \(X=2^s\) and write
\[
 M=t^2\prod_{i=1}^j(a_i X-1)
\]
where the product contains the distinct odd-exponent primes once each. Since \(M=7\bmod8\), j is odd. Also \(t^2=1\bmod X\), so \(t>1\) implies \(t\ge X/2-1\). A factor \(X-1\) is impossible because \(1<s<p\) and \(2^s-1\) is coprime to M. These facts give the following cases.

* With \(j\ge5\), or \(j\ge3\) and \(t>1\), we get \(M>X^5/64\) by \(a_i\ge2\) and \(X\ge128\). This contradicts \(5s-8\ge p\).
* With \(j=3,\ t=1\) use the three-factor calculation below.
* With \(j=1,\ t>1\) use the square calculation below.

The remaining case \(j=t=1\) gives a prime.

### Three factors

Order the coefficients \(a\ge b\ge c\ge2\). Expansion modulo \(X^2\) gives \(a+b+c=kX\), \(k\ge1\), so \(a\ge kX/3\). Since \(M\ge(X^2/3-1)(2X-1)^2>X^4/2\), one has \(p\ge4s\). Reducing \(2^p\) modulo \(cX-1\) after multiplying by \(c^4\) gives
\[
 2^{p-4s}=c^4\bmod (cX-1).
\]
Here \(2^{p-4s}<X\) and the exponent is odd. Equality as integers is impossible. Thus \(c^4\ge cX-1\), forcing \(c^3\ge X\).

Expanding \(M+1\) modulo \(X^3\) gives \(X\mid k+b^2+bc+c^2\). If \(k<X/4\) then \(b\ge\sqrt X/2\). Otherwise k alone is at least \(X/4\). Either way \(kbc\ge X^{5/6}/4\). Thus
\[
 M\ge abc X^3/8\ge X^{29/6}/96>2^p
\]
by \(29s\ge6p+42\), impossible.

### One odd-exponent prime and a square

Write \(M=qt^2\), \(w=v_2(q+1)\ge s\), \(Y=2^w\). Since q is proper, \(w<p\). Then \(q=aY-1\) with a odd and \(a\ge3\), since \(Y-1\) cannot divide M. Also \(v_2(t^2-1)=w\), so \(t=bY/2+\epsilon\) with b positive odd and \(\epsilon=\pm1\). In particular \(t\ge3bY/8\), \(q>2Y\), and \(p>3w-2\). If \(b\ge Y/8\), these bounds give \(M>9Y^5/2048\).

Otherwise expansion of \(4(M+1)/Y^2\) gives an integer \(k=4(a-\epsilon b)/Y\). Since \(b<Y/8\), k is nonnegative. Zero would require \(\epsilon=1,\ a=b,\ q=2t-3\), impossible since every divisor of M is 1 modulo p. Thus \(k\ge1\), and
\[
 2^{p-2w+2}=k+3b^2+\epsilon b(k+b^2)Y+kb^2Y^2/4 .
\]
It follows that \(Y\mid k+3b^2\), hence \(kb^2\ge Y/4\). As \(a>kY/8\), \(q\ge kY^2/8\), so \(M\ge9kb^2Y^4/512\ge9Y^5/2048\). Both cases imply \(p>5w-8\), contradicting \(5w-8\ge5s-8\ge p\) for \(p\ge23\).

## Circular bits

Work in p-bit words. Multiplication by two modulo M rotates the word. Group x under multiplication by \(\pm2^i\bmod M\). In each group use the least rotation of the odd-weight member, since complement changes weight parity for odd p. For prime p there are \((M-1)/(2p)\) groups. Squaring doubles the rotation index, a permutation of all p phases. Even at odd composite exponents, a shorter period divides p with an odd quotient, which preserves parity.

For each group let \(y=[x^2]_M,\ z=[ux^2]_M\). The contribution to \(A_j\) is the parity of all starting positions of j consecutive zero bits in y and z. If both are zero their contributions cancel. Counting runs of zeros with both endpoints bounded by ones gives an equivalent observable. A maximal run of length L contributes \(\max(0,L-j+1)\) starts. Consequently
\[
 A_j\oplus A_{j+2}=\text{parity of maximal runs of exactly j zeros}.
\]
Use \(1\le j\le s-3\) and the initial parity \(A_1\), recovered by the two popcounts. Equation (1) gives \(A_1=A_2\) since each prime power is 1 or 7 modulo eight. This last equality is for the aggregate.

### Reading only three positions

Another prime-safe probe counts all cyclic occurrences with a one at offsets \(0,1,j\), \(2\le j<p\). At a prime the answer for every j is again \(\lambda_M(u)\), since \(2^{p-3}-1\) positive residues have those three bits set, odd for \(p\ge5\). In (1) replace each \(\operatorname{bit}_j(d)\), \(d=q^a\), with
\[
 F_j(d)=\lfloor d/4\rfloor+
 \sum_{k=1}^{\lfloor d/4\rfloor}\left\lfloor 2^{j+1}k/d\right\rfloor\bmod2 .
\]
Indeed a p-bit word y repeated after the radix point represents \(y/M\). For a fraction with denominator d the first two bits are one on the final quarter, written \(1-k/d\), and the next tested bit is the complement of the bit at \(k/d\). Subtraction for multiples of q works as in (1). The replay evaluates this small-denominator formula by Euclidean floor sums and checks it against 1,584 literal counts. The general one-half guarantee above uses the run calculation.

### Measurements

All 51 comparisons at odd exponents 3 through 23 agreed between direct threshold counts, circular words and the CRT formula. The triple probe also matched the independent floor calculation. A further 48 controls included repeated factors. For the 23 prime exponents from 23 through 127, factoring just the small controls gave the complete probability distribution over all multiplier sign choices. Lucas–Lehmer independently checked the labels.

| Inputs | Discrepancy rank | Exact rejection probability |
| ---: | ---: | ---: |
| 5 primes | 0 | 0 |
| 10 composites | 2 | 75% |
| 7 composites | 3 | 87.5% |
| 1 composite | 5 | 96.875% |

For \(p=23\), setup took 0.18746 CPU seconds and 17 cached comparisons took 0.02164 seconds. Direct counting for the same 17 choices took 0.21994 seconds. Thirteen of those choices rejected the composite. The 17 multipliers were fixed small odd units.

For each of the [22,894 earlier exclusions](principal_triangular.md), the witness replay rechecked \(q=22p+1\) to exact multiplicity one by powering modulo \(q^2\). With \(w=v_2(q+1)\), the first nonzero run entry of this known column is at length \(w-2\). The last column below uses the first j where \(F_j(q)=0\). These are retrospective counts of nonzero columns, which give a probability guarantee even with unknown remaining factors. The complete aggregate was evaluated only on the small controls.

| Maximum length or offset | Known run columns detected | Known triple columns detected |
| ---: | ---: | ---: |
| 4 | 21,428 | — |
| 8 | 22,815 | 14,306 |
| 16 | 22,894 | 21,294 |
| 32 | 22,894 | 22,886 |
| 64 | 22,894 | 22,894 |

The maximum required run length in this sample was 15, and the maximum third position was 41. The current survivors were already screened against this entire divisor family. These checks give zero further exclusions.

## A limit on precomputing the summands

Fix a prime exponent p in the prize range and \(1\le L\le64\). For a nonzero binary linear combination f of popcount parity and parities of maximal zero runs of lengths through L, form the matrix over \(\mathbf F_2\)
\[
 H_{x,u}=f([ux^2]_M)\oplus f([x^2]_M)
\]
with x ranging over orbit representatives and u over units. The same analysis covers any single three-position probe with \(2\le j\le L\). Put
\[
 d=\left\lfloor\frac{\lfloor(p-L-2)/5\rfloor-3L-6}{4}\right\rfloor,\quad
 k=4d+3L+6,\quad B=2^k,\quad T=2^{2d+1}.
\]
Then **the rank is at least \(2^{d-1}\)**, even allowing a column-only correction such as the Jacobi bit. For every prime \(p\ge332192807\) and \(L=16\), monotonicity gives \(d-1\ge16609624\). The bound applies to an exact expansion into products of a function of x and a function of u for every summand. Directly evaluating the sum over x is a different problem.

For \(1\le i,t\le2^d\), choose \(x_i=B+i\). We may use these words since rotating or complementing x leaves the summand fixed. For each t combine four columns. Let \(z=T-t^2\), \(j_A=AT+z\), and use \(u=B^2+j_A,\ B^3+j_A\) at two values of A given below. Expanding with \(j=j_A\),
\[
 (B^2+j)x_i^2=B^4+2iB^3+(i^2+j)B^2+2ijB+i^2j ,
\]
\[
 (B^3+j)x_i^2=B^5+2iB^4+i^2B^3+jB^2+2ijB+i^2j .
\]
The choice of k leaves at least L+1 zeros of separation between occupied blocks. The top block also has this padding since \(5k+L+2\le p\). There is no modular wrap. Counting f on isolated blocks with zero padding, the XOR for these two columns reduces to
\(f(i^2+j)\oplus f(i^2)\oplus f(j)\).

* If only popcount is selected, take \(A=0,1\). Changing from A to A+1 in the upper block distinguishes the carry in \(i^2+z\).
* Otherwise let r be the smallest selected positive run length. Take \(A=2^{r+1}-1\) and \(A'=A+2^{2r+1}\). Without a carry these differ by one extra set bit after a gap of r zeros. With a carry the gap is \(r-1\), including the adjacent case at \(r=1\). Any run across the join with the lower block is unchanged because the lowest set bit of the upper block is the same in both choices for either carry state. The extra popcount also cancels.
* For a single triple at offset j, take \(A=2^j-1,\ A'=2^{j+1}-1\). Before the carry, one new triple appears. After the carry both upper words are powers of two. The low j bits of the upper words agree in each pair, so cross-boundary triples cancel.

In each case the four-column XOR is \([i^2+z\ge T]=[i\ge t]\). This gives a triangular matrix on the unrestricted columns.

To retain units, discard indices t where any of the four multipliers has a prime divisor in common with M. Each multiplier has the form constant minus \(t^2\), with at most two roots per prime. Every prime divisor exceeds \(2p\), and \(\omega(M)<p/\log_2(2p+1)\). Thus at most \(8\omega(M)(2^d/(2p+1)+1)<0.14\cdot2^d\) indices are lost for the prize exponents through 500 million. Keep the matching i rows. A column-only correction costs at most one further rank. The remaining bound exceeds \(2^{d-1}\).

The replay checked 392,860 triangular entries across run masks and 15,392 triple entries. At \(p=521\) the test included a 32-by-32 matrix and all triple offsets through 16.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_runs.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_run_rank.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_run_witnesses.py
~~~
