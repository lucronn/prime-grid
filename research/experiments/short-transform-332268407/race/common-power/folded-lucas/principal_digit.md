# An exact prime test from two ternary digits

For odd \(m\ge3\) put \(H=5\cdot2^m,\ N=H+1,\ E=H/2\).
Read digit E after the ternary point of each of
\[
                  \frac1N,\qquad \frac1N+\frac1H .
\]
**They agree if and only if N is prime.** The digit position has about as many binary digits as N. Direct access by modular powering cost 2.14 to 3.15 times the direct Proth test on smaller inputs. Sharing the residue recovers the original Proth test.

A calculation based on separating the high and low bits of the position runs into a rank bound. For any prime in the [search window](principal_window.md), approximating the equality indicator across all positions in the first H to root mean square error \(1/4\) requires rank greater than \(2^{83047945}\) at the split below. This result leaves evaluation of the specific position E open.

[Replay](principal_digit.py) · [Sieve and current search estimate](principal_relations.md)

## Carry criterion

Write \(3^E=qN+r\), \(1\le r<N\). Then \(q=r\bmod3\) because \(N=2\bmod3\). Also \(3^E=1\bmod H\) since \(4\mid E\) and the exponent of the unit group modulo \(2^m\) divides \(2^{m-2}\). Thus \(\lfloor 3^E/H\rfloor=-1\bmod3\) since \(H=1\bmod3\). The second digit minus the first is
\[
        -1+\left\lfloor r/N+1/H\right\rfloor\bmod3 .
\]
The carry is one exactly at \(r=N-1\), using \(1/N<1/H<2/N\).

For prime N, \(N=5\bmod12\), so Euler's criterion gives \(r=-1\bmod N\). Conversely, any prime divisor p of both N and \(3^E+1\) has \(2^m\mid p-1\) by the order of three. Then \(N/p=1\bmod2^m\), so a proper factorization would give \(N\ge(1+2^m)^2\), impossible. This also gives \(\gcd(r+1,N)=1\) on every composite.

Two independent evaluations of the digits agreed on all 200 odd exponents from 3 through 401. The first read a digit from the previous remainder and the second took the current numerator modulo three times the denominator. Exact integer division checked the results through m = 15. FLINT primality and direct Proth tests agreed. Both digits were 1 on all ten primes. The composite digit pairs were (0,2) on 69 numbers, (1,0) on 64 and (2,1) on 57.

| First exponent | Direct Proth, ms | Two digit reads, ms | Cost ratio |
|---:|---:|---:|---:|
| 255 | 0.0145 | 0.0310 | 2.14 |
| 1,023 | 0.2015 | 0.6343 | 3.15 |
| 2,047 | 1.2940 | 3.2788 | 2.53 |
| 4,095 | 9.9188 | 25.5617 | 2.58 |

Each timing is the median of three CPU measurements per label in a group of four successive odd exponents. The entire replay took 1.55 seconds elapsed and less than 63 MB peak resident memory on one low-priority CPU thread, Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.

## A random block of one reciprocal

Draw k uniformly from 1 through \(N-1\). Compare the first L ternary digits of \(k/N\) with the digitwise complement of positions \(E+1\) through \(E+L\) of the same fraction. A prime always passes because \(\{3^E k/N\}=1-k/N\), with neither number a ternary endpoint. A match requires
\[
        {\rm dist}(k(r+1)/N,\mathbb Z)<3^{-L}.
\]
On a composite, \(k(r+1)\bmod N\) is uniform on the nonzero residues. Thus the false-pass probability is at most \(2\lfloor(N-1)/3^L\rfloor/(N-1)\). With \(L=66\), a union bound over the 27,363,492 survivors is below \(2^{-78}\). Any survivor still needs proof.

The replay tested all k through m = 13 with L from 1 to 4. All 166,560 prime comparisons passed. Among 12,960 composite comparisons per depth, the pass counts were 4,496, 1,674, 556 and 188. The random multiplier has up to \(\lceil\log_2 N\rceil\) bits. The shifted block still involves \(3^E\bmod N\) in this implementation.

## A bound on reusing all digit positions

Suppose N is prime in the interval \(332192807\le m\le996578419\).
Set \(B=2^{\lfloor m/4\rfloor},\ M=H/B\).
Use an \(M\times B\) matrix G of the two-digit equality indicator at positions \(1+aB+b\), with \(0\le a<M,\ 0\le b<B\). Write
\[
 x=3^{aB+b+1}\bmod N,\qquad y=3^{aB+b}\bmod H .
\]
The indicator is \(g(x,y)=[\{x/(3N)+y/H\}<1/3]\), by the difference of floors modulo three. Shifting a by \(M/2\) negates x and fixes y. For the row difference D this gives the function
\[
             f(x,y)=g(x,y)-g((-x)\bmod N,y).
\]

### Mixed phases

For \(e_d(z)=\exp(2\pi i z/d)\) and \(u\ne0\bmod N\), the following bound holds for every v.
\[
 \left|{\mathbb E}_{a<M} e_N(u3^{aB}) e_H(v3^{aB})\right|
 \le\eta,\qquad \eta^2=1/B+5\sqrt N/M\le4/B .
\]
The sequence is periodic modulo M in a. Average its B translates \(a\mapsto a+jM/B\) and apply Cauchy–Schwarz before expanding the square. The diagonal contributes \(1/B\). For distinct i,j the H phase in the cross term is constant in a because
\[
              H\mid (3^M-1)(3^B-1).
\]
Indeed both exponents are multiples of four and their two-adic valuations add to m. The N coefficient stays nonzero since \(3^M\) has order B, by \(3^E=-1\bmod N\) and \(3^H=1\bmod N\). The points \(3^{aB}\bmod N\) are uniform on a subgroup of size at least \(M/5\). Each nontrivial additive character sums over this subgroup to magnitude at most \(\sqrt N\), by expanding its indicator in multiplicative characters and using the Gauss sum bound. This proves the inequality.

### Fourier mass and the diagonal

Use normalized Fourier coefficients over \(\mathbb Z/N\times\mathbb Z/H\). The sum of their absolute values for f is bounded by
\[
             S=2(4+\log(3NH))(4+\log N)<2^{61}
\]
with natural logarithms. Expand the interval indicator on \(\mathbb Z/(3NH)\) at \(Hx+3Ny\). The geometric sum gives absolute coefficients at nonzero frequencies t at most \(1/(2\min(t,3NH-t))\). Each resulting x exponential has frequency \(t/3\) on the N grid. Expanding it in integer frequencies costs at most \(4+\log N\) in absolute sum. In order of increasing circular distance to \(t/3\), the first coefficient is at most one and the ith for \(i>1\) is at most \(1/(i-1)\) by the same geometric sum bound. Differencing doubles the bound and removes all terms with zero x frequency.

Let \(K=D^*D/M\). In a diagonal entry expand \(f^2\). Terms with nonzero x frequency cost at most \(\eta S^2\) in total by the mixed bound. The rest give the mean with x replaced by an independent uniform residue. The actual y for fixed b runs uniformly through one coset modulo \(20B\) inside the H grid, since \(v_2(3^B-1)=2+\log_2 B\), \(3^B=1\bmod5\) and the order modulo H is \(H/(20B)\).

For fixed \(x\ne0\), the difference squared measures the symmetric difference of two arcs of length \(1/3\) in \(y/H\). Their separation is \(|1-2x/N|/3\). The continuous mean is twice this separation. For x zero the difference vanishes. Averaging over x yields \((N-1)^2/(3N^2)\). The two arcs of the symmetric difference give grid error at most \(40B/H\). Consequently
\[
           K_{bb}\ \ge\ (N-1)^2/(3N^2)-40B/H-\eta S^2>5/16 .
\]

### Correlations and approximate rank

For columns b and c, a pair of nonzero x frequencies u and v can cancel only when \(u3^b+v3^c=0\bmod N\), taking the expansion of the real product. For each pair and fixed b there is at most one c since the order of 3 is at least \(2^m\). Denote the sum of absolute products for these exceptional pairs by \(J_{bc}\), so \(\sum_c J_{bc}\le S^2\).
All other pairs satisfy the mixed bound. Thus
\[
 |K_{bc}|\le\min(1,\eta S^2+J_{bc}),\qquad
 \|K\|_F^2\le B(8S^4+2S^2)<B\,2^{248}.
\]
Here \(|K_{bc}|^2\le 2\eta^2 S^4+2J_{bc}\).

If G has an approximation of rank R with RMS error at most \(1/4\), applying the same row difference gives an approximation to D of rank at most R and RMS error at most \(1/2\). By the best low-rank approximation theorem, the largest R eigenvalues of K must sum to at least \({\rm tr}(K)-B/4>B/16\). Their sum is at most \(\sqrt R\|K\|_F\), so
\[
                      R>B/2^{256}\ \ge\ 2^{83047945}.
\]
This constrains a representation of the entire position table under this split. The target E alone is one entry.

### Finite controls

The replay tested 360 translated phase pairs and all grid translates at two small sizes. The table uses the eigenvalues of the binary matrix's column Gram matrix computed in double precision. The first three cases use every row with wider splits than in the bound. The last two use 512 sampled pairs of rows.

| m | Rows | Columns | Rank needed at RMS 1/16 | Rank needed at RMS 1/4 | Mean squared row difference |
|---:|---:|---:|---:|---:|---:|
| 7 | 160 | 4 | 4 | 2 | 0.33750 |
| 13 | 2,560 | 16 | 16 | 12 | 0.33574 |
| 15 | 2,560 | 64 | 62 | 37 | 0.33407 |
| 25 | 1,024 | 64 | 63 | 40 | 0.33423 |
| 39 | 1,024 | 512 | 454 | 213 | 0.33359 |
