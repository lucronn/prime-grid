# A 52.97% lower bound from 27 exact parity queries

The [16 equally spaced primes](grid_straight_runs.md) suggested preserving the small-prime residues of a whole group. Here the gap unit is **9,240**, four times the [2,310-pixel spacing](grid_circle_overlay.md). Three random groups of \(2^{24}\) positions admit a search with at most 27 binary answers and one final deterministic check. With exact answers, the probability of returning a 100,000,001-digit prime exceeds **52.9767%**. The probability concerns the random choices of the grid. It requires no conjecture on the distribution of primes.

**The runtime target remains open.** An answer is the parity of an entire sum, potentially much harder to calculate than one primality test. The explicit bit arrays here have exponential size. The [contiguous windows](grid_circle_windows.md) use only counts inside disks. The [random stride](grid_circle_stride.md) uses one geometric series per query. Both also give rigorous probability bounds. [Replay](grid_circle_cube.py)

## Three selections

Let
\[
 Q=9240,\quad \varphi(Q)=1920,\quad X=2^{332192797},\quad H=X/64.
\]
In each selection draw A uniformly from \([X,X+H)\) and 24 independent integers \(B_i\) uniformly from \([H,2H)\). All intervals use integer points. At a binary vertex \(\epsilon\) put
\[
 n_\epsilon=17+Q\left(A+\sum_{i=0}^{23}\epsilon_i B_i\right).
\]
Every n is between \(QX\) and \(2QX\), whose decimal logarithms are between 100000000.20618 and 100000000.50722. All entries are 17 modulo 24. They cannot be squares. The small test seeds merely make the runs repeatable. The lower bound uses independent uniform draws, including across selections.

Call a vertex marked when its number has an odd count of positive representations by \(x^2+y^2\) with x odd. Every prime is marked. For these n, the mark is equivalent to \(n=p h^2\), with p prime and the exponent of p in h even. In the Gaussian integers, an inert prime of odd exponent gives zero points. Otherwise twice the count is the product of \(e+1\) over split prime powers. An odd count requires exactly one prime of odd exponent, which must have exponent 1 modulo 4. Conversely in this case p is 1 modulo 8 because the other part is an odd square. [Representation count](grid_circle_sections.md)

Query the parity of all marks in a group. Discard it if even. For the first odd group, ask for the parity of one half. Keep that half if odd and the other half if even. There is always an odd half because the current total is odd. Repeat for all 24 coordinates. The single remaining vertex is marked. Check it exactly, stopping even if it is composite. If every group is even the search returns nothing.

The final check counts the positive solutions of the following three equations at the returned n, with x odd in the first and the displayed cap in the third.
\[
 x^2+y^2=n,\qquad x^2+2y^2=n,\qquad x^2-2y^2=n,\quad 2y^2\le n .
\]
Require one solution in each. The real cap includes exactly the first unit interval per conjugate pair. A prime splits in all three fields. For a marked composite, either the exponent of p exceeds one or an extra prime occurs to even exponent. Every extra prime splits in at least one field. Thus some count exceeds one. The proof uses [the three norms](grid_circle_score.md) and works for arbitrary n in this class. These new numbers have no guaranteed Proth form. A practical proof must evaluate the counts exactly or supply another deterministic certificate.

## The six rows

Write \(n=17+Qg\). The residues of an odd \(x^2\) and a multiple-of-four \(y^2\), excluding multiples of three, have 72 possibilities each modulo Q. Exactly six pairs sum to 17. Their first entries are
\[
 r=1,841,2641,3481,5041,7681.
\]
For \(s=(17-r)\bmod Q,\ c=(r+s-17)/Q\) put
\[
 P(z)=\sum_r z^c
 \left(\sum_{\substack{x>0\ \mathrm{odd}\\x^2\equiv r\pmod Q}}z^{(x^2-r)/Q}\right)
 \left(\sum_{\substack{y>0\\y^2\equiv s\pmod Q}}z^{(y^2-s)/Q}\right)
 \quad\text{over }\mathbf F_2 .
\]
All y in the latter sum are multiples of four. Thus \([z^g]P\) is the mark. For any subcube with free coordinates I, let T be its largest g. The answer is
\[
 \boxed{[z^T]P(z)\prod_{i\in I}(1+z^{B_i}).}
\]
A selected monomial subtracts its coordinate from T. Repeated indices have the correct multiplicity, even when the same integer occurs at two vertices. The implementation stores the first factor after each prefix of shifts and the second in reversed order. A parity dot product across six row pairs gives a query. Dropping the last shift keeps the half with that coordinate present. If its parity is even, reduce T by the omitted step.

## Rigorous marginal bounds

The same estimates hold for any H consecutive indices in the displayed size range. Put \(D=2^{96},\ w=\log X-2\log D\). For every integer \(1\le h\le D\) coprime to Q, testing whether \(n=p h^2\) amounts to counting primes \(p\equiv17 h^{-2}\pmod Q\) in an interval of length \(QH/h^2\). Use the open lower endpoint corresponding to one index before the first and the closed upper endpoint at the last. Their log weights lie in \([w,\log(2QX)]\), with lower bound \(\log X\) at \(h=1\).

By Theorem 1.2 and (1.10)–(1.11) of Bennett, Martin, O'Bryant and Rechnitzer, the sum of log primes through y in a reduced class modulo Q differs from \(y/\varphi(Q)\) by at most \(y/(840\log y)\) for \(y\ge8\cdot10^9\). Here \(Q<10^4\). The two endpoint errors sum to at most \(4QX/(840h^2w)\). [Source](https://arxiv.org/pdf/1802.00085#page=5)

Consequently the prime probability lies between
\[
 a=\frac{Q}{\varphi(Q)}\frac{1-256\varphi(Q)/(840\log X)}{\log(2QX)},
 \qquad b=\frac{Q}{\varphi(Q)}\frac{1+256\varphi(Q)/(840w)}w.
\]
The bound for fixed h is \(b/h^2\) from above. All larger h together have probability at most \(2QX\sum_{h>D} h^{-2}/H\le128Q/D\), even counting all multiples of their squares up to the upper endpoint. Any h sharing a prime with Q is excluded. Thus the extra probability of a composite mark satisfies
\[
 f=\left(\frac{\pi^2}6\prod_{p\mid Q}(1-p^{-2})-1\right)b+\frac{128Q}D
 <4.755\cdot10^{-10}.
\]
The replay uses 150-bit ball arithmetic and obtains \(a>2.09003687\cdot10^{-8}, b<2.0900488\cdot10^{-8}\).

## From two vertices to the first return

For distinct vertices i and j some coordinate is present in exactly one. Freeze everything except its step. The number at the vertex containing the step ranges over H consecutive indices. The other number is fixed. Use either the prime bound b or the mark bound \(b+f\) on the varying vertex, then the complementary marginal bound on the fixed vertex by averaging over A. This proves
\[
 \Pr(i\text{ prime}, j\text{ marked})\le b(b+f).
\]
With \(L=2^{24}\), summing over possible isolated primes and subtracting every ordered pair gives the lower bound
\[
 s=La-L(L-1)b(b+f)>0.2248959 .
\]
Every isolated prime is returned on its group. The probability of returning a composite on a group is at most \(u=Lf<0.00797735\).

If the actual per-group probabilities of returning a prime and a composite are g and c, the probability of a prime at the first return over J independent groups is
\[
 \frac{g}{g+c}(1-(1-g-c)^J).
\]
It increases with g and decreases with c, as is also seen by coupling the three possible outcomes. Taking \(g=s,\ c=u,\ J=3\) gives **0.529767098687…** as a lower bound. Charging half a year to the final check would leave 584,000 seconds per parity query including setup. This is a budget, with no evidence that the required queries can meet it.

## Controls

The replay checks all unshifted Gaussian coefficients in the following ranges against an independent \(p h^2\) rule. It verifies every parity decision through a second calculation that starts from explicit prime flags. The first interval also matches the HTML viewer. Finalists were decided by directly counting the three norms and checked with FLINT.

| Power of two for X | Dimensions | Groups | Distinct indices in the reference table | Binary queries | Even | Prime returned | Composite returned |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 24 | 12 | 52,906 | 36 | 11 | 1 | 0 |
| 17 | 7 | 160 | 157,278 | 825 | 65 | 90 | 5 |

The first run selected **390,491,657** in [Prime Grid](<../../../../../../Explore Prime Grid.html>). There are only a few thousand possible distinct values within each small 24-dimensional group, so the many repeats can cancel. The separate [window test](grid_circle_windows.md) uses 16,777,216 distinct values. These small controls verify the identities and implementation. The prize-size probability follows from the bounds above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_cube.py
~~~
