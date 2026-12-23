# One theta row and four random progressions

At most **28 exact binary coefficient queries** can select a single
100,000,001-digit prime with probability **greater than 50.549872%**.
The probability is over four independent random starts and strides.
The bound accounts for composite marks and correlations inside each
progression. Each returned number still needs a primality certificate.
The [weighted-coordinate check](grid_circle_tracks.md) now uses
the same row for proof and permits a separate nonadaptive search.
The [shared angular sweep](grid_circle_farey.md) checks whole windows.
Efficient evaluation at prize size remains open.

The [random stride method](grid_circle_stride.md) uses six pairs of
square residues. Here a choice of modulus leaves one pair. A second
use of the explicit progression estimate, averaged over the admissible
strides, replaces the earlier pair bound. The [Boolean cube](grid_circle_cube.md)
uses a separate independent step for each bit of the index.
[Self-contained verification](grid_circle_single.py)

## One row

Let
\[
 q=120,\quad \varphi(q)=32,\quad X=2^{332192803},\quad L=2^{24},
 \qquad D=X/L .
\]
Draw A uniformly from \(X,\ldots,2X-1\) and B independently from
\(1,\ldots,D\). Consider
\[
 n_i=17+q(A+iB),\qquad 0\le i<L .
\]
They lie between \(qX\) and \(3qX\), whose decimal logarithms are
approximately 100000000.125877 and 100000000.602998.

A mark means an odd number of positive solutions of
\(x^2+y^2=n\) with x odd. Every n is 17 modulo 24, so it is a
nonsquare. Twice the number of these representations equals the
number of Gaussian ideals of norm n. Indeed the units put the odd
coordinate first and positive, then conjugation pairs the two
signs of the nonzero even coordinate. This ideal count vanishes
if a prime inert in the Gaussian integers has odd exponent. Otherwise
it equals the product of \(e+1\) over split prime powers. Its 2-adic
valuation is one exactly when a unique prime p has odd exponent,
and that exponent is 1 modulo 4. Thus every prime is marked and a
composite mark must be \(p h^2\), \(h>1\), with \(p\) prime.
Here \((h,q)=1\), and \(p=17\bmod24\) since \(h^2=1\bmod24\).

Reducing the norm modulo eight forces \(4\mid y\). The squares
of both coordinates must be one modulo three and one modulo five,
since they sum to two in each field. The unique matching pair is
\((x^2,y^2)=(1,16)\bmod120\). Over the binary field set
\[
 U_r(z)=\sum_{\substack{x>0\\x^2\equiv r\ (120)}}z^{(x^2-r)/120},
 \quad W(z)=\sum_{\substack{k>0\\k^2\equiv1\ (15)}}z^{2(k^2-1)/15},
 \qquad G(z)=U_1(z)W(z).
\]
Taking \(y=4k\) shows that the mark of \(17+120t\) is
\([z^t]G\). A query on a subprogression of length \(2^r\), starting
at index a with step B, is
\[
 [z^{a+(2^r-1)B}]\, G(z)(1+z^B)^{2^r-1}.
\]
Binary Frobenius makes the last factor \(\sum_{j<2^r}z^{Bj}\).
A zero answer at the top skips this batch. For an odd batch, remove
the highest binomial, keeping the coefficient index to query the
upper half. If that answer is zero the lower half is odd, and the
index decreases by \(2^{r-1}B\). The 24 descents end at a mark.

## Bounds on one position

Write \(\ell=\log X,\ R=2^{96},\ w=\ell-2\log R\).
Use the explicit estimate
\[
 |\theta(x;m,a)-x/\varphi(m)|< c\,x/\log x
\]
for a reduced residue class a modulo m. We may take \(c=1/840\)
for \(m=q\), and \(1/160\) for every modulus \(qd\), \(1\le d<L\).
For moduli up to \(10^5\), the threshold is at most \(8\cdot10^9\).
For larger moduli the threshold logarithm is at most
\(0.03\sqrt{qL}\log^3(qL)<13234702<w\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

For any interval of M consecutive indices within our range with
\(M\ge X\), take endpoints immediately one step before its first
number and at its last number. Their difference is \(qM\), their
sum is at most \(6qX\), and the lower endpoint exceeds X. Divide
the difference of the log-weighted estimates by bounds on each
prime weight. The prime count per index lies between
\[
 a_0=\frac q{\varphi(q)}
       \frac{1-6\varphi(q)/(840\ell)}{\log(3qX)},\qquad
 b_0=\frac q{\varphi(q)}
       \frac{1+6\varphi(q)/(840w)}{w}.
\]
This applies to \(n_i\) by conditioning on B. For \(h\le R\)
coprime to q, divide the endpoints by \(h^2\) and count possible
prime cofactors in the class \(17h^{-2}\bmod q\). Their logarithms
are at least w and the count per original index is at most
\(b_0/h^2\). For \(h>R\), simply count all multiples of \(h^2\)
up to \(3qX\) and divide by X. The upper bound for a composite
mark at one position is
\[
 f_0=b_0\left(\frac{\pi^2}6
  \prod_{p\mid q,\ p\ \mathrm{prime}}(1-p^{-2})-1\right)
       +\frac{3q}{R}.
\]
The replay rounds the three bounds outwards to
\[
 a=1.62860429\cdot10^{-8}<a_0,\qquad
 b=1.62860529\cdot10^{-8}>b_0,\qquad
 f=8.592164\cdot10^{-10}>f_0 .
\]

## Averaging the exact stride intervals

Fix \(i<j\), write \(d=j-i\) and \(u=A+iB\).
The possible u are in \([X+i,2X-1+iD]\), an interval of
\(X+i(D-1)\) indices between X and \(2X\) in length.
For each u the admissible B form a consecutive interval
\[
 I_u=\{1\le B\le D:X\le u-iB\le 2X-1\},\qquad m_u=|I_u|.
\]
Let \(S_i\) be all u in this range with \(p=17+qu\) prime.
Their count and total weight satisfy
\[
 |S_i|\le 2Xb,\qquad \sum_{u\in S_i}m_u\le XDb.
\]
The first follows from the upper estimate for the whole interval.
For the second, count by B first. Each B admits exactly X starting
values, and at most \(Xb\) of them give a prime at i. Every pair
\((u,B)\) has exactly one preimage \((A,B)\).

For \(u\in S_i\) and nonempty \(I_u\), the second entry is
\(p+qdB\), a reduced class modulo \(qd\) because \(p>qd\).
Use the same log-weighted progression estimate on the interval
from one step before the first admissible B through the last one.
The lower endpoint is at least p, the upper one at most \(3qX\),
and their difference is \(qd m_u\). Thus the count of second
primes is bounded by
\[
 m_u\frac{q C(d)}{\varphi(q)\ell}
 +\frac{6qX}{160\ell^2},\qquad
 C(d)=\prod_{\substack{p\mid d,\ p\nmid q\\p\ \mathrm{prime}}}
                       \frac p{p-1}.
\]
Sum over \(S_i\), using its weighted bound for the main term and
the unweighted bound for the error. Divide by \(XD\).
Since \(q/(\varphi(q)\ell)<b\) and \(X/D=L\), we obtain
\[
 \Pr(n_i,n_j\text{ both prime})
 \le b^2\left(C(d)+\frac{12\varphi(q)L}{160\ell}\right).
\]
This step retains the shorter allowable stride intervals near
the ends of the u range.

Expand \(C(d)=\sum_{r\mid d,(r,q)=1}\mu^2(r)/\varphi(r)\).
For each i at most \(L/r\) other indices are congruent to it
modulo r. Therefore
\[
 \frac{1}{L^2}\sum_{i\ne j} C(|i-j|)
 \le \prod_{p\nmid q,\ p\ \mathrm{prime}}
       \left(1+\frac{1}{p(p-1)}\right)
 \le \exp\left(\sum_{\substack{2\le k\le200\\(k,q)=1}}
       \frac1{k(k-1)}+\frac1{200}\right)<1.063758 .
\]
The last summand bounds the entire tail by telescoping. Including
the endpoint errors gives a coefficient below 1.238628. For P
the number of primes, \(E[P(P-1)]\le1.24(Lb)^2\).

## Probability of one genuine output

The probability of exactly one prime and zero composite marks
is at least \(s=La-1.24(Lb)^2-Lf>0.16624432\), using
\(\mathbf1_{P=1}\ge P-P(P-1)\) and a union bound on composite marks.
Any composite output requires a composite mark, so its probability
per batch is at most \(v=Lf=0.0144152591335424\).

Draw four batches independently. Stop at the first odd batch,
descend and return just its selected number. If the true per-batch
probabilities of prime and composite outputs are g and c, the
probability of a prime from this rule is
\[
 \frac{g}{g+c}\big(1-(1-g-c)^4\big)
 \ \ge\ \frac{s}{s+v}\big(1-(1-s-v)^4\big)
 \ >\ 0.50549872 .
\]
The probability increases with g and decreases with c. The first
claim follows from the product form and the second from
\(g\sum_{j=0}^3(1-g-c)^j\). Only four initial queries and a single
descent are needed. The explicit prime probability concerns the
selection. The final primality proof is a separate computation.

## Two identities for the row

Split k in W into odd integers, twice an odd integer and multiples
of four. In the second group \(j=k/2\) satisfies \(j^2=49\bmod120\).
In the third, \(j=k/4\) again has \(j^2=1\bmod15\). This gives
\[
 W(z)=U_1(z^{16})+z^{26}U_{49}(z^{64})+z^2W(z^{16}).
\]
The companion series also satisfies
\[
 U_1(z)U_{49}(z)=\prod_{j\ge1}(1+z^{10j})\quad\text{over }\mathbf F_2.
\]
To see this, choose the sign of each x so it is \(6k-1\).
For \(U_1\), k is 0 or 2 modulo five. For \(U_{49}\), k is
\(-1\) or 3. Write the quintuple product identity modulo two as
\[
 \sum_{n\in\mathbf Z}t^{n(3n-1)/2}v^{3n}(1+vt^n)
 =(t,v,t/v;t)_\infty(tv^2,t/v^2;t^2)_\infty ,
\]
where \((a_1,\ldots,a_r;t)_\infty=\prod_{j\ge0}\prod_i(1+a_i t^j)\).
Substituting \(t=z^5\), then \(v=z,z^2\), gives exactly the two
series above by their k classes. Multiplying the products gives
\(\prod_{j\ge1}(1+z^{5j})^2\) times the product over positive
integers coprime to five and the product over the odd ones among
them. If the former product is J, its even-index part is \(J^2\)
by Frobenius. Its odd part is therefore \(1/J\), proving the formula.

## Verification

The replay uses 160-bit ball arithmetic for the constants. For
\(X=256,\ L=16\), it exhausted 4,096 possible draws. Direct
enumeration and the exact u-interval regrouping agreed on
23,207 prime visits and 122,402 ordered pairs.

The seeded controls checked the two row identities and all
coefficients through \(3X-1\) against direct quarter-disk point
counts. They compared every queried parity with the corresponding
interval sum and checked primality with FLINT. The small data
exercise the calculation. The large-size estimates follow from
the inequalities above.

| X | L | Seed | Batches | Coefficients | Primes | Marks | Queries | Even | Prime returns | Composite returns |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(2^{12}\) | 32 | 2310 | 128 | 12,288 | 3,509 | 3,833 | 488 | 56 | 63 | 9 |
| \(2^{15}\) | 256 | 9699690 | 128 | 98,304 | 24,282 | 26,364 | 704 | 56 | 63 | 9 |

Grouping these controls in fours and retaining only the first odd
batch gave 53 primes, nine composite returns and two empty groups.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_circle_single.py
~~~
