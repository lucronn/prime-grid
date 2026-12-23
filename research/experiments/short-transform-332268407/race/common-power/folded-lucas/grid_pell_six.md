# Six prime-divisor matches from one Pell identity

A 33,554,432-position grid of **100,000,001-digit** integers has an exact base-five primality test. Every possible prime divisor is a prime of the form \(x^2+11y^2\), with six matching positions per period. I used [Prime Grid](<../../../../../../Explore Prime Grid.html>) to supply the trial primes. The sieve proved **24,362,723** entries composite and left **9,191,709** unresolved. The two recognition methods agreed on every position. [Replay](grid_pell_six.py)

The Bateman–Horn multiplier is between 6.76698 and 6.76703 before screening. Screening through \(2^{20}\) already accounts for nearly all of it. The remaining multiplier over ordinary numbers screened to the same depth is between **1.000260 and 1.000267**. This calculation bounds a constant in a prime-density model. The last section gives separate bounds on actual prime fractions in a much wider version of this grid.

## Candidates and a deterministic proof

Let
\[
 s=55365436,\quad u=1000000001+10i,\quad 0\le i<2^{25},
 \quad b=2^su,\quad z=44b^2,\quad
 N=1-44b^2+21296b^6=1-z+z^3/4 .
\]
The decimal log of the leading term ranges from 100000000.08238 to 100000000.83634. The subtracted fraction is smaller than \(2^{-100}\). All entries are distinct.

More generally take \(s\ge4\) a multiple of four, \(u=1\bmod10\) positive, \(F=2^{2s+2}\), \(h=11u^2\) and require \(12h^6<F\). Then
\[
 \boxed{N\text{ is prime}\quad\Longleftrightarrow\quad
 5^{(N-1)/2}=-1\bmod N .}
\]
Here \(z=Fh\), and the exact power of two in \(N-1\) is F. A prime is 3 modulo 5, so quadratic reciprocity proves necessity. A passing N forces every prime divisor to be one modulo F by the order of 5. A proper split of that kind would give
\[
 N=(1+FA)(1+FB),\quad 1\le A\le B,\qquad
 A+B=Fv-h,\quad AB=Fh^3/4-v
\]
for an integer \(v\ge1\). Since \(B\ge Fv/4\), one has \(A<h^3/v\), hence \(v<h^3\). Substitution gives
\[
 F(4Av-h^3)=4(A^2+Ah-v).
\]
The right side has magnitude below \(12h^6<F\). The left side is nonzero because h is odd. This contradiction proves the criterion.

The long exponent can be evaluated by comparing
\(5^{10648u^6\,2^{6s}}\) to \(-5^{22u^2\,2^{2s}}\) modulo N. Both branches share the initial \(2s\) squares. The longer branch still needs a total of \(6s=332192616\) squares in the power-of-two part, plus short exponentiations. No full-size candidate has been proved by this calculation.

## Why only six matches occur

The construction starts with a polynomial solution of a negative Pell equation. For \(X=2b(22b^2+1)(44b^2-1)\) one has
\[
 N(1+44b^2)^2=1+11X^2,\qquad
 N=(44b^2-1)^2+11(44b^3-2b)^2 .
\]
At a root modulo a prime p, \(z^3-4z+4=0\). Set \(w=2/z\), giving
\(f(w)=w^3-2w^2+2=0\). The primes 2 and 11 never strike. At all other primes the Pell equation forces \(-11\) to be a square. The discriminant of f is \(-44\), so one root plus this square condition forces all three distinct roots. Conversely, for any of the three roots and either choice of \(\delta^2=-11\), take
\[
 b=\delta w(1-w)/22\bmod p .
\]
Since \(w^3(w-1)^2=-2\), this gives \(44b^2=2/w\). These six distinct values are all the roots. The progression from i to b is invertible at every striking prime.

Here is a way to find exactly the relevant primes without running the cubic at each one. Let L be the splitting field of f. The cubic is Eisenstein at 2, of field discriminant \(-44\) since 2 is totally ramified and 11 occurs to the first power. The group is \(S_3\) and the quadratic subfield is \(K=\mathbb Q(\sqrt{-11})\). The relative cyclic cubic extension \(L/K\) has conductor (2). Indeed 2 is inert in K, with tame relative ramification of index three. At 11 the inertia group of order two maps isomorphically to the quadratic quotient, and every other prime is unramified. The class number of K is one by Minkowski's bound and inertness of 2. Its ray class group modulo 2 is \((\mathcal O_K/2)^\times\) of order three, since both units reduce to one. Thus L is this ray class field. An odd unramified p splits completely precisely when a prime above it has a generator congruent to one modulo 2. This says exactly
\[
 p=x^2+11y^2,\qquad x,y>0 .
\]
The converse follows because x and y have opposite parity. Use \(\delta=x/y\bmod p\) for the six matches.

The viewer supplied all **82,025 primes** through \(2^{20}\), cross-checked by a separate byte sieve. Exactly **13,635** occurred on the form, starting with 47, 53, 103, 163 and 199. For example the six roots in b modulo 47 arise from \(47=6^2+11\). The resulting **81,810** strike classes explain why reducing the number of trial primes has little effect on the number of positions marked. Building the form table and striking took 0.29–0.36 CPU seconds in two runs, excluding the viewer and independent verification. A second pass found roots of the sextic directly at every prime, checked their substitution and reproduced the full flag array. The SHA-256 of one byte per position, one for a survivor, is

~~~text
663022c51ee0e1737164cce8473760364227e404059d6693a6770b729390f4f2
~~~

## Reduced experiments

For each of the first two rows take \(u=100001+10i\). The expected count sums \(\prod_{p\le4096}(1-1/p)^{-1}/\log N\) over survivors. The proof controls use \(u=1+10i\). All 512 base-five decisions agreed with FLINT, including twelve primes.

| s | Inputs | Survivors through 4,096 | Primes | Expected from screening |
|---:|---:|---:|---:|---:|
| 0 | 32,768 | 14,767 | 2,664 | 2,598.43 |
| 4 | 32,768 | 14,853 | 2,176 | 2,183.12 |

| s | Inputs | Primes | Direct Euler test, ms | FLINT proof, ms |
|---:|---:|---:|---:|---:|
| 80 | 256 | 5 | 11.11 | 25.12 |
| 100 | 256 | 7 | 17.79 | 54.06 |

The small proof timings include all labels. FLINT's general proof procedure and the dedicated Euler test have different work at prime inputs. These measurements supply no estimate of GPU throughput at prize size.

## Quantifying the prime-density multiplier

Let \(\rho(p)\) be six at the represented primes and zero elsewhere. Define \(k_p=1/\zeta_{L,p}(1)\), the reciprocal local ideal factor. At unramified primes with Frobenius order \(d=1,2,3\) respectively this is \((1-p^{-d})^{6/d}\). Order two occurs exactly for \((-11/p)=-1\). At the ramified primes \(k_2=1-2^{-2}\) and \(k_{11}=(1-11^{-1})^3\).

Write C for the cubic field and \(\alpha>1\) for the real root of \(x^3-x^2-x-1\), obtained as \(1-w\). The residue at one of the splitting-field zeta function is
\[
 R=\left(\frac{\pi}{\sqrt{11}}\right)^3\log^2\alpha
   =0.3155977787590756\ldots .
\]
Indeed \(\zeta_L=\zeta_K\zeta_C^2/\zeta^2\) by the permutation characters, and the class number formula gives the displayed expression. C has class number one by Minkowski's bound below two. The unit \(\alpha\) is fundamental. A smaller generating unit could be chosen positive and would be at most \(\sqrt\alpha<7/5\). Its conjugates would have magnitude below one, so its polynomial would be \(x^3+ax^2+bx-1\), with \(|a|,|b|\le3\) and discriminant \(-44\) times a square. None of those polynomials has its unique real root between one and \(7/5\), checked by endpoint signs.

The number-field Mertens formula, or the Euler products at one via the prime ideal theorem, gives the Bateman–Horn constant
\[
 C_\infty=\prod_p\frac{1-\rho(p)/p}{1-1/p}
   =R^{-1}\prod_p\frac{1-\rho(p)/p}{k_p}.
\]
The last product converges absolutely. Beyond \(B=2^{20}\), each log term has magnitude below \(16/p^2\) by expanding the logs. Partial summation with \(\pi(x)<1.25506x/\log x\) bounds the total omitted magnitude by \(32\cdot1.25506/(B\log B)\). The finite original product is 6.76521850927. The normalized product gives the bounds at the top.

Using the model \(C_\infty/(\log N\prod_{p\le B}(1-\rho(p)/p))\) for a survivor gives odds of about one in 9.32 million. Assuming equal independent odds, the whole fixed grid has a **62.7%** modeled chance of containing at least one prime. Finding it by individual trials would require about **6.46 million tests for 50%**, or **4.88 seconds per test** for one year. The count of actual primes in this fixed set is unknown.

## How much could a deeper sieve help?

Here we can bound the **actual** prime fraction on a wider family without a prime-density assumption. Use
\[
 a=7700000,\quad s'=s-a,\qquad
 u'=10^9\,2^a+1+10i,\quad 0\le i<T=2^{a+25},\quad b=2^{s'}u'.
\]
Both the digit count and the proof still hold by the endpoint checks in the replay. The bounds are for uniformly sampled survivors in this entire interval. They allow free screening up to the stated limit. The \(2^{128}\) case is an analytic bound.

| Trial limit B | Prime fraction upper bound | Minimum independent draws for 50% |
|---|---:|---:|
| \(2^{20}\) | \(9.433\cdot10^{-6}\) | 73,482 |
| \(2^{128}\) | \(1.1731\cdot10^{-4}\) | 5,909 |

Draw counts use unrounded upper bounds. A chosen shorter window or ranking may have a different fraction.

### Bounding the ideal sums

Let \(a_n\) count integral ideals of norm n in L and put
\[
 S(X)=\sum_{n\le X}\frac{a_n}{n}(1-n/X)^7 .
\]
For a constant c independent of X,
\[
 S(X)=R\log X+c+E(X),\qquad
 |E(X)|\le \frac{7!\,729\cdot21296}{(2\pi)^6 X^{3/2}} .
\]
To see this integrate \(\zeta_L(1+s)X^s7!/(s(s+1)\cdots(s+7))\) on a positive vertical line and shift to real part \(-3/2\). The double pole at zero gives the two displayed terms. The order-two zero of \(\zeta_L\) at zero cancels the kernel pole at \(-1\). L has three complex places and absolute discriminant \(2^4\cdot11^3=21296\) by the inertia groups above. The functional equation on the new line bounds the zeta factor by
\[
 \frac{21296}{(2\pi)^6}(1/4+t^2)^3\zeta(3/2)^6
 <\frac{21296}{(2\pi)^6}(1/4+t^2)^3\,729.
\]
The kernel is at most \(7!/(1/4+t^2)^4\). The integral of \(1/(1/4+t^2)\) divided by \(2\pi\) equals one. Standard vertical-strip bounds also make the horizontal integrals vanish.

Expanding the ideal factors through 65,536 gives \(S(2^{16})=3.3134409821422\ldots\). Subtracting at this point bounds \(|S(X)-R\log X|\) by 0.339 for \(X\ge2^{16}\). Checking \(S(2^j)\le R(j-1)\log 2+1\) for \(1\le j\le16\) and using monotonicity gives the upper bound \(R\log X+1\) for all \(X\ge1\).

### Bounding even the free 128-bit screen

Write \(P(B)=\prod_{p\le B}1/k_p\). Direct multiplication gives \(P(2^{20})<7.8\). For \(B=2^{128}\), let \(Y=2^{22}B,\ U=eY\), and let \(\Lambda_L(d)\) be the coefficients of \(-\zeta'_L/\zeta_L\). In the difference of the two smooth sums with each term multiplied by \(\log n\), the Dirichlet convolution for \(a_n\log n\) gives
\[
 \sum_{d\le U}\frac{\Lambda_L(d)}d
 (S(U/d)-S(Y/d))\le \log U\,(S(U)-S(Y)).
\]
All terms are nonnegative. For \(d\le B\) each difference is at least \(R-2E_{22}\), with \(E_{22}\) the error bound at \(2^{22}\). The difference on the right is at most \(R+2E_{22}\). For powers \(p^j>B\) at primes \(p\le B\), use \(\Lambda_L(p^j)\le 6\log p\) and split at \(\sqrt B\). Geometric summation on both sides costs at most \(24\log B/\sqrt B\). Thus the sum of \(\Lambda_L(d)/d\) over all powers of primes through B is below 106.

For \(t=1/106\), taking logs of Euler factors and using \(1-d^{-t}\le t\log d\) gives \(P(B)\le e\zeta_L(1+t)\). Integrating \(S(X)tX^{-1-t}\) from one to infinity and using the upper bound gives
\[
 P(B)\le e(106R+1)\prod_{j=1}^7(1+1/(106j))<97 .
\]

### From ideals to a survivor fraction

Use the [Selberg upper square](grid_classselection.md) with \(g(p)=\rho(p)/(p-\rho(p))\), extended multiplicatively on squarefree integers. Take \(z_0=2^{3780000}\), \(Z=z_0 B^{511}\). All labels exceed Z. The fraction prime among all inputs is at most
\[
 \left(\sum_{d\le Z}g(d)\right)^{-1}
   +Z^2(1+\log Z)^{10}/T .
\]
Indeed the CRT errors in a pair of squarefree indices are bounded by \(\rho([d,e])\le\tau_6(d)\tau_6(e)\), where \(\tau_6\) counts ordered six-factor decompositions, and the absolute Selberg weights are at most one. The error is below \(2^{-1000}\).

Put \(V=\prod_{p\le B}(1-\rho(p)/p)\). The sum of \(\rho(p)/p\) is at most \(\log P(B)<5\), and \(\rho(p)/p\le6/7\), so \(V>e^{-35}\). In the independent residue model the probability of 512 or more strikes is at most \(5^{512}/512!\). Bonferroni through order 511 gives the corresponding lower bound for survival on the actual interval, with CRT counting error at most \(512(6B)^{511}/T\). Thus at least \(V(1-2^{-900})\) of all positions pass. Also the sum of g over products of at most 511 distinct primes through B is at least \((1-2^{-900})/V\), by normalizing those weights to the same Bernoulli model.

For \(p>B\) split completely, the sum of the positive ideal powers at p is \((1-1/p)^{-6}-1\le g(p)\). The product for nonsplit primes beyond B is bounded by \(\prod_{n>B}(1-1/n^2)^{-3}\le e^{3/B}\). Grouping ideal norms up to \(z_0\) by their large split prime support and allowing all powers of the small primes therefore gives
\[
 \sum_{\substack{d\le z_0\\p\mid d\Rightarrow p>B}}g(d)
 \ \ge\ \frac{S(z_0)}{P(B)e^{3/B}} .
\]
Multiply by the small-prime sum. Every resulting index is distinct and below or equal to Z. Dividing the Selberg bound by the survivor fraction gives the table from
\[
 (1+2^{-500})\frac{P(B)e^{3/B}}{R\log z_0-1}.
\]
Even the free 128-bit screen leaves thousands of required trials under uniform independent sampling.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_six.py
~~~
