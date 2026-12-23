# Does a high power force all divisors into the label's class?

I tested a way to generate labels five modulo eight using the
[quartic family](grid_parallel_sqgenerate.md). Raising the degree
from 4 to 65,536 cut the number of possible unwanted primes through
two million from **18,507 to 6,192**. Their forbidden input residues
increased from **74,028 to 75,000**. Among labels screened through
65,536, over 12% still fail the desired class condition from these
primes alone at every tested degree.
[One-thread replay](grid_rough_construct.py)

The class condition is the one used by the
[odd-class sampler](grid_rough_class.md). The following family uses
its own power of three for certification. It tests whether that
condition can be supplied directly by the generator.

## A power substitution with a fixed proof base

Let \(h\ge2,\ d=2^h,\ r\ge1,\ u\) odd and positive, \(u<3^r\), and set
\[
 U=(3^r u)^{d/4},\quad I=6U^2,\qquad n=1+36(3^r u)^d=1+I^2.
\]
Require \(3^r u\equiv1\bmod17\). Every label is 13 modulo 24.
Its prime divisors p are all one modulo 12. Indeed \(I^2=-1\) and
\(S=(I-1)/(2U)\) satisfies \(S^2=-3\) modulo n. These give elements
of orders four and three modulo p, the latter via \((-1-S)/2\).
Thus only 1 and 5 modulo eight can occur. The goal is to exclude 1.

An exact test is
\[
 n\ \text{prime}\quad\Longleftrightarrow\quad
 4U\,17^{(n-1)/3}+2U+6U^2-1=0\pmod n.
\]
For necessity use the [cubic reciprocity argument](grid_parallel_sqgenerate.md#why-the-endpoint-is-forced-at-a-prime)
with the inert primary prime 17. The element
\(\pi=1-6U^2+2U\sqrt{-3}\) has norm n and is one modulo three.
If n is prime, the cubic symbol of 17 at \(-\pi\) equals that of
\(-\pi\) at 17. Since \(U\equiv1\bmod17\), the latter is
\[
 (-5+2\sqrt{-3})^{96}=8+8\sqrt{-3}=(-1-\sqrt{-3})/2\bmod17.
\]
The three cube roots of unity remain distinct. Reducing this unit
at \(\pi\) substitutes S for the square root, giving the test.

Conversely acceptance forces \(17^{(n-1)/3}\) to have order three
at every p. Thus 17 has order divisible by \(Q=3^{rd+2}\) there.
Since \(n=1+4Q u^d<Q^2\), two prime divisors counted with multiplicity
cannot both exceed Q. This proves sufficiency. The test still requires
an exponent almost as long as the label. The earlier base-five
construction needed \(U\equiv\pm2\bmod5\), impossible here for
\(h\ge3\) since U is a square.

## Exact local counts

For \(p>3\) let \(g=\gcd(d,p-1)\). A complete period of the free
variable u has
\[
 \rho_h(p)=
 \begin{cases}
 g & (-36)^{(p-1)/g}=1\bmod p,\\
 0 & \text{otherwise}
 \end{cases}
\]
forbidden residues. This follows by taking the image of the d-th
power map, since \(3^r\) is a unit. For every \(p=13\bmod24\),
\(g=4\) and \(\rho_h(p)=4\). Both square roots of minus one are
nonsquares, and six is a nonsquare by quadratic reciprocity. Thus
dividing a square root of minus one by six gives a square, precisely
the fourth-power condition. The higher powers have the same image
at these p. At \(p=1\bmod24\) the image can shrink, but each
admissible prime can remove more residues.

Choose \(N=332192810\) and
\(r=\lceil(N/d-2000)/\log_2(3)\rceil\). Draw u uniformly in
\([2^{2000},2^{2001})\) subject to the two congruences above. Every
label has more than 100 million digits. The first two count columns
use only \(p=1\bmod24\) through two million. At each h there are also
18,673 primes in the other class and 74,692 corresponding residues.

| h | r | Possible unwanted primes | Forbidden residues | Loss to unwanted class after initial screen | Overall survival through two million |
|---:|---:|---:|---:|---:|---:|
| 2 | 52,396,321 | 18,507 | 74,028 | 12.4853% | 17.9641% |
| 3 | 26,197,530 | 9,243 | 73,944 | 12.4685% | 16.8019% |
| 4 | 13,098,134 | 6,948 | 74,136 | 12.4693% | 14.6522% |
| 6 | 3,273,588 | 6,231 | 74,424 | 12.3420% | 12.1559% |
| 16 | 1,937 | 6,192 | 75,000 | 12.5021% | 12.1214% |

The loss column conditions on avoiding every prime through 65,536.
It measures divisibility by some \(p=1\bmod24\) from there to two
million. Any distribution supported on labels with only prime
divisors five modulo eight assigns probability zero to that event.
Hence even the best row here is over **0.1234 total variation** away
from such a distribution at that point in the generation process.
A deeper screen could remove these violations at additional cost.

For a specified subset of the test primes the independent product
\(\prod_p(1-\rho_h(p)/p)\) differs from the true survival probability
by under \(2^{-132}\). The candidates form a progression of step 34
and length exceeding \(2^{1994}\), coprime in step to every test prime.
The replay checks \(\sum_p \rho_h(p)/p<2\). Bonferroni truncations
of orders 43 and 44 have ideal gap at most \((2e/44)^{44}\).
The CRT expansion has at most \(45\cdot2^{37\cdot44}\) individual
residue classes, each with counting error at most one. These two
errors together imply the bound. The initial survival probability
exceeds 0.12, so passing to the conditional rate costs under
\(2^{-127}\) in absolute error.

## Why the unwanted mass persists

For any fixed irreducible nonconstant \(F\in\mathbb Z[x]\), let
\(\rho(p)\) count its roots modulo p. Take the compositum L of its
splitting field with \(\mathbb Q(\zeta_8)\). In \(G=\operatorname{Gal}(L/\mathbb Q)\)
let H be the image of the stabilizer of a root under the restriction
map to \((\mathbb Z/8)^\times\). Then for each odd class a,
\[
 \lim_{z\to\infty}\frac{\sum_{p\le z,\ p\equiv a\bmod8}\rho(p)}
                             {\#\{p\le z\}}
 = \frac{[a\in H]}{|H|}.
\]
Outside finitely many exceptional primes the root count equals the
number of roots fixed by Frobenius. Chebotarev averages that count
over G with the specified restriction. Sum over roots first. Every
stabilizer has the same image H since the action is transitive and the
target is abelian. Each stabilizer contributes a fraction \(1/|H|\)
of its elements at each class in H. The sum of stabilizer orders is
\(|G|\), proving the formula.

For this family \(1+36x^{2^h}\) is irreducible by the
[binomial criterion](grid_parallel_sqsplits.md#quadratic-polynomial-substitutions-never-split-the-quartic).
The number \(-1/36\) is negative and its valuation at three excludes
\(-4\) times a rational fourth power. Scaling and the progression
substitution preserve irreducibility. The local counts imply
\(H=\{1,5\}\), so precisely half the asymptotic root mass occurs in
each class for every fixed h. This concerns local incidence. The
finite screen rates above use exact sums at their actual cutoff.

## Reduced verification

Direct residue enumeration agreed with the formula for every prime
from 5 through 997 and all five h values. On the 94 inputs per degree
with \(2\le r\le7\) and the stated u conditions, the base-17 test
certified 7, 8, 1 and 1 primes at \(h=2,3,4,6\), respectively.
The largest had 1,401 bits. Every rejection independently failed
Fermat's test at base two. Each accepted power passed the separate
order and gcd checks, and decisions below 120 bits agreed with FLINT.
The prize-size calculation uses interval bounds and local counts.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_construct.py
```
