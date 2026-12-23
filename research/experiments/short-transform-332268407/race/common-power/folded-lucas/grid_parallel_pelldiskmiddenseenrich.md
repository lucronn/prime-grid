# How much can nonlinear binary patterns raise the prime rate?

On a progression of 100,000,001-digit Proth numbers, even 3,500
adaptive quadratic bits per random input and a free sieve through
\(2^{84}\) require **at least 9,616 final tests** for a 50% chance.
Each bit can combine all 166,096,403 variable bits, with arbitrary
coefficients on every pair and every single bit. The proof bounds
actual prime fractions. It uses randomness in the input words.
The same limits allow the selector to customize the start and
stride of the progression from the observed digits of each input.

A smaller experiment fitted three bits on the first half of a grid.
The chosen quadratic pattern gave 516 primes among 1,789 fresh
surviving inputs, against 538.51 expected for uniform picks.
[Replay and arithmetic checks](grid_parallel_pelldiskmiddenseenrich.py)

| Progression | Degree | Queries per input | Sieve exponent b in the proof | Chance in 14 tests below | Tests needed for 50%, at least |
|---|---:|---:|---:|---:|---:|
| Proth | 2 | 3,500 | 2,075,710 | 0.10087% | 9,616 |
| Proth | 3 | 950 | 518,556 | 0.40319% | 2,402 |
| Proth | 4 | 200 | 129,268 | 1.60828% | 599 |
| Certified step | 2 | 3,500 | 2,765,054 | 0.07573% | 12,810 |
| Certified step | 3 | 950 | 690,892 | 0.30276% | 3,201 |
| Certified step | 4 | 200 | 172,352 | 1.20851% | 799 |

## Search rules

Use the [independent-input grids and proofs](grid_scan_walsh.md#inputs-and-observations).
Draw independent uniform B-bit words u. Use either

* \(B=166096403\) and
  \(n=1+2^{166096406}(2^{166096404}+1+2u)\), or
* the certified product q of 216,697 distinct 512-bit primes,
  \(n=1+q(h_0+2u)\), with \(h_0\) the least even integer giving
  \(1+qh_0>2^{332192810}\). Use \(B=221243945\) or the larger
  full bit length in the linked construction.

For each u reveal \(u\bmod K\) for the product K of odd primes
through 719. Allow R adaptive queries per input, each the value of
any multilinear polynomial of degree at most d over the binary field,
with the row's R and d. Queries may involve multiple inputs and count
against each word they use.

At any point the algorithm can commit once per input to the indicated
candidate or to any \(n=A+Cu\) with A odd, C even and
\(1\le |C|\le2^{332192811}\). A and C may depend on all observations
so far. For instance, a choice of offset within a 134,217,728-position
strip can depend on quadratic patterns across u. Reveal whether this
one target survives trial division through \(Z=2^{84}\). Further bit
queries within the budget are allowed. The fixed progressions above
give explicit paths to proof. A custom target needs its own certificate.

The algorithm can rank, reject and select
by any function of its answers, even across arbitrarily many inputs.
A final test reveals whether a chosen committed n is a prime of at
least 100 million digits. Smaller numbers count as failures. Count fresh indices.
The bound allows arbitrary prior information independent of the draws.
It concerns predictions from bits of digits. A query about the prime
indicators themselves, several different sieve reports on one seed, or
a fixed short grid such as the [dense row](grid_parallel_pelldiskmiddense.md)
requires different analysis.

Fix the coins, all other inputs and a path selecting a fresh index.
Its word lies on a polynomial leaf plus the stated residue and sieve
conditions. Before imposing those last two conditions the leaf
indicator is a product of at most R factors \(1+Q_i(u)+a_i\) over
the binary field, where \(a_i\) is the observed bit. A nonempty leaf
therefore has probability at least \(2^{-dR}\). Indeed a nonzero
multilinear polynomial has a highest-degree monomial. After fixing
the other bits that monomial remains, so at least one setting of the
chosen bits gives one. Over the reals the same indicator is
\(\prod_i(1+(-1)^{Q_i+a_i})/2\). Its expansion is an average of
signed polynomial phases of degree at most d. Thus any uniform
absolute Fourier error for the phases costs at most \(2^{dR}\)
on conditioning on a nonempty leaf.

## A uniform envelope for polynomial phases

Write \(e(t)=\exp(2\pi i t)\) and \(\|t\|\) for distance to the
nearest integer. For uniform bits \(x_j\) and any real \(t_j\),
\[
 \left|E_x(-1)^{Q(x)}e\!\left(\sum_j x_jt_j\right)\right|
 \le \prod_j \cos\left(\pi\|2^dt_j\|/2^d\right).
 \tag{1}
\]
For d equal to one, each factor is at most the larger of the
absolute sine and cosine of \(\pi t_j\). For the induction step
square the left side and pair x with \(x\oplus h\), h uniform.
At fixed h the binary difference of Q has degree at most \(d-1\).
The real phase difference has coefficients \(2t_j\) when \(h_j=1\)
and zero otherwise, up to an additive constant. Apply the inductive
bound and average over h. Each new factor before taking a square root
is \((1+\cos(\pi\|2^dt_j\|/2^{d-1}))/2\). This proves (1).

Use \(t_j=2^j a/g\) for reduced fractions with odd denominator
\(2^{k-1}<g<2^k\), \(k\ge2\). Multiplication by a power of two
permutes the fractions in each group, modulo one. After the initial
shift by d, the envelope is the product over B doublings of the
function \(f(t)=\cos(\pi\|t\|/2^d)\). Set \(m=4^{d-2}\).

## Bounding all fractions together

Use L disjoint blocks of \(2k\) consecutive bits, with
\(L=20m\) or \(64m\). Let \(A(t)=\prod_{i=0}^{2k-1}f(2^it)\).
By Hölder and the permutation property the sum of absolute products
of these blocks over the group is bounded by
\(\sum_t A(t)^L\). There is at most one fraction in each dyadic
interval of length \(2^{-2k}\) by separation of reduced fractions.

For seven successive binary digits forming integer \(s<128\),
the weight \(f(t)^L\) is at most
\[
 w_s=\cos\left(\pi\,\min(s,127-s)/(128\cdot2^d)\right)^L
\]
when those digits start t. Use the positive operator
\[
 (Tv)_s=w_s(v_{2s\bmod128}+v_{(2s+1)\bmod128}).
\]
With \(v=T^{69}\mathbf1\) the replay verifies componentwise
\(Tv<2^\lambda v\) and \(\max v/\min v<2^{22}\) by interval
arithmetic. Take \(\lambda=0.37\) for \(20m\), or 0.02 for
\(64m\). Summing over all \(2k\)-bit strings with the last six
factors dropped costs at most
\(\mathbf1^\top T^{2k-6}\mathbf1\) when \(2k\ge7\). The terminal
transition can count a word twice. Thus for either choice,
\[
                 \sum_t A(t)^L\le 2^{29+2k\lambda}.
\]
For shorter words the trivial count also suffices.

Any additional block of \(k+40\) positions gives a further factor
\(2^{-0.14/m}\). The distance to the nearest integer is at least
\(1/g\), doubling while below \(1/4\). Reserve the first four
positions and start looking for a distance at least \(1/4\) within
the next k. If a distance at least \(63/128\) occurs after those
first four positions, its four predecessors are at least its
successive halvings. Otherwise after each hit of \(1/4\) the next
distance is at least \(1/64\), giving another hit within five steps.
Six hits fit. The replay bounds both the five-factor product and
\(\cos(\pi/(4\cdot2^d))^6\) by the stated factor.

## Applying the sieve

Use the [Selberg square, lower Bonferroni sum and Fourier grouping](grid_scan_walsh.md#two-joint-probabilities)
with \(D=2^b\) and b from the table. On the fixed path A and C are
specified. If a prime through Z divides both, success is impossible.
Use the upper square on odd squarefree indices up to D coprime to KC.
Use inclusion-exclusion through 127 primes between 719 and Z
omitting the divisors of C for the lower survival probability. Each
divisibility condition at an included prime excludes exactly one
class in u. The given class of u modulo K has probability \(1/K\)
in the main term. Write
\(M(z)=\prod_{p\le z}p/(p-1)\).
Each nonzero reduced frequency in either expansion has coefficient
of magnitude at most
\[
 M(D^2)^3\,3^{\omega(g)}/g\le 2^{81+19-0.8k}.
\]
Here \(127\cdot84<2b\), \(K<2^{989}\) and the product of the
exceptional \(3/p^{0.2}\) over odd primes below 243 is below
\(2^{18}\). The largest k is at most \(2b+989\), so the first
\(20m\) blocks always fit.

Including leaf normalization and fewer than \(2^{27}\) groups,
put \(C=dR+81+19+29+27\). For \(128mk\le B\), take \(64m\)
blocks plus the additional short blocks. With \(c=0.14/m\) the
resulting log-base-two error bound for these groups is
\[
 C-0.76k-c\left\lfloor\frac{B-128mk}{k+40}\right\rfloor
 \le C+0.76\cdot40+c(128m+1)-2\sqrt{0.76Bc}.
\]
For \(128mk>B\), take \(20m\) blocks, giving
\(C-0.06B/(128m)\). The larger bound is below −1,080 in every
row. The group count already covers both ranges together.

For the observed class of u require that n is a unit modulo K.
Put \(L=\prod_{719<p\le Z,\ p\mid C}(1-1/p)^{-1}\) and
\(J=\prod_{p>Z,\ p\mid C}(1-1/p)^{-1}\). The upper square
has reciprocal main denominator at most \(2KLJ/(\varphi(K)\log D)\)
by removing the prime divisors of \(2KC\) from the harmonic sum
through D and grouping by squarefree radical. Thus the joint prime
numerator on a leaf is at most \(2LJ/(\varphi(K)\log D)+2^{-1080}\).
The joint survival denominator is at least
\(2L/(\varphi(K)M(Z))-4^{128}/(K\,128!)-2^{-1080}\).
The factor L cancels after dividing both bounds by L and enlarging
their errors. There are at most \(\lfloor332192811/84\rfloor\)
distinct prime divisors of C above Z, giving \(J<1+2^{-60}\).
Divide the resulting bounds to get a per-test cap r.
The leaf argument holds on every past-failure path, so t tests have
success at most \(1-(1-r)^t\).

## Reduced checks

The replay checks (1) on all four-bit binary polynomials of degrees
up to two, three and four, dropping constant sign. It verifies
10,637,312 polynomial and reduced-frequency pairs with odd
denominators through 31. For the selection experiment use
\(n=1+2^{22}(2^{19}+1+2u)\), \(0\le u<2^{18}\), requiring
\(n=2\bmod3\) and survival through 127. Base-three Proth tests
agreed with FLINT on all 29,851 survivors, including 9,120 primes.

Each query XORs 24 randomly chosen monomials of the indicated
degree in the lower 17 bits. For each degree select the highest
prime fraction among the eight answer patterns on the lower half.
The same pattern on the upper half gave the following results.

| Degree | Training rate | Fresh picks | Prime hits | Uniform mean |
|---|---:|---:|---:|---:|
| 2 | 32.87% | 1,789 | 516 | 538.51 |
| 3 | 31.91% | 1,969 | 570 | 592.69 |
| 4 | 32.66% | 1,980 | 578 | 596.00 |

## Choosing a stride before screening

For a separate trial let \(s=(1,7,11,13,17,19,23,29)\) and
\[
 n_j(u)=1+2^{30}\bigl(19+30(2^{24}+j+8s_j u)\bigr),
 \qquad 0\le j<8,\quad 0\le u<65536 .
\]
All 524,288 labels are distinct because the quantity after
division by 30 in the multiplier offset identifies j modulo eight
and then u. Each multiplier is below \(2^{30}\) and each label is
17 modulo 120. The replay checked the base-three proof against FLINT
for every survivor through 127.

Divide u into eight successive blocks of 8,192 inputs. Fit on the
first block using three quadratic queries of the lower 13 bits.
For each observed pattern choose the j with the highest fraction
of prime labels among its survivors. In pattern order the selected
\(s_j\) were \(1,1,7,11,13,7,13,11\). Commit to that j before
screening on subsequent blocks. The first fresh block showed a
small excess, so I froze the rule and checked six further blocks.

| Fresh blocks | Surviving picks | Primes | Uniform mean | Matched mean | Matched SD |
|---|---:|---:|---:|---:|---:|
| First | 3,760 | 837 | 819.50 | 813.57 | 21.90 |
| Next six | 22,855 | 4,945 | 4,875.43 | 4,900.73 | 53.71 |

The uniform comparison draws the same number of survivors within
each block. The matched comparison also preserves the chosen count
at each stride. Its reference variance sums the hypergeometric
variances for independent random picks without replacement in
each block and stride. The second excess was 0.82 matched standard
deviations. These small trials give little evidence of an advantage.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseenrich.py
~~~
