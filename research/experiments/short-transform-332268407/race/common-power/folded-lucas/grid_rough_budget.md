# How selective must a filter be for 14 checks?

On the [certified progression](grid_rough_draw.md), a fixed filter that
keeps every prime and at most **1.70 composite labels per ten million
raw positions** suffices for a 50% chance in 14 checks, using the
finite campaign below. With 90% prime recall the corresponding target
is 1.53. The required accuracy concerns the entire population for
each good step. Measuring it on examples selected by the filter would
omit the rejected primes.

A sieve can meet the full-recall requirement in principle. The first
depth giving 50% in 14 independent uniform draws from its survivors
is **\(2^{9009473}\)**. No implementation here reaches that depth.
The fast screen I tested uses primes through 65,536. Even an arbitrary
predictor seeing all its strike data and the additional inputs below
has a **0.000361% ceiling** in 14 choices.

[Replay](grid_rough_budget.py) · [Odd walks](grid_rough_concentration.md) ·
[Strike reporter](grid_rough_line.md) · [Earlier 14-draw bracket](grid_affine_depth.md)

## What the live calculation cost

I tested 65,536 positions at the actual digit length with the
[synthetic step](grid_order_new_theta36_axisreduce.md)
\(q=2^{110948863}-1,\ m=2q,\ n_0=2^N+1+m-2^{N-2\cdot110948863}\).
Here \(N=332192810,\ M=2^{N-110948864}\). The step is a timing
fixture. The discovery probability requires a fresh certified q.

The two methods agreed on the entire mask from 6,541 odd trial primes.
There were **6,645 survivors**, the first at zero-based index 30.
I also reconstructed both large seeds, checked the strike coefficients
at every trial prime and checked the actual integers at positions 0,
30 and 65,535 by gcd. The timings below are single-thread CPU seconds
on one replay. The second and third rows share the same full-seed
reductions. Each row includes those reductions once.

| Operation | Seconds |
|---|---:|
| Generate the mask directly from small residues | 0.098 |
| Generate the same mask from two supplied full-size seeds | 0.804 |
| Stop at the first gcd survivor using the two supplied seeds, build its label | 0.754 |
| Generate the small-residue mask and build that same first label | 0.384 |
| Draw one different screened label directly from complete wheel periods | 0.197 |

The first four rows use the same walk. The last row draws a uniform
residue modulo the odd primorial until the label clears the screen,
then supplies the remaining random quotient once. It is the faster
option when only one screened label is wanted. All timings start with
the trial prime list, primorial and common label offset available.
They exclude certificate generation and verification. In particular
clearing the screen tests only small divisibility.

On 128 separate 257-bit campaigns with walks of length 16 and a cutoff
of 251, both implementations checked 6,874 positions and made 1,341
order-certificate attempts before stopping. Each returned a prime on
the same 60 campaigns. FLINT independently reproduced every first hit
and failure. Direct gcds and updating a common residue took 0.144 and
0.145 CPU seconds respectively including the proofs, as medians of
four alternating passes. These small inputs have different prime
density from the prize progression.

## Delaying the large inputs

Let \(M=2^D\) and \(n_i=n_0+m k_i\) with
\(k_i=(a+ib)\bmod M\) for uniform a and uniform odd b. For now take
independent walks. Write \(Q=2^{96}, H=M/Q\) and choose high words
\(A,B\) independently in \([0,Q)\). For \(0\le i<L\), check that
the two sequences
\[
 \lfloor(A+iB)/Q\rfloor,\qquad
 \lfloor(A+1+i(B+1))/Q\rfloor
\]
have equal sums. The second dominates the first pointwise, so this
certifies every wrap count \(w_i\) for any low parts. The floor-sum
algorithm checks both sums without a scan. Abort on a difference.
The probability of a difference is at most \(L(L+1)/(2Q)\) per walk
by uniformity of A. For \(2^{28}\) total positions and \(L\le65536\)
this costs less than \(2^{-52}\) over the entire campaign.

Let W be the product of odd primes through the implemented cutoff Y.
All are coprime to m. For each such p put \(t_p=-n_0/m\bmod p\).
Rather than evaluating two gigantic inputs at each p, draw two
independent uniform residues \(c_p,e_p\bmod p\) for
\[
 c_p=(a-t_p)/M,\qquad e_p=b/M\pmod p.
\]
The [modular interval reporter](grid_rough_line.md#one-short-calculation-per-trial-prime)
marks exactly those indices with
\[
 (A-Qc_p+i(B-Qe_p))\bmod(Qp)<Q .
\]
This step needs only the two small words, p and the random residues.
Reconstruct a surviving label only if needed. Combine the columns
by CRT into \(c,e\bmod W\). Solve
\[
 x=(-n_0/m+Mc-AH)\bmod W,\qquad
 y=(Me-BH-1)/2\bmod W
\]
using modular division. Take \(a=AH+x+Wu,\ b=BH+1+2(y+Wv)\).
The low parts are uniform on complete periods since multiplication
by M or two permutes residues modulo W. One large multiplication by W
of \(u+2iv\) gives the selected address together with
\(H((A+iB)\bmod Q)+x+i(1+2y)\).

For \(w=\operatorname{bits}(W)+96,\ R=\lfloor2^w/W\rfloor\), the replay
takes uniform u below \(R2^{D-96-w}\) and v below \(R2^{D-97-w}\).
Their low parts cover a fraction \(RW/2^w>1-2^{-96}\) of each original
range. This changes the joint law by less than \(2^{-95}\) per walk.
With \(Y\le150000000\), \(W<2^{216442000}\), and \(D\ge221243944\),
these ranges are valid. The procedure does not extend this CRT
construction to the millions-of-bits cutoffs in the probability table.

## What an arbitrary ranking can extract

In the independent deferred sampler, disclose every column through Y,
the high words, q and even each entire slope b. Keep the u quotients
hidden. A selector can compute any scores from these observations and
receive binary success or failure on nominations. Fix any position on
the all-failure path. All wraps are certified, so varying its hidden u
gives J consecutive terms with spacing \(mW\) and
\[
 \log_2 J>221243944-97-\operatorname{bits}(W).
\]
A nonreduced class has no primes here. On a reduced class, the interval
Brun–Titchmarsh bound with interval length \(JmW\) gives prime fraction
at most
\[
 \frac{2mW}{\varphi(mW)\log J}
 \le\frac{2C_Y(1+2^{-492})}{\log J},\qquad
 C_Y=\prod_{p\le Y}\frac{p}{p-1}.
\]
Every first success is on the all-failure list. A union bound on
that list allows dependence and repeated choices. This uses the
[explicit wheel bounds](grid_order_new_theta36_screenyield.md#main-prime-probability).

| Y | Lower bound on remaining bits | 14 choices below | 731 choices below |
|---:|---:|---:|---:|
| 65,536 | 221,149,821 | 0.000361% | 0.018844% |
| 150,000,000 | 4,801,847 | 0.028208% | 1.47285% |

Showing the selector actual full labels, additional residues from u
or detailed test transcripts changes this information model.

## A finite filter budget

Condition on a good q. Let p and f be the unconditional fractions of
raw positions that pass the filter and are prime or composite
respectively. Write \(s=p+f\). The filter is fixed independently of
the draws. For a power-of-two walk length \(L\), use \(K=2^{28}/L\)
walks. In order, offer only the first passing label of each nonempty
walk to the [order proof](grid_radial_order_tree.md#certificate).
Stop on success or after 14 offers. The table uses exact filter
outcomes, with the cost of supplying them still outstanding.

Condition on one position's address k. The stride is still uniformly
odd. For each \(j<\log_2 L\) there are \(L/2^{j+1}\) other positions
whose index differences have 2-adic valuation j. Their address
differences are individually uniform among the \(M/2^{j+1}\) values
of that valuation. Summing over j gives at most \(Ls\) expected other
survivors. Reversing the walk preserves its law, so just half the
expected ordered pairs of a passing prime and a different survivor
have that survivor earlier. Subtracting these pairs from the prime
count gives the following one-walk bounds
\[
 g=\Pr(\text{first passing label prime})\ge Lp(1-Ls/2),
 \qquad h=\Pr(\text{first passing label composite})\le Lf .
\]
For length one use \(g=p\). For independent walks substitute the lower
bound for g and upper for h. This can only hurt because a bad offer is
worse than an empty walk and a good offer is best. Put \(z=g+h\) and
\(r=h/z\). The success probability at these values is
\[
 1-r^{14}-\sum_{j=0}^{13}\binom Kj z^j(1-z)^{K-j}(r^j-r^{14}).
\]
Indeed the offer count has the binomial law and up to 14 offers are
taken. The table gives sufficient budgets at \(L=65536,\ K=4096\).
A recall specifies the retained proportion of all prime labels.

| Recall at least | Composite mass f at most | Success above |
|---:|---:|---:|
| 100% | \(1.70\cdot10^{-7}\) | 50.02508% |
| 90% | \(1.53\cdot10^{-7}\) | 50.04500% |
| 50% | \(8.50\cdot10^{-8}\) | 50.07101% |

For higher recall than a row requires, use only the stated lower
recall in both occurrences of p in \(p(1-L(p+f)/2)\), which increases
with p throughout this range. Even unlimited independent draws to
obtain 14 offers require \(f\le p/(2^{1/14}-1)\) for 50% discovery,
so the full-recall allowance is below \(1.711282\cdot10^{-7}\).
A year across the full raw budget allows **0.1175 seconds per position**
including all overhead. Fourteen is a comparison budget from the
[Mersenne projection](grid_census.md#one-year-of-direct-tests). This
different family requires separate proof timings.

### Reducing randomness

The same bounds with a deduction of \(2^{-40}\) work for 192-wise
independent full walks. For example use degree-191 interpolation over
a binary extension field with at least K elements for each independent
word of the two seeds, as in the [ten-wise construction](grid_rough_concentration.md#using-fewer-random-bits).
Compare to independent copies of the true walk law before substituting
the bounds on g and h. For a first good at i and j earlier bad offers,
fix those \(1+j\) walks. For the other earlier walks use Bonferroni
through orders 177 and 178 for the event that none emits. With
\(0\le j\le13\) these joint terms use at most 192 walks. Summing the gap
over first positions and placements gives
\[
 \sum_{j=0}^{13}\binom{178+j}{j}\binom K{179+j}
 g h^j(g+h)^{178}
 \le\sum_{j=0}^{13}\frac{49^{179+j}}{(179+j)j!\,178!}
 <5.969\cdot10^{-13},
\]
since \(K(g+h)\le2^{28}s<49\). The probability charge for q, duplicates
and a missed witness at the first true prime is below \(2^{-60}\).
The replay subtracts both allowances. The independent deferred
construction at shallow depths has separate abort and rounding charges.

## The ideal depth for 14 checks

Use the [rough count](grid_rough_class.md#moving-the-count-to-the-fixed-class)
with \(m=2\) in that note, \(a=c=1,\ \delta=1\), and no residue
restriction on odd primes. At each cutoff tested below the endpoint
arguments \(v=N/b-1,(N+1)/b-1\) lie between 35 and 36. The simplex
estimate needs an adjustment. The coordinate mass is below four
because \(\log v<\log36\), and at most 35 factors enter the harmonic
sum. The replacement error per ordered simplex is bounded by
\(36\cdot4^{35}2^{-390}<2^{-300}\), with repeated factors costing
at most \(\binom j2 4^{j-2}/2^b\). The remaining bilinear and endpoint
bounds hold at these cutoffs, and \(H_1(v)\le v<36\). Thus the ratio
of survivors to primes lies between
\(H_1(N/b-1)-2^{-44}\) and \(H_1((N+1)/b-1)+2^{-44}\).

The replay evaluates the half-step series and checks it against
\(e^{-\gamma}(v+1)\). To see the accuracy of this second expression
put \(D(v)=H_1(v)/(v+1)\). Then
\(D'(v)=(D(v-1)-D(v))/(v+1)\). The supremum of \(|D'|\) on
\((j,j+1)\) is at most \(1/(j+1)!\) by induction, bounding the
difference by the maximum derivative on the two adjacent intervals.
The limit of D is \(e^{-\gamma}\) since the simplex expansion gives
\[
 z\int_0^\infty e^{-zv}H_1(v)\,dv
 =\exp\left(\int_z^\infty e^{-u}\frac{du}{u}\right)
 \sim e^{-\gamma}/z
\]
as z decreases to zero. The derivative tail therefore bounds the
error on this interval by \(74/36!<2^{-131}\).

The 14-draw probability at \(b=9009472\) is below 0.499999983
and at \(b=9009473\) above 0.500000021. Every eliminated label is
composite through these cutoffs, so this brackets the first crossing.
For the finite campaign take the [raw prime bounds](grid_rough_concentration.md#splitting-the-budget)
and multiply by the upper ratio minus one to bound f.

| Walk length | Walks | Sufficient b for screen through \(2^b\) | Success above |
|---:|---:|---:|---:|
| 1 | 268,435,456 | 9,009,473 | 50.0000020% |
| 256 | 1,048,576 | 9,010,000 | 50.00130% |
| 4,096 | 65,536 | 9,013,000 | 50.00145% |
| 65,536 | 4,096 | 9,064,000 | 50.01580% |

These counts price the draw and the number of final checks. The
explicit prime-by-prime sieve still requires more than
\(2^{9009400}\) trial primes even at the first depth, by the fixed
prime-count estimate. The useful target for a different filter is
the false-positive allowance above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_budget.py
~~~
