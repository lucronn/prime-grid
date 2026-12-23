# Nearby primes in an empty reciprocal row

A prime count smoothed around each candidate can pick up a real prime
outside the grid. In the **620 independent rows** of the two-word
search, with probability greater than \(1-4.2\cdot10^{-12}\), both
examples below occur. Each involves a row containing zero primes and
a prime p outside all 6,944,000 positions. The two rows may differ.
Here n is the largest candidate in the row.

| Congruences retained by p | Separation \(0<\log(p/n)<\) |
|---|---:|
| \(p\equiv n\bmod qA\) | \(2^{-98181381}\) |
| \(p\equiv n\bmod qAW\) | \(2^{-86068034}\) |

Requiring n to survive trial division through 100 million still gives
joint probability above **99.9246%**. These statements concern a fresh
random draw. The replay checks the probability bounds and actual primes
on smaller rows. [Two 23-bit results](grid_reciprocal_score.md) ·
[Replay](grid_reciprocal_neighbor.py)

## A consequence for smoothing

Consider approximating the first signed sum one row at a time. Its
rank weights are the centered residues of the ranks modulo 6,944,009.
They all have the same sign within each row except row 311, which we
omit. At a position \(n_d\), replace its normalized quadratic score by
\[
 \sum_{\substack{X\le p<H,\ p\ \mathrm{prime}\\
                   p\equiv n_d\bmod Q_d}}
       \frac{d^2(p-1)^2}{R^2}\,f_d(\log(p/n_d)).
\]
Take \(Q_d=qA\) or \(qAW/d\), with \(0\le f_d\le1,\ f_d(0)=1\).
For each d the first choice combines \(p\equiv1\bmod q\) and
\(dp\equiv R\bmod A\) since \((A,dq)=1\). The second choice also
keeps \(p\equiv A\bmod qW/d\).

On an empty row the actual first sum has magnitude below 0.085655 by
the composite error estimate for the whole grid. For the d = 1
neighbor in the table, \(p>n=R+A\) so \((p-1)^2/R^2\ge1\).
Its rank weight has magnitude at least one and all contributions in
the row have the same sign. An approximation within 0.4 on that row
therefore needs \(f_1(\log(p/n))<0.485655\).
[Score and error bound](grid_reciprocal_score.md#two-signed-sums-on-new-rows)

If \(f_1(y)=\int_{-L}^L e^{iuy}\,d\mu(u)\) for a finite measure,
then \(\|f_1'\|_\infty\le L\|f_1\|_\infty\). To see this, expand the
triangle wave on \([-1,1]\) as
\[
 x=\frac{8}{\pi^2}\sum_{r\ge0}
   \frac{(-1)^r}{(2r+1)^2}\sin((2r+1)\pi x/2).
\]
The coefficients follow by integration, extending the wave by
reflection at 1 and period 4. Insert \(x=u/L\) in the derivative
integral. Each sine gives a difference of two translates of \(f_1\)
divided by \(2i\), and the absolute coefficients sum to one.

The mean value theorem now requires a log-frequency cutoff
**above \(2^{98181380}\)** for the first filter or
**above \(2^{86068033}\)** for the second. These are resolution
requirements for nonnegative smoothing with a row error guarantee.
They give no operation count for using a sparse set of high
frequencies. Cancellation across signed rows and other methods of
producing the two sums remain open.

## Constructing the neighbors

Use \(N=332192810,\ X=2^N,\ H=2^{N+44},\ B=2^{23},\ t=11200\),
\(P_B=\prod_{p\le B}p,\ W=P_B\operatorname{lcm}(1,\ldots,t)\).
The certified step has \(q<2^{110948864}\), \(W<2^{12113524}\) and
\(K=\lceil BX/(qW)\rceil>2^{209130445}\). Use the density calculation
with one q and independent \((c,k)\) given q. Each c is uniform on
\(0\le c<W\) with \(\gcd(1+qc,W)=1\), independently of k uniform in
\([K,2K)\). Set \(R=qWk,\ A=1+qc,\ n_d=A+R/d,\ n=n_1\).
Fix a good q from that calculation. Let a and \(a_+\) bound the
probability of a prime at one position from below and above, and
b bound an ordered pair from above.
[Distribution and bounds](grid_reciprocal_density.md)

For the first filter, take the first B positive j through \(2^{200}\)
satisfying \(\gcd(1+qj,W)=1\). Each prime through B forbids exactly
one residue. Bonferroni through order 11 gives the following lower
bound on the fraction of j available, with \(C=P_B/\varphi(P_B)\).
\[
 \frac1C-\frac{(\log C)^{12}}{12!}
        -2^{-200}\sum_{r=1}^{11}\binom{564163}{r}>0.03107.
\]
Indeed each intersection count has error at most one relative to
the number of trials divided by its modulus. In the complete-period
model the odd partial sum falls short of the product by at most the
order-12 term, bounded using \(\sum_{p\le B}1/p\le\log C\).

Set \(m_j=n+qAj\). Define \(c'\) and v by
\(c+Aj=c'+Wv,\ 0\le c'<W\). Then
\[
 1+qc'\equiv(1+qj)(1+qc)\pmod W,\qquad
 m_j=1+qc'+qW(k+v).
\]
The map \(c\mapsto c'\) permutes the admissible shifts and \(0\le
v\le qj\). Thus the total variation of \((c',k+v)\) from a fresh row
is at most \(qj/K<2^{-98181381}\), by conditioning on c and counting
the displaced endpoints. Also
\[
  0<\log(m_j/n)<qAj/n<qj/K.
\]
For the second filter take \(m_j=n+qAWj,\ 1\le j\le B\).
This keeps c fixed and replaces k by \(k+Aj\). Both the total
variation and log distance are at most \(AB/K<2^{-86068034}\).
Each construction stays below H. For general d, this latter shift
adds \(qAWj/d\) to the candidate, preserving both required classes.

## From a list of neighbors to an actual prime

For the chosen filter let E denote its table exponent and Z count
prime neighbors in one row. Its conditional mean is at least
\(\mu=B(a-2^{-E})\). The same Selberg pair argument applies because
each label has slope qW in k. Primes dividing qW forbid no residues.
For \(p>B,\ p\nmid q\) the two forbidden residues coincide precisely
when \(p\mid A(j-j')\). In the second construction \(|j-j'|<B\).
In the first, \(|j-j'|<2^{200}\) allows at most
eight distinct prime divisors above B. Their extra cost in the
harmonic sum is at most \(\exp(8/B)\), since
\(\log(p/(p-1))\le1/B\). The average over prime divisors of A is
already in b. Thus
\[
 \mathbb E[Z(Z-1)]\le V=B(B-1)b
 \begin{cases}
 e^{8/B}&\text{first filter},\\
 1&\text{second filter}.
 \end{cases}
\]
[Selberg bound and shift average](grid_reciprocal_density.md#two-positions-in-the-same-row)

Cauchy–Schwarz gives \(\Pr(Z>0)\ge\mu^2/(\mu+V)\), increasing
in the mean. The chance the row itself contains any prime is at most
\(t a_+\). Subtracting that cost gives probability above 0.04589378
of an empty row with a prime neighbor, for either filter. The miss
probability over 619 independent eligible rows is below
\(2.347\cdot10^{-13}\) per filter.

All the neighbors exceed their own row's maximum. Conditional on q,
a fixed neighbor coincides with one specified label in another row
with probability at most \(q/X\), by the bound on the number of
representations of each integer. Over both filters the union cost
is at most \(2\cdot619 B\cdot6944000\,q/X<2^{-200000000}\).
Add this and the bad-step risk \(2^{-38}\) once to the sum of the
two miss bounds. [Point mass bound](grid_reciprocal_density.md#why-the-shift-supplies-a-prime-count)

## Requiring n to pass the larger screen

Take \(x=10^8\). For this bound Z counts the same neighboring primes
only if n passes every trial prime through x, and is zero otherwise.
For fixed c and \(B<p\le x\), the condition \(p\mid n\) restricts k
to one class with L representatives, \(|L-K/p|\le1\). A specified
neighbor then runs through L terms of a progression of step \(pqW\).
A nonreduced progression cannot hit a prime here because every
candidate exceeds \(pqW\). In the reduced case apply Brun–Titchmarsh
on the interval of length \(LpqW\) starting one below the first term.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

Since \(L>2^{209130445-28}\) and \(pL/K<1+2^{-500}\), the cost to
the prime probability for one neighbor after summing over p is at most
\[
 \eta=\frac{2C(1+2^{-492})(1+2^{-500})}
               {(209130445-28)\log2}
 \left(\log\frac{M(x)}C+\frac1B\right)<5.684\cdot10^{-8},
 \qquad M(x)=\prod_{p\le x}\frac{p}{p-1}.
\]
Here \(\sum_{B<p\le x}1/(p-1)\le\log(M(x)/C)+1/B\) by splitting
\(1/(p-1)=1/p+1/(p(p-1))\). The replay uses the explicit upper
bound on \(M(x)\). [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Reduce \(\mu\) by \(B\eta\) and keep V as an upper bound. The same
argument gives an empty row with a screened target and an actual
neighbor with probability above 0.01265637 per row. The combined
failure bound for the two filters falls below 0.000754.

## Small check

Use \(B=5,\ t=4,\ q=10007\cdot10009,\ W=360,\ X=2^{74}\).
All 96 shifts and 16 equally spaced multipliers per shift gave
1,536 rows, including 1,148 empty rows. The first filter found
530 prime neighbors and the second found 514. Of the empty rows,
340 and 332 respectively had a prime neighbor. Each positive FLINT
result also passed a separate order certificate. The control verified
the entire shift permutation for each chosen j.

For actual prime neighbors beside empty rows the control also measured
\((\sin(Ly/2)/(Ly/2))^2\), \(y=\log(m/n)\), with
\(L=K/(q\max j)\) using the effective j in \(m=n+qAj\).
The smallest response was 0.9306359.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_neighbor.py
~~~
