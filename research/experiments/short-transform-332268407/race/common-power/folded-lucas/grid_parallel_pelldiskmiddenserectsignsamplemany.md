# One repeated powering map across rows, columns and both signs

A set of **35 fixed binary selectors** lets one powering map process
all the [paired labels](grid_parallel_pelldiskmiddenserectsignsample.md)
in a batch. The same selectors work for every repetition, and the two
signs diverge only at the final combination. A quotient of two gcds
gives the exact product of the prime entries certified by the chosen
base. Across ten reduced panels, two bases together certified all
12 prime entries. The batched computation took about eleven times
as long as individual powers in these controls.

On a direct overlay of every survivor, storing the 35 selectors as
independent integer fractions costs over **2,707 decimal TB** even
counting only the larger component of each fraction. The last section
examines a single-selector alternative. [Replay](grid_parallel_pelldiskmiddenserectsignsamplemany.py)

## A shared long calculation

For each label i use the paired-grid construction
\[
 B_i=3s_iq_i,\quad Y_i=B_i^D,\quad U_i=\epsilon_iY_i,\quad
 N_i=U_i^2+U_i+1,\quad D=3^{14}.
\]
Let \(P_i\) be the product of the distinct primes selected in the
[proof](grid_parallel_pelldiskmiddenserectsignsample.md#at-most-one-extra-column-prime).
It divides \(B_i\), includes three and the two row primes, and may
include one extra column prime.

First discard any label sharing a divisor greater than one with
another label in the batch. This is safe since each \(N_i\) exceeds
\(2\max_j Y_j+1\) by the digit bounds. A prime entry dividing another
would divide
\[
             (U_i-U_j)(U_i+U_j+1)=N_i-N_j.
\]
Both factors have smaller absolute value than the prime. The first is
nonzero by distinctness and the second is odd. The replay checks this
size condition for each reduced panel as well.

Let H be the product of the remaining pairwise coprime labels, and
use the Chinese remainder theorem to specify a single residue by its
components modulo these labels. For \(j=35,\ldots,1\) let \(m_j\)
have component equal to bit j of \(B_i\), numbering from zero. Let
\(m_-\) indicate negative signs. Define \(T(x)\) by the following
operations modulo H.
\[
 \begin{aligned}
 y&=1+m_{35}(x-1),\\
 y&\gets y^2(1+m_j(x-1))\qquad(j=34,\ldots,1),\\
 T(x)&=y^2x .
 \end{aligned}
\]
Every \(B_i\) is odd. Thus component i is \(x^{B_i}\).

For a unit a modulo H take \(g=2a^3\). Initialize a residue with
components \(g^{B_i/P_i}\). Apply T exactly \(D-1\) times to obtain W,
then D further times to obtain V. Form
\[
              Z=V\big(W+m_-(W^{-1}-W)\big)\pmod H .
\]
In component i these operations give
\[
 W_i=g^{Y_i/P_i},\qquad V_i=g^{Y_i^2/P_i},\qquad
 Z_i=g^{(N_i-1)/P_i}\pmod{N_i}.
\]
No individual large exponent needs to be expanded. There are
**334,807,795 squarings** in the repeated map, plus selector
multiplications and setup. A separate binary power per initial
survivor would need over \(1.1848\cdot10^{15}\) squarings in total.
The batch operates on a much wider modulus per squaring. The ratio
of the counts exceeds 3.53 million, with no corresponding speedup
demonstrated.

## Reading the certified product

For the short finishing powers combine the following components,
with the product over primes.
\[
 A_i=Z_i^{P_i/3}-U_i,\qquad
 C_i=\prod_{\ell\mid P_i,\ \ell\ne3}(Z_i^{P_i/\ell}-1).
\]
Write A and C for the combined residues. Return
\[
                  G=\frac{\gcd(H,A)}{\gcd(H,A,C)}.
\]

Suppose a prime p contributes to the numerator, with
\(p^r\parallel\gcd(H,A)\), and belongs to \(N_i\). Then
\(Z_i^{P_i}=1\bmod p^r\). If a factor of \(C_i\) vanishes modulo p,
it vanishes modulo \(p^r\). Its underlying power has order dividing
\(\ell\), which is coprime to p, whereas the kernel of reduction has
p-power order. Such a contribution cancels entirely.

Otherwise the order of g modulo p contains the full parts of
\(N_i-1\) at all selected primes. This follows at three because
\(U_i\) has order three, and at each other selected prime from
\(Z_i^{P_i/\ell}\ne1\bmod p\). The paired-grid
[single-divisor proof](grid_parallel_pelldiskmiddenserectsignsample.md#at-most-one-extra-column-prime)
forces \(p=N_i\). Therefore every surviving contribution is a whole
prime label. At prime entries, a cube twist preserves the forced cubic
symbol of two. A prime missed on other selected orders can be
certified with another seed.

For a seed \(a\) drawn uniformly from the units modulo H, the chance
of capturing any fixed prime entry is at least
\((1-1/5)(1-1/193)^2\). In a cyclic group, multiplication of the
random exponent by three preserves uniformity modulo the distinct
selected primes other than three, simultaneously. For 45 independent
draws, a union bound over 3,566,711 entries gives probability below
\(2^{-80}\) of missing any prime present, with no assumption about
prime density. This bound presumes exact uniform sampling. The two
deterministic seeds used in the tests have no such guarantee.

## Can the selectors be compressed?

For the [saved mask](grid_parallel_pelldiskmiddenserectsignsample.bits)
there are \(n=3566711\) labels at \(m=2834528\) distinct B values.
Each label exceeds \(2^L\) for \(L=332192809\), so a full product
would occupy over 148 decimal TB. The following bounds concern a
direct representation retaining all n labels. After removing overlaps
the formulas apply with the retained sizes and counts.

**Binary selectors.** Suppose reduced rational numbers, with
denominators invertible at every label, encode each B as a word of
binary residues. Existence of such a representation forces coprime
moduli. Indeed a common prime would force identical bits and hence
identical B values. Opposite signs at the same B are coprime.
For a nonconstant bit \(a/b\) with u ones, the product of the zero
labels divides a, and that of the one labels divides \(a-b\). Both
integers are nonzero. Consequently
\[
       \log_2\max(|a|,|b|)\ \ge\ L\max(u,n-u)-1 .
\]
At least 22 nonconstant bits are needed to distinguish the m values.
This gives more than **1,629 TB** total in the larger components alone
if stored separately. Summing the bound for the actual 35 counts of
ones gives **2,707 TB**. These are storage bounds for explicitly
materialized fractions. They permit regenerating or sharing information
among selectors.

**One rational selector.** A single rational \(a/b\) with residues
\(B_i\) also forces pairwise coprimality, since distinct B values differ
by less than \(2^{36}\) and every prime divisor exceeds \(2^{44}\).
The full product divides
\(a^{4D}+a^{2D}b^{2D}+b^{4D}\), a positive integer. This already
requires at least 61,929,930 bits in the larger component.

There is a further obstruction to using this selector for a formal
power substitution. Suppose integer polynomials \(R(t,x),S(t,x)\)
satisfy
\[
 R(B_i,x)=x^{B_i} S(B_i,x)\pmod {N_i}
\]
as polynomials in x at every entry, with a nonvanishing denominator.
If all integer coefficients have magnitude at most \(2^{281171319}\),
the degree in t must reach **1,417,264** in at least one polynomial.

Indeed for a common degree bound \(d<1417264\), each difference
coefficient has magnitude bounded by
\(2(d+1)2^{36d+281171319}<2^L\), so the congruence is an identity
over the integers. Choose any \(2d+2\) distinct B values. With
\(v_i=(1,B_i,\ldots,B_i^d)\) the matrix with rows
\((v_i,-x^{B_i}v_i)\) would have a nonzero kernel over
\(\mathbf Q(x)\). In the determinant the highest power of x comes
only from choosing the largest \(d+1\) values for the second block.
Its coefficient is a signed product of two nonzero Vandermonde
determinants. This contradiction proves the claim. The bound is on
formal degree. It allows special-purpose formulas for the particular
orbit and circuits generating a high degree by repeated squaring.

## Checks

The replay uses ten panels of four columns, two rows and both signs,
at reduced exponents 3 and 9. Some panels were selected to contain
several primes. Among the 160 entries, 65 shared divisors within their
panel and FLINT confirmed 12 primes. Four panels had multiple primes.
The seeds \(a=1,3\) each certified 11 of the 12. Their union covered
all 12. The replay compares every retained endpoint with direct GMP
powering and every product with independent per-entry checks.

In two runs the 20 batch evaluations took 0.128 and 0.194 CPU seconds,
including assembling the selectors. The individual powers and checks
took 0.012 and 0.017 seconds. The replay also checks the determinant
ranks at \(x=2\bmod1000000007\) for degrees 1 through 19 using actual
grid addresses.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsamplemany.py
~~~
