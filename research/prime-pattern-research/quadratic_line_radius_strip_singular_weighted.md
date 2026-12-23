# Prime-weighted pairs for complete quadratic rows

## Protocol · 2026-12-19

Check the [signed theta stopping rules](quadratic_line_radius_strip_singular_twist.md)
again with the first-prime sieve from the
[Riesel windows](quadratic_line_radius_strip_singular_riesel_window.md).
Use the existing ternary widths 262,144, 510,000
and 382,500 with 39, 19 and 26 first probes as
suggested independently. Compare each preceding
cap. Add complete quadratic Riesel rows in which
the ordinary mask is a single Euler power. Before
the arithmetic replay the analytic approximations
suggest 33 ordinary probes at 485,000 labels,
17 wide at 1,000,000, and 16 wide at 1,048,500
using a continuation-dependent quadratic. Charge
zero first moments on triples for the latter.
Use \(Y=2^{16}\). Include both proof paths,
and make no assumption that the cost of obtaining
a word is proportional to the returned bits.

Check the signed tag order at degrees 19 and 20.
On reduced Riesel rows use \(a=6,7\), then fresh
\(a=8,9\), \(B=3D,\ n=4,\ X=16B\), the full
CRT class with wheel through five, and every
center in the stated interval. Check label support,
both proof ladders and marks by divisor parity.
Compare direct tagged sums with Euler coefficient
extraction at powers 0, 1, 3, 5. Exhaust through
three marks on the first eight tags at both degrees.
One low-priority thread and no target labels.

## Results with all charges

These are finite lower bounds assuming Dirichlet GRH
and exact, affordable coefficients. Each schedule
stops on its first nonzero reply. Extra queries apply
only there. At the original ternary width, 39 ordinary
answers and one twist replace 50 ordinary answers
and one twist in this calculation. The
[single arithmetic word](quadratic_line_radius_strip_singular_one_word.md)
uses a variable stride. The quadratic schedules keep
a fixed dilation.

| Family | Positions | First probes + recovery | One fewer | Floor | Seconds per probe |
| --- | ---: | --- | ---: | ---: | ---: |
| Ternary | 262,144 | 39 binary + 1 wide | .498500838375 | .507526810821 | 405,888–431,243 |
| Ternary | 510,000 | 19 wide + 2 wide | .484472513683 | .503103632332 | 773,111–821,405 |
| Ternary | 382,500 | 26 two-bit + 3 wide | .496905466433 | .510541824135 | 559,825–594,797 |
| Riesel | 485,000 | 33 binary + 1 wide | .489519362422 | .500133857742 | 456,700–518,579 |
| Riesel | 1,000,000 | 17 wide + 2 wide | .492739759356 | .513807833527 | 817,120–927,851 |
| Riesel | 1,048,500 | 16 wide + 2 wide | .480616933215 | .502569588006 | 862,523–979,406 |

Prices assume equal costs for all probes on a line.
Include all transforms, masks and field work within
that total. Charge 1 ms per position at each planned
probe, 75 days for setup, CRT, draws, decoding, gap
checks, retries and validation, and 6.6899224 ms per
T4 modular square. The [ternary proof and replay](quadratic_line_radius_strip_singular_twist.md)
take 90.23–101.97 days with product cost one or two
squares and fused linear steps. The Riesel paths
take 85.74–110.09 days for fused or 1 ms linear steps.
No production price is known for the first coefficient.

## The fixed dyadic dilation

Keep the [ternary CRT rules and masks](quadratic_line_radius_strip_singular_twist.md)
for the first three plans, including their eight or
nine witnesses. For the Riesel plans set
\[
 X=2^{332192808},\quad D=2^{110730944},\quad
 Y=2^{16},\quad m=3D\prod_{5\le p\le Y,\ p\ {\rm prime}}p,
 \qquad B=3\cdot 2^k .
\]
Take \(k=332192785\) at 485,000 positions and
\(k=332192784\) at both larger widths. Choose the
center \(A\) uniformly from a single class modulo
\(m\) in \(B(2n-1)^2+(X/2,X)\), with replacement.
Use \(A=-1\bmod D,\ A=1\bmod3\). For each remaining
wheel prime prescribe \(A/B\) to be its least positive
nonsquare. Every \(N_i=A-B(2i+1)^2\) is then a unit
through \(Y\), congruent to seven modulo 24. There
are exactly \(n\) positive positions since \(8nB>X\).
All have at least 100 million digits and satisfy
\(2^{332192807}<N_i<2^{332192829}<D^3/4\).
The [trace and gap test](quadratic_line_radius_strip_singular_riesel_window.md)
therefore applies. The 6,540 wheel primes from five
give a product of log size below 96,960 bits by
dyadic bins. The number of distinct last labels
is between \(2^{221360000}\) and \(2^{222000000}\).
Use 222,000,128 random bits and charge rejection
of a final incomplete multiple at most \(2^{-128}\)
per draw for all six schedules.

Give the positive odd position the unique sign
making it \(4j+1\). Put \(d=(A-B-7)/24\).
At powers \(u=0,1,3,5\) query
\[
 W_u=[t^d] E(t)^7\sum_{j\in\mathbb Z}
                    \alpha^{uj}t^{2^k j(2j+1)} .
\]
This follows by subtracting \(B((4j+1)^2-1)/24\)
from \(d\). In particular the ordinary query is
\([t^d]E(t)^{7+3\cdot2^k}\) by Jacobi and Frobenius.
At the smallest width use \(W_0\) first and
\(W_1\) for singleton recovery. At either larger
width use \(W_1\) first and \(W_3,W_5\) for the
[three-mark decoder](quadratic_line_radius_strip_singular_twist.md).
Take the generator \(z\) modulo
\(z^{19}+z^5+z^2+z+1\) at 485,000 and
\(z^{20}+z^3+1\) at both wider settings. The full
orders 524,287 and 1,048,575 exceed the respective
widths. Consecutive signed exponents give distinct
nonzero tags. The [replay](quadratic_line_radius_strip_singular_weighted.py)
checks the full power without reducing its exponent
and each prime-factor quotient. Exhausting all nonzero
words by powers proves the field property.

## First-prime upper bound

Put \(V=\varphi(m)/m,\ x=1/(VU\log2)\),
\(\epsilon=2^{-120}\). Use the [same finite product](quadratic_line_radius_strip_square_budget.md)
bounds throughout each schedule. In the table
\(2^{\mathcal H}\) lower-bounds the number of
admissible centers, \(L,U\) are the binary endpoints
and \(2^\ell\) is the level.

| Positions | \(\log_2 Y\) | \(L,U\) | \(\mathcal H\) | \(\ell\) | Pair multiplier upper |
| --- | ---: | --- | ---: | ---: | ---: |
| 262,144 | 19 | 332192809, 332192831 | 220686900 | 27295000 | 12.170466 |
| 510,000 and 382,500 | 20 | 332192809, 332192831 | 219801000 | 26850000 | 12.372174 |
| Riesel | 16 | 332192807, 332192829 | 221360000 | 27631500 | 12.022619 |

The [first-prime argument](quadratic_line_radius_strip_singular_riesel_window.md)
gives a marginal at least \((1-\epsilon)x\)
and a pair cap \(c_2=\rho x^2+\epsilon\).
In the ternary rows both factors of the gap
\(4B(j-i)(j+i+1)\) are at most \(Y\) apart from
the smooth multiplier. In the Riesel rows both
are below \(Y^2\), so at most two primes above
the wheel divide their product. Write \(R=1\)
in the former case, \(R=(1+1/Y)^2\) in the latter.
The harmonic sum by radical gives the Selberg
denominator at least \(V\ell\log2/R\), as each
omitted prime costs at most \(1+1/Y\).
Hence \(\rho=R U^2/(L\ell)\). The inequality
\(2\ell+\lceil U/2\rceil+30+120<\mathcal H\)
absorbs the combined GRH errors. The upper bound
on the index sum for the first ternary line is
\(2n-2\), so \(2n=Y\) is allowed.

For \(b=\log_2 Y\), use the same small-cofactor
GRH count and large-square tail as on the dyadic
windows. With \(x_{\rm hi}\) the upper bound for
\(x\), the per-row debit including sampling is
\[
 e=n\left[\frac{x_{\rm hi} U}{L-120}
          \left(\frac4{bY}+\frac1{Y^2-1}\right)
           +2^{-60}+2\epsilon\right]+2^{-128}.
\]
In the first five plans use the [existing pointwise stopping bounds](quadratic_line_radius_strip_singular_twist.md)
with the improved \(c_2\). That gives the increment
\((1-v)g\) over a suffix floor \(v\), where
\(g=\min_x[n(1-\epsilon)x-Pc_2]\).
Use \(P=n(n-1)\) for ordinary parity,
\(\binom n2\) for wide tags and
\(\binom n2+3\binom{n/3}2\) for the three colors.
Minimize over the two endpoints of the same \(x\)
by concavity. The independent check of these three
ternary caps used the larger Brun–Titchmarsh debit
and got the same first passing probe counts.

### Adapting the three-mark bound

For the last plan let \(s=v/(1-v)\), \(0\le v\le1/2\)
and let \(K\) count primes. Use
\[
   Q(K)=\frac{6+s}8K-\frac{2+s}8K(K-1).
\]
This is one at two, at most one at one and three,
equals \(-s\) at four and decreases thereafter.
Thus \(v+(1-v)Q(K)\) pays for losing the entire
suffix at an oversized stop. A nonzero first word
is certain through two positive marks. For three
distinct tags a zero sum is possible. There are
at most \(\binom n2/3\) such triples because each
pair fixes the third. The [ordinary three-form sieve](quadratic_line_radius_strip_singular_budget.md)
at \(\ell_0=110670000\) bounds this loss per row by
\[
 z=\frac{\binom n2}3
    \left[6(x_{\rm hi}U R^3/\ell_0)^3+\epsilon\right]
       <1.904\cdot10^{-8}.
\]
There are three gaps and the sieve remainder fits
since \(2\ell_0+4\cdot27+120<\mathcal H\).
Use the same endpoint minimization on \(\mathbb E Q\)
and subtract \(z\) after the increment. Round all
continuation floors down to multiples of \(10^{-16}\).
Finally subtract the sum of all row debits. The
[five-mark calculation](quadratic_line_radius_strip_singular_quintet.md)
uses a related continuation argument with more moments.

## Arithmetic checks

All 93 subsets through three of eight tags decoded
at each degree. At the toy wheel take \(A/B=2\bmod5\).
The two initial heights gave three rows with five
primes and six marks in 12 positions. Fresh heights
gave two rows with four primes and five marks in
eight positions. Every ordinary and twisted answer,
label, support boundary and deterministic proof
agreed. The same labels were used at both degrees.
The ordinary Euler power agreed independently in
all cases. These are arithmetic controls only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_weighted.py
~~~

An initial geometry assertion used \(2n<Y\) instead
of the exact \(2n-2<Y\). The check then passed.
The two M4 runs used .24 CPU and .29 summed wall
seconds, with maximum RSS 26,542,080 bytes. No GPU,
cloud or training.

