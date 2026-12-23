# Joint Proth tests across the fourfold layers

A single linear seed tests two adjacent numbers at one exponent.
A degree-31 construction covers all 32 numbers with the same label.
Both need arithmetic modulo the product. In a 4,100-bit comparison
the two individual powers took 19.27 ms, the joint power 27.89 ms.

A separate attempt to share the late states across different labels
identified **8,994 more composite positions** relative to the
[fourfold divisor scan](grid_divisor_runs.md). There were 255,788,750
positions left in the 31 higher layers after applying these witnesses
to that scan. Other screens can overlap. The [replay](grid_run_late.py)
regenerates every witness with **new_hits(y)**, yielding the layer,
prior survivor count and pairs of zero-based label and prime divisor.

Use \(A=6j+5,\ 0\le j<2^{23},\ N=50331647,\ H=L^2\) from the
[original interval](proth_binary_interval.md), \(m=186964201\),
\(Y=2^mH,\ n_t=1+4^tY/A,\ 0\le t<32\). Each prime divisor exceeds
\(N\). Each primality decision is exactly the Proth condition
\(3^{(n_t-1)/2}=-1\bmod n_t\).

## One seed for adjacent layers

Set \(n=n_t,\ n'=4n-3=n_{t+1}\), and \(b=3+104n\). Then
\[
 b=3\bmod n,\qquad b=3+26\cdot3=81\bmod n'.
\]
Consequently \(b^{(n-1)/2}\bmod nn'\) gives both individual Proth
residues. Multiplication by the seed on a mixed-radix pair satisfies
\(b(u+nv)=3u+n(104u+81v)\bmod nn'\) by \(4n^2=3n\bmod nn'\).

The timings below use FLINT modular powers with \(n=1+5\cdot2^M\),
\(M=257,1025,4097\). The third method takes \(3^{(n-1)/2}\bmod nn'\)
and fourth-powers its projection to \(n'\). All results agreed,
including the full residues at composites. Times include extracting
the two answers. They exclude setting up the seed and moduli.

| Bits in \(n\) | Two powers, ms | Joint seed, ms | Joint base 3, ms |
|---:|---:|---:|---:|
| 260 | 0.018 | 0.018 | 0.018 |
| 1,028 | 0.359 | 0.580 | 0.582 |
| 4,100 | 19.2705 | 27.8895 | 27.81 |

The replay rotates the three methods over 15, 9 and 6 trials and uses
medians. It uses the library's own multiplication for the linear seed.

## All 32 tests of a fixed label

Put \(W=Y/A,\ V=\prod_t n_t,\ D_r=\prod_{d=1}^r(4^d-1)\).
The 992-bit denominator \(D_{31}\) is invertible modulo every actual
label. The only primes above \(N\) in its factorization are 715,827,883
and 2,147,483,647. The residues of \(-Y\) at these two primes were
453,801,893 and 125,251,581. Repeated multiplication by four modulo
each prime never gives an allowed offset in 32 layers.
Since \(\gcd(n_t,n_s)\mid4^{|t-s|}-1\) for \(t\ne s\), the moduli
of this fixed label are pairwise coprime.

The Lagrange selector
\[
 E_t(W)=
 \frac{(-1)^{31-t}4^{t(t+1)/2}}{D_tD_{31-t}}
 \prod_{s\ne t}(1+4^s W)
\]
is one modulo \(n_t\) and zero modulo the rest. Indeed, at \(n_t\)
we can substitute \(W=-4^{-t}\). All 32 products \(D_tD_{31-t}\)
divide \(D_{31}\) by direct integer division. Compute
\[
              b=\sum_{t=0}^{31} E_t(W)\,3^{4^t}\pmod V .
\]
Only 62 modular squarings are needed for the sequence of seed powers.
Then \(b^{W/2}\bmod V\) projects to all 32 exact Proth residues.
The product \(V\) exceeds 10.63 billion bits for one fixed label.

A scaled interval with cutoff 71 and \(m=183\) has four offsets
17, 41, 47 and 59 for which the same denominator is invertible.
All 128 residues agreed with individual powers and all three primes
agreed with FLINT.

## A collision at every nonadjacent pair of higher layers

The following bounds refer to the masks of the
[fourfold divisor scan](grid_divisor_runs.md), **before** dropping the
new witnesses. The coordinate \(z=A/4^t\) always reduces to
\(-Y\bmod n_t\). Consider the late states
\[
                x_{a,t}=3^{H 2^{a+2t}}\bmod n_t,\quad a\ge0.
\]
At \(a=m-1\) these are the exact common-exponent tests of each layer.
An integer rational function of \(z\) with unit denominator must give
identical values at two labels modulo any shared prime \(q\).

Take the first 2,400 primes above 67,108,861 satisfying
\(q=1\bmod162\) and \(3^{(q-1)/3}\ne1\bmod q\), stopping at
70,596,199. For \(3^v\parallel q-1\) the order of three is divisible
by \(3^v\). Since \(3\nmid H\), whenever \(q\) occurs in layers
\(s<t\) and \(4^{t-s}\ne1\bmod3^v\), the two states differ modulo
\(q\) **at every \(a\)**. Of these primes, 2,378 gave hits. Testing
all pairs of retained hits gave 15,233 such witnesses, between 10
and 51 for each of the 435 nonadjacent pairs in layers 1 through 31.

Thus even with unlimited degree and coefficient size a single
function of \(z\) can serve at most two whole higher layers at once.
Exactly **16 groups of whole layers** suffice and are necessary across
all 32. The lower bound follows from the 31 higher layers alone.
Pair consecutive layers for the upper bound. The preceding scan removed
all shared primes between adjacent layers, and each individual layer
has pairwise coprime moduli. The Chinese remainder theorem therefore
provides a constant per group. The proof places no size limit on those
constants. The same collision obstruction applies after multiplication
by the [shared scale](grid_layers_fold.md), since its value modulo
each label is \(C^{-2}\) for the same invertible \(C\).

## Allowing separate layer features

Prime \(q=68939749\) divides nine retained labels in layers
\(3,8,10,13,16,19,22,26,29\). The replay verifies all nine divisions
on the full integers. Write \(q-1=81d\), where \(d/4\) is odd, coprime
to three and below \(N\). Then \(d/4\mid H\). For \(a\ge2\),
\(3^{H2^a}\bmod q\) is a primitive 81st root. All 54 possibilities
are the powers of \(3^d\) indexed by \(2^i\bmod81\), \(0\le i<54\).

For each of the 54 starting phases, the nine-by-nine matrix of nine
successive states on the nine labels has rank nine modulo \(q\).
Thus an expression \(\sum_\ell f_{\ell,a}(z)g_\ell(t)\) needs at
least nine terms over any nine consecutive states, for functions
\(f_{\ell,a}\) respecting congruences at \(q\) and fixed layer features
\(g_\ell\) defined there. At any one phase, let \(u=4^t,\ x=x_{a,t}\).
The columns \(1,u,\ldots,u^7,x\) have rank nine and the columns
\(1,u,u^2,u^3,x,xu,xu^2,xu^3\) have rank eight. Thus a polynomial
in \(u\) needs degree at least eight, and a ratio of two polynomials
needs maximum degree at least four, even with coefficients depending
on \(z\) and the phase and with the denominator a unit at every cell.

## Synchronizing the powers instead

For \(x_a=3^{H2^a}\bmod n_t\), the shifted-state collision disappears.
This common calculation supports the [joint product test](grid_layers_series.md).
Its late states obey a different restriction. On layers 1 through 14
let \(M_*\) be the lcm of all retained moduli. Then
\[
 \log_2 M_*> C_* = 35370521318939000.
\]
Each layer has at least 8,251,000 pairwise coprime moduli above
\(2^{332192815}\). When adjoining the next layer at distance \(d\)
from the first, a prime power shared between its product and the
preceding lcm occurs in one modulus at each of two layers. Hence
it divides \((4^i A-A')/3\) for some \(1\le i\le d\), since the
difference is a multiple of three and the prime exceeds \(N\).
The nonzero quotient has absolute value at most
\(B_d=\lfloor(4^dN-5)/3\rfloor\). Thus the entire overlapping gcd
divides \(\operatorname{lcm}(1,\ldots,B_d)\), even if its prime powers
come from different earlier layers. The distance-one loss is zero.
Subtracting \(\sum_{d=2}^{13}2B_d\) from the total bit lower bound
gives \(C_*\). To see \(\operatorname{lcm}(1,\ldots,b)\le4^b\) by
induction, observe that it divides the lcm through \(\lceil b/2\rceil\) times
\(\binom b{\lfloor b/2\rfloor}\), by counting prime powers. For odd
\(b\) the central binomial coefficient is at most \(2^{b-1}\).

Suppose a rational scalar \(p_a/q_a\) with unit denominator represents
the synchronized state on all these labels. Reduce the fractions.
If both limbs have magnitude below \(2^h\) throughout a block with
\(3h+1<C_*\), then every transition satisfies
\[
                  p_{a+1}q_a^2=q_{a+1}p_a^2
\]
over the integers. The difference is divisible by \(M_*\) and smaller
in magnitude. Every absolute height \(\max(|p_a|,|q_a|)\) therefore
squares exactly. It starts at least two because the nine-label prime
above occurs in the block of layers and has order divisible by 81
even after the exponentiation. Taking
\(h=11790173772979666<2^{54}\), any **55 consecutive states** need
at least one scalar with a limb of magnitude at least \(2^h\).
An explicit binary limb of this size exceeds 1.47 decimal petabytes.

For polynomials in \(z=A/4^t\) of degree at most \(D\) with integer
coefficients of magnitude below \(2^{332192904}\), evaluate at
\(-Y\). The resulting integer is below \(2^{(D+1)332192904+1}\)
in magnitude. Thus at least one numerator or denominator needs
degree **35,491,949 or higher** in every such block.

The joint seed's alternate coordinate \(W=Y/A\) reduces to \(-1/4\)
on layer one. For degree \(D\) and the same coefficient limit, clearing
\(4^D\) bounds each limb by \(2^{2D+332192904}(D+1)\).
Taking \(D=450000000000000\) gives a bit bound below \(2^{50}\),
with three times the bit bound plus one below the product bit bound
of layer one alone. Layer one has a retained order witness by
the pair count above. Thus even that degree cannot cover 51 consecutive
states there. These height arguments work for any other masks meeting
the same size and nontrivial-state hypotheses. A remaining prime
in a higher layer also ensures nontriviality through \(a=m-1\)
by the two-part \(2^{m+2t}\) of the order of three.

One low-priority replay used 3.52 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_late.py
~~~
