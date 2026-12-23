# Counting signed square pairs on a fixed packed label

For the [packed grid](grid_axis_packed.md), two local tests select
exactly one of the eight signed permutations of every pair. Applying
them before the [two-list search](grid_affine_signs.md) shortened a
reduced run from **16.662 to 2.234 CPU seconds**. Direct FLINT primality
tests took **0.122 milliseconds** on the same 320 labels.

A fixed-label count below bounds the list entries, pair inspections
and unwrapped visits together by \(2^{b/3-1505000}\) for a b-bit
packed input. This uses the distribution of possible squared lengths
in a residue class and requires no randomness in the label. The lists
alone still exceed \(2^{109174000}\) entries per label at prize size.
[Single-thread replay](grid_axis_repcount.py)

## One of eight, selected locally

Write \(n=1+Y^2\). The grid gives \(3\nmid Y,\ 5\mid Y\). Among the
signed permutations of \(x^2+y^2=n\), keep
\[
             x=y=1\bmod3,\qquad y=0\bmod5 .
\]
Modulo five exactly one coordinate is zero since the squares are
0, 1, 4 and the norm is one. Put that coordinate second. Modulo three
both coordinates are nonzero since the norm is two, so the two signs
are unique. Neither coordinate vanishes over the integers since n lies
between successive squares. Their absolute values differ since n is odd.

Let C count the retained pairs with coprime coordinates. Each prime
dividing n splits in the Gaussian integers, since Y is a square root
of minus one there. Coprimality assigns the whole multiplicity to one
of the two conjugate primes. Units and conjugation account for the
eight signed permutations, so
\[
        C=2^{\omega(n)-1},\qquad C^2=R(n)/4,\qquad
        C\bmod2=C^2\bmod4=[n\text{ prime}].
\]
Here R counts [fourth roots of one](grid_axis_periods.md). The last
equality uses the packed proof excluding proper powers. These bits
can supply the [locator](grid_axis_locator.md) one label at a time.

## The projected search

Use a product D of the first k odd primes, including three and five,
coprime to n. At each prime p take the pairs of norm n modulo p up
to overall sign and lift one representative per pair to the same norm
modulo \(p^2\). The number of representatives is
\((p-\chi_4(p))/2\), where \(\chi_4(p)=(-1/p)\). At three keep the
single lift with both coordinates one modulo three and fix its sign.
At five keep the single lift with second coordinate zero modulo five
and allow both signs. Hence the class count is divided by four and
the number of sign assignments per class is halved.

For each class let \(v_p\) denote its lifts multiplied by the Chinese
remainder projectors for \(p^2\) modulo \(D^2\). Reduce the lattice
of rows parallel to these directions modulo each p to a matrix H with
determinant D. Use the fixed vector \(Hv_3\) as an offset on the right
half of the [signed sum join](grid_affine_signs.md#joining-two-lists).
Writing \(v=\sum\epsilon_p v_p\), a vector z satisfies
\[
          z=v\bmod D,\quad \|z\|^2=n\bmod D^2
          \quad\Longleftrightarrow\quad Hz=Hv\bmod D^2 .
\]
Indeed on the left, \(z=v+Du\) forces \(v\cdot u=0\bmod D\).
Conversely \(Hz=Hv+D^2w\) gives \(z=v+D\,\mathrm{adj}(H)w\),
an integer vector whose correction is perpendicular to v modulo D.
Each p sees a nonzero row of H modulo p by the determinant.

For rows \(h_i\) of H put \(L_i=\lfloor\sqrt n\|h_i\|\rfloor\).
The join uses cells of width \(2L_i+1\) on axis i and checks all
cells intersecting the required interval modulo \(D^2\). A pair of
half sums is inspected at most once. Every inspected combination
has a translate t of Hv with \(|t_i|\le3L_i\), including the ones
rejected inside a boundary cell. Gauss reduction bounds the absolute
cosine between the rows by \(1/2\), giving
\[
             \|H^{-1}t\|^2\le2\sum_i t_i^2/\|h_i\|^2\le36n .
\]
Distinct combinations give distinct vectors since their local signed
residues differ. The same bound and injection hold separately for
all translates actually visited in the smaller rectangle. The final
quadratic test retains exact norm n and the gcd test retains primitive
pairs.

## A deterministic bound for the inspected points

Set \(U=\lceil36n/D^2\rceil\), with \(36n<U^{7/2}\) as verified below.
Both inspections and rectangle visits are separately bounded by
\[
        \sum_{\substack{1\le m\le36n\\m=n\bmod D^2}}r_2(m)
        \le 2^{30}U(1+\log U)^{16},
\]
where \(r_2\) counts ordered signed square pairs and log is natural.

To prove this, write \(\tau\) for divisor count. The prime factors of
m exceeding \(U^{1/8}\) number at most 27 with multiplicity. Group the
remaining prime copies greedily into products at most U, starting
a new product when the next prime would exceed U after multiplying.
Each closed product exceeds \(U^{7/8}\), so there are at most four
products including the last. By submultiplicativity,
\[
       r_2(m)\le4\tau(m)
       \le 2^{29}\sum_{\substack{d\mid m\\ d\le U}}\tau(d)^4 .
\]
Indeed the large primes cost at most \(2^{27}\) and the four smaller
products cost at most the fourth power of their largest divisor count.
For any d contributing, \((d,D)=1\), and there are at most
\(U/d+1\le2U/d\) eligible multiples. Finally
\(\tau(d)^4\le\tau_{16}(d)\), where the latter counts ordered products
of sixteen positive integers equal to d. For each prime power, encode
four divisors by marking each successive copy of the prime by the
subset of the four exponents reaching that copy. The counts of the
sixteen subsets recover all four exponents. Summing the sixteen
reciprocal factors independently through U gives the bound.

## Finite work exponents

For \(332192811\le b\le340581418\) choose the first D with
\(D^6\ge 2^{2b+k}\). Each added odd prime increases \(D^6/2^k\).
The replay counted odd primes and used the exact primorial at both
endpoints.

| Cutoff | k | Bit length of odd primorial |
|---:|---:|---:|
| 77,250,000 | 4,518,326 | 111,437,193 |
| 80,000,000 | 4,669,381 | 115,399,125 |

The crossing lies between these endpoints. The primes are below
the packed cutoff and each is smaller than \(2^{27}\). Thus
\[
 b/3+k/6\le\log_2 D<b/3+k/6+27,\qquad
 (b-k)/3-50<\log_2 U<(b-k)/3+6 .
\]
These inequalities imply \(36n<U^{7/2}\) and \(1+\log U<2^{27}\).
Each of the two visit counts is below \(2^{(b-k)/3+468}\).

Let \(F_D=\prod_{p\mid D}(1-\chi_4(p)/p)\). Comparison with products
over all integers from two through 80,000,000 gives
\(2^{-27}<F_D<2^{27}\). The exact number of half-list entries is
\[
    \frac{D F_D}{4\cdot2^k}
         \left(2^{\lfloor(k-1)/2\rfloor}+2^{\lceil(k-1)/2\rceil}\right).
\]
Its binary logarithm lies between \((b-k)/3-31\) and
\((b-k)/3+55\). Adding the three item counts gives the stated
upper bound. Arithmetic, sorting and building the local tables
cost additional work.

## Reduced controls

Use \(Y=8840t,\ 1\le t\le480,\ 3\nmid t\) and
\(D=3\cdot5\cdot7\cdot11\cdot13\). This D is fixed for the timing
comparison. Both searches returned identical primitive point lists
after restoring the positive odd-first convention. Direct enumeration
also matched on the first 32 labels. The counts 1, 2, 4, 8 and 16
occurred 71, 129, 94, 25 and 1 times. All bits agreed with FLINT
and the [1105 form](grid_axis_genus.md), whose scan used 133.293 ms.

| Search | Classes | List entries | Inspected | Rectangle visits | Exact points before gcd |
|---|---:|---:|---:|---:|---:|
| Full | 184,320 | 2,211,840 | 5,238,470 | 42,523,312 | 7,400 |
| One per orbit | 46,080 | 368,640 | 654,905 | 5,315,414 | 925 |

The replay took 22.30 CPU seconds including endpoint checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_repcount.py
~~~
