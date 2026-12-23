# Pooled unary sections with their actual high carries

## Protocol · 2026-12-19

The [pooled mask](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) sums many
quadratic progressions before extracting one bit.
Try compressing the two unary inputs against that
sum after fixing an odd wheel and a large binary
period. Keep the high carry as a variable and
discard energies beyond the final request.
Test whether all but a few section products
vanish or have a low-rank dependence. Compare
with keeping only one cyclic bit at the low
period, and with the actual final coefficient.

Use \(L=3M2^s\), a wheel including the selector
at three. For \(a,b=(1,6),(4,3)\) index rows
by \(ar^2\bmod L\) and columns by \(bz^2\bmod L\)
with positive odd \(r,z\). Keep a matrix of the
full high series at these residues. Test a minor
using the largest norm remaining in the pooled
mask after binary cancellations. Choose all
distinct matched exponent residue pairs at
this norm. Require exact agreement between a
local product formula, direct enumeration and
the rank of the selected square minor. Try
isolating the same minor at the final bit by
shifting the first input sections by separate
multiples of \(L\). Clearly distinguish those
interventions from the unshifted reader.

Use small \(s\) from 5 through 9 without an odd
wheel, then \(s=5,6\) with \(M=5,7\). Exercise
both signs, repeated norms, complete cancellation,
two different shifts agreeing at the low period
and a second residue at three or another wheel
prime where allowed. Use real finite cutoffs
large enough to contain the least product of
each selected pair. Check all pivot weights,
both recovered parities and all above-diagonal
entries of the shifted final bit. Use direct
polynomial elimination or independent evaluation
in a finite extension on miniature minors. Reject
the proposed identity on one mismatch. Record
also the ranks observed when taking just the
final bit without the shifts. This is an algebra
test, with no training data or full-size labels.

## Exact rank with the high part retained

Let \(\mathcal N\) contain the distinct retained
norms having odd multiplicity in the query. The
empty case gives zero. Otherwise put \(N_*=\max
\mathcal N\). Use \(K=166490646\), the actual
wheel bit length \(\ell\) and
\[
       s=K-\ell-65,\qquad L=3M2^s,\qquad Y=x^L.
\]
The selector at three is included in \(L\).
The [pooling clip](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
has \(N_*>L^2/18\). Indeed if a row has
width \(n\) and \(\sigma=\lceil\log_2(3n)\rceil\),
then \(T'/L=n2^{65-\sigma}>2^{65}/6\)
and \(N\ge2^{-129}T'^2\).

Index a matrix by the realized residues \(i=ar^2\)
and \(j=bz^2\bmod L\) for positive odd \(r,z\).
Give it the **actual** entries
\[
 H_{ij}(Y)=
 \sum_{\substack{N\in\mathcal N,\ ar^2\equiv i,\ bz^2\equiv j\\
                 ar^2+bz^2\equiv N\bmod L\\
                 ar^2+bz^2\le N}}
           Y^{(ar^2+bz^2-N)/L}                                      \tag{1}
\]
over the binary field. These finite Laurent polynomials
are the high parts after shifting the target to zero.
The final request is \([Y^0]\sum H_{ij}\). The high
matrix includes every earlier coefficient in that
section, with each summand already clipped at its
actual target. The reference energy \(T^2\) in the
unshifted formula need not be divisible by \(L\).

For the minor choose **all** pairs \(i+j=N_*\bmod L\)
in this indexing. Each row and column occurs at most
once. Denote their number by \(R\). With
\(\chi_p\) the quadratic character modulo \(p\),
\[
 R=2^{s-c}\prod_{p\mid M}
  \frac{p-\chi_p(-ab)+2[\chi_p(N_*a)=1]+2[\chi_p(N_*b)=1]}4,
 \qquad
 c=\begin{cases}4&(a,b)=(1,6),\\5&(a,b)=(4,3).\end{cases}           \tag{2}
\]
At two, the odd squares are precisely \(1\bmod8\).
For \(a=1\), \(6z^2\) has \(2^{s-4}\) images
and each complementary residue is an odd square.
For \(a=4\), \(4r^2\) has \(2^{s-5}\) images
and each complementary residue divided by three
is an odd square. At three the unique pair is
\((1,0)\). At any other wheel prime there are
\(p-\chi_p(-ab)\) oriented solutions since
\(N_*\ne0\bmod p\). This follows by summing the
quadratic character in the second variable, using
\(\sum_z\chi_p(z^2-u)=-1\) for nonzero \(u\)
by counting a difference of squares. Off the axes
four choices yield each exponent pair, on each
occupied axis just two. This proves (2) by CRT.

Let \(r_i,z_j\) be the least positive odd roots
for their respective residues. For \((1,6)\) take
an odd representative \(0<r<L/6\) of an original
root modulo \(L/6\). Both \(r,r-L/6\) have the
same square modulo \(L/3\), and at least one is
nonzero modulo three. Its absolute value gives
\(r_i<L/6\). The period \(L/12\) of \(6z^2\)
and sign symmetry give \(z_j\le L/24\).
Thus \(r_i^2+6z_j^2\le11L^2/288<L^2/18\).
For \((4,3)\) the respective periods are \(L/8,L/6\),
and \(4r_i^2+3z_j^2\le7L^2/192<L^2/18\).
All periods here are even. The least pair at
every selected entry therefore survives the
true upper cut.

Order the selected pairs as the diagonal.
The determinant over \(\mathbb F_2((Y))\) has
a unique lowest term. Every permutation pays at
least the sum of the same row and column minima,
and every one of its \(R\) targets is at most
\(N_*\). Equality requires each minimum root and
that largest norm in every entry. Only the chosen
permutation can do that, and each positive
minimum root is unique. Hence the rank of (1)
is at least \(R\). This argument truncates the
entries before forming the determinant. Truncating
the determinant itself at the same precision
can discard its lowest term.

### Wheel loss and uniformity across a plan

Write \(m\) for the number of primes in \(M\).
A numerator in (2) can be less than \(p\) only
if both axis flags vanish and \(\chi_p(-ab)=1\).
Then \(\chi_p(ab)=\chi_p(-1)=1\). For split primes
this forces \(p=1\bmod24\) in both forms. For inert
primes it forces \(5\bmod24\) for \((1,6)\) or
\(13\bmod24\) for \((4,3)\), by the characters
at two and three. Charge \(4/5\) for the initial
possible inert loss. Using
\(\log(1-1/p)\ge-1/(p-1)\), the remaining
product of numerator ratios is bounded below
by the corresponding harmonic estimate. Including
the initial factor, the lower is
\[
 \frac45\exp\!\left(-\frac{H_{\lfloor 2^{23}/24\rfloor}
                                    +H_{42}}{24}\right)>1/4
\]
since the two harmonic numbers are below 15 and 5.
Thus \(M\ge2^{\ell-1}\) gives \(R>2^{K-68-c-2m}\).
At the largest wheel the two lower bounds are
**\(2^{165926620}\)** and **\(2^{165926619}\)**.
A separate binary-only partition at \(L=2^{K-66}\)
gives \(2^{K-70}\) matched pairs for the first
form. Its minimum roots are at most \(L/4,L/8\),
so their joint energy is at most \(5L^2/32\),
below \(N_*>L^2/2\). That partition omits the
odd-residue matching test.

For the preassigned independent schedules,
distinct slots within a signed row have distinct
norms. Conditional on a sign, slice, fixed height
and local residues, the first address is uniform
on at least \(2^{K-E-37-d+1}\ge2^{48830206}\)
lifts in its strip, where \(E\le6169758\) is the
wheel bit upper and \(d=111490646\). For any fixed
index the norm on that sign is strictly monotone
in the start. The probability of equality with
another row's fixed slot is at most \(2^{-48830206}\).
This uses the entire first strip, including the
choice of a unit within it. A union bound over
fewer than \(2^{48}\) pairs gives failure below
\(2^{-48830158}\) simultaneously for all
subintervals of either 23- or 24-answer plan.
Rank rejection is charged in the sampling proof.
Independently of this probability bound, (2)
always applies after removing duplicate pairs
of identical norms.

### The final-bit distinction

For the selected pairs \((i_k,j_k)\), order by
increasing \(z_{j_k}\). On row \(k\), multiply
the first input section by
\(x^{N_*-ar_{i_k}^2-bz_{j_k}^2}\), a nonnegative
multiple-of-\(L\) shift. The final-bit matrix on
these perturbed inputs is triangular with diagonal
one. Equality at the diagonal requires both
minimum roots at \(N_*\). A later column already
overshoots \(N_*\) at its smallest root.
Equivalently, different row functionals on the
true entries of (1) expose the same pivots.
A small representation supporting all such shifts
would have to preserve these independent responses.

Taking the **same** final coefficient in every
entry can destroy the rank. For example a single
admissible prime has one positive representation
by the first form. Existence follows from the
[ordinary identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md). In the ring
of integers of \(\mathbb Q(\sqrt{-6})\) there
are at most two ideals of this prime norm, and a
generator has just the two unit signs. The four
sign choices already exhaust them. Its unshifted
final matrix consequently has rank one. A direct
scalar identity or a recurrence that drops all
unneeded lower degrees remains possible. The
rank calculation rejects preserving the entire
carrier of high coefficients in a small linear
basis, including after masking all starts together.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry.py) uses
\((h,t)=(4L+1,-3),(4L+1,-L-3),(4L-1,21)\).
Compare the first norm alone, the first two
and all three. Also repeat one norm twice in
a nonempty mask and cancel an entire mask.
The first two agree modulo \(L\). Substituting
one for the high shift variable in their **mask**
loses both terms. The actual truncated minors
at those 18 two-term masks all have full rank.

Use bitsets shifted to nonnegative common degree
and check the unshifted counts by independent
integer square roots. Eliminate the selected
matrices after specialization to a root of
\(X^{31}+X^3+1\). As a control use the smaller
\(X^7+X+1\). Both have prime degree, no linear
factor and pass \(X^{2^d}=X\) modulo the
polynomial. A successful full-rank specialization
certifies full rank over the function field.
The converse can fail. An initial run stopped
when four degree-seven evaluations all lost
rank on one minor. The second check recorded
one singular specialization at the specified
degree-seven root, with all 54 full rank at
degree 31.

| Form | Minors | Pivots | Strict upper zeros | Sum of unshifted final ranks | Zero final minors |
| :--- | ---: | ---: | ---: | ---: | ---: |
| \(r^2+6z^2\) | 27 | 240 | 2,076 | 31 | 6 |
| \(4r^2+3z^2\) | 27 | 129 | 507 | 28 | 7 |

The minors reach sizes 32 and 16. The integer
tests counted 53 and 49 positive pairs across
their respective norm lists. All parity, degree,
local count and triangular tests passed. The
two attempts took 2.78 M4 CPU seconds, 2.82
summed wall seconds and 19,251,200 bytes peak
RSS. Independent paper review checked the
determinant, sharpened the size constraint
and distinguished the shifted tests from
the unperturbed final scalar. No production
throughput or probability credit is assigned
to the rank bound.
