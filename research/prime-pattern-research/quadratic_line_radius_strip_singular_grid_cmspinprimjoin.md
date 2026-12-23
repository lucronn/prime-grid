# A coprime generator sum with the same signed parities

## Protocol · 2026-12-19

In the [short divisor sum](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
replace the correction on each split \(N=df,\ d<f\) by
\([ (d,f)=1]\). Predict that some individual counts change,
but that **every** signed parity is preserved. Identify the
exact discrepancy, including its two-adic order. Test both
claims at each label, using independent primitive spin counts.
Try to compute the proposed replacement directly with one
gcd on complementary generators of \(\mathbb Z[\sqrt2]\).
Check both signs of the generator coefficient, repeated
factors, the strict real boundary, selection at five and all
signed addresses. Use the uncorrected count and the ordinary
coordinate gcd of each separate generator as controls.

Predict that the new integer histogram equals an ordinary
spin count weighted at the content, with the old Möbius
sign multiplied by \(\chi_{-40}\). If true, transfer the
absolute bounds for the [first levels](quadratic_line_radius_strip_singular_grid_cmspinmass.md),
evaluate the changed Euler product with two cutoffs and
give an explicit anchor for the [rounded stream](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md).
Use the changed histogram throughout. Test direct decoding
of primitive parities from the rounded coprime counts on
\(K=5,\ldots,8\), then \(9,\ldots,11\). Reject exact claims
on any mismatch. A wrong anchor is a separate control.

Price the direct generator visit separately from evaluating
the occupied splits. Seek a lower bound before clipping and
an upper bound after clipping, without modeling the labels
as random. Use only small integers, low priority and two
short Euler sums. No production powers or search labels.

## Change the histogram before taking the parity

Write \(H=2K+3,\ L=2^{K+1},\ N=2L^2-z^2>0\) for signed
\(z=1\bmod4\). Let \(\chi=\chi_{-40}\) and
\(S(N)=[N\bmod5\in\{2,3\}]\). Use the histogram
\[
 U(N)=S(N)\!\!\sum_{\substack{df=N,\ d<f\\ (d,f)=1}}\!\!\chi(d)
     =\frac12\prod_{p^e\parallel N}(1+\chi(p)^e).             \tag{1}
\]
In fact \(\chi(N)=2S(N)-1\) because \(N=7\bmod8\) and
\(5\nmid N\). At selection one the complementary weights
agree and no square is possible. At selection zero at least
one local factor on the right vanishes. The full split
chooses one side for each entire prime power.

Compared with the positive primitive representation count
\(R(N)=\tfrac12\prod_{p\mid N}(1+\chi(p))\), one has
\[
 U(N)-R(N)=
  \begin{cases}
    2^{\omega(N)-1}&\text{if at least one inert prime occurs
      and every inert exponent is even},\\
    0&\text{otherwise}.
  \end{cases}                                                 \tag{2}
\]
Here inert means \(\chi(p)=-1\). Since \(N\) is a nonsquare,
the first case requires another prime with odd exponent. Its
contribution is **even at each label**. For example at
\(K=4,z=5,N=7\cdot17^2\), the change is from zero to two.
Both integer histograms and their differences can change
modulo four. Every final count has the same parity, even
after any further selection by signed labels.

### The early levels still admit one constant

Let \(r(N)\) be the ordinary positive representation count.
On selected labels it is half the ideal count with local
series \(1/((1-x)(1-\chi(p)x))\), by the
[ordinary formula](quadratic_line_radius_strip_singular_grid_cmdebris.md).
Multiplication by \(1-\chi(p)x^2\) gives coefficients
\(1+\chi(p)^e\) for \(e>0\) and one at zero. Selection at
five and the residue seven modulo eight are preserved under
division by \(q^2\). Thus
\[
 U(N)=\sum_{q^2\mid N}\mu(q)\chi(q)\,r(N/q^2)
     =\sum_{\text{ordinary words at }z}
          \prod_{p\mid c}(1-\chi(p)),                           \tag{3}
\]
where \(c\) is the content of the two representation
coordinates. The second equality follows by scaling the
coordinates. It also gives zero at an unselected label.

All three absolute error bounds for the
[conditional primitive fraction](quadratic_line_radius_strip_singular_grid_cmspinmass.md)
apply to (3), since multiplying each Möbius term by
\(\chi(q)\) preserves its magnitude. In particular at
\(h=55496582,\ K=166490646\) the mean of this weight over
ordinary words in each signed prefix, with either last sign
fixed, is within \(2^{-80}\) of
\[
 C_U=\prod_{p=\pm1\bmod8}
        \left(1-\frac{2\chi(p)}{p(p+\chi(p))}\right)
    =0.96915940904612440067975789757477796917\ldots .          \tag{4}
\]
The product runs over primes. By the same raw mass estimate
the normalized count at the first retained prefix differs
from (4) by less than \(2^{-79}\). Start the 52-fractional-bit
stream at **4,364,705,953,442,736**, use \(U\) for all later
increments and apply the previous final rounding. The proof
of the .465171 bound is unchanged, and (2) supplies the
primitive bit at the end.

On the small trees substituting the primitive starting counts
caused zero errors at the tested terminal depths. The same
substitution at production height would fail. At \(m=K-10\)
the difference from the previous anchor divided by \(2^{42}\)
lies within \(1/80\) of 23. The error budget at this depth
is below \(1/65000\) since
\(9(K-h+2)/2^{46}<1/65000\). Thus using the primitive
anchor with these increments reverses **every** such bit.

### Evaluating (4)

For a local sign \(\eta=\pm1\) the factor at \(x=1/p\) is
\((1+\eta x-2\eta x^2)/(1+\eta x)\). Write its log as
\(\sum_{n\ge2}c_n(\eta)x^n/n\). The two reciprocal roots of
the numerator have sum \(-\eta\) and product \(-2\eta\), so
\[
 s_0=2,\quad s_1=-\eta,\quad
 s_n=\eta(2s_{n-2}-s_{n-1}),\qquad
 c_n(\eta)=(-\eta)^n-s_n .
\]
Use \(\lambda=\chi_8\) and Dirichlet characters on the
units modulo forty, zero elsewhere. With \(L_{>P}\)
omitting primes through \(P\), the remaining logarithm is
\[
 \sum_{n\ge2,\ j\ge1}\ \sum_{\nu=0}^1
 \frac{\mu(j)(c_n(1)+(-1)^\nu c_n(-1))}{4nj}
 \sum_{u=0}^1\log L_{>P}(nj,\chi^{\nu j}\lambda^{uj}).
\]
The two projections select the local sign and
\(\lambda(p)=1\). Möbius inversion removes higher prime
powers. Since the reciprocal roots have magnitude at most
two, \(|c_n|\le3\cdot2^n\). Using
\(|\log L_{>P}(t,\psi)|\le2P^{1-t}/(t-1)\) and at most
\(t\) pairs \(nj=t\), truncation at \(nj\le D\) costs at
most \(12P(2/P)^{D+1}/(1-2/P)\) in the log. The two
192-bit Arb intervals from \((P,D)=(61,28),(127,22)\)
overlapped with radii below \(2^{-120}\). The direct product
through 4096 using modular powers gave .9691586563454453,
within the crude log tail \(3/4096\) from the individual
factors.

## One gcd per occupied split

Use the norm-Euclidean ring \(\mathbb Z[\sqrt2]\). Rounding
both rational coefficients to nearest integers leaves
absolute norm at most \(1/2\). For \(d\mid N\), the ideal
\((d,z+L\sqrt2)\) has index \(d\) by evaluating
\(\sqrt2\mapsto-z/L\bmod d\). Choose its generator
\(\alpha=a+b\sqrt2\) with norm \(d\), both embeddings
positive and \(|b|<a/2\). Indeed \(1+\sqrt2\) changes the
norm sign and \(3+2\sqrt2\) generates the totally positive
units, being the least one larger than one. Multiplying
by its powers reduces the ratio of the two embeddings
between \(3-2\sqrt2\) and \(3+2\sqrt2\) uniquely. Equality
is excluded by odd \(a\). The coordinates are coprime
since any common prime would divide both \(d\) and \(L\).
Conversely a primitive generator in this cone with odd
norm determines a single root \(z=La/b\bmod d\), since
\(b\) is a unit modulo \(d\). At \(d=1\) take the sole
residue.

Write \((a+b\sqrt2)(c+e\sqrt2)=z+L\sqrt2\), giving
\[
 ae+bc=L,\qquad ac+2be=z,\qquad f=2e^2-c^2=N/d .
\]
For one solution of the first equation all the others have
\[
 c=c_0+at,\quad e=e_0-bt,\quad z=z_0+dt,\quad
 w=ae-bc=w_0-2ab t .
\]
Both generators separately have coprime coordinates because
any common factor of \(c,e\) divides the odd \(f\) and the
power of two \(L\). That condition alone gives the ordinary
sum. The needed test is
\[
          \gcd(d,f)=\gcd(d,w),\qquad
 Lw=a^2e^2-b^2c^2\equiv b^2 f\bmod d .                        \tag{5}
\]
Both \(L,b\) are units. Use the real clip
\(z^2<2^H-d^2\), the desired signed progression and
selection at five. Equation (5) uses no prime support,
squarefree test or subset expansion in the producer.

For \(s=K-j,\ j>h\), drop generators with \(d\le A=2^{s-81}\).
To justify the loss only, expand the coprimality indicator
as \(\sum_{q\mid(d,f)}\mu(q)\). Each root sum has the same
absolute bound as in the [divisor strip](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md).
Its odd convolution estimate gives, for \(A\ge1\),
\[
  3\cdot2^{-s-1}A(1+\tfrac14\log A)
    \le 2^{-56}\frac{3(1+.694\cdot110994063/4)}{2^{26}}
    <.861\cdot2^{-56}.
\]
At \(A<1\) the omission is empty. There is no cut on \(dq\).

### Reflecting the complementary generator

On one selected class at five and the prescribed parent,
write \(t=t_*+5\cdot2^{j+1}i\), \(0\le i\le l\). Its
child sign alternates with \(i\). By (5) the test is
\((d,i-\kappa)=1\) for one \(\kappa\bmod d\), since
\(2ab\cdot5\cdot2^{j+1}\) is a unit modulo \(d\).
Choose \(C=2\kappa+d\bmod2d\) nearest \(l\). The map
\(i\mapsto C-i\) preserves the gcd and reverses the sign.
Cancel the overlap of the interval and its reflection.
At most \(\min(l+1,|C-l|)\le d\) entries on one edge
remain. A single occupied entry survives unchanged. The
map moves the complementary generator and fixes \(\alpha\).

## Cost before and after clipping

Put \(M=2^{K/2},\ T=\sqrt{2^H}\) at the production height.
The number of generator visits before clipping is at most
\(T\) by the active-root bound in the divisor strip, and
exceeds **\(2^{K-5}\)**. Take odd
\(M\le a<3M/2,\ 1\le b\le M/4\). Then
\(7M^2/8\le d<9M^2/4<T\), above the cutoff. Of the
\(M^2/16\) pairs the number sharing any odd factor is at
most
\[
    \frac{M^2}{16}\sum_{r\ge3,\ r\ {\rm odd}}r^{-2}
                   +\frac M4\log(M/4)<\frac{M^2}{32}
\]
by the union bound. Distinct coprime pairs give distinct
generator and root records, including when norms coincide.

In contrast, even counting **all** earlier square corrections
on actual occupied splits for one \(N\) gives at most
\[
    \sum_{df=N}2^{\omega((d,f))}
            =\prod_{p^e\parallel N}2e <2^{19230000}.
\]
At a prime the two end choices count once and the \(e-1\)
interior choices count twice. There are at most \(2^{17}\)
eligible primes below \(2^{19}\), using the two residues
modulo eight. For \(m>0\) such primes in the norm, their
product of \(2e\) is at most \((2H/m)^m\) by AM–GM.
This increases through \(m=2^{17}\), giving less than
\(2^{13\cdot2^{17}}\). For larger primes \(2e\le2^e\)
and \(\sum e\le H/19\). A parent has at most
\(1+2^{s+3/2}<2^{s+3}\) positions. Across one increment
the total is below \(2^{s+19230000+3}\le2^{130224066}\).
These are counts of indices. Generating the occupied ones
alone at affordable cost remains open. The preclip visit
bound rules out the individual generator loop even with
free gcd tests and cancellations. It gives no lower bound
for a different joint summation.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinprimjoin.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinprimjoin.py)
matched 4,064 spin words and 5,747 signed labels against
2,905 generators and 14,923 clipped splits including 612
overlaps. The coprime surrogate changed 35 integer counts
and recovered every primitive parity. Keeping the ordinary
count instead gave 102 parity errors. With the first level
provided directly and precision scaled to each small height,
8,114 increments including 2,494 negative ones recovered
all 15,748 target bits. On the two overlapping zero-parent
samples at \(j=1,3\), 3,527 rows paired 5,756 positions,
including 1,468 at \(d>1\), leaving 5,386. The first run
and the added reflection control took **.67 M4 CPU seconds**,
.73 summed wall, peak RSS 34,832,384 bytes.

The [pooled allowance](quadratic_line_radius_strip_singular_grid_cmspinzerochild.md)
remains .15921–.17253 T4 seconds per increment across the
two schedules, including production of the increment.
No measured target speedup, new prime labels, model fitting,
GPU or cloud use. The proof and independent replay costs
in the [annual model](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
still apply.
