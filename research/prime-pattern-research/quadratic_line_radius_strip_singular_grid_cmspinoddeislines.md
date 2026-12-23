# The primitive rows on all forced primes

## Protocol · 2026-12-19

Use the [forced CRT law](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
and [norm-prime transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeishecke.md).
Let \(m\) be the product of the 3,263 forced primes.
Predict that after composing all norm-prime actions
and cancelling exactly equal signed rows, the remaining
count is \(\prod_{p\mid m}(p-(-6/p))\). Require the same
answer on the physical signed section with all 26 high
bits and the power weights. Compare removing all common
coordinates with dropping the common **projected row**.
Count the remaining parent shell even if the whole
forced multiplier is processed at once.

Test the projection for the four classes modulo 24 from
the first forced primes. Compare direct normalized
quaternion enumeration and multiplication of row maps,
including both orders, all distinct two-prime products
of a small set, and one three-prime product. Compare
direct reflected coefficients on deterministic signed
centers and a separate larger set, including empty bins
and common addresses. Check the exact and parity counts.
Reject any identity at one discrepancy.

Test two distinct meanings of combining the rows. First
ask if the surviving row functions are independent on
the complete local binary shell after applying the
prescribed output test. Seek private witnesses via a
conic, and test rank with actual 26-bit tags. Second,
on actual integer inputs, let a row picker see the first
five million bits of the two fixed-width draws and their
residues modulo the square of the odd primorial through
\(2^{20}\). Allow it to choose different lists at each
offset, and adaptively query rows until seeing any hit.
Can fewer than \(2^{40000}\) rows at every slot supply
half odds? Test the odd local output law on complete
small fields and selected lifts. Bound the simultaneous
row cost by the existing mean argument with new residue
restrictions. These are tests of exact row operations and
sparse query access. Use only short local tests and
integer bounds on the large widths.

### Refinement after the line-count replay

The local counts suggest that the fraction of the total
integer mass with \(\gcd(x,m)=1\) is the **square** of
the retained row fraction. Check this at the production
constants by exact rational arithmetic. Reprice a
\(2^{29}\) cap for a method emitting only those hits,
and quantify the sparse row bound with the same mass.

## Composition across the squarefree multiplier

Write \(m=\prod_{p\in{\cal P}}p\), with \({\cal P}\)
the forced primes of the [lag-23 draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md).
Set \(y_*=y/m\). Each forced prime divides \(y\) exactly
once, so we can apply the [single-prime bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeishecke.md)
successively, without a repeated-prime correction.
Use its notation for the quaternion \(g=Q(\alpha,\beta)\),
\(M_g\), \(G=\operatorname{diag}(1,3,1)\), the input
triple \(v=(a,b,c)^t\), and \(L=(-1,-3,2)\).
A row is \(R_g=LM_g\). Write
\(\chi_p=(-6/p)=(-3/p)\) at the forced primes.

Consider all normalized norm-\(m\) quaternions modulo
their common sign. They are in bijection with independent
choices of an image line of \(g\bmod p\) in the split
matrix algebra for each \(p\mid m\). Indeed each list
of lines specifies a right ideal of index \(m^2\) by
CRT. Its normalized generator has norm \(m\), and a
norm-\(m\) quaternion is nonzero modulo each such prime.
Equivalently the prescribed left prime factors are removed
in any fixed order using the single-prime division. Hence
the integer number of maps is \(H_m=\prod_{p\mid m}(p+1)\).

A line is special if its associated ternary isotropic
image lies in \(Lv=0\bmod p\). There are \(1+\chi_p\)
special lines and, by the one-prime calculation, their
normalized generators have the same projected row
\(\widehat p L\), where \(\widehat p=(-1)^{(p-1)/2}p\).
A row is divisible by \(p\) exactly on such lines.
When this occurs, remove a left factor of norm \(p\).
The remaining projected row is \(R_g/\widehat p\), and
both special left factors yield the original row.

If \(R_g=R_f\) is primitive, then \(LM_{gf^*}=m^2 L\).
Should \(gf^*\) be nonzero at any \(p\mid m\), its
rank-one image there is the image line of \(g\). The
trace-zero matrix action from the prime proof forces it
to be special, contrary to primitivity. Therefore
\(gf^*/m\) is an integral norm-one quaternion reducing
to the identity modulo two. It is \(\pm I\), giving
\(g=\pm f\). Every common divisor of the row divides
\(m\), since \(R_gG^{-1}R_g^t=8m^2\), the second entry
is divisible by three and the first is odd. Removing all
common primes in fixed order shows that a row of content
\(c\) has exactly \(2^{\omega(c)}\) occurrences, where
\(\omega(c)\) counts distinct prime divisors. In particular
only primitive rows survive in parity. The number is
\[
       R_m=\prod_{p\mid m}(p-\chi_p),\qquad
       R_m/H_m= .43444732084627\ldots .
\]
Both \(m\) and \(R_m\) have **46,955 bits**. The full
map count has 46,956 bits. A primitive row can still
produce an output divisible by a forced prime at a
particular input. Equal-row cancellation and a test
on the resulting label remove different contributions.

For any signed integer weight \(f\) reduced modulo two
the answer is
\[
    \sum_{v\in S_{y_*}}\ \sum_{R\ {\rm primitive}} f(Rv)
                      \pmod2 ,
\]
with input multiplicities from the normalized pairs.
For the requested vector use \(f(x)=0\) off
\(x=x_0\bmod 2^k,\ k=K-24\). On this class compute
\(i=(x-x_0)/2^k\bmod 2^{26}\) with the sign bit flipped
for the tag. This requires the value modulo \(2^{k+26}\)
before the high word is taken. The row is formed over
the integers, so signs and carries enter before field
addition. All full-shell outputs in this class satisfy
the [signed endpoint bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md).
The remaining parent shell still has more than
\(2^{166443690}\) oriented pairs since its size is at
least \(y_*/2\) by the [exact shell formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).

## Independence of the output tests on the local shell

Here allow all compatible two-adic inputs, with the
center fixed. Each primitive row can hit any specified
legal output \(x=x_0+2^k i\) while all other primitive
rows miss the low address. To see this, first construct
a target triple. Take \(t=1\bmod4\) arbitrary and let
\(s=3\bmod4\) be the two-adic square root of
\(2y^2-x^2-6t^2\). This quantity is one modulo eight.
Set
\[
 c=(s+x)/4,\qquad b=(2c-x-t)/4,\qquad a=b+t .
\]
Since \(x^2+s^2=10\bmod16\) we have \(s+x=4\bmod8\),
so \(c\) is odd and \(b\) integral. The identity
\[
 8(a^2+3b^2+c^2)=x^2+(4c-x)^2+6(a-b)^2
\]
gives the sphere and \(L(a,b,c)^t=x\). Modulo four
the sphere forces \(a\) even and \(b\) odd. A local
pair exists. Choose \(A=1\bmod2\) with norm \(y/2-c\)
and take \(B=(a+b\sqrt{-3})/\bar A\). Every odd norm
is available by lifting a unit, since multiplication by
\(1+2^j\omega\) flips its next norm bit at \(j\ge1\).
Now \(B=1\bmod2\) and \(NB=y/2+c\). Applying \(g^*/m\)
gives an oriented local input at \(y_*\) for row \(R_g\).

For another primitive row \(R_f\), a simultaneous hit
would require
\[
        R_f M_g^{-1}(a,b,c)^t=x_0\bmod 2^k .
\]
Clearing \(8m^2\) gives the necessary congruence
\(A_1s+B_1t+C_1=0\bmod 2^k\). The first two coefficients
cannot both vanish. Otherwise the two rows are proportional,
hence equal or opposite by the norm, and the common
orientation excludes opposite signs. Both coefficients
have absolute value below \(2^{20}m^2\), by the displayed
coordinate formulas and \(m^2 M_g^{-1}=G^{-1}M_g^tG\).
Squaring out \(s\) gives a quadratic in \(t\) with leading
coefficient \(B_1^2+6A_1^2>0\) of valuation \(e<188000\).

Put \(j=\lceil(k-e)/2\rceil\). At most two classes
modulo \(2^j\) contain solutions. Otherwise interpolate
the quadratic at three solutions in distinct classes.
In each term giving its leading coefficient the numerator
is divisible by \(2^k\), while the two differences in
the denominator have total valuation at most \(2(j-1)\).
This would give valuation greater than \(e\).
There are \(2^{j-2}\) admissible classes of \(t\).
Even using the worst \(e\), the excluded fraction
\(R_m\,2^{3-j}\) is below one. This proves the assertion.

The 105 output coordinates of the [quadratic tag](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md)
span dimension 105 over the selected offsets, certified
by elimination on 192 such offsets. The private inputs
therefore give rank \(105R_m\) for the collection of
scalar tests indexed by row and output bit on this local
shell. This statement concerns a representation retaining
the individual tests. A circuit returning only the sum
has a different output space. The private inputs also
need not be small integer points on the real sphere.

## Mass per row on the actual integer draw

At a forced prime \(p\) use
\(Z=(A,B)^t,\ \Gamma=Q(A,B)\). The center is \(Z^*Z\)
and the signed output is \(Z^*JZ\) with
\[
              J=\begin{pmatrix}-1&\omega\\\bar\omega&1\end{pmatrix}.
\]
The image line of \(\Gamma\bmod p\) is the one used
for the left divisor \(g\), since the parent quaternion
is invertible at \(p\). On \(y=0\bmod p,\ x\ne0\bmod p\)
the number of choices for each nonspecial line and
**each fixed nonzero \(x\)** is \(p-\chi_p\).

* For \(p=1,7\bmod24\) work in the two embeddings of
  the Eisenstein ring modulo \(p\). In one embedding
  write the rank-one matrix as \((u,w)^t(c_1,c_2)\)
  after fixing the line representative. The two projected
  columns for \(Z\) and its conjugate are \((u,w)^tc_1\)
  and \((w,-u)^tc_2\). The output is
  \(c_1c_2(w,-u)J(u,w)^t\). Off the two eigenlines
  of \(J\), any fixed nonzero output admits \(p-1\)
  choices.
* For \(p=17,23\bmod24\) the isotropic lines for
  \(Z^*Z\) in the quadratic field number \(p+1\), by
  the norm-one ratio of the two coordinates. The
  associated nilpotent line of \(ZZ^*\) distinguishes
  them. The output cannot vanish, since otherwise
  \(JZ\) lies in \(Z^\perp=\langle Z\rangle\). The
  two eigenvalues of \(J\) are distinct in the base
  field and their eigenvectors are orthogonal and
  nonisotropic. Scaling \(Z\) multiplies the output by
  the scalar norm, with \(p+1\) choices per value.

At these points the gradients of the two forms are
independent. The center form is nonsingular off zero,
and dotting their gradients with the input gives \(0,2x\).
All lifts to fixed higher digits of the two targets are
therefore equally numerous across the admissible lines.
Before specifying \(x\), the \(p^3+p^2-p-1\) nonsingular
points for the center each have equal lift counts.
Consequently deleting all \(p\mid x\) retains fraction
\[
 \frac{(p-1)(p-\chi_p)^2}{p^3+p^2-p-1}
                  =\left(\frac{p-\chi_p}{p+1}\right)^2
\]
of the representation main term.

### Conditioning a row picker on sieve information

Let the observable data be the leading 5,000,000 bits
of each fixed-width draw \(u,v\), together with
\(u,v\bmod C^2\). These include every frozen-prime test
on all slots. The [mean proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
with the [new CRT center](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
continues to compare counts with complete local densities
for every such data class. Use the real box of the given
two prefixes with the same integer progressions restricted
to the observed residues. The odd conditions now fix
\(2y\bmod C_* C^2,\ 2x\bmod45 C^2\); the requisite
common odd modulus is \(3 C_* C^2\). Relative to the
previous proof the boundary margin loses at most
\(5000000+4\cdot2^{20}\) bits, leaving over 1,200,000.
The low binary match and high slope are unchanged after
dividing by the new odd unit.

For the chart orientation, writing the mean proof's
\(\gamma=A_0+(1+\sqrt2)C_0\) gives
\[
 A_0=(b-a+(c+d)\sqrt{-3})/2,\qquad
 C_0=(a+b+(c-d)\sqrt{-3})/2
\]
in its four original coordinates. The common unit
and possible conjugation taking the two residues to
\(1,\omega\bmod2\) depend only on these inputs modulo
four. Then \(Z=(A_0,C_0/\omega)^t\) after that change.
Each map is invertible at odd primes. For each matching
binary low tuple the number of permitted odd classes
is consequently the same. The absolute nonzero-frequency
bound sums over all binary low tuples with arbitrary
interval phases, so it applies with this common odd
multiplicity. Zero local main terms correspond to empty
classes. At positive ones, relative errors below
\(2^{-1800}\) more than suffice for the comparisons.

Thus, for a fixed slot with \(\gcd(x_i,m)=1\), the
integer mass of any specified primitive row in any
such data class is at most
\((1+2^{-512})/R_m\) times its total representation mass.
This uniformity is under counting representations. It
does not assert uniformity of the prime labels.
Over all slots and draws let \(T_{\rm keep}\) count
representations with \(\gcd(x_i,m)=1\). The preceding
product and the unfiltered mean give
\[
        \mathbb E T_{\rm keep}
       \le(1+2^{-512})101576554(R_m/H_m)^2<19172014 .
\]

Suppose a procedure can request contributions from at
most \(b\) distinct primitive rows at each slot, using
these public data, independent coins and earlier filtered
answers. It needs a hit to earn discovery credit. Follow
its path with all replies zero. Until the first hit all
row choices are fixed by the data and coins, so even
allowing arbitrary dependence across slots,
\[
 \Pr(\text{any hit})\le(1+2^{-256})
        \frac{101576554\,b}{R_m}(R_m/H_m)^2
                       <\frac{19172014\,b}{R_m}.
\]
This is below half even for \(b=2^{46929}\). The bound
also applies to stronger replies listing the actual hits
of the requested rows. It leaves open using further
input digits to choose rows, or computing their sum
without visiting them. It does not price unfiltered
side information returned by another oracle.

## Price and checks

The filtered count permits a \(2^{29}\) emission cap
with the [same conditional hypotheses](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md).
Adding back just \(101576553/2^{36}\) of the prior
debit and charging \(19172014/2^{29}\) gives floors
**.50071478** for one quadratic list and **.52799224**
for the cubic method. Every true prime passes this
filter. The original false-mark debit remains sufficient.
An implementation must enforce it before emission to
use this cap. All work including discarded intermediates
and retries still has to fit 180.70372–203.84772 T4-days.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeislines.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeislines.py)
matched 8,048 maps at eleven multipliers in both orders,
7,449 distinct projected rows and 6,852 surviving rows.
There were 8,424 integer hits and 2,296 signed bins,
999 empty. Primitive rows produced 658 hits at labels
sharing a factor with the multiplier. The four complete
field checks at 7, 17, 23 and 73 counted 391,320
nonzero-output tuples. The two lift tests checked 338
fibers. All 396 private binary witnesses passed. Exact
integer comparison put the last tested power-of-two
row exclusion at exponent 46,929, one higher than the
initial bracket. The main run and two scalar checks
used **.84 M4 CPU seconds**, .91 summed wall, peak RSS
30,867,456 bytes. A separate paper check verified the
local counts, orientation and conditioning margins.
