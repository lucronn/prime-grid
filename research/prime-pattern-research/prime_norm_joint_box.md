# Same bounded coordinates for every chosen modulus

## Protocol · 2026-12-19

Try to improve the [local rejection test](prime_norm_joint_local.md)
by asking for **one common bounded pair per form**, compatible
with all moduli and agreeing closely with the real target. For a
locally surviving slot allow an adaptive combined modulus \(M\)
supported on primes through \(2^{1024}\), with
\(M\le2^{214000000}\). Both pairs must match the target
modulo \(M\). Require positive coordinates, the original row
congruences, and relative error below \(2^{-1048576}\) in each
real norm. Seek an obstruction valid even in small real boxes
on one side of the true arc.

Use additive Fourier completion and the prime Kloosterman
bound. Derive prime-power estimates directly, including
ramification at two and three, imprimitive frequencies and
the density at zero. Charge all prime divisors of the
combined modulus simultaneously, the harmonic tails and
the smallest allowed label. Reject the obstruction if at
either form the error can reach the main term. Check
whether this also rules out upper and lower approximations
on opposite sides of the conic.

Before pricing, compare direct local solution tables with
their Fourier transforms for every primitive frequency
at powers of 2 and 3 through 512 and primes 5 to 19 and
their squares. Include targets 31, 127, 223 whenever
coprime. Check zero frequency and conductor reduction.
Independently reconstruct box counts by Fourier inversion
and direct enumeration on mixed moduli including powers of
2 and 3, widths on both sides of a period, wrapping
intervals and negative starting coordinates. Include
a nonunit target and an omitted nonzero-frequency
control. Check that a composite can pass both bounded
tests yet have no true positive witness. Validate all
physical margins without constructing a full-size integer.
No learned ranking, physical candidate test or speed claim.

## Result

Suppose \(N\equiv31\bmod96\) is a label with no prime divisor
through \(2^{1024}\). Put \(k=166096420\) and
\[
 w=2^{20},\qquad L=2^{k-w-32},\qquad r=\sqrt{N/7}.
\]
For each permitted combined modulus \(M\), both forms have
simultaneous witnesses modulo \(M\) with each coordinate in
\((r-L,r]\). They also have witnesses with both coordinates
in \((r,r+L]\). The same pair in each form works across all
chosen congruences. The two pairs need only agree on the slot.

Indeed work modulo \(m=\operatorname{lcm}(96,M)\),
so \(\log_2 m\le214000007\) and \((N,m)=1\). We show that
**every** box of \(L\) consecutive integers on each axis
contains a solution modulo \(m\) for either form. For the
two boxes displayed above, the sums of the two coefficients
are both seven. The [lower bound on the
label](prime_row_origin.md) gives \(r>2^{k-16}\), so the
coordinates are positive and each real norm differs from
\(N\) by at most \(14rL+7L^2<N2^{-w}\). The lower box gives
strictly smaller values, since \(N\) is a unit at seven.
The upper box gives strictly larger ones. Even their narrow
windows respect the original individual coordinate clips.
Hence neither one-sided test certifies an exact equality.
The same conclusion holds when both sides are requested.

### Complete Fourier coefficients

Write \(Q(X,Y)=aX^2+bY^2\), where \((a,b)=(4,3)\) or
\((1,6)\). For \(q=p^e\) dividing \(m\) define
\[
 T_q(h,j)=\sum_{\substack{X,Y\bmod q\\Q(X,Y)=N\bmod q}}
                 \exp(2\pi i(hX+jY)/q).
\]
At \(p\ge5\) the zero frequency is \(q(1-(-ab/p)/p)\)
by the field count and nonsingular lifting. At three it is
\(2q\), since each \(Y\) leaves two choices of \(X\).
At two it is between \(q\) and \(4q\). For \(e\ge3\)
every odd value of the coordinate with even coefficient
leaves four odd square roots for the other, and there are
at most four per choice. The first two exponents can be
checked directly.

Write \(v=\min(v_p(h),v_p(j),e)\). We will use
\[
 |T_q(h,j)|\le C_p\sqrt{qp^v},\qquad
 C_p=2\ (p\ge5),\qquad C_p=2^{18}\ (p=2,3).               \tag{1}
\]
The zero frequency already satisfies (1). Otherwise put
\(d=e-v>0\) and divide both frequencies by \(p^v\) to
get a primitive frequency \((H,J)\) at conductor \(p^d\).
At odd primes every solution modulo \(p^d\) has precisely
\(p^v\) lifts, so the smaller sum suffices there.

#### Primes at least five

Expand \(Q=N\) by additive orthogonality modulo \(p^d\).
Only unit multipliers \(t\) contribute, since a translation
by \(p^{d-1}\) cancels the sum in a primitive frequency
coordinate at every nonunit. Complete both quadratic
squares. The unshifted Gauss sums have magnitude
\(p^{d/2}\) and their product is independent of \(t\).
Indeed for \(d\ge2\) each unshifted sum reduces by a
factor \(p\) to the sum at exponent \(d-2\), by summing
over the last digit. At exponent one the dependence is
the quadratic character of \(t\), appearing twice.
After the normalization the remaining sum has the form
\[
  \sum_{t\bmod p^d}^{*}\exp(2\pi i(At+B/t)/p^d),
  \qquad A=-N,\quad p\nmid A .
\]
At \(d=1\) use the [prime Kloosterman bound of
Weil](https://doi.org/10.1073/pnas.34.5.204), with the
zero-\(B\) case immediate.

For \(d=2j\ge2\), expand at a unit \(x\bmod p^j\) by
putting \(t=x+p^j y\). The sum on \(y\) vanishes unless
\(Ax^2=B\bmod p^j\). There are at most two unit roots,
each contributing at most \(p^j\). For \(d=2j+1\ge3\)
use the same expansion with \(y\bmod p^{j+1}\).
The terms of positive degree are
\[
 p^j(A-B/x^2)y+p^{2j}B y^2/x^3\bmod p^{2j+1}.
\]
The digits above the first in \(y\) force the same root
condition, in particular \(p\nmid B\) when any term
survives. The remaining quadratic sum has size \(\sqrt p\)
with multiplicity \(p^j\). This proves (1) for all
unramified powers.

#### Two and three

Order the coordinates so \(p\nmid a\) and \(p^\nu\Vert b\),
where \(1\le\nu\le2\). Every solution has \(X\) a unit.
For \(d<8\) the trivial \(4q\) bound suffices. For \(p=2\),
\(v>0\), retain only the pairs modulo \(2^d\) satisfying
\(Q=N\bmod2^{d+1}\). This extra bit is determined by the
pair. Each retained pair has exactly \(2^{v+1}\) lifts
modulo \(2^e\). At the first step all four lifts solve
the next congruence, and exactly two retain the extra
bit for another lift, since toggling the high bit in
the odd coordinate changes \(Q\) by \(2^{d+1}\) modulo
\(2^{d+2}\). Repeat this argument at successive levels.
For \(p=2,\ v=0\) there is no extra bit.

Put \(c=\lceil(d+1)/2\rceil,\ b_0=d-c\ge3\). Group the
pairs modulo \(p^d\) by their residues \((x,y)\) modulo
\(p^c\). The lifts within a group have the form
\((x+p^c U,y+p^c V)\) for \(U,V\bmod p^{b_0}\).
All quadratic terms in the increments vanish even with
the extra bit. The resulting linear restriction, after
dividing by two at the even prime, has at most
\(2p^{b_0}\) solutions. Its coefficient on \(U\) is a
unit. Translation in the tangent direction \((by,-ax)\)
preserves that restriction. Thus a nonzero frequency
contribution requires
\[
                 Hby-Jax=0\bmod p^{b_0}.
\]
This forces \(H\) to be a unit, \(p^\nu\mid J\), and
\(y\) to be a fixed multiple of \(x\bmod p^{b_0-\nu}\).
Substitution into \(Q=N\) determines a unit square for
\(x\) at that precision, or is impossible. At most four
pairs remain there, hence at most
\(4p^{2(c-b_0+\nu)}\le4p^8\) base pairs. Multiplying
by the within-group bound and at most \(2p^v\) original
lifts proves (1), since \(16\cdot3^8<2^{18}\).

### Composite moduli and box count

CRT only rescales the two frequencies by local units.
Writing \(\omega=\omega(m)\), the product of the preceding
bounds gives
\[
 T_m(0,0)\ge m/(\omega+1),\qquad
 |T_m(h,j)|\le2^{36+\omega}\sqrt{m\gcd(h,j,m)} .
\]
For the first inequality order the distinct primes and
use \(p_i\ge i+1\) in \(\prod(1-1/p_i)\).
If \(m\le L\), complete periods give the claim. Otherwise
write \(V_I(h)=m^{-1}\sum_{x\in I}\exp(-2\pi i h x/m)\)
for either integer interval. Then \(V_I(0)=L/m<1\).
Summing the geometric bound over nonzero multiples of
\(g\mid m\) modulo \(m\) gives
\[
 \sum_{h\ne0,\ g\mid h}|V_I(h)|\le(1+\log m)/g .
\]
Apply Fourier inversion, bounding \(\sqrt{\gcd(h,j,m)}\)
by the sum of \(\sqrt g\) over its divisors. Separate
the cases with one and two nonzero frequencies. With
\(U=1+\log m\) the lower bound on the main term and
absolute error upper are respectively
\[
 \frac{L^2}{m(\omega+1)},\qquad
 2^{36+\omega}\sqrt m\,3U^2\sum_{g\mid m}g^{-1/2}.         \tag{2}
\]

For \(P=2^{25}\) charge each prime divisor 25 bits and
refund any deficit at primes below \(P\), even when
absent from the product. Using the 48 units modulo 210
and the four small primes gives \(\pi(x)\le48x/210+52\).
Integrating this bound against \(dx/x\) yields
\[
 25\omega\le214000007+\frac{48P}{210\log 2}+52\cdot25,
 \qquad \omega<9004000 .
\]
Moreover
\[
 \log\sum_{g\mid m}g^{-1/2}
 \le\sum_{i=1}^{\omega}\frac1{\sqrt{i+1}-1}
 \le4+4\sqrt{\omega+1}<20000\log2.
\]
Here use \(1/(\sqrt j-1)\le2/\sqrt j\) from four
onwards. In (2) take \(3U^2<2^{60}\) and
\(\omega+1<2^{24}\). The base-two logarithm of the
ratio of the main lower bound to the error upper
exceeds
\[
 2(k-w-32)-\tfrac32(214000007)-9004000
             -20000-36-60-24=71493.5 .
\]
This proves the bounded simultaneous approximation
statement with slack for both forms. Each individual
coordinate in the displayed boxes already has the
right sign and lies inside its real positivity bound.

## Controls and consequence

The [replay](prime_norm_joint_box.py) checked all 2,016
unit residue cases at the unramified powers and 312
target residues at two and three. All 4,062,222 Fourier
frequencies passed the local bounds, including 524,160
checks of the extra-bit rule and 50,364 smooth lifts.
All 360 mixed-modulus box counts agreed to absolute
tolerance \(10^{-7}\) with direct integer enumeration.
The constant term alone failed 272 times. At the
24 unramified form and prime-power combinations the
primitive solution count at zero differed from the
unit-target formula.

Over a complete 17,017-start period the two slope
controls and two truncation orders gave 128 comparisons.
The step divisible by seven had 2,431 common starts.
Treating slot hits as independent gave 52 erroneous
subset probabilities. The rational six-read bound on
a prime and a short-survivor window in the same row
is below \(6.80\cdot10^{-12}\), using the conservative
exponential estimate in the [local proof](prime_norm_joint_local.md).

For example, \(N=96000031\) has two ordinary points
and no second-form point. In a common lower box of
width 40, \((3671,3667)\) and \((3685,3671)\) give
94,245,631 and 94,436,671. Both are within 3% of
the label and congruent to it modulo 480. The example
exhibits the false positive at reduced precision.

Every root of the [519-request design](prime_norm_saturated_checks.md)
contains a 4,096-slot window. Each slot surviving the
local sieve admits the bounded tests just proved.
Consequently substituting counts of such feasible slots
for the exact capped count still makes the probability
of a successful prime selection below \(2^{-36}\), even
granting free evaluation. This applies to separate
approximation searches for each side of the arc with
one combined modulus per pair in the stated range.
An exact equality check or a smaller prescribed set of
coordinates would require a separate argument.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_joint_box.py
~~~
