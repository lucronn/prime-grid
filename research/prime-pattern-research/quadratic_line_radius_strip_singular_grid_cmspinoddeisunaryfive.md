# Five simultaneous tests using only diagonal unary products

## Protocol · 2026-12-19

Replace each [adaptive support](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md)
by a single diagonal positive representation count.
Use the freedom to twist by \(\alpha=\chi_8\) at
the positive branch of 13, replacing discriminant
\(-39\) by \(-312\). Attempt \(u^2+78v^2=N\).
At seven try \(u^2+7v^2=N\) and \(3u^2+7v^2=N\).
At eleven try \(u^2+11v^2=4N\) and
\(3u^2+11v^2=2N\). At negative thirteen use
\(u^2+13v^2=2N\). Include the two forms at five
and the original Eisenstein form. Predict that
on \(N=7\bmod24\), coprime to 5005, exactly one
reduced class in each discriminant can have this
residue and its positive count equals half of the
ideal count. Check all classes, parity restrictions
and nonprimitive representations.

If this works, multiply the five counts modulo
three and square to give a one-sided position bit.
Require every prime to give one and every one to
lie in the old joint support. No requirement to
keep composites. Revisit the [sampling bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md)
for this reader. Test whether the ternary signal
can differ from ordinary parity and from existence.
Test omission of the factor four at eleven, omission
of the factor two in the other branches and the
use of the principal class at \(-39\) as negative
controls. Check all \(7\bmod24\) labels below
\(2^{18}\) coprime to 5005, including those that
are real norms, against a small prime sieve,
direct positive-pair counts and local ideal
counts. Verify each of the 16 sign choices and
every reduced class. Reject a false exact identity
on the first failure. Use a small low-priority run.

## One diagonal product per sign

Write \(C_{a,b,h}(N)\) for the number of positive
integer pairs with \(au^2+bv^2=hN\). For
\(N=7\bmod24,\ (N,5005)=1\), each row below has
\[
              2C_{a,b,h}(N)=(1*\chi_\Delta)(N).
\]
The sign column chooses the row at the indicated
prime using \((N/p)\). The identity holds even
if the other row was selected, in which case the
count is zero. Here \([A,B,C]\) means the form
\(Ax^2+Bxy+Cy^2\).

| Test | Sign | \(\Delta\) | \((a,b,h)\) | Selected class | Other reduced classes |
|---|:---:|---:|---|---|---|
| Eisenstein | both | −3 | 4,3,1 | [1,1,1] | none |
| 5 | + | −15 | 1,15,1 | [1,1,4] | [2,1,2] |
| 5 | − | −20 | 1,5,2 | [2,2,3] | [1,0,5] |
| 7 | + | −7 | 1,7,1 | [1,1,2] | none |
| 7 | − | −84 | 3,7,1 | [3,0,7] | [1,0,21], [2,2,11], [5,4,5] |
| 11 | + | −11 | 1,11,4 | [1,1,3] | none |
| 11 | − | −132 | 3,11,2 | [6,6,7] | [1,0,33], [2,2,17], [3,0,11] |
| 13 | + | −312 | 1,78,1 | [1,0,78] | [2,0,39], [3,0,26], [6,0,13] |
| 13 | − | −52 | 1,13,2 | [2,2,7] | [1,0,13] |

These discriminants are fundamental. Enumerate
primitive reduced forms by \(1\le A\le\sqrt{|\Delta|/3}\),
\(|B|\le A\le C=(B^2-\Delta)/(4A)\) integral,
requiring \(B\ge0\) at \(|B|=A\) or \(A=C\).
Substitution of the 24 residues for each coordinate
eliminates every other class for the required norm.
For instance at \(-312\) the first two alternatives
miss one modulo three and the third misses seven
modulo eight.

For a fixed integral ideal \(I\) representing the
form, evaluating the norm on its basis and dividing
by \({\rm N}I\) gives that form. An integral ideal
\(J\) of norm \(N\) in the inverse class gives
the generators of \(IJ\subseteq I\). Conversely
a represented element \(z\in I\) gives the integral
ideal \((z)I^{-1}\). This is valid with common
coordinate factors. Except at \(-3\) there are
two units. Since only one class can represent \(N\),
the signed count is twice the total ideal count.
Use the [Eisenstein unit calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
for \(-3\).

For \(-15,-7\) odd norm forces \(y\) even in
the indicated reduced form. Use \(u=x+y/2,\ v=y/2\).
For \(-20,-11,-132,-52\) take \(u=2x+y,\ v=y\).
The diagonal equation forces equal parities,
so the inverse is integral. At \(-11\) both even
and odd pairs are necessary. The two remaining
forms are diagonal already. A zero coordinate
would violate the nonsquare or coprimality
conditions. Four free signs give the positive count.

At positive thirteen the original character was
\(\chi_{-39}\). Multiplication by \(\alpha=\chi_8\)
gives \(\chi_{-312}\). At physical norms every
prime occurring to odd exponent has \(\alpha(p)=1\).
All other local factors are positive odd numbers
for either character. Thus the twist preserves
joint support, though it can change the integer
count. It resolves a real class obstruction. The
prime 79 misses the principal form for \(-39\)
but is \(1^2+78\cdot1^2\). An independent
prime-researcher checked the six rows for seven,
eleven and thirteen by the reduction inequalities
and the coordinate substitutions.

## One-sided thinning by a ternary coefficient

For each of the five chosen rows the count is
\[
 C_i(N)=[z^{h_iN}]\left(\sum_{u>0}z^{a_i u^2}\right)
                         \left(\sum_{v>0}z^{b_i v^2}\right).
\]
The two unary inputs may be truncated at scaled
summand \(h_i X\), since every target is below
that limit. Only nine distinct products are required
across the whole population. Choices are fixed
per grid. At a physical position let
\[
 W(N)=\prod_{i=1}^5 C_i(N),\qquad
                     T(N)=W(N)^2\bmod3 .
\]
A prime gives \(W=1\). Jointly empty positions
give zero, so pointwise
\[
              [N\text{ prime}]\le T(N)\le[W(N)>0].
\]
The [one-proof sampling bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.md)
use only the lower on grids containing a prime and
the upper on mean occupied positions. They therefore
apply without alteration to \(T\), even if the twist
or reduction removes composites. All five factors
must concern the **same** physical position before
summing across positions. A method that separately
sums the five lists loses this alignment.

There is also a useful integer divisibility. If
\(N\) has \(d\ge2\) distinct primes occurring to odd
exponent and \(W\ne0\), each of these primes must
split for every chosen test. Each contributes an
even factor to every ideal count. Therefore
\[
                          2^{5(d-1)}\mid W(N).
\]
In particular a nonzero product away from the
shape \(P_0 h^2\) is a multiple of 32. This requires
only the five positive counts. No factorization of
a production input is needed to apply the identity.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfive.py) checked 21 reduced
classes and 56,565 diagonal count identities on
6,285 labels. Among the 4,499 real norms, 90
had a repeated prime factor. There were 2,964
jointly occupied labels, 2,880 ternary marks and
2,962 ordinary parity marks. All 2,877 primes
survived the ternary test with every count one,
with at least 170 primes per sign vector. Three
composites also passed. At 8,959 the counts
\((1,3,3,1,3)\) give zero modulo three and odd
ordinary parity. At \(29791=31^3\) all counts
are two, giving a ternary mark with even parity.
The twist changed 18 integer multiplicities.
The principal-class shortcut at \(-39\) missed
717 primes on its branch. Omitting the scale
factor changed 2,179, 1,625, 2,488 and 2,340
counts at \(-20,-11,-132,-52\), respectively.

One low-priority run used .27 M4 CPU seconds,
.29 wall and 32,751,616 bytes peak RSS. These
are exact identity checks on a complete small
range. The cost of extracting even the required
ternary coefficients from the nine large products
at production size remains open.
