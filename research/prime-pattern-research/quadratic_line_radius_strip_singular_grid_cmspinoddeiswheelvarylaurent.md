# A common Laurent coefficient and the cost of shared factors

## Protocol · 2026-12-19

Use the [forced coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
for dyadic \(J\). Put \(u=8J^2\), \(m=u+17\),
\(X_N=X(q^N)\). Try replacing the whole dilation sum by
\[
           \operatorname{CT}\frac{X^7}{X_N^{17}}
                     \left(\frac{X^3}{X_N}\right)^u.         \tag{1}
\]
Use a literal Laurent series and also move the power to
a section of the first factor, retaining all negative
indices. For \(J=1,2,4\), test \(N=7+24i,\ 0\le i<32\)
against the full Hecke rule and the unscaled positive
conic. Include a common divisor and a term whose omission
changes the answer. Test the difference of two successive
levels through the fourth-power map. Charge every missing
divisor term. Reject the coprime or corrected identity on
any discrepancy. Avoid assuming that an uncorrected
constant term is valid outside its proved range.

For the physical wheel identify possible common factors
of active scales at \(J=1,2,\ldots,128\) by generating just
the small inverse Euler mask and using trial division or
a sieve of scales. Check when a row-level divisibility
test suffices and when exact position data are required.
Use toy signed rows with forced inert prime divisibility
to check the selector. Bound all inputs that must be read
after this change, including the cost of the remaining
constant term. No production-size arithmetic.

## Exact formula and binary section

Let \(D_J=(J^2+2)/3\) and \(a_k=[z^k]E(z)^{-17}\).
Write \(H_J=X^{7+24J^2}\), and call (1) \(F_J(N)\).
The numerator of (1) is \(H_J\). The inverse denominator
is \(q^{-mN}E(q^{24N})^{-m}\). Since \(u\) is dyadic,
\(E(z)^{-u}=E(z^u)^{-1}\), contributing just one through
degree \(D_J<u\). No later terms have negative enough
degree to enter this constant term. Thus
\[
 F_J(N)=\sum_{t=0}^{D_J}a_{D_J-t}
                  [q^{(1+24t)N}]H_J .
\]
By the [forced dual block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
and [Hecke coefficient rule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md),
the full answer at every \(N=7\bmod24\) is
\[
 [q^N]X^7=F_J(N)+
 \sum_{t=0}^{D_J} a_{D_J-t}
 \sum_{\substack{d\mid(N,1+24t)\\d>1}}
       [q^{(1+24t)N/d^2}]H_J .                               \tag{2}
\]
In particular (1) alone is exact when no active multiplier
shares a factor with \(N\). At \(J=1,N=55\) the scale 25
needs the extra coefficient of \(H_1\) at 55, which is one.
Both 5 and 11 in this toy input are excluded by the wheel.

Write \(A_N=X^7/X_N^{17},\ B_N=X^3/X_N\). For \(U\) the
even section taking coefficient \(2k\) to \(k\), including
negative \(k\), Frobenius gives
\[
 F_J(N)=\operatorname{CT}\big[(U^{\log_2 u}A_N)B_N\big],\qquad
 F_J(N)+F_{2J}(N)=
       \operatorname{CT}\big[(U^{\log_2 u}A_N)(B_N+B_N^4)\big]. \tag{3}
\]
The second expression vanishes for inputs coprime at both
levels. This compares two equal answers there. It does
not give either one in isolation.

There is no need to expand the denominator of \(B_N\).
The lowest exponent of \(A_N\) is \(7-17N\), so only
degrees of \(B_N\) through \((17N-7)/u\) enter. But
\(B_N=q^{-N}X^3/E(q^{24N})\), whose first nonconstant
denominator contribution begins at \(23N+3\), above that
cutoff for every \(u\ge8\). Jacobi's cube therefore gives
the precise remaining sum
\[
 F_J(N)=\sum_{\substack{s>0\ {\rm odd}\\3us^2\le mN-7}}
           [q^{N-3s^2}]\,U^{\log_2 u}A_N .                   \tag{4}
\]
There are \(\sqrt{(mN-7)/(3u)}/2+O(1)\) slots here.
Even at the largest \(u\) the count is of order \(\sqrt N\).
Further expanding the section as ordinary conic requests
recovers exactly the [large support](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md).
A useful improvement must sum (4) implicitly or obtain
the one required coefficient by another method.

## Which rows have a clean constant term?

The actual inputs satisfy \(N=h^2-2t^2\). At \(J\le16\)
all scales are at most 2,065. A prime scale splits in
the real quadratic field since it is one modulo eight.
Every prime factor of a composite scale is at most
\(2065/5<1024\). In either case the wheel guarantees
coprimality. The optimized witness at \(J=32\) in the
[scale table](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md) has maximum index
3,529 and the same guarantee by \(3529/5<1024\).
That witness differs from the single Laurent expression.

For (1) through \(J=128\), \(m\le131089\).
Every possible common prime is inert in the real field
and exceeds 1,024. It occurs just once in the scale and
is the only possible common prime of that scale, since
\(1024^2>131089\). Such a prime divides \(N\) precisely
when it divides **both** \(h,t\), by nonsquareness of two.
Precompute the list of active primes. A height avoiding
them all certifies the whole row, for example by reducing
the height modulo their product and taking one gcd.
A height divisible by \(p\) requires looking at
\(t=t_0+iS\). The hit indices are one progression
\(i=-t_0/S\bmod p\) for a unit stride. If \(p\mid S\),
all indices hit or none do, according to \(t_0\bmod p\).
Intersect with the actual clip. Charge these reductions,
the common-divisor terms in (2) at each hit, or the use
of a clean smaller \(J\) on the affected row. Choosing
16 throughout already avoids this work.

## Exact controls

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.py) computed literal
Euler products, formal reciprocal series, sections and
independent positive-pair counts. All 96 corrected answers
agreed. The raw coefficients equaled the uncorrected
dilation sums. There were 44 extra terms, ten answers
changed by omitting them, first at \(J=1,N=55\).
The section used 98 nonzero products involving negative
degrees of \(A_N\). All 64 fourth-power differences
agreed, ten of them nonzero.

| \(J\) | Active scales | Potential shared primes | Affected scales |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 0 | 0 |
| 2 | 2 | 0 | 0 |
| 4 | 6 | 0 | 0 |
| 8 | 14 | 0 | 0 |
| 16 | 50 | 0 | 0 |
| 32 | 177 | 6 | 6 |
| 64 | 679 | 83 | 83 |
| 128 | 2,688 | 410 | 501 |

At 32 the first potential overlap primes are 1,109,
1,277 and 1,301. The miniature real inert selector
tested 820 signed positions with 14 hits. A height-only
test overcounted 396. This control deliberately permits
small inert primes removed by the actual production wheel.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.py
~~~

On Apple M4 with Python 3.14.6 the run used .35 CPU
seconds, .37 wall seconds, 37,355,520 bytes peak RSS.
The coefficient extraction at production sizes remains
unpriced.
