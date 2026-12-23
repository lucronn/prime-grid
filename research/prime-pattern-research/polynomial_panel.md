# How much can a polynomial parametrization buy on the five-factor grid?

## Test and scope · 2026-12-21

Can a choice of polynomial increase the residual Bateman–Horn factor
by the [earlier 10× threshold](polynomial.md#protocol--2026-12-16)?
Use the same cutoff \(B=234858361249\cdot2^{44}\) on both sides,
just above \(2^{81.773}\) in the
[fixed grid calculation](gfn_aligned_octet_quota.md#quota-at-81773-bits).
For \(r_f(q)\) roots modulo q, the observable is
\[
 C_f(B)=\prod_{q>B}\frac{1-r_f(q)/q}{1-1/q}.
\]
Compare \(f_0(X)=1+(512X)^n,\ n=2^{21}\), with
\(f=f_0\circ G\), irreducible over the rationals, for a polynomial G
of degree \(k\ge1\). The inputs are distinct integers and the sampled
outputs of G must lie in the [actual range of S](gfn_aligned_octet_quota.md#proof-and-survivor-checks).
The estimates are uniform in the coefficients and choice of inputs.

| G and sample requirements | Degree cap | Upper bound on \(C_f(B)/C_{f_0}(B)\) |
| --- | ---: | ---: |
| Integral affine, at least two samples | 1 | \(1+5.076\cdot10^{-19}\) |
| Integral, at least \(k+1\) samples | 46 | 1.008562802819 |
| Integral, at least \(\max(k+1,1600003)\) samples | 7 | 1.001165340035 |
| Integer-valued on all integers, at least \(\max(3k+1,1600003)\) samples | 8 | 1.001446821941 |

The degree and affine bounds are unconditional. The other Euler
product bounds assume GRH for the indicated number fields and
\(\mathbb Q\). All reject 10× through this mechanism. The sample
threshold uses the [nominal primary quota](gfn_aligned_octet_moment.md#shortage-and-matched-prices).
Distinct candidate supply requires distinct outputs as well.
When these outputs belong to the actual five-factor grid, a
[congruence argument](polynomial_grid.md#residual-root-counts)
forces an affine map and exact equality of all residual local
factors at either quota under the stated degree requirements.

Predicting actual prime probabilities requires a separate heuristic.
In particular the ratio of complete-period sieve survival to realized
survival on a selected finite set can change. A ranking within one
fixed panel can also change while all of its complete-period factors
stay the same. The last experiment tests the converse failure.

## Small values bound the height after translation

Let \(P\in\mathbb Q[X]\) have degree d and \(|P(x_i)|\le Y\)
at \(d+1\) distinct integers. For \(D_i=\prod_{j\ne i}|x_i-x_j|\)
choose an index a minimizing \(D_a\). Each Lagrange basis polynomial
after translation by \(x_a\) has coefficient 1-norm at most
\[
 \frac{\prod_{j\ne i}(1+|x_a-x_j|)}{D_i}
 \le \prod_{j\ne a}\left(1+\frac1{|x_a-x_j|}\right)
 \le (d+1)^2 .
\]
The first inequality uses \(D_a\le D_i\) and the omitted numerator
factor is at least one. On each side of \(x_a\), the j-th nearest
integer is at distance at least j, so each side telescopes.
Consequently the translated height is at most \(Y(d+1)^3\).
Translation preserves the local root counts. If P is integer-valued
on all integers then \(d!P\) is integral by the binomial basis.

Now take M ordered inputs, \(M\ge d+1\), and choose every
\(h=\lfloor(M-1)/d\rfloor\)-th input starting at the first.
The selected \(D_i\) satisfy \(D_i\ge h^d i!(d-i)!\) with zero-based
indices. When the sample values lie in an interval of width W, subtract
its midpoint before bounding the leading coefficient. Lagrange gives
\[
 |[X^d]P|\le\frac{W2^{d-1}}{h^d d!}.
\]
For integral P this forces \(h^d d!\le W2^{d-1}\).
For globally integer-valued P the necessary condition is
\(h^d\le W2^{d-1}\).

For G the endpoints are
\[
 L=942856071999328764754674892209731916905054209,\quad
 U=1136119556520794264209259743558914178603810817.
\]
Use \(W=U-L\), \(Y=2^{150}>U\). Even the weaker inequality
\(k!\le2^{150+k}\) fails at 47 and all larger k. For integer-valued
G with \(M\ge3k+1\), \(h\ge3\) and \(3^{256}>W2^{255}\)
eliminate \(k\ge256\). Checking the remaining integers yields the
table. At all 5,312,089 samples the integer-valued cap falls to seven.
With integral affine \(G=aX+b\) we have \(0<|a|\le W<B^2\).
At most one prime \(q>B\) divides a. At every other q substitution
permutes the residues. A fixed divisor makes the ratio zero, and the
largest possible increase is \(n/(B-n)\) above one.

## The smaller relative discriminant

Put \(c=1\) for an integral G and \(c=k!\) for an integer-valued G.
Translate as above and put \(H=512cG\), an integral polynomial with
leading coefficient a. Use \(H^n+c^n\) after clearing the denominator.
For each relevant \(q>B\) this preserves all roots. If \(\alpha\)
is a root then \(\zeta=H(\alpha)/c\) is primitive of order \(2n\).
Write \(K=\mathbb Q(\zeta)\), \(E=\mathbb Q(\alpha)\). The assumed
irreducibility gives \([E:K]=k\), \([K:\mathbb Q]=n\).

First check the content of \(H^n+c^n\). If a prime \(q>B\)
divides every coefficient, the local numerator is zero and
every upper bound on the residual product follows immediately.
Use the absolute log estimates below only after excluding this
case. All remaining reductions at \(q>B\) have at most \(nk\)
roots, even at primes where the degree drops.

Over K use \(P=H-c\zeta\) as defining polynomial. The
[integral lattice argument](polynomial.md#conditional-bound) applies
over the integers of K at every finite place. The relative field
discriminant therefore divides the discriminant of P. For every
embedding of K its coefficients have magnitude at most
\[
 A=c\big(512(k+1)^3 2^{150}+1\big).
\]
The Sylvester determinant of P and its derivative bounds the absolute
norm of \(a\,\mathrm{disc}(P)\) by \(\exp(V)\), where
\[
 V=n(2k-1)\log(k(k+1)A).
\]
The absolute cyclotomic discriminant is \(n^n\). By the tower formula
we can take \(D=kn\log n+V\) for the log discriminant of E.

For an exceptional prime budget take \(J=\log(2c)+V\). Indeed, away
from \(2ca\) the roots of \(Z^n+c^n\) are distinct and nonzero.
The reductions of the conjugates of P have disjoint roots and their
product is \(H^n+c^n\). A multiple root would divide a conjugate
resultant already charged in V. The same resultant norm includes
every prime dividing a. Away from these primes the polynomial has
full degree and separable reduction, so degree-one prime ideals count
precisely the roots.

Apply the [prime ideal tail estimate](polynomial.md#conditional-bound)
directly at B with degree \(nk\), D and J. For the control use degree n,
\(D=n\log n,\ J=0\) by invertible scaling at odd primes. The bound on
\(|\log C_{f_0}(B)|\) is .000020217162. For the three nonlinear rows
in table order the bounds on \(|\log C_f(B)|\) are .008469886574,
.001143766437 and .001424514511. The replay adds the unrounded log
errors and applies \(\exp(x)\le1/(1-x)\). It uses exact rational
intervals and a downward integer square root. This controls a choice
among arbitrarily many such polynomials without a multiple-test penalty.

## General univariate polynomials

For a separate comparison suppose f itself has d+1 sampled integer
arguments with \(|f(x_i)|\le 2^{340000000}\), and is irreducible.
For integral f we have \(d!\le2^{340000000+d}\), hence \(d<2^{24}\)
since \(d!/2^d\ge(d/(2e))^d>2^{21d}\) at and above \(2^{24}\).
For globally integer-valued f use the indicated degree caps and clear
\(d!\). For \(d<B\) clearing the denominator preserves the residual
roots. A prime in the residual interval dividing every coefficient
makes the product zero. Otherwise take the primitive part.

Use the translated height bound, including \(d!\le d^d\) when needed,
in the [general resultant and intermediate cutoff bound](polynomial.md#conditional-bound).
These are absolute ceilings for \(C_f(B)\), conditional on the same
GRH assumptions. The cutoffs were selected for the numerical bounds.

| Class | Intermediate cutoff | Absolute ceiling |
| --- | ---: | ---: |
| Integral with d+1 bounded values, no prior height or degree cap | \(2^{114}\) | 1.440493313816 |
| Integer-valued, d at most 5,312,088 | \(2^{112}\) | 1.408797697222 |
| Integer-valued, d at most \(2^{80}\) | \(2^{346}\) | 4.261909452248 |

## Counterexample when the panel is too short

Use precisely the M = 5,312,089 distinct grid inputs \(S_i\).
Let \(W(X)=X\prod_i(X-S_i)\) and
\[
 f_u(X)=f_0(X)+2uW(X).
\]
Every odd u gives an irreducible polynomial. Its reciprocal is
Eisenstein at two since \(M+1>n\), the constant coefficient of
\(f_u\) is one, and its leading coefficient is \(2u\).
All samples, all sieve histories and all primality labels coincide.
The anchor at zero also forbids any fixed prime divisor.

Choose any finite set of primes \(B<q\le T\). For each q, at every
residue where W is nonzero exactly one value of u modulo q would make
\(f_u\) zero. Since W vanishes at zero there are at most \(q-1\)
forbidden values. Use CRT to choose a single odd u avoiding all of
them at every requested q. The only roots left are sampled residues
already forced by \(q\mid f_0(S_i)\). Write \(A_0=\prod_i f_0(S_i)\).
Each such residue consumes at least one prime multiplicity in \(A_0\).
Thus for a complete finite interval
\[
 1-\prod_{B<q\le T}(1-r_{f_u}(q)/q)
 \le\sum_{B<q\le T}r_{f_u}(q)/q
 \le\frac{\log A_0}{B\log B}
 < 5.346\cdot10^{-12}.
\]
As T grows the reciprocal denominator of the finite product is
unbounded, yet this change in parametrization has exactly zero effect
on the candidates. The construction changes u with T and gives no
bound on the infinite tail of that polynomial. Explicit CRT would
process every prime in the interval and a modulus of order T bits.
It is an identifiability check, with no search savings.

## Cost and reproduction

The [replay](polynomial_panel.py) expands 3,810 translated Lagrange
basis polynomials, including nodes separated by \(10^{12}\), and
checks 354 quadratic relative discriminants against direct simultaneous
roots, including 11 repeated-root cases. A toy sparse control uses
\(1+(2X)^4\) at inputs zero through five. One odd CRT coefficient
reduced 24 roots to exactly three mandatory roots across 25 primes in
\((13,127]\). Six primes changed, and all six sampled values agreed.
Any extra root, sample mismatch or failed basis bound rejects the
corresponding check. An initial assertion expected the integer-valued
cap eight also at the largest panel, where the calculation gives seven.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B polynomial_panel.py
~~~

The final Apple M4 run used .08 CPU and .16 wall seconds, peak RSS
18,219,008 bytes. Including pilots, .27 CPU and .42 wall seconds,
peak 19,709,952 bytes. No feature training, inference, target labels,
cloud or GPU use. The checks reuse the earlier prime ideal estimate.
An independent review identified the zero-content-factor case
handled above. Direct numerical evaluation at degrees 7, 8 and
46 gave respective ceilings 1.001109, 1.001378 and 1.008114
rounded upward, within the rational bounds.

For scale, give 15 jobs free screening and verification, treat the
[nominal floor](gfn_aligned_octet_price.md#supply-and-quotas) as the
actual marginal rate at a generous 82 bits, and scale it by the
largest integral relative factor. The union bound in that scenario
is .000006631229. A floor alone cannot upper-bound actual odds.
No measured enrichment earns a reduction in the
[114,975.848 T4-year projection](gfn_aligned_octet_ring.md#required-native-improvement)
at .5000883668069 with .62 late screening, recovery, proof and replay.
The next discriminating test for a proposed local predictor is whether
its advantage survives changes of the polynomial away from the sampled
inputs, with the same realized sieve masks on both sides.
