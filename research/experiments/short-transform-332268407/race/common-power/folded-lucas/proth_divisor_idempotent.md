# Two counts with a uniform error bound for the fixed candidates

Two solution counts over the original product \(P\) can locate up to
two primes. The chance of a misleading result is below \(2^{-83}\)
over a fresh, uniformly sampled auxiliary prime. This bound holds for
the actual list under any factorization. It requires no distribution
assumption on the candidates. The remaining cost is evaluating the
counts on the unknown prime components of \(P\).

Two implementations agreed on the contribution of all 401 previously
tested primes at one fixed auxiliary prime. Across the full list they
account for 70,720,368 prime factors counted with multiplicity. Of the
401 primes, 330 divide several labels and just three divide exactly
one label. The experiment reuses the [earlier sieve](proth_divisor_recurrence.md).
[Replay](proth_divisor_idempotent.py) · [An exact alternative](proth_divisor_derivative.md)

## The local choice encoded in a global ring

Use the [26 specified primes](proth_divisor_order.md), \(m=332192816\),
\(B=2^m\), \(N=2^{26}\), \(h_j=\prod_{i:\,j_i=1}p_i\),
\(n_j=1+B h_j\), \(P=\prod_j n_j\). Take a prime
\(2^{160}\le \ell<2^{161}\) and let \(u\) be the positive
representative of \(-B\bmod\ell^3\). For \(t=0,2^{27}\), let
\(C_t\) be the following number of solutions modulo \(P\).

* Use \(e^2=e\) and a free coordinate \(y\) with \(ey=0\).
* Use 26 label bits \(b_i^2=b_i=eb_i\) and impose
  \[
       e\left(1+B\prod_i(1+(p_i-1)b_i)\right)=0.
  \]
* On the \(e=0\) branch set all auxiliary bits to zero. On the
  \(e=1\) branch with label \(j\), give the auxiliary bits exactly
  \(u h_j-1+\ell(1+t j)\) choices.

These are polynomial equations over a single ring. Binary gates
can use \(xy,1-x,x+y-xy\) for AND, NOT and OR. Use uniquely determined
gate outputs, set all unused inputs to zero and encode each choice
by one binary word below a fixed bound. The first menu has \(u\)
choices and independently \(p_i\) choices for each selected bit.
The second menu has \(\ell-1\) choices. When \(t=2^{27}\), allow
an extra menu of size \(\ell\,2^{27+i}\) for each selected bit.
Their disjoint union has the required size. The ring can select
different branches, bits and words at different prime powers.

For \(R=r^a\parallel P\), the only local idempotents are 0 and 1.
The default \(e=0\) gives \(R\) choices of \(y\). The other branch
has \(y=0\) and exists only when \(R\mid n_j\). At most one label
can satisfy this since \(a=\sum_i v_r(n_i)\). A prime dividing two
labels always uses the default. By CRT,
\[
 C_t\equiv\prod_{R=r^a\parallel P}
 \begin{cases}
 R-n_j+\ell(1+t j)&R\mid n_j,\\
 R&\text{otherwise}
 \end{cases}
 \pmod{\ell^3}.
\]

Equality \(R=n_j\) holds precisely for a prime label. Every \(n_j\)
is 2 modulo 3, excluding squares. If \(n_j=r^a\) for odd \(a>1\),
then \(v_2(r-1)=m\), forcing \(r>2^m\) and \(r^a>n_j\).
A prime label cannot divide another label, since it would divide the
nonzero difference of their multipliers, smaller than \(B\).

## Decoding

The bad auxiliary primes divide at least one nonzero local constant
\(R-n_j\) or \(R\) above. Outside this event each prime label contributes
valuation one and every other component valuation zero to both counts.
Two zeros modulo \(\ell^3\) mean at least three hits. For \(a\le2\)
hits the common valuation is \(a\). Divide both residues by \(\ell^a\)
before taking their ratio modulo \(\ell\). The common nonzero factor
cancels, giving
\[
 \frac{C_{2^{27}}/\ell^a}{C_0/\ell^a}
   \equiv\prod_{j:\ n_j\ {\rm prime}}(1+2^{27}j)\pmod\ell .
\]
The product is below \(2^{106}\). For two labels its digits starting at
bits 27 and 54 give their sum and product exactly. For one label the
first digit suffices. Valuation separates label zero from no hits.
For larger counts restrict the label bits to smaller subfamilies.
Keeping \(P\) fixed makes an excluded component use the default, so
one random prime works throughout if it also avoids the factors of \(P\).
Each proposed prime needs a Proth proof and independent verification.

## Probability of a bad auxiliary prime

Write \(U=m+3225=332196041\) and \(D=NU\), so \(\log_2P<D\).
Let \(b\) denote the number of different prime divisors of \(P\).
An upper bound on the product of all possible bad factors, including
default choices after restrictions, is \(P\,2^{Ub}\).

For the numerical estimate use \(x/\log x<\pi(x)<1.25506x/\log x\)
for \(x\ge17\). Thus the \(i\)-th prime exceeds \(17i\) for \(i>2^{32}\).
If \(a=b-2^{32}\ge2^{48}\), then \(P\ge17^a a!>(17a/e)^a>2^{50a}\).
Consequently \(b<2^{32}+D/50\), also valid for smaller \(a\).
This gives \(D+Ub<2^{77}\). The same bounds give more than \(2^{160}/160\)
primes in the chosen interval, since
\(2/161-1.25506/160>\log(2)/160\). Fewer than \(2^{77}/160\) of them
can divide that product, proving the claim.
[Rosser and Schoenfeld, Corollary 1](https://doi.org/10.1215/ijm/1255631807)

## What can be calculated now

The small-ring implementation enumerates idempotents directly. To add
two menus, combine their support masks \(e,f\) only when \(ef=0\),
placing the result on \(e+f\). Binary doubling builds a menu of size
\(c\) in \(O(\log c)\) such convolutions. The free coordinate contributes
\(\gcd(e,P)\) on the combined support. This passed 41 direct comparisons.
A second path using the prime powers passed 1,041 grouped Proth controls,
including 32 with at least three hits, and 1,541 planted sets checked
the decoder. Independent enumeration passed 12 other toy groups.
A deliberate collision at \(n=65,\ell=3\) gave two residues of 12
modulo 27 and a false hit that failed the Proth check.

The [lcm bound](proth_divisor_eliminate.md) implies at least
\[
 \left\lfloor\frac{mN-649\cdot3^{26}}{U}\right\rfloor+1
 =62,142,257
\]
distinct prime components, since each prime power in the lcm is below
\(2^U\). Enumerating all idempotents would therefore require at least
\(2^{62142257}\) masks. Even the 23,671,234 unresolved labels alone
give an exponent of at least 18,705,049 for this approach.

At the prize exponent the replay instead splits the multipliers into
two lists of 8,192. For each trial prime it counts \(r^i\mid n_j\)
using the two lists modulo \(r^i\), stopping at zero. The counts summed
over the 401 primes for powers one through seven were 69,061,022,
1,578,921, 75,499, 4,583, 325, 17 and 1. The three unique matches were

| Prime | Label | Exponent |
|---:|---:|---:|
| 22,996,651 | 48,203,251 | 1 |
| 32,234,893 | 48,082,731 | 1 |
| 47,763,361 | 40,843,046 | 1 |

At the fixed replay prime \(2^{160}+7\), both partial products reduced
to \(205355156524287033084338668134504035282024646131\bmod\ell\).
Independent 13+13 and 12+14 splits agreed on both residues modulo
\(\ell^3\). The complete replay took about 2.4 low-priority CPU seconds.
The unmeasured work is the rest of the product, including the unknown
cofactors of previously eliminated labels.

## Why an unrestricted counter would also help with factoring

Allow a singleton \(n=1+Bh\), an arbitrary odd output base \(d=pq\)
for distinct primes \(5\le p<q\), and the first menu with \(t=0\).
Take \(m\) even, \(B=2^m>18d\). Choose \(0<h_0<6d\) with
\(h_0\equiv-B^{-1}\bmod d,\ h_0\equiv1\bmod6\).
For \(h=h_0+6di,\ i=0,1,2\), \(n=dk\) and the three values of
\(k\bmod d\) are distinct. Take one outside \(0,1\bmod d\).
Any nontrivial gcd of \(k\) or \(k-1\) with \(d\) gives a factor.

Otherwise the local count is \(R+d(1-k)\bmod d^2\).
Expanding the product gives
\[
 C_0\equiv dk+d(1-k)k(p+q)\pmod{d^2}.
\]
Only \(R=p,q\) survive the linear term since all other \(n/R\)
are multiples of \(d\). Thus one count gives \(p+q\bmod d\), which
equals the ordinary sum. The replay recovered all 78 test semiprimes,
65 via simulated counts and 13 by gcd. This reduction uses variable
multipliers and a composite output base. Specialized methods for the
fixed family or just the leading-digit ratio remain open.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_idempotent.py
