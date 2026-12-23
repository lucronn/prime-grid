# A lower bound on a prime squarefree kernel

## Protocol · December 21, 2026

The [raw interval census](gfn_theta_raw_square.md) excluded
all small square divisors below the 32-bit prime limit.
Try to remove the need for a large-square probability law on
the rows with a known first strike. For \(N=X^2+1\), a
positive ordinary circle parity on a composite forces
\(N=qY^2\) with q prime. Predict the 2-adic order of X
equals that of the real part of the least negative Pell
unit at q. Test whether a regulator bound contradicts that
order on the shift-48 family through at least 32 bits.
Determine a stronger explicit threshold if possible.

Check all 44 early progression primes by the period of
\(\sqrt q\), reducing their convergents modulo \(2^{64}\).
Require every odd-period numerator to have a nonzero residue
and the correct signed norm. Check the valuation under odd
powers through 15. Include small actual controls from
\(8\le X\le65536\) in steps of eight. For \(q=17,41,73,89,97\)
test every \(X^2+1=qY^2\) by direct division and require a
counterexample to applying the same conclusion to a squared
prime divisor in place of the kernel. Include the first five
primes as design and hold the 44 columns for transfer. Stop
at any false exclusion or if tiny checks exceed .6 M4 CPU
seconds. No additional physical orbit scans.

## Prime core and Pell depth

Use \(L=2^{22},\ X=(2^{48}D)^{L/2}\) with D odd, so
\(h=\nu_2(X)=48\cdot2^{21}=100663296\). Every prime
divisor q of \(N=X^2+1\) is one modulo \(2L\) by the
order of \(2^{48}D\). Since N lies strictly between
successive squares, a positive [ordinary parity](gfn_theta_sparse_gate.md#a-screen-charged-only-on-parity-positives)
\(O=\tau(N)/2\bmod2=1\) implies a unique prime q
with odd exponent, and \(N=qY^2\).

Write \(\epsilon=A+B\sqrt q>1\) for the fundamental unit
of \(\mathbb Q(\sqrt q)\), taken positive in the displayed
embedding. Because \(q=1\bmod8\), every unit in the full
integer ring has integral coordinates. Indeed, with odd
numerators a,b over denominator two the norm would require
\(a^2-qb^2=\pm4\), impossible modulo eight. The unit
\(X+Y\sqrt q>1\) of norm minus one therefore equals
\(\epsilon^n\) with n positive odd and \(\epsilon\)
of norm minus one. Both A and B are positive. The norm
identity modulo four gives A even and B odd. In the real
part of the binomial expansion, divide by A. The term
\(n(qB^2)^{(n-1)/2}\) is odd and every other term has a
factor \(A^2\). Hence
\[
      \nu_2(X)=\nu_2(A),\qquad
      2^h\le A<\epsilon.
\]

A first bound follows from Dirichlet's real quadratic class
number formula. The field discriminant is q. With ordinary
class number \(h_K\ge1\) and primitive quadratic character
\(\chi=(\,\cdot\,/q)\),
\[
  2h_K\log\epsilon=\sqrt q\,L(1,\chi).
\]
After one full period the partial sums of the remaining
character have absolute value at most q. Partial summation
gives \(L(1,\chi)\le H_q+1\le\log q+2\). Therefore
\(q<2^{44}\) implies
\(\log_2\epsilon<2^{21}(44+2/\log 2)<h\).

## Extending the bound through 46 bits

The following short estimate suffices for an additional
factor four. Use the even quadratic character and define
\[
  S(t)=\sum_{j\ge1}\chi(j)e^{-\pi j^2t/q},\qquad
  T(v)=\sum_{j\ge1}e^{-\pi j^2v}.
\]
Poisson summation in residue classes modulo q gives
\(S(t)=t^{-1/2}S(1/t)\) by the quadratic Gauss sum at
\(q=1\bmod4\). The Mellin identity, split at one, is
\[
 \sqrt q\,L(1,\chi)
   =\int_1^\infty S(t)\left(t^{-1/2}+t^{-1}\right)dt.
\]
It follows first with exponent \(s/2-1\) for \(s>1\),
including the factor \((q/\pi)^{s/2}\Gamma(s/2)\).
Exponential convergence at each end after reflection
permits the limit at one.

Bound \(|S(t)|\le T(t/q)\le\frac12\sqrt{q/t}\) by the
decreasing Gaussian integral. Thus the term with \(t^{-1}\)
costs at most \(\sqrt q\). For the other term divide by
\(\sqrt q\), substitute \(v=t/q\), and use
\(T(v)=\tfrac12(v^{-1/2}-1)+v^{-1/2}T(1/v)\) up to one.
The resulting upper bound is
\[
 \int_{1/q}^\infty T(v)v^{-1/2}\,dv
 =\tfrac12\log q-1+q^{-1/2}
   +\int_1^q T(u)\frac{du}{u}
   +\int_1^\infty T(u)\frac{du}{\sqrt u}.
\]
The two last integrals total at most
\(2\int_1^\infty T(u)\,du\le2/(\pi(e^\pi-1))<2/57\).
Since \(q>2^{23}\), this yields
\(L(1,\chi)<\tfrac12\log q+.04\). For \(q<2^{46}\)
we obtain the contradiction
\[
 \log_2\epsilon<2^{22}(23+.04/\log 2)
       <24\cdot2^{22}=h .
\]
Consequently **a positive ordinary bit forces every prime
divisor below \(2^{46}\) to have even multiplicity**.
Combining this with the two verified square censuses, every
raw row with a divisor below \(2^{32}\) has O zero. Such
rows contribute zero to any linear aggregate, irrespective
of weights and duplicate representations. On an aggregate
of the original clipped products, this permits omitting the
first-strike mask. The duplicate and perfect-power choices
still need accounting. On the entire raw interval there
remain additional unscreened rows outside the original
product supply.

A square divisor can have even multiplicity at any of these
depths above the audited cutoff. This theorem therefore
removes the extra risk law for known first-strike rows only.
The risk model for surviving rows and the cost of computing
their aggregate remain open. No direct improvement to the
50% discovery price is credited.

## Independent check

The [continued-fraction check](gfn_theta_raw_tail.cpp) uses
the classical negative Pell period theorem. An odd period
of length n for \(\sqrt q\) gives the least negative-norm
solution at convergent \(n-1\). The partial quotient
recurrence uses ordinary integers, with only the numerator
and denominator of the convergents reduced modulo \(2^{64}\).
Every reported numerator was nonzero modulo that modulus,
so the valuations are exact.

The five design primes supplied 40,960 small comparisons,
one true kernel occurrence and 16 false exclusions if a
squared prime were used instead. For example
\(5240^2+1=17^2\cdot95009\) has O one and
\(\nu_2(5240)=3>\nu_2(4)=2\) for the unit at 17.
All 44 progression primes had odd periods. The lengths
totaled 1,537,554 with maximum 92,201. The respective counts
at depths 2, 3, 4, 5, 6, 7 were **23, 13, 3, 2, 2, 1**.
Each of 392 odd powers through 15 across the 49 primes
preserved its corresponding depth. This verifies the
32-bit obstruction independently of the analytic estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O2 -std=c++17 -Wall -Wextra gfn_theta_raw_tail.cpp -o /tmp/gfn_theta_raw_tail
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn_theta_raw_tail
~~~

On one Apple M4 thread the build and run used .29 CPU and
.45 elapsed seconds together, with peak RSS 52,576,256
bytes in compilation. The check itself took .01 CPU seconds
and 1,490,944 bytes. No physical prime tests or further
full-orbit scans.
