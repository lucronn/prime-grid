# Can two shifts replace a full Proth residue?

## Protocol · 2026-12-16

Use the [shared population](shared.md), including all 53,352,670
survivors through 97. Set \(h=166096402,\ m=2h,\ u=30j+3,\ k=3u^2\)
and \(N=1+k2^m\) for \(0\le j<2^{27}\). Test the common chain
\(x_t=5^{2^t}\bmod N,\ 0\le t<m\), followed by the exponent \(k\).
Also check what follows for \(g_t=5^{k2^t}\) on a prime input.

Allow a different pair of shifts and signed coefficients at every
step and on every candidate. For bit budget \(B\), a covered state
has a representative \(a2^v+b2^w\) with \(0\le v,w<m\) and
\(|a|,|b|<2^B\), allowing either term to be zero. Predict that
no 48 consecutive common states are covered at \(B=64\), including
on composites. A single valid counterexample rejects that prediction.
Try to strengthen the bound by letting \(B\) grow. Retire literal
two-term storage for full paths if coefficient writes alone exceed
one T4-year at 320 GB/s on the optimistic median number of trials.
Allow free shifts, arithmetic, grouping metadata, screening, proof
overhead and replay for this lower bound. Reprice the experiment
separately using the existing full-test and replay scenario.

Test the following claims before applying them to a cost estimate.

1. In the square of a covered input with a covered output, the
   three source powers must have two nearby exponents on the circle
   modulo \(m\). Test the resulting restriction on the input shifts
   with all one- and two-term signed unit representations at
   \(h=122,\ j=0\). Include both signs and repeated shifts.
2. Test the exact quadratic lift on every matching triple of residues
   using a canonical representation per residue. Also construct
   chains at \(h=514\) and \(j=0,1,7\) using powers of 5, powers of
   \(1+u\sqrt{-3}\), and both nontrivial cube roots of unity.
   The last two roots should give indefinite short descriptions
   when the starting value changes. Compare the lifts to direct
   modular squaring and check their height recurrence.
3. Require independent mathematical review of the lift, the
   nontriviality condition, and the consecutive-state count. This
   is an exact representation question with no labels, fitted
   ranking or selection of a favorable holdout. The binary and
   cyclotomic confirmation sets remain reserved.

### Refinement after the first controls

Test a second bound from the valuations of \(A\) at primes other
than 2 in the Eisenstein ring. Use \(B=64\) and \(8\,000\,000\).
Check whether the exceptional multipliers are confined to
\(10j+1=r^3\). Count these before and after the same sieve. On all
of them try \(\delta=-3r^2\,2^{(m+1)/3}\) as a deliberately different
starting value, predicting 29 consecutive one-term representatives
at the target. Test all 29 identities by direct modular powers at
\(h=514\) as well. Check the Jacobi symbol before treating such a
chain as a possible prime witness.

## Spacing after a square

Write \(k<2^C,\ C=66\) and set

\[
 G=2B+C+3,\qquad \Delta=2(G-1),\qquad H=B+\Delta+C+1.
\]

The square of the input minus the output has at most five terms of
exponents in \([0,2m)\) and absolute coefficient sum below
\(2^{2B+3}\). Omit zero terms. Suppose one source exponent has
circular distance at least \(G\) from every other exponent modulo
\(m\). Subtract its representative in \([0,m)\) from every exponent.
Reduce to \([0,m)\) using \(2^m=-1/k\bmod N\) and multiply by \(k\).
The multipliers are \(-k^2,k,-1\), since the wrap
counts are \(-1,0,1\). Every resulting exponent is at most \(m-G\).
The absolute sum is below

\[
 k^2 2^{2B+3} 2^{m-G}<k2^m<N.
\]

The rotated sum must be zero as an integer. Only its constant term
contributes modulo \(2^G\). Its coefficient has valuation at most
\(2B+1\) since \(k\) is odd, a contradiction.

When both input terms are present the three source exponents are
\(2v,v+w,2w\). If every pair had circular distance greater than
\(\Delta\), each would need a different output neighbor within
\(G-1\), yet only two are available. Thus \(v-w\) or \(2(v-w)\)
is within \(\Delta\) of a multiple of \(m\). In both cases
\(v-w\) is within \(\Delta\) of a multiple of \(h\). A single input
term satisfies the resulting representation directly.

## The common quadratic field

In the Eisenstein integers set \(R=-u\sqrt{-3}\) and
\(\pi=1-2^hR\). Then \(R^2=-k\), the norm of \(\pi\) is \(N\)
and \(2^h=1/R\bmod\pi\). This quotient is the ordinary residue
ring modulo \(N\). Choose an anchor \(0\le s<h\) at one of the
two shifts reduced modulo \(h\), oriented so both exponents are
\(s+d_i+n_i h\), with \(0\le d_i\le\Delta\) and \(n_i\in\{-1,0,1\}\).
One offset is zero. Every covered state with a covered successor
therefore satisfies

\[
 x=2^s A/R\bmod\pi,\qquad
 A=\sum_i a_i 2^{d_i} R^{1-n_i},\qquad 0<|A|<2^H .
\]

The lower bound uses that the state is a unit modulo \(N\).
For two consecutive such inputs use primes to mark the second
state and write \(2s-s'=\ell h+\delta\) with
\(-1\le\ell\le2,\ |\delta|\le h/2\). The square relation gives

\[
 2^{\max(\delta,0)} A^2
 =2^{\max(-\delta,0)}R^{\ell+1} A'\pmod\pi .
\]

The difference has absolute value below \(2^{h/2+2H+1}\) since
\(H\ge3C/2\). For both tested budgets \(h/2+2H+1\le h\).
Its norm is strictly below \(N\), making this equality exact.
The argument uses divisibility by the full element \(\pi\) and
applies to composite \(N\).

The prime 2 stays prime in the Eisenstein integers. Set
\(w=v_2(A)\) and \(U=A/2^w\), so \(0\le w<H\). The exact equality
gives \(w'=2w+\delta\), \(U'=U^2/R^{\ell+1}\).
The following ordinary algebraic number removes the variable shift.

\[
 Z=\frac{U^h}{R^{h+s+w}},\qquad Z'=Z^2,\qquad
 Z=x^h\bmod\pi .
\]

The [cubic character argument](shared.md) makes \(x_t^h\) distinct
from every global unit, since \(3\nmid h\). For the alternative
chain \(g_t\) on a prime, the order of \(g_t^h\) is
\(2^{m-t-1}\) for \(0\le t<m\), exceeding the 2-part of the unit
group whenever \(t\le m-3\). A run longer than the bounds below
must start in this range.

For a reduced Eisenstein fraction use the log base two of the larger
norm of numerator and denominator as height. It doubles on squaring
by unique factorization, starts at least at one, and is less than

\[
 \max\{2h H,\ C(2h+H)\}.
\]

At \(B=64\) this is below \(2^{38}\). A run of 40 covered states
would give 39 lifted inputs and 38 exact links, which is impossible.
At \(B=8\,000\,000\) the height bound is below \(2^{54}\), giving
at most 55 covered states.

## Shorter runs away from cubes

This refinement concerns \(x_t\) on every candidate. For
\(\lambda=\sqrt{-3}\) and any Eisenstein prime \(\rho\) away
from 2 and \(\lambda\), define

\[
 D_\rho(A)=v_\lambda(A)v_\rho(R)-v_\rho(A)v_\lambda(R).
\]

Each determinant doubles at every exact link. If all vanish, the
prime valuations of \(U\) are proportional to those of \(R\).
Writing \(g\) for the gcd of the positive valuations of \(R\)
gives \(U^g=\epsilon R^a\) for a global unit \(\epsilon\) and an
integer \(a\). By cubic reciprocity \((2/\pi)_3=(-\pi/2)_3=1\)
since \(2\) is primary and \(-\pi=1\bmod2\). Also \(R=2^{-h}\)
in the quotient. Thus \(x_t^g\) has trivial cubic symbol. This
forces \(3\mid g\). As \(v_\lambda(R)=1+2v_3(u)\) and all other
odd primes are unramified, \(u/3=10j+1\) must be a cube.

For noncubes at least one determinant is a nonzero integer.
The only multiples of \(3^{19}\) in range have residues 27, 24
and 21 modulo 30, so \(v_\lambda(R)\le37\).
Other prime factors have valuation at most 11 since \(u<7^{12}\)
and \(5\nmid u\). All \(\rho\) under consideration have norm
at least 7, including the inert prime 5. Both products in the
determinant are nonnegative. Bounding their maximum gives

\[
 |D_\rho|<2H\max\left(\frac{11}{\log_2 3},
                         \frac{37}{\log_2 7}\right)
 <185H/7 .
\]

The last comparison uses \(3^2>2^3,\ 7^5>2^{14}\).
The bounds fall below \(2^{14}\) and \(2^{30}\), excluding
16 and 32 consecutive covered states respectively.

## Counterexamples, computation and cost

The nontrivial cube roots of unity have the two-term descriptions
\(k2^{m-1}\pm3u2^{h-1}\). Squaring exchanges them indefinitely.
For the 111 raw cube indices, 77 of which pass trial division
through 97, \(k=27r^6\). The alternative seed in the protocol
satisfies \(\delta^3=2\bmod N\). For \(2^t=3a+e,\ e=1,2\) this gives

\[
 \delta^{2^t}=(-3r^2)^e\,2^{a+e(m+1)/3}\pmod N .
\]

The coefficient has magnitude below \(2^{44}\) and the exponent
stays below \(m\) for \(0\le t\le28\).
This shows the noncube bound of 15 cannot be transferred to arbitrary
starting values. Since \((\delta/N)^3=(2/N)=1\), the new seed would
give the wrong Proth sign on every prime.

Run [python3 -B shifts.py](shifts.py). At \(h=122\) the 120,048
signed representations included 488 cancellations. The 1,458
covered edges all satisfied the spacing rule, and 366 distinct
triples passed the exact lift and height check. At \(h=514\) all
14 additional nontorsion links and six unit links passed. Here the
equalities were tested directly even where the uniform size bound
would be too crude. For a lifted value \((a+bR)/c\) the checker uses
the larger of \(c^2,a^2+kb^2\) divided by the content of
\(c^2 X^2-2acX+a^2+kb^2\) for the exponential of its height.
This is the squared absolute multiplicative height from the primitive
polynomial, also valid when the polynomial has a double rational root.
All 3,219 alternative powers agreed. Independent mathematical review
checked the constants and exceptions. The Apple M4 run with Python
3.14.6 took 0.28 s wall, 0.26 s CPU and 21.2 MiB peak RSS.

At \(B=8\,000\,000\), each block of 32 common states on a noncube
input needs a coefficient with at least \(B+1\) literal bits when
limited to two shifts. Each cube input has the corresponding guarantee
in 56 states. For 18,865,889 distinct complete paths this charges
at least **1,566,775,578,105,946,782,378 bits**, more than **19.39
T4-years** at 320 GB/s. The model writes each pair separately at
every state. Shared writes, fused operations, extra terms and early
rejections could have different costs. The [existing Bateman–Horn
scenario](shared.md) still takes 1,348,634 T4-years at 26.11 days
per complete Proth test with one additional replay, before generation,
screening, checkpointing and retries. The present experiment changes
the cost bound for a representation. It supplies no new prime labels
or measured improvement in discovery odds.
