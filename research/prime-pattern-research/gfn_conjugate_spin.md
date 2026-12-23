# Global conjugate symbols on the doubled GFN grid

## Protocol · December 21, 2026

A prime N gives a single principal ideal above it, whereas a
composite may give several prime ideals. Test whether power
residue symbols between conjugate principal ideals, often
called spins, can separate the two cases cheaply. Take
\(A=2^a,\ L=A/2,\ B=2^sD,\ N=B^L+1\). For every odd
\(g\bmod A\) other than one, grant the full oriented A-th
symbol of the g-th conjugate against the original ideal.
Include lower orders and all products for free. The
[earlier binomial result](gfn_cyclotomic_power.md) treated
quadratic signs.

* Prove or refute the prediction that every symbol for
  \(g=1\bmod4\) is one, and that the entire vector is the
  \(D^2\)-th power of the vector for \(D=1\). Check the
  dyadic precision required for this claim. At the physical
  \(a=24,s=8\), test the proposed upper bound of 172
  possible signatures. A single contradictory symbol rejects
  the identity.
* Use \(s=3\). At \(a=5,6\) try \(1\le D\le64\).
  Use the explicit sum-of-cubes decomposition of \(2^{3L}+1\)
  at \(D=1\) to obtain the reference vector. At other
  D take all complete decompositions obtained by progression
  primes through \(2^{16}\) and a proven prime residual,
  and report the unresolved count. At \(a=7,8\) scan
  \(1\le D\le384\) for prime controls using the known
  factorization of \(N-1\). Use the first proven odd-D
  prime to recover the reference by inverting \(D^2\) on
  the predicted group. Test every other proved prime and
  every allowed g. Keep composites and unresolved inputs
  separate. Require both a nonconstant control and agreement
  on all predictions. These are algebraic checks, with no
  fitted prime-ranking claim.
* Compare a precommitted ranking with an oracle allocating
  a fixed number of tests among classes. State exactly which
  information is available within each chosen class. Check
  the oracle bound on a finite population and challenge it
  with a location oracle. Apply the most favorable
  [inverse-height rate](gfn_height_gain.md) as an explicit
  upper scenario, granting screening, feature generation,
  training, inference, retries, proof and replay for free.
  Keep the current power price for initial tests. Retire the
  signature as a one-year route under that scenario if the
  50% threshold is out of reach.

### Follow-ups

After inspecting the orders of the reference vectors the
parent researcher proposed that every \(g=3\bmod4\) coordinate
at \(D=1\) has order exactly \(2^{a+2-2s}\) when this
exponent is positive. Check each such coordinate in all
four panels. Count this as a retrospective observation.
Also repeat the price sensitivity with the
[protected phase rates](gfn_transition_budget.md).

The primary controls included no repeated prime ideals.
For a direct multiplicity check take \(a=5,s=3\) and
the first \(1\le D\le97^2\) with \(97^2\mid N\) and a
complete decomposition under the same rule. Check whether
dropping a copy of 97 changes any coordinate.

## Exact dependence on a single square

For \(a\ge3,\ s\ge3,\ 4s\ge a+3\), put
\[
  r=\max(0,a+2-2s),\quad K=\mathbb Q(\zeta),\quad
  E=\mathbb Q(\zeta^2),\qquad \zeta=\zeta_A .
\]
Write \(\alpha=1-B\zeta\), \(\sigma_g\zeta=\zeta^g\).
The norm of \(\alpha\) is \(N=B^{A/2}+1\). In the quotient
by \((\alpha)\), \(\zeta\) equals \(B^{-1}\) modulo N. In
fact evaluation at \(B^{-1}\) gives a surjection onto
\(\mathbb Z/N\mathbb Z\) and both rings have N elements.
For every \(q\mid N\) prime, B has exact order A modulo q,
so \(q\equiv1\bmod A\). The single prime above q dividing
\((\alpha)\) has residue degree one, evaluation
\(\zeta\mapsto B^{-1}\bmod q\), and multiplicity \(v_q(N)\).

Define the oriented spin by
\[
 S_g(B)=\left(\frac{\sigma_g\alpha}{(\alpha)}\right)_A
       =\left(\frac{\delta_g}{(\alpha)}\right)_A,\qquad
 \delta_g=1-\zeta^{g-1}.
\]
The second identity follows by reduction modulo \(\alpha\).
At q the local code e satisfies
\[
  (B^{-1})^e\equiv
     (1-(B^{-1})^{g-1})^{(q-1)/A}\pmod q.
\]
Add these exponents with multiplicities modulo A. All
allowable g give nonzero \(\delta_g\) lying in E. Its ideal
is supported above two because it is one minus a root of
unity of nontrivial power-of-two order. By total ramification
the normalized ideal valuation in K is \(2^{v_2(g-1)}\),
and in E it is \(2^{v_2(g-1)-1}\). Indeed this element is a
uniformizer where its root of unity is primitive, then the
extension to K multiplies the valuation by \(2^{v_2(g-1)}\).

The following argument treats **any fixed** \(\delta\in E^\times\)
whose valuations away from two vanish. Write \(K_2,E_2\)
for the unique dyadic completions and \(\mathcal O\) for the
integers of \(K_2\). The integer-valued valuation of \(\delta\)
in \(K_2\) is even. In analytic formulas use \(v_2(2)=1\).
At every odd place use the tame symbol convention
\[
 (x,y)_{v,A}=
 \left((-1)^{v(x)v(y)} x^{v(y)}/y^{v(x)}\bmod v\right)^{(Nv-1)/A}
\]
with the root of unity lifted back to K. Away from two, only
the factors of \((\alpha)\) contribute. Infinite places are
complex. Hilbert reciprocity gives
\[
 S_\delta(B)=\left(\frac{\delta}{(\alpha)}\right)_A
       =\chi_\delta(\alpha),\qquad
 \chi_\delta(y)=(\delta,y)_{K_2,A}^{-1}.
\]
This is a global identity for primes and composites alike.

### Dyadic precision at the endpoint

For \(1\le j\le a\) and \(u\in1+2^{j+1}\mathcal O\),
\((\delta,u)_{K_2,2^j}=1\). To see this, set
\(w=\exp(2^{1-j}\log u)\in1+4\mathcal O\). Logarithm and
exponential are inverse and preserve valuation of the
increment on these domains. Then \(u=w^{2^{j-1}}\) and
compatibility reduces the symbol to \((\delta,w)_{K_2,2}\).
The polynomial \(T^2-T-(w-1)/4\) has separable reduction,
so adjoining \(\sqrt w\) gives a split or unramified
quadratic algebra. In the unramified case all units and
all elements of even valuation are norms. This proves
triviality at the precision boundary even if w has a
nontrivial unramified square class.

### First descent and linearity

Set \(\omega=\exp(\tfrac12\log\alpha)\). It lies in
\(1+2^{s-1}\mathcal O\subseteq1+4\mathcal O\). Even for
\(s=3\) the preceding lemma at \(j=1\) gives
\(\chi_\delta(\omega)^{A/2}=1\). The involution
\(\tau\colon\zeta\mapsto-\zeta\) fixes \(\delta\) and
\(\mu_{A/2}\). Equivariance gives
\(\chi_\delta(\tau\omega)=\chi_\delta(\omega)\). Hence
\[
 S_\delta(2^sD)=\chi_\delta(\omega^2)
   =\chi_\delta(\omega\,\tau\omega)=\chi_\delta(\gamma(D^2)),
 \qquad \gamma(z)=\exp\!\left(\tfrac12
       \log(1-2^{2s}z\zeta^2)\right).
\]
For integral z and w, \(\gamma(z+w)/(\gamma(z)\gamma(w))\)
lies in \(1+2^{4s-1}\mathcal O\). Squaring the ratio leaves
only the product cross term in its difference from one,
and the half logarithm loses at most one bit. Further,
\(\gamma(z)/\gamma(w)\in1+2^{a+1}\mathcal O\) whenever
\(z\equiv w\bmod 2^r\), since \(2s-1+r\ge a+1\).
The precision lemma at \(j=a\) kills both errors. Thus
\[
 \boxed{S_\delta(2^sD)=C_\delta^{D^2},\qquad
 C_\delta=S_\delta(2^s),\qquad C_\delta^{2^r}=1.}
\]

### Second descent for \(g\equiv1\bmod4\)

Now \(\delta_g\) lies in \(\mathbb Q(\zeta^4)\). Set
\(\lambda=\exp(\tfrac14\log(1-B^2\zeta^2))\), a square
root of \(\gamma(D^2)\). Here \(v_2(\log\lambda)\ge2s-2\ge4\).
Taking the root after the first descent keeps the exponential
inside its convergence domain at \(s=3\). The precision lemma
at \(j=2\) gives \(\chi_{\delta_g}(\lambda)\in\mu_{A/4}\).
The automorphism \(\rho\colon\zeta\mapsto\zeta^{1+A/4}\)
fixes \(\delta_g\) and \(\mu_{A/4}\), and negates \(\zeta^2\).
Consequently
\[
 S_g(B)=\chi_{\delta_g}(\lambda\,\rho\lambda)
 =\chi_{\delta_g}\!\left(
      \exp(\tfrac14\log(1-B^4\zeta^4))\right)=1,
\]
where the last increment has valuation at least
\(4s-2\ge a+1\).

### Sharpness for odd valuation in \(E_2\)

When \(r>0\), put \(z=2^{1-2s}\log\gamma(1)\) and
\(h=\exp(4z)\). Then z is a unit of \(E_2\) by the first
logarithm term, and \(\gamma(1)^{2^{r-1}}=h^{2^{a-2}}\).
By compatibility in the order, then base change on two
arguments from \(E_2\), we obtain
\[
 C_\delta^{2^{r-1}}
 =(\delta,h)_{K_2,4}^{-1}
 =(\delta,h)_{E_2,4}^{-2}
 =(\delta,h)_{E_2,2}.
\]
Indeed \(E_2\) contains \(\mu_4\) and the local norm of
h down from \(K_2\) is \(h^2\). Now \((h-1)/4\) reduces to
one in the residue field \(\mathbb F_2\). The quadratic
polynomial of the precision lemma reduces to \(T^2+T+1\),
irreducible there. The corresponding extension of \(E_2\)
is unramified quadratic, and the last symbol is minus one
for odd normalized valuation of \(\delta\) in \(E_2\).
In particular **every** \(g\equiv3\bmod4\) coordinate has
order exactly \(2^r\) at \(D=1\).

For \(a=24,s=8\), \(r=10\). The whole spin vector distinguishes
exactly \(D^2\bmod1024\) as D ranges over the integers. Group
nonzero squares by \(v_2(D)=0,1,2,3,4\). Their respective
counts are 128, 32, 8, 2 and 1 since the odd squares modulo
\(2^m\) are exactly \(1\bmod8\) for \(m\ge3\), and only 1
modulo 4. Including zero gives **172**. This upper bound
continues to hold for an arbitrary panel of fixed dyadic
S-units from E, all lower-order symbols, products and any
function of their joint values. A conjugate denominator can
also be transported back by the inverse automorphism,
permuting coordinates and powering the symbol by a unit.
A restricted inventory may occupy fewer classes. Choosing
the panel using other information about D, taking individual
local symbols before aggregation or adding features from
outside this panel can introduce additional information.

## Direct checks

The [driver](gfn_conjugate_spin.py) evaluates every symbol
at its odd prime ideals, independently of the dyadic formula.
For the small panels it checks the displayed reference
factors and certifies each retained residual with FLINT.
For the larger panels GMP screens the prime controls. For
each prime p dividing \(8D\), an order witness c must satisfy
\(c^{N-1}\equiv1\bmod N\) and
\(\gcd(c^{(N-1)/p}-1,N)=1\). Different p may use different
witnesses. Every prime divisor of N must then be one modulo
each full prime power in \(N-1=(8D)^L\), which proves N
prime. No unresolved input is labeled prime.

| a | Reference D | Primes | Complete composites | Partial | Negative prime scans | Nonreference symbols | Constant errors | Signatures | Order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 1 | 4 | 8 | 52 | – | 165 | 48 | 2 | 2 |
| 6 | 1 | 6 | 5 | 53 | – | 310 | 96 | 2 | 4 |
| 7 | 91 | 7 | – | – | 377 | 378 | 192 | 3 | 8 |
| 8 | 15 | 3 | – | – | 381 | 254 | 64 | 2 | 16 |

All 1,107 nonreference symbol predictions agreed. The
control that assigns every D its panel's reference vector
missed 400 coordinates. All coordinate orders and all
trivial-coordinate predictions passed. For the follow-up,
the first qualifying D was 942, with prime factors 97, 97,
577, 51,713 and a certified prime residual. All 15 symbols
agreed and omitting one occurrence of 97 changed all 15.
These are deterministic checks. The references used to
recover constants are excluded from prediction counts.
No positive-rate inference, fitted classifier, choice among
rankings or extrapolation from small prime labels enters
the proof.

## Which selections are bounded

Condition on the equally screened design and any fixed
independent tie seed. Suppose each candidate's marginal
prime probability is at most p in that model. A fixed
ranking testing k candidates has success probability at
most kp by the union bound, with arbitrary dependence.
The same holds for a policy receiving only binary test
results until the first success, by considering its path
of k consecutive misses. This assumes that training data
and auxiliary information conditioning the policy preserve
the marginal bound.

Give an oracle even the entire label vector when allocating
tests among G classes. Inside class j of size \(m_j\) it
must consume a precommitted order independent of labels,
or an independent uniform permutation. Every possible hit
lies in the union of the first \(\min(k,m_j)\) positions
of those orders. Thus
\[
  P(\text{hit})\le \min\left(1,\ p\sum_j\min(k,m_j)\right)
                   \le \min(1,kGp).
\]
For independently randomized orders it suffices that each
class's *mean* marginal is at most p. Conditional on its
number \(H_j\) of positives, the expected hits in that
prefix are \(H_j\min(k,m_j)/m_j\). This also covers an
oracle told just the class counts with uniformly hidden
locations conditional on those counts. If the oracle may
point to a location within a class, one class with one
uniformly hidden prime among six has \(p=1/6\) but a single
oracle test succeeds with certainty. The driver checked
all six such locations and 336 conditional hypergeometric
allocations for class sizes 1, 2, 3 at quotas 1 through 3.

## Economic sensitivity

Use \(p=1.781072417990198\cdot79/332192807\) as a
**hypothetical upper** marginal after the same 79-bit screen.
This adopts the largest inverse-height benchmark as a ceiling.
The [existing lower-rate assumption](gfn_height_gain.md)
alone cannot imply this ceiling. There are no target labels
to validate it. Give the oracle all screening, discarded
inputs, features, fitting, inference, setup, checking, retries,
proof and independent replay for free. The physical class
key itself needs only a square modulo 1024.

* Price 332,192,650 steps at the earlier short mixed rate of
  5.348248477 ms. Each job takes 20.563065 days under this
  sensitivity. In the protected sensitivity use 5.3903609822
  ms mixed and 5.5549011641 ms for the mandatory minimum
  \(8\cdot2^{23}-1\) plain steps. Add 318 intervals of
  683 draws at 19.006243 ms and 684 exports at 4.154600 ms
  per job. This gives 20.911020 days.
* Either budget permits 17 jobs per 31,557,600 seconds.
  The fixed-ranking and class-oracle ceilings are respectively
  **0.00072006% and 0.12384994%**. At 16 jobs they are
  0.00067770% and 0.11656465%. At least 6,864 jobs are
  necessary just for the oracle union bound to reach one half.
  That costs 386.43 or 392.97 T4-years at the two prices.
  These are necessary-work sensitivities. They give no
  feasible schedule attaining 50%.
* The oracle fails the one-year criterion even with every
  class present and a free proof. Credit zero measured
  savings. The [full protected projection](gfn_private_prefix.md)
  at this comparison point was 101,111.09 nominal and
  102,111.17 T4-years at 99% density, including the screen,
  recovery, proof and independent verification. The
  class bound applies only to the specified information
  and probability models. The arithmetic identity is
  unconditional.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_conjugate_spin.py
~~~

The primary and follow-up runs together used .96 CPU /
1.03 wall seconds on one low-priority M4 thread, peak
RSS 39,157,760 bytes. No accelerator or target job.
