# One checked square root per trial

The one-year budget allows **3.135444 seconds** to find and verify one
modular square root if every prime trial succeeds. Using the same short
prime across the cohort allows **3.133705 seconds**. A solver succeeding
on 95% of prime trials gets **2.297608 seconds** with independent inputs.
These are cost targets. The known exponentiation for a prime takes about
332 million sequential squarings per root.
[Code](root_budget.py) · [Recorded calculations](root_budget.json)

Each row targets at least a 50% chance of reaching a proven prime in
one year. The [30-bit sieve](paired_band.md) leaves 10,874,643 Riesel
candidates. The [campaign model](screen_band.json) assigns independent
prime indicators with rates between \(D=160846852/10^{15}\) and
\(D_+=D+10^{-15}\). The twist bound assumes GRH as specified below.
The model reserves 27,023,977 seconds for screening after the sieve,
one [deterministic Lucas proof](../folded-square/batch.md#independent-proof-for-a-selected-index)
and one independent verification. An advance goes to that proof.

| Prime pass rate | Input sharing | Max trials per number | Total trials | Seconds per trial |
| ---: | --- | ---: | ---: | ---: |
| 100% | Independent | 144 | 8,618,865 | 3.135444 |
| 100% | Pairwise independent | 144 | 8,623,607 | 3.133720 |
| 100% | One common prime per trial index | 144 | 8,623,649 | 3.133705 |
| 99% | Independent | 272 | 9,328,189 | 2.897022 |
| 95% | Independent | 416 | 11,761,786 | 2.297608 |
| 75% | Independent | 1,792 | 40,071,445 | 0.674394 |
| 60% | Independent | 11,200 | 270,650,640 | 0.099848 |

## The direct test covers every composite in this block

Draw a uniform 128-bit prime \(s\). For candidate \(n\) compute the
Jacobi symbol \(\chi_n(s)\). A zero supplies a factor and rejects the
candidate. Otherwise set \(d=\chi_n(s)s\). The solver may propose one
root \(r\). A trial passes exactly when \(r^2\equiv d\pmod n\).
Since \(n\equiv7\bmod8\), \(\chi_n(-1)=-1\), so \(\chi_n(d)=1\).
For a prime, \(d^{(n+1)/4}\bmod n\) supplies a root.

Write \(n=k2^m-1\) with \(m=332192808\) and \(k<2^{31}\).
A composite prime power \(q^j\) would have odd \(j\), since \(n\)
cannot be a square. Then \((q^j+1)/(q+1)\) is odd, forcing
\(2^m\mid q+1\). This contradicts \(q\le\sqrt n<2^m-1\).
Thus every composite has at least two distinct prime divisors.

Let \(S\) be the primes of odd multiplicity and \(P\) all prime
divisors. For \(q\in P\) let \(\chi_q\) be its Legendre symbol.
For any subset \(J\subseteq P\), write \(\chi_J=\prod_{q\in J}\chi_q\).
On units,
\[
 \chi_J(d)=
 \begin{cases}
 \chi_J(s)&\chi_J(-1)=1,\\
 \chi_{J\mathbin{\triangle} S}(s)&\chi_J(-1)=-1 .
 \end{cases}
\]
Only \(J=\varnothing,S\) give a principal character. In particular if
\(n=qa^2\), an additional prime \(\ell\mid a,\ \ell\ne q\) still gives
a nonprincipal sign at \(\ell\). This sign constrains a **square root**
even though it is absent from the [Jacobi prediction target](sign_budget.md).
For \(175=5^2\cdot7\), exactly 60 of the 120 unit twists have a root.

Solubility requires all signs positive. Conversely roots modulo the
distinct odd primes lift to their powers on units and combine by CRT.
Expanding \(2^{-|P|}\prod_{q\in P}(1+\chi_q(d))\) and applying the
[short twist bound](twist_bias.md#explicit-prime-count) with
\(\delta=2^{-30}\) gives, for \(h=|P|\),
\[
 \Pr(\text{pass})\le 2^{1-h}+(1-2^{1-h})\delta
              \le p=(1+\delta)/2 .
\]
The bound holds for every solver because the check is necessary.
It assumes GRH for zeta and primitive quadratic characters of conductors
dividing the candidate. The common-input option also uses conductors
dividing products of two candidates.

## Independent perfect trials

Process candidates in order. Reject at the first miss. Advance after
\(R=144\) passes. Start a new candidate only if at least \(R\) trials
remain in the total cap \(C\). A false advance has probability at most
\(Cp^R<2^{-110}\). Set aside this event and couple the unfinished
composite tests to independent Bernoulli misses of probability \(1-p\).
Until the first prime, each such miss eliminates at least one candidate
in the cumulative count. Thus the first \(C-R\) trials reach at least
\(1+\operatorname{Binomial}(C-R,1-p)\) eligible starts, or reach a
prime earlier. There are enough positions even if every trial misses.
The model gives success at least
\[
  1-(1-D)\,[1-(1-p)D]^{C-R}-Cp^R .
\]
The replay checks that the displayed cap clears 50% and that removing
one trial puts this bound below 50%. The parameters of the underlying
prime-density model are heuristic.

## Sharing twists

The common plan needs only 144 distinct draws with replacement. Position
\(i\) uses \(s_j\) on its \(j\)-th attempt. There are at most two signed
values per round, \(s_j,-s_j\), so precomputations depending only on the
small signed input can be shared. Even charging two ten-second setups
per round leaves 3.133371 seconds per test. The Jacobi sign, the residue
and its square verification depend on the candidate. With
\(n=k2^m-1\), reciprocity uses just \((k2^m-1)\bmod s\) and \(s\bmod4\).
All local computations, input generation, data movement and verification
must fit the allowance. Using the same \(s_j\) leaves the large modular
exponentiation problem for each candidate.

For pairwise-independent draws, use position indices below \(2^{24}\).
For each trial and each rejection-sampling attempt draw independent
uniform 150-bit words \(a,b\) shared by the cohort. The high 126 bits
of \((a+ib)\bmod 2^{150}\) supply the middle bits of a 128-bit odd
integer. For two positions, condition on the first affine word.
The difference is uniform on multiples of \(2^{v_2(i-j)}\), with
\(v_2(i-j)<24\). Thus the second high part is uniform independently
of the first. Drawing until primality preserves independence of each
pair of complete tapes. This option needs only single-modulus GRH.

### Bounding work before the first prime

For each composite choose one \(q\in P\) with \(\{q\}\ne S\).
Charge trials through the first failure of the necessary condition
\(s\nmid n,\ \chi_q(d)=1\), truncated at \(R\). Its probability lies
between \(l=1/2-\delta\) and \(p\), since the chance \(s\mid n\) is
below \(2^{-80}\). The [prime-count bound](twist_bias.md#explicit-prime-count)
before discarding divisors has denominator
\(L>2^{128}/180-90\cdot2^{64}>2^{120}\). For a product of two moduli
the bit bound doubles from \(B=332192839\) to \(2B\). The bias numerator
at most doubles and the denominator changes from \(L-B\) to \(L-2B\).
Since \(L>4B\), the product-modulus bias is at most \(3\delta\).

The sieve and the small nonzero multiplier differences imply pairwise
coprime candidates. At a pair of positions, both obstruction characters
and their product are nonprincipal. Expanding the two pass indicators
on their joint units gives joint upper bound \(q_*=(1+9\delta)/4\)
for a common prime, or \(q_*=p^2\) for pairwise-independent tapes.

Write \(\mu=1/(1-p)\), \(\mu_-=(1-l^R)/(1-l)\).
The mean charge is between these values. Its raw second moment is at
most \((1+p)\mu^2\). For two charges, summing the joint tails
\(q_*^{\min(i,j)}p^{|i-j|}\) over \(i,j\ge0\) bounds their product
moment by \((1+p)\mu/(1-q_*)\). For any prefix of up to \(K=N-1\)
composites a variance bound is therefore
\[
 V=K[(1+p)\mu^2-\mu_-^2]
    +K(K-1)[(1+p)\mu/(1-q_*)-\mu_-^2] .
\]

Use \(C=R+\lceil K\mu\rceil\). If the first prime follows \(K-j\)
composites, the workload margin is at least \(j\mu\).
With \(a=\sqrt V/\mu\), Cantelli's inequality bounds overrun by
\(a^2/(a^2+j^2)\). The location has probability at most
\(D_+(1-D)^{K-j}\). By convexity the exponential factor is at most
\(w+(1-w)j/K\), \(w=(1-D)^K\). The sum of the Cantelli terms is
bounded by one plus their integral on the positive line. For the
terms weighted by \(j\), use \(a^2/j\). Total overrun is at most
\[
 D_+\left[w(1+\pi a/2)+(1-w)a^2(1+\log K)/K\right].
\]
Subtract this and \(Np^R\) from \(1-(1-D)^N\). The common plan uses
4,311,753 positions and the pairwise plan 4,311,732.

## Noisy solvers with independent trials

For each prime require the stated pass rate \(t\) over fresh independent
inputs and solver randomness. Start at score zero, add \(g=\log(t/p)\)
on a pass and subtract \(b=\log((1-p)/(1-t))\) on a miss. Reject at
or below \(-A\), advance at or above 100, and reject unresolved cases
after \(R\) trials. The [walk moment calculation](bin_tolerance.md#stopping-and-time-accounting)
and [binomial timeout bound](sign_budget.md#stopping-rules) give
retention \(r\), mean \(\mu\) and second moment \(m_2\). Count early
lower exits through \(\min(R,512)\) trials, extended to 1,024 in
the 60% row. For composites charge the lower exit or \(R\) while
ignoring upper exits. False advances cost at most \(Ne^{-100}\).

| \(t\) | \(A\) | \(r\) at least | Mean composite trials at most |
| ---: | ---: | ---: | ---: |
| 99% | 0.01 | 0.939399443 | 2.033394 |
| 95% | 0.01 | 0.791919167 | 2.161340 |
| 75% | 0.17 | 0.415968252 | 3.867621 |
| 60% | 0.44 | 0.399630374 | 25.096773 |

### A trial cap with a random number of starts

At each rank draw an independent virtual composite charge \(T\) at the
upper pass endpoint \(p\). Add \(\mu-\mathbb E T\ge0\) to obtain \(V\)
with exact mean \(\mu\), second moment at most \(s=m_2+\mu^2\), and
maximum \(L=R+\mu\). Charge \(V\) to a composite and exactly \(R\)
to a prime. These charges dominate the actual work by monotone coupling.
Let \(H\) denote a retained prime and \(Y\) this virtual charge.

For a positive \(\lambda\), the composite moment is at most
\(1+\lambda\mu+\lambda^2 e^{\lambda L}s/2\) by Taylor's theorem.

Set \(x=Dr/\mu\) and
\[
 \lambda=\frac{Dr}{\mu+e^{xL}(xs/2+D(1-r)R)} .
\]
With the prime charge \(R\),
\[
 \mathbb E[(1-H)e^{\lambda Y}]
 \le (1-D)(1+\lambda\mu+\lambda^2e^{xL}s/2)
    +D(1-r)e^{\lambda R}\le1 .
\]
The replay checks both this inequality and \((1-r)e^{\lambda R}<1\),
so the smallest prime rate is the worst endpoint. The product of
these factors is a nonnegative supermartingale. Stop at the first
sum of charges above \(C-R\) or at the end of the cohort. The chance
of crossing without a retained prime is at most \(e^{-\lambda(C-R)}\).

The calculation also charges the chance of exhausting \(N=10,874,643\)
positions too soon. The per-position charge has mean at least \(\mu\).
For the lower tail compare the composite Laplace bound with the prime
factor \(e^{-aR}\). For \(a\ge0\), Jensen's inequality gives
\[
 e^{-aR}\le e^{-a\mu}\le\mathbb E e^{-aV}
 \le 1-a\mu+a^2s/2 .
\]
This holds since \(R>\mu\). Independence and the optimizing
\(a=(N\mu-C+R)/(Ns)>0\) bound early exhaustion by
\(\exp[-(N\mu-C+R)^2/(2Ns)]\). Subtract the crossing, exhaustion
and false-advance probabilities from one.

## One shared full-width challenge without GRH

Allow both signs and draw a single **664,385,838-bit** uniform integer
\(S\) per round, independently of previous rounds. For \(Q=2^m\) write
\(S=C_0+C_1Q+C_2Q^2\) with the first two digits below \(Q\). At a
candidate \(n=kQ-1\) the target is
\[
    z=k^2S\bmod n=((kC_0+C_1)k+C_2)\bmod n .
\]
Accept any proposed \(r\) if \(r^2=z\) or \(r^2=-z\bmod n\).
There are two short scalar multiplications in the projection. The
sign comparison replaces computing the Jacobi symbol. Disclosure
of the entire shared input to the solver is permitted. This route
also accepts a measured result from an isolated quantum calculation
on a single candidate. [Replay](root_uniform.py) · [Results](root_uniform.json)

Each prime \(p\) is 3 modulo 4, so a root always exists, including at
zero. The reference calculation \(z^{(p+1)/4}\) squares to one of the
two targets. For a composite fix any two distinct prime factors
\(q,l>2^{30}\). On a uniform residue, even including zero, the chance
of a square at both is \((1+1/q)(1+1/l)/4\). Both signs together
therefore cover less than \(\beta=1/2+2^{-29}\). This is necessary
for a checked root regardless of the solver's strategy. The argument
uses neither a factorization in the algorithm nor a character bias
assumption.

The [CRT estimate](crt_cost.md#pairwise-distribution) makes each
pair of targets within \(\epsilon=2^{-160}\) in total variation of
independent uniform residues. For an upper bound on work, enlarge
each necessary event by accepting an independent fraction of its
complement to bring the ideal probability to exactly \(\beta\). Use
independent auxiliary coins per candidate and round. Under the actual
shared draw the enlarged marginal lies in \(\beta\pm\epsilon\), and
the joint probability is at most \(\beta^2+\epsilon\). Applying the
shared workload calculation above gives **8,623,495 trials** over at
most 4,311,676 positions, or **3.133761 seconds per trial** including
all overhead. The 144 shared words occupy 11,958,945,120 random bytes
in total and can be generated one round at a time.

The composite bound is unconditional. The 50% campaign estimate
still assumes the prime-density model, proof timings and a solver
that succeeds on every prime. The direct power remains too costly.
Exhaustive square sets on nine primes and 19 composites verified
the local bounds. All 1,792 projected inputs agreed with direct
reduction, and enumeration of 65,536 shared words verified the CRT
variation formula for one small pair.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B root_uniform.py

## Sensitivity to factor counts

The universal ceiling uses only two distinct prime divisors.
The following additional **unverified hypotheses** each assign at most
1% probability to exceeding the indicated exception count in the first
\(C-R+1\) positions. These rows use independent perfect trials and pay
the full 1% risk. No factor counts of the large survivors were measured.

| Minimum distinct factors | Composites allowed below the minimum | Seconds per trial |
| ---: | ---: | ---: |
| 3 | 1,000 | 4.569418 |
| 5 | 100,000 | 5.601863 |
| 8 | 100,000 | 5.914325 |

For minimum \(h\), set \(g=2^{1-h}+(1-2^{1-h})\delta\).
Conditional on the prime locations and the factor hypothesis holding,
the work before the first prime is dominated by geometric lengths with
pass probability \(p\) on the first \(B\) composites and \(g\) thereafter.
Moving the \(B\) largest charges to the beginning in this distribution
maximizes every prefix sum in stochastic order. Add the probability
of a failed hypothesis separately, allowing dependence on prime locations.

For a geometric length with pass probability \(u\), its exponential
moment at \(\lambda=-\log(1-D(1-g))\) is
\(M_u=(1-u)/(e^{-\lambda}-u)\). Then \((1-D)M_g=1\).
The same stopped product argument, dividing by \(M_p/M_g\) for each
of the first \(B\) starts, bounds crossing before a prime by
\((M_p/M_g)^B e^{-\lambda(C-R)}\). Every charge is at least one so
the listed prefix suffices. The replay deducts this bound, 1% and
\(Cp^R\).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B root_budget.py
