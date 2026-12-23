# Can conditioning on the entire deep sieve change the high-prime rate?

## Protocol · December 20, 2026

The [TF19 study](prime_norm_window_wheel_quarticcoincidence.md)
allows an exact joint early survival times later
unconditional marginals. A different model first
conditions all later marginal probabilities on
the observed early event. Does the small common
wheel limit survive if that event can use every
prime through TF61 on all translated candidates?

Fix \(W=\operatorname{lcm}(W_0,U),\ 1\le U\le2^{64}\),
one of the 633 quartics and a class \(b\bmod W\).
Lift uniformly to \(M=\operatorname{lcm}(W,1,2,\ldots,2^{61})\).
Allow an arbitrary event on the lifts of relative
density at least \(\alpha\). For each prime in the
higher band use its full-period marginal averaged
over precisely those selected lifts. The objective
is an upper bound on the product with the same
denominator as the TF17 calculation, allowing any
early joint survival at most one. Use the same
physical log endpoints and clearly state the
additional density, GRH and rate-model assumptions.
Do not impose an assumed density on a rare exact
record or use the observed aggregate supply as
evidence for density at a fixed anchor.

The full modulus is far larger than the starting
log endpoint. Instead truncate the new gcd and use
a short Bonferroni expansion, checking the numerical
tail and discriminant bounds. On prime indices
avoiding all newly exposed prime factors, averaging
the large power-map proxy over all lifts ought to
recover the old small proxy. Test this with direct
finite-field counts, full conditional distributions
on small extensions, a counterexample without the
index restriction and a check that different choices
of selected subset cannot increase nonnegative losses
by more than \(1/\alpha\). Verify all truncated gcd
identities on small integer cases. Treat every
failure as evidence against the corresponding step.

Use \(P=2^{64}\), \(\log n\le3000\) for the
enlarged gcd, orders 299 and 300 for lower and
upper inclusion truncation. First check
\(\alpha=1,1/2,1/3,1/4,1/5,1/8,1/16\) by a
floating estimate with shell coefficient
\(140/\alpha\) and \(K=3000/\alpha\).
For a directed certificate require a strict upper
bound below .50 for three attempts by the union
bound at \(\alpha=1/4\), with 9.115 times ten to
the minus eight as the nominal TF17 rate. This
density is close to the modeled low-end retention
\(.90(17/61)\). Report the full grid and any
misses. Use integer bounds on positive results,
independent checks, and at most three local CPU
seconds before reassessing. No GPU, cloud, proof
launches or new prime labels.

## Result at quarter density

Under the field GRH hypotheses below, the normalized
survival multiplier is at most **1,814,000** even
after conditioning the later marginals on any event
of relative density at least one quarter on the
lift space. Under the additional TF17 prime-rate
model, three proposals have union probability at
most **.4960383**. This is an upper limit. No
selector achieving anything near it is known.

Write \(g=-2,\ B=2^{17}\). For a prime \(p\)
put \(I_p=(p-1)/\operatorname{ord}_p(g)\).
Conditional on a lift \(a=b+Wj\bmod M\), the
full-period strike fraction for this prime is
\[
 q_p(a)=\frac{\#\{z\in\mathbb F_p^\times:
                    f(g^a z^{M I_p})=0\}}{p-1}.
\]
Write \(q_p^A\) for its mean under the selected
lifts. The event \(A\) may use any combination
of joint sieve masks through TF61 on all rows and
offsets. Each decision there is fixed by the lift
since every relevant period divides \(M\). It may
also use other information on the same finite
space. The selected distribution must be common
to every prime in the product.

For any \(0\le J\le1\), \(B\le R\le\exp(180000)\)
and \(115000000\le\log T\le117000000\), the claim is
\[
 J\,\frac{\prod_{R<p\le T}(1-q_p^A)}
             {\prod_{B<p\le T}(1-1/p)} <1\,814\,000 .
\]
For a split at TF61, \(J\) can be the exact
conditional joint survival from TF17 to TF61,
including the value one if survival was required
by the event. This allows the early selection
to change **every** later marginal. The remaining
product still models dependence among the higher
primes. The result makes no assertion about the
true prime density at a particular exponent.

### Lifting and the costly exceptions

Use the [wheel calculation](prime_norm_window_wheel_quarticwheelcap.md)
with the same blocks \(x=e^L,\ x<p\le e^{.1}x\),
\(L_0=180000,\ L_1=115000000\), and
\(\Delta=\log((L+.1)/L)\). Set
\[
 d=\gcd(W,p-1),\qquad n=\gcd(M,p-1),\qquad
 S_k(a)=\#\{z\in\mathbb F_p^\times:f(g^a z^k)=0\}.
\]
Retain only \(d\le L/12000\) and \(\log n\le3000\).
Each \(S_k\) for \(k\mid p-1\) depends only on
\(a\bmod k\) and lies between zero and \(4k\).

First remove any prime with
\[
 \ell\mid I_p,\quad \ell\le P=2^{64},\qquad
 \ell^{1+\nu_\ell(W_0)}\mid p-1
\]
for some prime \(\ell\). The prime two is impossible
here since \(d<2^{16}\) while \(2^{16}\mid W_0\).
For the remaining primes
\(\gcd(I_p,n/d)=1\). Indeed every prime of \(n/d\)
is at most \(P\) and has higher valuation in
\(p-1\) than in \(W\). Also \(\gcd(n,W)=d\).
Consequently the image of \(g^W\) in the quotient
by the \(n\)-th powers has order \(n/d\), and
\(n/d\mid M/W\). The equally weighted lifts visit
all \(n/d\) smaller cosets inside the original
\(d\)-power coset equally often. Counting roots
with kernel sizes \(d,n\) gives
\[
 \mathbb E_j S_n(b+Wj)=S_d(b),\qquad
 \mathbb E_{j\mid A}S_n(b+Wj)
       \le\alpha^{-1} S_d(b)\le4d/\alpha.                 \tag{1}
\]
If no larger index prime intervenes then
\(\gcd(MI_p,p-1)=n\), so the \(n\)-power proxy is
exact. For larger index primes we will remove the
proxy using (1). This avoids paying \(4n\) in the
middle shell. The order of the two exclusions is
essential. At \(p=17,v=59,s=1,W=6,M=36,b=0\)
the index is two with \(d=2,n=4\). The coarse count
is two and all six fine counts vanish.

### Counting without expanding the full modulus

For the unrestricted proxy and for each small-index
exclusion, apply the [degree-one estimate (1)](prime_norm_window_wheel_quarticfiniteindex.md)
to each retained \(n\mid M\), then average over
the selected lifts. Here \(d=\gcd(W,n)\). Impose
\(n\mid p-1\) and forbid \(nq\mid p-1\) for
prime divisors \(q\) of \(M/n\). Use inclusion
terms through 299 prime divisors for a lower bound
on the unrestricted count and through 300 for an
upper bound on the loss. These directions are valid
pointwise because the root counts are nonnegative.
Each term has \(nr\mid p-1\) for a squarefree
product \(r\) of at most 300 primes \(\le P\).

Without the extra exclusion take \(m=1,N'=nr\).
For the loss at \(\ell\) take
\(m=\ell,\ N'=\operatorname{lcm}(nr,\ell^{1+\nu_\ell(W_0)})\).
Assume GRH for the Dedekind zeta functions of the
fields \(F_{m,N'}\) and \(K_{a,n}F_{m,N'}\) defined
in that estimate, including the rational field and
the separate index fields for the medium range.
The [633-row field checks](prime_norm_window_wheel_quarticshiftdual.md)
give the required disjointness. Each \(\ell^{1+\nu_\ell(W_0)}\)
is at most \(P\). Thus
\(\log N'\le3000+300(45)+45=16545\).
The log root discriminant is below
\(10+3000+2(3000+45+16545)<43000\).
The block avoids all exceptional prime divisors.

The reciprocal weight \(1/p\) gives a lower
estimate for the true weight \(1/(p-1)\) on
the final retained positive counts. The main
term for each inclusion term is independent of
the lift, with coefficient \(1/\varphi(nr)\) or
\(1/(\ell\varphi(N'))\) respectively, just as for
the unweighted count. For an odd \(\ell\), the
radical degree over the cyclotomic field is
\(\ell\) by the nonnormal real-root argument.
The error per term is at most \(4nLe^{-L/2}\).
There are at most \(e^{3000}\) choices of \(n\),
\(e^{13500}\) distinct \(r\)'s for each and
\(1+2^{64}\) choices including the main term.
The aggregate GRH error over all blocks is below
\(e^{-70000}\). No factor for the number of lifts
is incurred by taking a probability average.

### Explicit unit-law errors

In the main term use a uniform unit \(u\bmod M\)
and extend the modulus for the extra congruence
when necessary. For
\(S=\sum_{\ell\mid M}1/(\ell-1)\) the elementary
harmonic bound gives \(S<46\). Also
\[
 \sum_{n\mid M}\frac1{\varphi(n)}
 \le\prod_{\ell\mid M}\left(1+\frac{\ell}{(\ell-1)^2}\right)
 \le e^{48}.
\]
The difference of the two inclusion brackets consists
of the order-300 terms. Since
\(\varphi(nr)\ge\varphi(n)\varphi(r)\), their total
main coefficient, even summed over all exclusions,
is at most
\[
 (1+2^{64})e^{48}\frac{46^{300}}{300!}<10^{-60}.
\]
The same estimate applies after imposing the extra
condition since it only reduces the unit mass.
Restoring the exact gcd law, the small-index loss
is at most \(.000174\Delta\) by the old calculation,
dropping all gcd restrictions in that positive main
term.

It remains to bound the probability that
\(n=\gcd(M,u-1)\) was too large in the unrestricted
main term. Take \(t=1/64\). Independence of the
prime-power coordinates and the probabilities
\(1/\varphi(\ell^k)\) of reaching level \(k\)
give
\[
 \log\mathbb E n^t
 \le \sum_{\ell\mid M}
 \frac{\ell^t-1}{(\ell-1)(1-\ell^{t-1})}
 \le 2t\cdot2.1\sum_{\ell\le P}\frac{\log\ell}{\ell-1}<12 .
\]
Here \(\ell^t\le2\), \(2^{1/64}\le22/21\),
and \(\sum_{\ell\le P}\log\ell/(\ell-1)\le4\log P\)
by counting the first powers in \(P!\) and using
\(\lfloor P/\ell\rfloor\ge P/(2\ell)\).
Markov's inequality bounds the omitted probability
by \(\exp(12-3000/64)<10^{-14}\). These two truncation
errors are charged only on main coefficients after
removing the root weights.

### Large-index losses and directed sum

All large-index counts use the original \(W\),
with \(\log W<21343\), and discard conditions
on the larger \(M\). At \(\alpha\ge1/4\) the
conditional charge \(4d/(\alpha x)\) in (1) is
at most \(4L/(3000x)\). Thus the medium and very
large ranges of the [old estimate](prime_norm_window_wheel_quarticwheelcap.md)
still cost below .0014, using the smaller old
cutoff \(10^{15}\) in the upper bound. In the
middle Brun–Titchmarsh shell, (1) multiplies the
old integrand penalty by at most four. Together
the small-index, medium, very large and truncation
debits are below
\(.000174(6.47)+.0014+.000001<.0026\).

For \(D=\gcd(W,u-1)\) the integrated benefit is
therefore the old \(G(4D)\). Its lower integration
endpoint is \(\max(180000,12000D)\) and its
integrand is \((1-560D\log L/L)/L\). It is
nonnegative on the retained range. Uncap the
original prime powers as before and require no
new prime from \(U\) to divide \(u-1\). The
[directed replay](prime_norm_window_wheel_quarticcondition.py)
gives the numerator at scale \(10^{48}\)
\[
 1726791982350320752085720289554618525157543959065 .
\]
In particular the expected benefit exceeds 1.726.
With the old denominator debit .023 the bound is
\[
 \frac{117000000}{17\log 2}\exp(-1.726+.0026+.023)
 <1814000 .
\]
The agent independently obtained 1.72695416816657
with natural logs and 1.72679198235033 using 18.57
for the upper endpoint log. The cap uses the
directed series and an integer exponential comparison.
The proof also works with a prior on row and anchor
pairs and a single event of global relative density
at least one quarter, for the product of the globally
averaged marginals. Indeed the unnormalized nonnegative
loss in (1) can be averaged with the original prior
before division by the total selection probability.
A rare individual posterior need not meet this bound.

### Sensitivity and controls

The exploratory calculation below uses \(h=1/\alpha\),
\(K=3000h\), the pointwise floating integral and
the same debits. Only the quarter-density case here
is certified by the new directed sum.

| \(h\) | Integral | Modeled three-slot ceiling from floating estimate |
|---:|---:|---:|
| 1 | 2.240901 | .296276 |
| 2 | 1.983199 | .383367 |
| 3 | 1.833011 | .445493 |
| 4 | 1.726954 | .495337 |
| 5 | 1.645350 | .537454 |
| 8 | 1.474257 | .637743 |
| 16 | 1.227073 | .816575 |

All 1,674 small gcd brackets held, 278 with positive
width. Of 948 finite-field lift cases, 788 met the
coprimality condition. The coset average and 22,956
selected subset inequalities passed. Direct exponent
orbits agreed whenever the fine proxy was exact.
Omitting the coprimality test broke the average in
67 cases. No prime labels were generated.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_quarticcondition.py
~~~

The grid and replay used .39 M4 CPU and .43 wall
seconds, peak RSS 25,001,984 bytes. The independent
integral used .03 CPU seconds. No GPU or cloud.
The [two-row projection](prime_norm_window_wheel_quarticinner.md)
still takes 296,748.23 years at .500083251 with
2,181,282 slots, concurrent screening, per-slot
builds and corrections, reserve and independent
proof. Actual density on the translated TF61 sieve,
sustained hardware rates and transfer to the true
prime law remain unknown. Next test whether the loss
can exploit the shared selection across divisors,
so the model can cover significantly rarer events.
