# A one-bit version of the CM screen

One random sign per query would suffice if it could be calculated
fast enough. At conductor \(f=8\), a cap of **27,813,920 bits**
across the 13,886,960 unresolved labels allows **0.55493 T4 seconds
per bit**. Six terminal proofs and one repeat then give a modeled
success floor of **50.0592%**. The \(f=16\) version allows 0.80301
seconds per bit and gives 50.6509% in three tries. The sign still
requires an efficient algorithm. The [replay](proth_cm58partial.py)
used factorizations on reduced inputs.

## The bit

Use the family \(n=1+58S^2,\ S=2^u(3073+6i)\), at the prize
exponent \(u=166096403\). Call \(p\) good if
\(p=x^2+58f^2y^2\), bad otherwise. Let
\[
 D_f=\prod_{\substack{p^e\parallel n\\ p\ \mathrm{bad}}}p^e,
 \qquad J_f(a,n)=\left(\frac{a}{D_f}\right).
\]
For \(D_f=1\) the value is one. The bit asks only whether
\(J_f(a,n)=+1\). An implementation can use the sparse description
of \(n\). It must compute from public inputs, including a fresh
uniform \(1\le a<n\). The product defines the required output.

Every prime label gives a positive bit for every challenge. When
some bad prime has odd exponent, the character on the units
modulo \(D_f\) is nontrivial by CRT. Exactly half of those units
give \(+1\). Counting the \(n/D_f\) complete periods modulo \(n\),
then omitting \(a=0\), gives pass probability
\[
       \frac{n\varphi(D_f)}{2D_f(n-1)}\le\frac12.
\]
Stop at the first nonpositive answer, retaining a label after 32
successes. The expected number of retained labels of this type is
at most \(N/2^{32}<0.003234\), \(N=13\,886\,960\). If every bad
prime has even exponent, charge the label as an automatic pass
for the bound. These include every exact CM pass. Any additional
one has a repeated factor.

On a semiprime the fixed challenge \(a=3\) already gives the exact
decision. The ideals picked by \(1+S\sqrt{-58}\) have product
class one, so the two prime ideal classes are inverses. Thus both
primes are good or both are bad. In the latter case
\(D_f=n,\ (3/n)=-1\) since \(n=5\bmod12\).
The random protocol below uses no separate fixed challenge.

## How much error does a cheaper classifier have room for?

Keep the [CM count assumptions](proth_cm58depth.md). Write \(H\)
for the original number of primes, \(\lambda=\mathbb E H\) in
\([1.5,2.2]\), and \(\mathbb E H(H-1)\le1.1\lambda^2\).
For an exact screen write its upper expected composite count
as \(\lambda R+e\), using the following outward-rounded values.

| \(f\) | \(R\) | \(e\) |
|---:|---:|---:|
| 8 | 1.96223 | 0.05322 |
| 16 | 0.72033 | 0.02743 |

Suppose the classifier loses at most \(\epsilon\lambda\) primes
in expectation, and admits at most \(A\) additional composites
in expectation. Both counts can be correlated with everything
else. For \(r\) uniformly ordered distinct final tries, put
\[
 \beta_r=\frac{2(2r-1)}{3(3r-2)(3r-1)},\qquad
 L_r=\frac7{80}-\beta_r(1.5R+e).
\]
The sharp 50% tradeoff using just these aggregate bounds is
\[
                  \boxed{\ \epsilon+\beta_r A\le L_r\ } .
\]
Table entries round down and give the separate intercepts. For
example, with six proofs at \(f=8\), doubling the rate of false
admissions from one per 100 million to two per 100 million
would already exceed this budget.

| \(f\) | Tries | Extra expected admissions | Extra rate over full pool | Fraction of primes lost |
|---:|---:|---:|---:|---:|
| 8 | 6 | 0.248889 | \(1.7922\,10^{-8}\) | 0.6710% |
| 8 | 8 | 1.430935 | \(1.0304\,10^{-7}\) | 2.8279% |
| 8 | 12 | 3.794195 | \(2.7322\,10^{-7}\) | 4.8888% |
| 16 | 3 | 0.362075 | \(2.6073\,10^{-8}\) | 2.1552% |
| 16 | 4 | 0.954575 | \(6.8738\,10^{-8}\) | 4.0497% |
| 16 | 6 | 2.137529 | \(1.5392\,10^{-7}\) | 5.7629% |
| 16 | 12 | 5.682835 | \(4.0922\,10^{-7}\) | 7.3224% |

To prove this, use the [hypergeometric minorant](proth_diffusion_fareybalance.md)
\[
 g(h)=\max\{h(5-h)/6,\ h(7-h)/12\},\qquad
 \Pr(\mathrm{success}\mid h,F)\ge g(h)-\beta_r F
\]
for \(h\) retained primes and \(F\) retained composites.
Losing \(d\) primes decreases \(g\) by at most \(2d/3\) by
the first differences of the quadratics. Taking expectations
gives the previous count bound with \(\beta_r R\) replaced by
\(\beta_r R+2\epsilon/3\), and \(e\) by \(e+A\). Under the
displayed tradeoff the former is at most \(7/120\), so the
minimum occurs at \(\lambda=1.5\).

For sharpness at equality let \(d=1.5\epsilon\). Give \(H=0,1,2,3\)
probabilities
\[
       33/80-d/3,\quad d,\quad21/80-d,\quad26/80+d/3.
\]
This has mean \(1.5\) and factorial second moment \(99/40\).
Lose the prime on every singleton outcome. Within \(H=2\), put
\(F=3r-2\) on unconditional mass
\((7/80-\epsilon)/(\beta_r(3r-2))\), and zero elsewhere.
The mass fits at both endpoints and hence throughout each
segment. The extra and original false counts can be allocated
randomly within that mass in the prescribed mean proportions.
Success is exactly \(1/2\) since the miss rate there is
\((3r-2)\beta_r\). This establishes sharpness for the count
information alone.

## A uniform bound for the repeated factors

For the bit protocol retain the squarefree term \(\lambda R\).
Replace \(e\) with an allowance for **all** repeated factors
across the original \(T=2^{26}\) labels. The same square-incidence
assumption gives the upper expectation
\[
            2T\sum_{\substack{p>B\\(-58/p)=1}}\frac1{p(p-1)},
            \qquad B=2^{24}.
\]
The replay counted 492,755, 946,391 and 1,822,964 split primes
in the successive octaves up to \(C=8B\). Use 64 equal bins
per octave and \(1/(a(a+1))\) for each prime above a bin's
lower endpoint \(a\). The subtotal is below 0.204336.

For the tail, use the 56 split classes modulo 232, excluding
multiples of the twelve primes from 3 to 43 other than 29.
Let \(\delta=(56/232)\prod_{\ell}(1-1/\ell)\) over those primes.
By inclusion-exclusion and CRT the count in \((C,x]\) is at
most \(\delta(x-C)+56\cdot2^{12}\), since each congruence
has error at most one. Integrating against \(2/x^3\), the
tail costs at most
\[
 2T(1+1/C)\left(\frac{\delta}{C}
             +\frac{56\cdot2^{12}}{C^2}\right)<0.072569.
\]
The combined allowance is below 0.276905. This bound applies to
the model for the full interval including all previously excluded
labels, so it needs no conditioning on passing those sieves.

## Keeping the randomized queries within a fixed budget

Abort the selection if it would exceed \(C_*=2N+40000\) calls.
For the analysis compare to a process that always spends all
32 bits on each label with square \(D_f\), automatically admitting
those labels. This can only increase the call count and the
number of admitted composites. Write \(G\) for their count
including primes. If \(G>6+\lfloor1/\beta_r\rfloor\) then
either \(H\ge7\) or the comparison already admits \(1/\beta_r\)
or more composites. Its minorant is nonpositive either way,
so an abort costs nothing against this lower bound.

In the remaining case, each other label's cost is dominated by
an independent geometric variable of parameter \(1/2\), since
each challenge is fresh. Set
\(m=C_*-32(6+\lfloor1/\beta_r\rfloor)\).
Exceeding the cap requires fewer than \(N\) successes in \(m\)
fair coin tosses under the dominating coupling. Hoeffding gives
\[
             \Pr(\mathrm{overrun})\le
             \exp(-(m-2N)^2/(2m))<10^{-10}.
\]
The resulting floor is
\(47/80-\beta_r(1.5R+0.276905+N/2^{32})-10^{-10}\).
The timing allowance includes a 1,000 second setup and reserves
\((r+1)\cdot2\,300\,000\) T4 seconds for proofs in a 365-day year.
The per-bit figure must cover challenge generation, data movement,
selection, retries and other costs averaged over the cap.

| \(f\) | Tries | Modeled floor | T4 seconds per bit |
|---:|---:|---:|---:|
| 8 | 6 | 50.0592% | 0.55493 |
| 8 | 8 | 52.3794% | 0.38955 |
| 8 | 12 | 54.5964% | 0.05878 |
| 16 | 3 | 50.6509% | 0.80301 |
| 16 | 4 | 52.9776% | 0.72032 |
| 16 | 6 | 55.0816% | 0.55493 |
| 16 | 12 | 56.9968% | 0.05878 |

## Limits on a fixed local implementation

Already at \(a=3\), no fixed residue table on a single split
prime \(p\) can reproduce \(J_f(3,p)\) for all but finitely
many such primes. Let \(H_f\) be the ring class field over
\(K=\mathbf Q(\sqrt{-58})\). The
[class calculation](proth_cm58depth.md) gives
\(A=\mathrm{Gal}(H_f/K)=C_2\times C_f\), with conjugation
acting by inversion. A split prime is good precisely at
the identity. Since \(H_f\) is unramified at 3 and
\(\mathbf Q(\sqrt3)\) ramifies there, the sign of \(\sqrt3\)
is independent of its action on \(H_f\).

Adjoin the roots of unity of order \(\operatorname{lcm}(12,m)\)
for any proposed table modulus \(m\). Take an automorphism that
fixes \(H_f\) and negates \(\sqrt3\). Multiply it by a commutator
of lifts of a generator of \(C_f\) and conjugation. The commutator
acts on the ring class field by a nonidentity square and fixes
the cyclotomic field. By Chebotarev both conjugacy classes occur
infinitely often at the same residue modulo \(m\), but with
opposite output bits.

Even a fixed polynomial over \(K\) whose local root existence
recognizes the positive bit on those split primes must have
degree at least \(2f\). In a common Galois closure over \(K\),
condition on negating \(\sqrt3\). This coset has fraction
\(1/(2f)\) good Frobenius elements, precisely the positive bits
in the coset. The average number of distinct fixed roots over
the coset is an integer. Indeed the average first projects the
permutation representation to invariants under the subgroup
fixing \(\sqrt3\), then permutes that subgroup's orbits. Its trace
counts fixed orbits. The average is positive and at most the
degree divided by \(2f\), proving the bound. Degree-one prime
ideals suffice by Chebotarev since the inert ideals have density
zero. These restrictions concern uniform local implementations.

## Reduced checks

At \(u=16\) take indices 0 through 511 without a sieve. Independent
base-three Proth and FLINT checks agreed on 67 primes. With
supplied factors, the replay checked each bit by Euler powers
and independently by Jacobi evaluation on \(D_f\). All 191
semiprimes gave the exact decision at \(a=3\). Seeded random
challenges retained all primes, 12 composites at \(f=8\) and
9 at \(f=16\). They used 871 calls on 433 labels with nonsquare
\(D_8\) and 878 on 436 with nonsquare \(D_{16}\), catching
every one. The other labels each used their full 32 calls.

At index 38, both conductors give
\(D_f=278903\cdot797039,\ n=D_f\cdot12210857\).
Here \(J_f(3,n)=+1\). The challenge 5 has ordinary
\((5/n)=+1\) but \(J_f(5,n)=-1\). At index 366,261,
\[
 n=541^2\cdot4121838156190722809
\]
has \(D_f=541^2\) for both conductors. Every challenge coprime
to 541 gives a positive bit, illustrating the repeat allowance.

The one-thread nice-19 M4 replay took 0.168945 internal CPU
seconds, 0.36 elapsed and 43,384,832 peak resident bytes.
Exploratory calculations took additional time. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58partial.py
~~~
