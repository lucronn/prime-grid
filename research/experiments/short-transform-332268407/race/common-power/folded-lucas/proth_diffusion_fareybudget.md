# Sparse terms and short divisors in the norm screen

For the [quadratic pool](proth_diffusion_fareypool.md), each extra
positive norm point certifies a composite. There are two natural
ways to sample the sum in the [layer screen](proth_diffusion_fareydepth.md).
Their costs depend on what one sample reveals.

* **Uniform coordinate draws.** Even after simultaneous local square
  tests at all odd moduli through \(2^{26}\) and arbitrary dyadic
  precision, \(2^{100}\) draws from the first 60 layers hit any
  actual extra point with probability at most \(2^{-12\,337\,666}\).
  This bound holds for the fixed original trial survivors, allowing
  each draw to check every survivor.
* **Testing divisors.** Under the local comparison below, give away
  every trial result through \(2^{160}\), all progressions at divisors
  made of these primes, and any further \(2^{100}\) individual
  divisors of any size up to the square root. Even with arbitrary
  adaptive grouping the chance of finding a prime in 12 final
  attempts stays under **0.004269%**.
* **Free divisor cutoff.** Under the same conditional marginal cap,
  a cutoff at \(2^{6\,293\,000}\) leaves success below 50%.
  An explicit shared-unit model at the central prime yield pushes
  this threshold above \(2^{10\,460\,000}\).

These results constrain sampling and truncating the *terms* of
the sums. An algorithm for an entire coefficient, or a method
concentrating draws on actual points using arithmetic beyond the
specified local information, has a different cost model.
[Reproduction code](proth_diffusion_fareybudget.py)

## Coordinate samples after local square tests

Set \(u=166\,096\,403\), \(s_i=3073+6i\), \(0\le i<T=2^{26}\),
\(n_i=1+58(2^u s_i)^2\). Write
\[
 M_i=(2^{u-1}s_i)^2,\qquad K(a)=a(29a+1)/2.
\]
In layer \(t\) a term is present if \(M_i-K(a)=j^2>0\)
with \(\nu_2(j)=t\). Each such \(a\) gives a distinct positive
norm point \((|58a+1|,2j)\). The known point has \(t=u-1\).
For \(0\le t<60\), put \(a=2^{2t+1}h\) and impose
\[
 h\equiv -1-29\cdot 2^{2t+1}\pmod8.
\]
This odd class gives \(K(a)/4^t\equiv-1\bmod8\) by \(h^2=1\bmod8\).
Consequently \(M_i-K(a)\) is \(4^t\) times a unit equal to one
modulo eight. It is a square at every dyadic precision with
the desired valuation.

Let \(P\) be the lcm of all odd test moduli. Impose also \(P\mid a\).
Then \(M_i-K(a)\equiv M_i\bmod P\), a square with the *same*
root \(2^{u-1}s_i\) modulo all those moduli. The Chinese
remainder theorem puts \(a\) in one class modulo \(2^{2t+4}P\).
The range \(1\le a\le2^{u-4}\) keeps the residual positive.
Thus at least \(\lfloor 2^{u-2t-8}/P\rfloor\) positions per
label and layer pass all local tests.

Write \(\psi(x)=\sum_{p^k\le x}\log p\) with \(k\ge1\) and
natural logarithms. Every prime power in \((m,2m]\) contributes
\(\log p\) to \(\log\binom{2m}{m}\) by the factorial valuations.
Summing the resulting upper bounds at powers of two yields
\(\psi(2^b)\le 2^{b+1}\log2\). Since the log of the lcm through
\(2^{26}\) is exactly \(\psi(2^{26})\), we can use
\(P\le2^{2^{27}}\). This gives at least \(2^D\) local positions,
where \(D=u-126-2^{27}\), even on the last retained layer.

On each original survivor every prime factor exceeds \(2^{17}\)
and \(n_i<2^{332\,192\,870}\). Hence the number of prime factors
with multiplicity satisfies \(\Omega(n_i)\le19\,540\,757\).
The total number of actual positive points is
\(\tau(n_i)/2\le 2^{\Omega(n_i)}\) by the
[norm bijection](proth_diffusion_fareywhole.md).

Allow the layer, labels and odd moduli to be chosen adaptively.
Conditionally on the history and those choices, suppose the
probability of any one proposed offset on each inspected label
is at most \(2^{-D}\). Uniform draws with replacement from the
locally admissible positions satisfy this, including draws
conditioned on all the specified local tests simultaneously
at many labels. The displayed CRT progression works for all
the labels at once. Dependence across labels in one draw is
arbitrary. A union bound gives
\[
 \Pr(\text{any actual term hit})
 \le 2^{100}\,2^{26}\,2^{19\,540\,757-D}=2^{-12\,337\,666}.
\]
The same conclusion holds for uniform draws without replacement
from one fixed set, by exposing a random order on that set
and querying its first \(2^{100}\) positions. More generally, losing
\(k\) bits in the pointwise conditional probability cap multiplies
the displayed bound by \(2^k\). A sampler observing only term
presence can be coupled to one returning all zeros until the
first hit. Its probability of improving the search by that
feedback alone is bounded by the same expression.

## What information does divisor truncation give?

Define \(B=2^{17}\), \(Y=2^b\), \(b\ge64\), and
\(\chi=(-232/\cdot)\). A split prime has \(\chi(p)=1\).
Let
\[
 R(Y)=\prod_{\substack{B<p\le Y\\\chi(p)=1}}
       \left(1-\frac2{p-1}\right)^{-1}.
\]
Use \(v=1.125\cdot10^{-7}\), the [raw comparison](proth_diffusion_fareyraw.md)
prime cap. After [known exclusions](proth_diffusion_fareysample.md)
there are 19,611,146 unresolved labels. The provisional 365-day
budget, with 1,000 seconds of setup, 2,300,000 seconds per
attempt and one independent repeat, allows 12 attempts if all
the information gathering is free.

Give the selector the joint local data at **every** prime up to
\(Y\), including all valuations and root choices. This determines
all positive form progressions at every \(Y\)-smooth divisor
\(d\) (all prime factors at most \(Y\)), even \(d>Y\).
Logarithmic bins, restrictions on the valuation of the second
coordinate and sums over groups of labels may use these data
arbitrarily. For a larger divisor containing a prime above \(Y\),
count one test for each distinct \(d\) whose progressions could
contribute. Only proper divisors \(d\le\sqrt{n_i}\) are queried,
since the form enumeration takes the smaller member of each pair.

The following are comparison assumptions about unknown factor
patterns, conditional on the local data through \(Y\).
The last section gives a model realizing both.

1. Each remaining label has probability at most \(vR(Y)\) of
   being prime.
2. Each fixed prime \(p>Y\) in the smaller-divisor range hits
   each label with probability at most \(2/(p-1)\).

Consider an adaptive strategy with at most \(Q\) nonsmooth
divisors. Fix its random coins and the local data. Run it with
every nonsmooth divisor returning zero incidences and every
terminal proof attempt returning failure. Its at most twelve
terminal labels have total probability at most \(12vR(Y)\)
of containing a prime. For each nonsmooth divisor on this path
choose any one prime divisor \(p>Y\). A positive incidence at
any label requires this prime, of probability at most \(2T/Y\)
by a union bound. Up to the first such incidence or success
the actual transcript agrees with this path. Therefore
\[
 \Pr(\text{discovery})\le 12vR(Y)+2TQ/Y.                         \tag{1}
\]
This uses only the two conditional bounds. It allows correlations
between all the labels and among larger prime incidences.
A truly aggregated operation capable of summing exponentially
many nonsmooth rows in one step would pay for a different
primitive. Here \(Q\) measures the number of contributing
divisor indices inspected, including those covered in groups.

At \(b=160,\ Q=2^{100}\), the extra term in (1) is \(2^{-33}\).
The finite estimates below give an overall ceiling of
0.000042685. At \(Q=0\) the following entries round upward.

| Exponent \(b\) in \(Y=2^b\) | \(R(Y)\) upper | Success upper from (1) |
|---:|---:|---:|
| 64 | 14.394 | 0.00001944 |
| 160 | 31.618 | 0.00004269 |
| 1,024 | 186.730 | 0.00025209 |
| 10,000 | 831.535 | 0.00112258 |
| 1,000,000 | 59,021.586 | 0.07967915 |
| 6,293,000 | 370,342.731 | 0.49996269 |

## Explicit finite bound for the sieve gain

Let \(L=L(1,\chi)=2\pi/\sqrt{232}\) by the
[quadratic class number calculation](proth_diffusion_fareypool.md).
The character has period 232, zero total and partial sums of
absolute value at most eight by direct enumeration. Put
\[
 M(x)=\prod_{p\le x}(1-1/p)^{-1}(1-\chi(p)/p)^{-1}.
\]
For split primes above \(B\) the ratio of the desired local
factor to the corresponding \(M\) factor is
\((p-1)^3/(p^2(p-3))\le1+4/p^2\). At all other primes the
\(M\) factor is at least one. Thus
\[
             R(Y)\le e^{4/B}M(Y)/M(B),\qquad
             M(B)>8.6586269641 .
\]
The replay computes this denominator with 160-bit balls.
Write \(y=\log Y\). We bound the numerator in two ways.

### Short ranges

Write \(\Lambda_K(p^k)=(1+\chi(p)^k)\log p\), zero away from
prime powers. It is nonnegative and at most twice the ordinary
von Mangoldt function. From the earlier dyadic binomial bound,
\(\psi(x)\le4x\log2\) for all \(x\ge1\). Hence
\(\psi_K(x)=\sum_{n\le x}\Lambda_K(n)\le6x\).
The factorial identity
\(\sum_{p^k\le Y}\lfloor Y/p^k\rfloor\log p=\log(Y!)\)
gives
\(\sum_{n\le Y}\Lambda_K(n)/n\le2y+6\).
The terms with \(p\le Y,\ p^k>Y\) contribute at most
\(8y/(\sqrt Y-1)<1\) more. Indeed for each \(p\le\sqrt Y\)
the geometric tail without the \(\log p\) factor is at most
\(4/Y\). For \(p>\sqrt Y\) it is at most \(4/p^2\), and
\(\sum_{j>\sqrt Y}j^{-2}\le1/(\sqrt Y-1)\).

Move the Euler factors of \(M(Y)\) from exponent one to
\(1+\delta\) with \(\delta=1/(2y+7)\). Their log loss is
at most \(\delta(2y+7)=1\), using the positive logarithmic
series and \(1-e^{-x}\le x\). At that exponent the full
Euler product is at least the partial product. The zeta
factor is at most \(1+1/\delta\). For \(s\ge1\),
\(|L'(s,\chi)|\le16/e\) by partial summation against
\(\log x/x^s\), whose total variation is \(2/(es)\).
Consequently
\[
             M(Y)\le e(2y+8)\big(L+16/(e(2y+7))\big).
\]

### Large ranges

Here is an explicit estimate with the leading constant of Mertens'
theorem for this quadratic field. For
\(a(n)=\sum_{d\mid n}\chi(d)\) and \(A(x)=\sum_{n\le x}a(n)\),
\[
               |A(x)-Lx|\le33\sqrt x.
\]
Indeed, split the sum \(\sum_{d\le x}\chi(d)\lfloor x/d\rfloor\)
at \(m=\lfloor\sqrt x\rfloor\). Up to \(m\) the floor errors cost
at most \(m\). Beyond \(m\) reverse the summation, giving absolute
value at most \(16x/(m+1)\) by the character partial sums.
The omitted tail \(x\sum_{d>m}\chi(d)/d\) is bounded by another
\(16x/(m+1)\).

Logarithmically differentiating \(\zeta(s)L(s,\chi)\) in its
region of absolute convergence gives the coefficient identity
\[
  \sum_{n\le x}a(n)\log n=\sum_{d\le x}\Lambda_K(d)A(x/d).
\]
The left side differs from \(L(x\log x-x+1)\) by at most
\(33\sqrt x(\log x+2)\le66x\) by partial summation. Replacing
\(A(x/d)\) on the right by \(Lx/d\) costs at most \(396x\),
since \(\sum_{d\le x}\Lambda_K(d)/\sqrt d\le12\sqrt x\)
by partial summation with \(\psi_K\). Thus
\[
 E(t)=\sum_{d\le e^t}\Lambda_K(d)/d-t,\qquad
 |E(t)|\le1+462/L<1200\qquad(t\ge0).
\]
A second partial summation, for \(t\ge\log2\), gives
\[
 G(t)=\sum_{2\le d\le e^t}\frac{\Lambda_K(d)}{d\log d}
      =\log t+C+\frac{E(t)}t-\int_t^\infty E(v)\frac{dv}{v^2}.
\]
To identify the constant, take \(z\downarrow0\) in
\(z\int_0^\infty G(t)e^{-zt}\,dt=\log(\zeta(1+z)L(1+z,\chi))\).
The contribution of \(\log t\) is \(-\gamma-\log z\).
The error terms vanish by the bound on \(E\), and the interval
below \(\log2\) contributes a vanishing correction. The pole of
zeta has residue one, giving \(C=\gamma+\log L\). Therefore
\(|G(y)-\log y-C|\le2400/y\).
The prime-power tail above \(Y\) in \(\log M(Y)\) costs at most
\(8/(\sqrt Y-1)\) by the geometric sums from the short ranges,
now using \(1/k\le1\). This proves
\[
       M(Y)\le e^\gamma L y
                  \exp\big(2400/y+8/(\sqrt Y-1)\big).
\]
The replay takes the better upper estimate and uses
\(\sqrt Y\ge 2^{32}\) to keep arithmetic small.

## One comparison experiment with shared masks

At each unexamined prime above \(B\) through \(2^{166\,096\,435}\),
draw an independent uniform unit in place of \(2^u\), shared
across all labels. Lift it uniformly for higher powers. Keep
the previously examined primes fixed and use the unresolved
pool. Each label has zero or two excluded units, giving the
second assumption when data through \(Y\) are revealed.
Call the survival probability over all unexamined primes
\(s_i^*\). Give each label an independent acceptance coin of
probability \(p_i/s_i^*\), with \(p_i\le\min(v,s_i^*)\).
Mark it as a winner exactly when it survives and the coin
succeeds. Upon revealing all data through \(Y\) the resulting
probability is zero or at most \(p_i R(Y)\). This proves the
first assumption in this experiment.

The full-range estimate gives \(s_i^*>1.02358\cdot10^{-7}\).
Thus a common \(p_i=1.78825/19\,611\,146\) is feasible.
The experiment has the [central mean](proth_diffusion_fareypool.md)
and its pair inflation is at most \((131072/131070)^2\)
by the [shared-residue argument](proth_diffusion_fareyhash.md).
It is a local probability model. Actual powers are fixed and
the synthetic masks need not come from integers of the target size.

For \(Q=0\) one can sharpen (1) in this experiment. At each
prime above \(Y\) the excluded pairs of the at most twelve distinct
terminal labels on the all-failure path are disjoint, since
\(p>s_i+s_j\) for every pair. Compare to independent exclusions
with the same marginal probabilities \(w_i\le2/(p-1)\).
The shared mask has at most one exclusion. Its probability of
no exclusions is at most that in the independent model by the
union bound. Positive differences therefore occur only on
singleton masks, with total at most
\(\sum_i w_i\sum_{j\ne i}w_j\le528/(p-1)^2\).
This bounds total variation at the prime. Summing over the
independent primes and retaining the same acceptance coins
costs at most \(528/(Y-1)\) by coupling. Hence the success
probability is at most
\[
 1-\big(1-p_*R(Y)\big)^{12}+\frac{528}{Y-1},
     \qquad p_*=\max_i p_i,\quad p_*R(Y)\le1.
\]
At \(p_*\le v\) this is below 0.499975 for \(b=8\,478\,000\).
At the central common prior it is below 0.499956 even for
\(b=10\,460\,000\). Stronger trial information may have value
if a way to obtain it becomes available.

## Replay

The replay verified 1,143 CRT offsets on 36 small settings by
explicit square tables, 4,096 logarithmic convolution identities
and 90 shared-mask distributions by exhaustive counting. The
observed product gain from \(2^{17}\) to \(2^{18}\) in the local
formula was 1.05883737 against the Euler-product upper 1.05886935.
The single-thread low-priority M4 replay took 0.0336 internal
CPU seconds, 0.30 elapsed and 52,002,816 peak resident bytes.
Small numerical pilots were additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybudget.py
~~~
