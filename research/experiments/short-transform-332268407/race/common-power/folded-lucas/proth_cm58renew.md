# Locating four primes from a single weighted diffusion calculation

For \(n_i=1+29(3073+6i)^2 2^{332192807}\) and any subset of
the \(2^{26}\) labels, consider a random walk that waits on
one label until a stopping condition is met. A **143-bit**
residue of a weighted sum gives the prime count and recovers
all locations if there are at most four. A second version gives
the same integer by ordinary rounding of an expected reward.

Under the previous two assumptions on prime supply alone,
the chance of one to four primes is at least **57.93%**.
The computations below test the identities on smaller inputs.
The unresolved cost is evaluating the aggregate without
enumerating coprime residues or knowing the factors.
[Replay](proth_cm58renew.py)

## Two waiting rules

Write \(L_i=n_i-1,\ C_i=\varphi(n_i),\ D_i=L_i-C_i\).
Draw independently and uniformly from \(1,\ldots,L_i\).
A unit is a draw coprime to \(n_i\).

1. Wait until the first unit. The expected number of draws
   counting the last one is \(T_i=L_i/C_i\).
2. At each step stop successfully with probability \(1/(1+R)\).
   Otherwise draw once, stop unsuccessfully at a nonunit and
   stay at the same index at a unit. The eventual probability
   of success is
   \[
          A_i(R)=\frac{L_i}{L_i+R D_i}.
   \]
   This follows from \((1+R)A_i=1+R(C_i/L_i)A_i\).

For a prime both values equal one. For a composite the
[valuation gap](proth_cm58gap.md) gives
\(\nu_2 C_i\le M-51353\) where \(M=332192807=\nu_2 L_i\).
Thus \(\nu_2D_i=\nu_2C_i\). For any odd positive \(R\),
both \(T_i\) and \(A_i(R)\) are zero modulo \(2^{51353}\).
For rational numbers this means cancel all common factors
and invert the remaining odd denominator modulo that power.

A separate real estimate follows from a prime factor
\(p\le\sqrt{n_i}\) at a composite. Multiples of \(p\) give
\(D_i\ge n_i/p-1\), hence \(D_i/L_i\ge1/(\sqrt{n_i}+1)\).
Take \(R=2^{166096610}-1\). As \(n_i<2^{332192870}\),
each composite contributes \(A_i(R)<2^{-173}\).

## Weights and inversion

Take the prime \(q=67108879\), \(B=2^{29}\), and integer weights
\[
       w_i=1+2^{27}\sum_{j=1}^4 B^{j-1}(i^j\bmod q).
\]
Compute either \(\sum_i w_i T_i\) or \(\sum_i w_i A_i(R)\)
modulo \(2^{143}\). Both return
\[
                  \sum_{i:\ n_i\ {\rm prime}}w_i\bmod 2^{143}.
\]
The second also works by computing the real sum to absolute
error at most \(1/4\) and rounding before reduction. Each
\(w_i<2^{143}\), so the total excess is less than
\(2^{26+143-173}=1/16\) regardless of the number of primes.

The low 27 bits give the exact prime count \(h\). For \(h\le4\)
there are no carries between the power sums, since
\(4(q-1)<B\). Reduce each power sum \(s_j\) modulo \(q\).
Starting with \(c_0=1\), compute
\(c_j=-j^{-1}\sum_{t=1}^j c_{j-t}s_t\) for \(1\le j\le h\).
These are Newton's identities. The monic polynomial with those
successive coefficients has the desired indices as its roots.
Every index is strictly less than \(q\), including label zero.
At \(h>4\) the count is still exact and a subinterval can be
queried if a fast evaluator becomes available.

## Cost of using the walk directly

The rational operation matters. For each composite the failure
probability \(f_i=D_i/L_i\) in the first rule has valuation
at most \(-51353\). Although the series \(1+f_i+f_i^2+\cdots\)
converges in the reals, truncating at \(t\) terms gives valuation
\((t-1)\nu_2 f_i\) since the last term is the unique minimum.
On the full eight-label reduced control the 354-bit example
has valuation \(-293\), against \(-291\) for the other composites.
All weights are odd. The partial sums therefore have denominator
divisible by exactly \(2^{293(t-1)}\) in the sense of two-adic
valuation, confirmed for \(t=2,3,8,16\). For the second rule
a prime would take \(2^{166096610}\) steps on average.
Real rounding of the reward still requires resolving the tiny
failure probabilities before multiplying by \(R\).

There is also a lower bound for a generic finite replacement.
Consider a decision based only on the unit bits of at most
\(t\) independent uniform draws, with rational output in
expectation and **no division by another expectation**. Allow
adaptive stopping and rational coefficients depending on \(L\).
Its expectation is a polynomial of degree at most \(t\) in
the number \(D\) of nonunits by expanding each path probability.
Require an odd value at \(D=0\) and an even value for every
mask with \(\nu_2(L-D)\le M-51353\). Set \(P=2^{M-51355}\).
At \(D=4j,\ P<j<2P\), the composite condition holds and these
masks may respect reflection in pairs. They give \(P-1\)
consecutive even outputs as a function of \(j\). If \(t<P-1\),
integer finite differences extrapolate even values all the
way back to \(j=0\), a contradiction. This is a bound on a
universal estimator from independent bits. It leaves room for
a calculation using the arithmetic positions of the units or
a genuinely rational method with unnormalized counts.

## Probability, validation and resources

Let \(H\) count primes in the full pool. Use only the
[moment assumptions](proth_diffusion_fareybalance.md)
\(1.5\le\lambda=\mathbb EH\le2.2\) and
\(\mathbb E[H(H-1)]\le1.1\lambda^2\).
For integer \(h\ge0\),
\([1\le h\le4]\ge h(5-h)/6\). The minimum of
\((4\lambda-1.1\lambda^2)/6\) is \(869/1500\) at 2.2.
This lower bound is sharp for those assumptions, with mass
\(869/1500\) at three, \(0.0924\) at five and the rest at zero.
The floor applies if the readout can be obtained. At the
assumed costs of 1,000 setup seconds and two 2,300,000-second
proof runs, the entire selection and decoding calculation
gets 26,935,000 T4 seconds, or about 1.941 per
[remaining label](proth_cm58lowpart.md).

Direct enumeration of all nonzero inputs for \(233,14849,
503047,59393,237569\) gave \(232,14340,467712,59392,236544\)
units. The rational equations agreed with FLINT's totients.
These include the earlier trace collision and zero profile.
The [three larger counterexamples](proth_cm58walk.md) at
197, 201 and 354 bits have valuation gaps 127, 141 and 293.
All three vanish at parity. Only the last vanishes at 143 bits.

At \(M=295\) the prime indices were \(73,89,167,168,173\) in
a deliberately selected control. Indices \(773,789,17819131\)
had prime factors \(37,61,16788067\) with prime cofactors.
Use their known unit counts. On all 255 nonempty subsets,
both rational residues, the rounded second rule with
\(R=2^{351}-1\) and the known answers agreed. For counts above
four the decoder reported the count. A further 896 planted sets
tested the field inversion, overflow handling and endpoint labels.

The final nice-19 M4 replay used 0.823 CPU seconds, 1.23 elapsed
and 32,423,936 peak resident bytes. Pilots and regression were
additional. No GPU or Colab use. The final Proth proof remains
necessary for a prize submission.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58renew.py
~~~
