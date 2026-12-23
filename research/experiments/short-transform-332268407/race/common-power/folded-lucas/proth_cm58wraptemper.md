# Tempering the idempotent count

One equilibrium sample in each of the two [candidate bands](proth_cm58wrapbitlength.md)
would classify the entire pool with error below
\(8.41\cdot10^{-8}\) at suitably chosen weights. It would
bypass estimation of the bit length. Getting these samples
from the unfactored inputs is the open operation.

In a direct parallel-tempering check, even the one-component
example \(q=17\) produced **zero visits** to the marked state in
1,000 sweeps at the largest weight, where its equilibrium
probability exceeds 95%. Below, the stationary probability of
entering that state gives a mixing bound for arbitrary temperature
schedules with local edits and replica exchanges.
[Replay](proth_cm58wraptemper.py)

## What to read from the samples

Write \(I_H(x)\) for the number of idempotents modulo \(H\)
annihilating each coordinate of the \(d\)-tuple \(x\). Use the
Gibbs distribution \(\pi_t(x)=I_H(x)^t/Z_{d,t}(H)\) with
\(T=2^t\). Call a full prime power \(q=p^e\parallel H\)
active when the tuple is zero modulo \(q\). CRT makes these
components independent. The local all-zero tuple has weight
\(T\) and each other tuple has weight one. Thus
\[
 \alpha_q(t)=\Pr(q\text{ active})=\frac{T}{q^d-1+T}.
\]
Conditional on inactivity, the component is uniform over its
\(q^d-1\) other tuples. This describes its law even when the
factorization is unavailable.

For each band let \(H\) be the product of the chosen labels.
For one sample, report all indices for which some coordinate
is **nonzero** modulo \(n_i\). The readout needs only the
individual labels. A reported candidate still requires a
primality proof.

Use the [frozen pool](proth_cm58wrapkernel.md) of 11,186,716
pairwise coprime labels. Let \(M=332192807,\ n_i=1+k_i2^M\),
\(k_i=29(3073+6i)^2\). In each band put \(a=M+l-4\)
and \(t=da-b\).

| \(l\) | Multiplier interval | Labels | Gap \(g\) |
|---:|---|---:|---:|
| 28 | \([2^{28},2^{46})\) | 43,124 | 7 |
| 46 | \([2^{46},2^{63})\) | 11,143,592 | 8 |

A prime label is larger than \(2^{a+4}\), so its omission
probability is at most \(2^{-4d-b}\). Every composite label
has two or more distinct prime factors. An even power is
impossible modulo three. For an odd proper power \(n=u^j\),
the odd geometric sum forces \(2^M\mid u-1\), making the
power too large. Split its full prime powers into two nonempty
groups. Each group product is below \(n_i/2^{29}<2^{a-g}\)
by the sieve. In each group the sum of \(d\)-th powers is
at most the \(d\)-th power of the product, by merging factors
of size at least two. The probability of reporting a composite
is therefore at most \(\sum_{q\parallel n_i} q^d/T\le2^{1-gd+b}\),
where the sum uses full prime powers. Use the larger of the two
error bounds per label and sum over both bands.

| Lower band \((d,b)\) | Upper band \((d,b)\) | Whole-pool error bound |
|---|---|---:|
| \(8,11\) | \(8,15\) | \(8.40827\cdot10^{-8}\) |
| \(5,7\) | \(6,11\) | 0.000645621 |

Total variation errors of the two samplers add to these bounds.
Even \(d=1,b=1\) gives per-label error at most \(1/32\).
Nineteen independent draws in each band and a majority vote
per label give error below 0.000709 by the binomial tail and
union bound. With one coordinate, resampling a whole site
already requires sampling the full Gibbs distribution.

## A barrier for local updates, including replica exchange

Fix one component \(q\) and suppose a step changes at most
\(k<d\) coordinates of a tuple. For an inactive tuple to become
active, all \(d-k\) unchanged coordinates must already be zero
modulo \(q\). For a fixed block, conditional on inactivity at any
temperature, this happens with probability
\[
             \frac{q^k-1}{q^d-1}\le q^{k-d}.                \tag{1}
\]
For an exact conditional heat-bath update on a fixed block the
stationary flow into the active state is exactly
\[
        \alpha_q(t)\frac{q^k-1}{q^k-1+T}.
\]
This follows by counting exits, since an active state leaves
when the new block is nonzero. For arbitrary adaptive block
selection, a union over \(\binom dk\) blocks in (1) bounds
the probability of any opportunity to enter.

Consider a stationary parallel-tempering algorithm with
\(R\) independent Gibbs replicas at its assigned temperatures.
Let \(K\) count active replicas for this \(q\). Swaps of entire
replicas and changes of temperature leave \(K\) invariant.
Each round may permute tuples and modify up to \(k\)
coordinates in each, even with state-dependent block choices.
The chance of an increase in \(K\) at stationarity is at most
\(R\binom dk q^{k-d}\) by (1).

Suppose the schedule includes even one replica with
\(\alpha_q\in[1/3,2/3]\). Every integer temperature from zero
through the transition suffices, since the odds double at
each step. At equilibrium \(K\) is a sum of independent
Bernoulli variables. Conditioning on all the other replicas
shows that no atom exceeds \(2/3\). Some threshold therefore
splits its probability into two tails each of mass at least
\(1/6\), by accumulating mass until it first reaches \(1/6\).
Let \(A\) be the larger tail. The stationary one-step probability
flow \(Q\) across this cut in either direction is the same
by stationarity, so \(Q\le R\binom dk q^{k-d}\).
Starting in equilibrium conditioned on the smaller tail,
the probability of being in \(A\) after \(s\) rounds is at
most \(sQ/\pi(A^c)\), by a union bound on crossings in the
stationary trajectory before conditioning. Since
\(\pi(A)\ge1/2\) and \(\pi(A^c)\ge1/6\), the worst-start
mixing time to total variation \(1/4\) obeys
\[
            t_{\rm mix}(1/4)\ \ge\
                  \frac{q^{d-k}}{24 R\binom dk}.
\]
The same cut works for a single simulated-tempering chain
when the stationary active and inactive masses both exceed
\(1/6\), using its Gibbs law conditional on the temperature.
For \(d=8,\ k=1\), every \(q>948967414\) gives over
\(2^{201}/R\) rounds if the corresponding transition is covered.

This is a worst-start result with a specified cut. It leaves
open nonlocal moves, special initializations and schedules
that skip the transition. Whole-tuple draws would jump the cut.
The next two calculations address initialization and the
information content of such draws.

## Starting at uniform and using importance weights

Start particles at uniform tuples. Consider exact fixed-block
heat baths, swaps and importance resampling with choices driven
by temperatures, observed energies and independent randomness.
Until the frozen coordinates are all zero modulo some component,
every heat bath is uniform because every completion of the
block keeps all components inactive. All importance
weights from changing \(t\) equal one while every component
is inactive.

Couple this procedure to one that always refreshes the selected
block uniformly and always uses the inactive energy for its
decisions. In this latter process each inspected tuple has a
uniform marginal, even if cloning creates dependencies. The
first opportunity to differ, including an initially active
particle, is bounded by a union over inspections of this
reference process. With \(Y=948967414\) and the
[shared reciprocal bound](proth_cm58wrapkernel.md)
\(\sum_{p\mid H}1/p<1.14\), a single-site inspection for
\(d=8\) costs probability at most
\[
                 \sum_{q\parallel H}q^{-7}
                      <1.14/Y^6<1.561\cdot10^{-54}.
\]
A 50% chance of even one such opportunity requires a budget
above \(3.20\cdot10^{53}\) inspections. This applies to the
specified uniform-start scheme. Raw residue-dependent
selection or arithmetic using already identified factors
can alter the reference marginal. Ordinary uniform importance
sampling without local moves requires an entire zero component
and has the smaller bound \(1.14/Y^7\) per draw.

## What an intermediate-temperature sampler would provide

For an individual composite with at least two full prime-power
components, a sampler for \(d=8\) at requested integer \(t\)
gives a proper factor with probability at least \(4/9\) in
at most 31 calls at the prize width. Use
\(G=\gcd(n,x_1,\ldots,x_8)\). Search the integers from zero
through \(4\operatorname{bitlength}(n)\) by binary search.
At each midpoint sample once. Return \(G\) if proper, go
higher for \(G=1\), and lower for \(G=n\).

For the proof let \(q_*\) be the smallest full prime power
and \(t_*\) the first integer with \(\alpha_{q_*}\ge1/2\).
It lies in the search interval since \(q_*\le\sqrt n\).
There \(u=\alpha_{q_*}\in[1/2,2/3]\). Another component
has activation \(v\le u\). Disagreement forces a proper GCD,
with probability \(u+v-2uv\ge2u(1-u)\ge4/9\).

At an earlier midpoint \(u<1/2\), write \(P_1,P_n,S\) for
the probabilities of a unit, zero tuple and proper GCD.
Then \(P_n\le u^2\) and \(1-P_1\ge u\), so
\(S\ge(1-P_1)/2\). At a later midpoint \(u>1/2\),
\(P_1\le(1-u)(1-v)\) and \(P_n\le v\), giving
\(S\ge(1-P_n)/2\). The immediate chance of success at any
non-target node plus the chance of the desired branch times
\(4/9\) is at least \(4/9\). Backwards induction proves the
claim. Approximate sampling with fresh per-call total variation
error \(\epsilon\) reduces the bound by at most \(31\epsilon\).

With precisely two components, one draw at
\(t=\lfloor4\log_2 n\rfloor\) suffices for the same guarantee.
The two activation odds \(a,b\) satisfy \(1/4\le ab\le4\)
by \(n=q_1 q_2\) and \(q_i\ge3\). Disagreement has probability
\[
   \frac{a+b}{1+a+b+ab}\ge
   \frac{2\sqrt{ab}}{(1+\sqrt{ab})^2}\ge4/9 .
\]
This reduction requires an endpoint sampler that supports
requested intermediate weights.

## Checks

Direct enumeration of constrained idempotents and block
conditionals verified 50 flow identities at moduli 15, 21
and 45. Exact rational recursion for binary search covered 147
odd composites through 511 with at least two distinct primes.
Minimum success was 0.836092 at 323. For the 129 inputs with
exactly two full prime powers the one-draw minimum was
0.517018, also at 323.

The following separate experiment uses single prime components,
an initially uniform replica at every integer from zero through
\(t_*+4\), one exact random-site heat bath per replica per
sweep, and alternating adjacent Metropolis exchange pairs.
The first-passage column is computed independently at the
fixed critical temperature starting with no coordinate zero.
The last two columns compare 1,000 visits to the largest
weight with the equilibrium probability of activation there.

| \(q\) | \(t_*\) | Mean updates to first activation | Replicas | New activations | Observed active fraction | Equilibrium |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 13 | 4,156.03 | 18 | 2 | 0.322 | 0.95234 |
| 5 | 19 | 116,844.13 | 24 | 0 | 0 | 0.95551 |
| 17 | 33 | 503,595,117 | 38 | 0 | 0 | 0.95170 |
| 257 | 65 | \(8.50\cdot10^{16}\) | 70 | 0 | 0 | 0.96877 |

For first passage, let \(z\) count zero coordinates. The
upward transition has probability \((d-z)/(dq)\) except
at \(z=d-1\), where the final \(1/q\) becomes
\(T/(q-1+T)\). The downward probability below \(d\) is
\(z(q-1)/(dq)\). For the mean hitting time \(E_z\), the
first-step equations give
\(E_z-E_{z+1}=(1+P_{\rm down}(E_{z-1}-E_z))/P_{\rm up}\)
with the downward term zero at \(z=0\). The replay sums
these differences and checks the last one against
\((q^d-1)(q-1+T)/((q-1)T)\).

The replay took 0.313 internal CPU seconds, 0.49 seconds
elapsed and 18,841,600 peak resident bytes, using one
low-priority thread and zero GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_cm58wraptemper.py
~~~
