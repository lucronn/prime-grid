# Time allowed for a pair of hidden-sign predictions

On the [30-bit Riesel list](paired_band.md), a perfect prime response
would allow **2.109848 seconds per complete trial**, including both
predictions. At 95% prime pass rate the allowance falls to **1.300047
seconds**. These are one-year cost targets. The existence and speed of
a suitable predictor, the prime density, and the time for the final
Lucas proof and independent verification are assumptions.
[Replay](sign_budget.py) · [Schedules and bounds](sign_budget.json)

In the [small prime trials](sign_game.json), the full modular power
passed 4,096 of 4,096 trials. The three shorter substitutions passed
2,041 to 2,092 trials each. The schedules require a faster predictor
with much higher accuracy than those substitutions achieved.

| Prime trial pass on units | Positions | Maximum rounds | Total trial cap | Seconds per trial | Modeled success floor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100% | 4,400,000 | 224 | 12,800,000 | 2.109848 | 50.6065% |
| 95% | 6,370,000 | 600 | 20,750,000 | 1.300047 | 50.4476% |
| 100% | 7,100,000 | 224 | 20,600,000 | 1.310973 | 67.9833% |
| 95% | 7,100,000 | 600 | 23,100,000 | 1.167791 | 54.1325% |

These rows require every composite in the cohort to pass a trial with
probability at most 65%. The last section budgets for exceptions.
The 95% target measures agreement across a **pair** of outputs with a
known tag. An error bound of 2.5% per output suffices by a union bound.

## Obtaining the composite ceiling

Write \(\chi\) for the Jacobi character modulo a candidate \(n\).
First take \(t,u,v,w\) independent uniform units. Draw three independent
uniform prime units \(s,s',a\) per trial, each of 96 or 128 bits.
An independent fair sign may multiply \(a\). Use
\[
 d=\chi(s)s,\quad d'=\chi(s')s',\quad t'=aw^2t .
\]
For a fixed predictor \(F\) returning one sign, set
\[
 Z(t,u,d)=F(n,d,u(t^2+d),ut).
\]
The last two inputs are canonical residues. Pass if
\(Z(t,u,d)Z(t',v,d')=\chi(a)\).
Each invocation sees only its own inputs, with independent private
coins if needed. The scoring logic keeps the seeds, tag, other label
and other output private. Prime perfection on units follows whenever
the output is \(\chi(t)\), since \(\chi(t')=\chi(a)\chi(t)\).

Let \(G(t)=\mathbb E_{u,d} Z(t,u,d)\), averaging over any coins too.
Expanding in multiplicative characters and averaging over \(t,w\)
gives
\[
 2\Pr(\text{pass on units})-1
   =\sum_{\psi^2=1}|\widehat G(\psi)|^2\mathbb E_a(\chi\psi)(a).
\]
The square in the multiplier kills all nonquadratic frequencies.
Under the [short prime twist hypotheses](twist_bias.md), including
GRH, the absolute bias of any nonprincipal quadratic character is
at most \(\delta=2^{-15}\). A random tag sign can only reduce the
absolute bias. If at least two distinct primes have odd multiplicity
in \(n\), the [single-label involution](twist_bias.md#the-blinded-game)
gives \(|\widehat G(\chi)|\le(1+\delta)/2\).
Parseval bounds the remaining squared mass by one. Thus the unit
pass probability is at most
\[
 p_u=\tfrac12\left(1+((1+\delta)/2)^2+\delta\right)<0.6251 .
\]

In the actual sampler the four inputs are uniform residues up to the
CRT error below. On ideal uniform residues the chance any is a nonunit
is at most \(b=4\lfloor332192839/30\rfloor 2^{-30}\), since every
prime factor exceeds \(2^{30}\). Even crediting every such event as
a pass gives \(p_u+(1-p_u)b<0.65\). For a prime the chance of any zero
over \(R\) rounds is at most \(4R/n<10^{-9}\), charged as a loss.

## Stopping rules

Use independent ideal trials at one position with composite pass
ceiling \(p_0\). For a perfect prime response, reject on the first
miss and advance after \(R\) consecutive passes. Composite advancement
has probability at most \(p_0^R\). The untruncated geometric waiting
time gives upper bounds \(\mu=1/(1-p_0)\) and
\(m_2=(1+p_0)/(1-p_0)^2\) on the first two raw moments of trial count.
At \(p_0=0.65\) this costs at most \(20/7\) trials per composite on average.

For \(p_1=0.95\), start at zero and add \(g=\log(p_1/p_0)\) on a pass
or subtract \(l=\log((1-p_0)/(1-p_1))\) on a miss. Reject at or below
\(-A\), advance at or above 100, and reject unresolved inputs after
\(R\) trials. At \(p_0=0.65\), choose \(A=0.01\). The
[likelihood walk](bin_tolerance.md#stopping-and-time-accounting)
bounds false advancement by \(e^{-100}\) and gives the mean, raw
second moment and prime rejection bound using the first 512 exact
lower exits. The replay checks these exit sums on all 4,096 tapes
of length 12 at each noisy setting.

For the timeout bound, a full tape without either exit has pass
fraction below \(x=(100/R+l)/(g+l)<p_1\). The binomial Chernoff bound
on this event is
\[
 \exp\left(-R\left[x\log(x/p_1)+(1-x)\log((1-x)/(1-p_1))\right]\right).
\]
At \(R=600\) this is below 0.000146. Counting both types of rejection
and the zero loss, prime retention is at least 0.699824493, with mean
composite work below 3.192 trials.

An independent recurrence uses integer path weights with a common
denominator \(20^j\) at step \(j\), applying both boundaries through
all 600 steps. On ideal unit-rate endpoints it gives mean charged
work 3.1916805 trials, composite advancement about \(2.17\,10^{-44}\)
and prime retention about 69.9965%. These check the stopping rules
under the assumed pass rates.

## Shared inputs and campaign risk

Use four fresh independent 664,385,838-bit seeds per round across the
active positions. Reduction and unit scaling give the four hidden
residues. The [pairwise CRT argument](crt_cost.md#pairwise-distribution)
bounds the total variation on any pair of complete tapes by
\(4R2^{-160}\). We allow \(\tau=6R2^{-160}\) throughout. Independent
per-position twists and private randomness preserve this bound.
The analysis preassigns full tapes before any stopping decisions.

Use the [prime-location model](bin_budget.md) of independent indicators
with probabilities in \([d,d_+]\), where \(d=160846852/10^{15}\) and
\(d_+=d+10^{-15}\). Let \(X\sim\operatorname{Binomial}(N,d)\).
For retention floor \(r\), credit the first two primes with
\[
 r\Pr(X\ge1)+r(1-r)\Pr(X\ge2)-\tau .
\]
The pairwise bound suffices after conditioning on prime locations.
Deduct \(\binom N{17}d_+^{17}\) for more than 16 primes and
\(N(f+\tau)<2^{-110}\) for any ordinary false advance, where \(f\)
is the ideal composite advance bound.

Charge \(16R\) trials for primes and let \(C\) be the campaign cap.
For each ordinary composite subtract its own ideal mean from its
charged work, which lies between zero and \(R\). The ideal centered
product vanishes for distinct positions, and each centered product
lies in \([-R^2,R^2]\), so shared seeds change its expectation by
at most \(2R^2\tau\). The diagonal ideal moments are at most \(m_2\).
Deduct the resulting second-moment overrun bound
\[
 \frac{Nm_2+2(NR)^2\tau}{(C-16R-N\mu)^2}.
\]
Every denominator uses a strictly positive margin.

The [time allocation](screen_band.json) leaves 27,023,977 seconds
after sieving and two proof slots. Reserve eight shared operations
at ten seconds each per round. The remaining \((27023977-80R)/C\)
seconds per trial cover both predictions, label construction, local
prime generation, memory traffic and all other costs. At a weaker
composite ceiling of 85%, the allowances for the perfect and noisy
plans fall to 0.905234 and 0.264375 seconds. At 90% they fall to
0.602952 and 0.078893 seconds. These sensitivity rows use the
cohort sizes and barriers in the recorded schedules.

## Allowing exceptional composites

A composite \(qa^2\) with \(q\) prime and \(a>1\) has only one
odd-multiplicity prime factor. Its unit correlation can reach one.
The model supplies no prevalence estimate for these exceptions.
For a budget of \(E\) arbitrary exceptional composites, raise the trial
cap to \(C+ER\) and reserve \(E\) additional [proof slots](shift_budget.json)
of 2,256,001 seconds each. Test each advance by the
[deterministic Lucas criterion](../folded-square/batch.md#independent-proof-for-a-selected-index),
resume after a composite, and independently verify the first prime.
The ordinary workload margin and modeled success floors stay valid
when at most \(E\) exceptions occur.

| Exceptional composites covered | Perfect, 4.40M positions | 95%, 6.37M positions |
| ---: | ---: | ---: |
| 1 | 1.933564 s | 1.191289 s |
| 3 | 1.581014 s | 0.973793 s |
| 6 | 1.052237 s | 0.647597 s |

If the location model instead bounds the probability of more than
\(E\) exceptions by \(\epsilon\), subtract \(\epsilon\) from the
success floor. This union bound requires no independence between the
exception count and the prime locations.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B sign_budget.py
