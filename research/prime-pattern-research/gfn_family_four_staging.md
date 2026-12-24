# Can delaying a shared prime screen save work?

## Protocol before the numerical checks · December 23, 2026

Use a serial search that stops after the first confirmed discovery.
Charge the full grid for each new band of the screen on
$P=(4z^4)^{2^{21}}+1$, even when some rows have already been
tested. Compare a delayed schedule with buying a single depth
up front at equal success probability. Report the all-miss cap
and unconditional mean consumption separately, following the
[earlier stopping analysis](gfn_discovery_stop.md). Require a
single fixed depth to match or improve **both** quantities.

* In a continuous model let $x$ be cumulative negative log miss
  probability and $H$ its endpoint. For $0<H\le1$, try the visited
  cut minimizing cumulative screening cost plus primary cost per
  unit of $x$. Prove the claim for an arbitrary finite set of cuts.
  Look for a failure at $H=2$ with prices $(2,5)$ for the screens,
  $(4,2)$ for the primaries per unit and a switch at $x=1/4$.
* Independently enumerate the first-hit outcomes of a discrete
  control with per-attempt success probability $1/8$. Use every
  nondecreasing schedule of one through eight attempts on four
  depths. Start screening fees at one, with each successive
  increment in $\{0,1,3\}$. Test primary rates $(5,4,2,1)$,
  $(4,4,4,3)$ and $(1,2,3,2)$. Require exact agreement with
  the discrete identities for both differences on every schedule.
  Repeat the failure control with sixteen attempts and a switch
  after two. Include ties and single-depth schedules.
* For scale use $H=\ln 2$ and normalize one screening charge to
  one at the [84.375-bit comparison](gfn_family_four_mark.md#conditional-cost-at-the-same-delivery-target).
  Use a doubling fee per bit and inverse-depth primary rate
  calibrated to put the cap minimum there. Find the fixed mean
  minimum and check delays from 84 to 85 bits after one quarter,
  one half and three quarters of the hazard. Reconcile the direct
  charges and the two differences within $10^{-10}$ units.
  This illustration uses no device tariff or delivery adjustment.

Run [the replay](gfn_family_four_staging.py) offline on one
low-priority CPU thread with the Python standard library. Use no
inventory, candidate labels or device time.

## A fixed cut dominates when the whole grid is charged

For $0<H\le1$, **one of the visited cuts, bought at the start,
costs at most as much on both measures**. The result allows gaps
in the depth menu and arbitrary primary rates. The numerical
control found strict improvement on both measures in 36,582 of
40,014 discrete comparisons.

At cut $i$ let $S_i$ be the cumulative charge for screening the
whole grid and $c_i$ the charge per unit of negative log miss
probability from primary tests. For example, independent attempts
costing $a_i$ with success probability $p_i$ have rate
$a_i/[-\ln(1-p_i)]$ in a divisible-work approximation. Suppose
the campaign can buy the entire horizon at any visited cut at
that rate. Along the all-miss path, $S(x)$ is nondecreasing
and $c(x)$ is constant within each stage. On entry pay just the
increase in $S$, including the initial screen. An incremental
screen has the same cost regardless of previous primary work.
Any common fixed charges cancel from the comparison.

Let $T$ be the first success in hazard units, so the chance of
reaching $x$ is $e^{-x}$. Stop at $\min(T,H)$. The probability
of discovery is $1-e^{-H}$ in every arm. Write $S_f$ for the
last screen fee. On a miss the bill is the cap $F$. On a hit at
$x$, the screen bill is $S(x)$. The unconditional mean $M$
therefore includes the last fee when the entire search misses.

$$
 F=S_f+\int_0^H c(x)\,dx,\qquad
 M=e^{-H}S_f+\int_0^H e^{-x}\big[S(x)+c(x)\big]\,dx .
$$

Choose any visited cut $m$ minimizing $L_i=S_i+c_i$.
Its two charges are $F_m=S_m+Hc_m$ and
$M_m=S_m+(1-e^{-H})c_m$. Subtracting gives

$$
\begin{aligned}
 F-F_m &=
 \int_0^H [L(x)-L_m]\,dx +
 \int_0^H [S_f-S(x)]\,dx +(1-H)(S_f-S_m),\\
 M-M_m &=
 \int_0^H e^{-x}[L(x)-L_m]\,dx +e^{-H}(S_f-S_m).
\end{aligned}
$$

Every term is nonnegative. Only the cap argument needs $H\le1$.
The minimizing cut supplies a common comparison even if other
fixed cuts separately minimize the cap and the mean.

For two depths $a<b$, changing from $a$ to $b$ at $x$ costs
$x(c_a-c_b)$ extra on the all-miss path versus starting at $b$.
The difference in mean bills is

$$
 (1-e^{-x})[(c_a-c_b)-(S_b-S_a)] .
$$

The sign is independent of the switch point. For a fixed-depth
choice, an extension with $c_a>c_b$ lowers the cap exactly when
$S_b-S_a<H(c_a-c_b)$. It lowers the mean only below the smaller
threshold $(1-e^{-H})(c_a-c_b)$. The expected number of reached
primaries determines this second threshold. Removals on rows
outside the paid quota give no extra credit.

## Exact finite control

The replay enumerates all first-hit bills with integers. For
$n$ attempts let $p=1/8$, $q=1-p$ and $i_j$ be the depth on
attempt $j$, starting at zero. In this control a complete attempt
costs $p c_{i_j}$. A first hit at $j$ has probability $q^j p$
and consumes $S_{i_j}+p\sum_{k=0}^j c_{i_k}$. Charge the whole
list on an all-miss outcome of probability $q^n$. The program
also enumerates the fixed policy and compares the differences
against a second calculation using the identities

$$
\begin{aligned}
 F-F_m &= p\sum_{j=0}^{n-1}
 [L_{i_j}-L_m+S_f-S_{i_j}] +(1-np)(S_f-S_m),\\
 M-M_m &= p\sum_{j=0}^{n-1} q^j [L_{i_j}-L_m] + q^n(S_f-S_m).
\end{aligned}
$$

These follow by summing per-attempt costs on reached paths.
For whole attempts the sufficient condition is $np\le1$.
Here $np$ defines the sum of the per-attempt probabilities,
while the exact negative log miss probability is $-n\ln q$.
The comparison uses the same $n$ and $p$ in each arm. It tests
the accounting identities independently of the continuous
approximation. All 494 ordered schedules per tariff passed for
the 81 tariffs, including repeated prices and outright ties.

The longer-horizon controls show why the cap condition matters.
The delayed schedule costs less on a miss than the shallow cut,
and consumes less on average than the deep cut. Neither single
cut dominates it in both measures.

| Schedule | Continuous cap | Continuous mean | Finite cap | Finite mean |
| --- | ---: | ---: | ---: | ---: |
| Shallow | 10 | 5.458659 | 10 | 5.527732 |
| Delayed | 9.5 | 6.508130 | 9.5 | 6.529491 |
| Deep | 9 | 6.729329 | 9 | 6.763866 |

## Illustration at 50% gross probability

Use $b_0=84.375$, $S(b)=2^{b-b_0}$ and $c(b)=b_0^2/b$ in
normalized units. At $H=\ln 2$ the cap derivative vanishes at
$b_0$ by construction. The mean derivative vanishes where
$(\ln 2)2^{b-b_0}=(1-e^{-H})(b_0/b)^2$. Both objectives are
strictly convex in positive $b$. Bisection puts the mean optimum
**0.455611 bit shallower** than the cap optimum. A shallower
fixed cut spends more on primaries only on paths reaching them.
A deeper screen is bought on every path.

| Cut or switch from 84 to 85 | All-miss cap | Mean consumed |
| --- | ---: | ---: |
| Fixed 83.919389 | 59.531015 | 43.145744 |
| Fixed 84 | 59.516489 | 43.146942 |
| Fixed 84.375 | 59.484293 | 43.187500 |
| Fixed 85 | 59.596473 | 43.419509 |
| Switch at $H/4$ | 59.769253 | 43.455462 |
| Switch at $H/2$ | 59.942034 | 43.485695 |
| Switch at $3H/4$ | 60.114814 | 43.511117 |

For this pair, 85 is the visited cut with smaller $L_i$.
It beats each delayed schedule on both measures. The normalized
units only borrow the location of the reference depth. The
[funded campaign](gfn_family_four_joint.md) requires modeled
delivery of .500089126765061 after losses, with finite inventory,
class-dependent prices, retries and verification. Applying the
result there requires checking the hazard rate and available
supply for every compared policy. Limiting later work to a
cheaper subgrid, learning new information that changes the
rates, or varying the primary price by rank can change the
comparison. Prepaid parallel batches also change the stopping
law. This model earns no campaign discount.

The replay used 0.095 CPU and 0.095 wall seconds on one M4
thread. Reproduce from the research directory.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_family_four_staging.py
~~~
