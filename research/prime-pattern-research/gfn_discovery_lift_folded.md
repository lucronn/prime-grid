# Checking the quarter correction with one folded sum

## Protocol · December 23, 2026

Use the full provisional q transfer of the
[single-quarter rule](gfn_discovery_lift_quarters.md) and the
group sizes from the [sparse check](gfn_discovery_lift_syndrome.md).
The provisional raw square has zero projection at every omitted
quarter root. Test whether the exact discrepancy can therefore
be computed using only the predicted half of the even quartic
lift and a small projected square.

* On the two archived arithmetic inputs, retain the first
  quarter root for q = 1,102,053,377 and 1,092,616,193.
  Choose the additional root below the opposite sibling.
  Prove the signs, cofactors, scaling and signed crossing rule.
  Verify that the sibling supplies the small transform input
  from intermediates of the retained quarter. Include an
  example that prevents deriving that input from the retained
  evaluation alone.
* Test the actual transfer, 31-bit prediction, original repair
  and output code at reduced lengths, with both multipliers,
  both inverse conventions and fresh and reused residues.
  Compare the single folded sum with a direct projection of
  the provisional-to-corrected q difference. Plant signed
  errors and test their recovery before output. Require
  failure on zeroing a necessary term or using the wrong
  predecessor sign. Use synthetic seed 20261223317.
* Check full group lengths and signed accumulation limits.
  Price one extra fold and the shared sibling, including
  an explicit split and reduction schedule and the earlier
  lookup allowance. Compare with the previous projection
  prices and the available 118.03125 lane operations per
  word. Separate correction under a known error cap from
  any statement about its frequency. Use one low-priority
  host thread, no new outcomes or accelerator work.

## Result

The provisional q transfer makes the extra check much
cheaper in the operation count. One weighted sum of the
already computed lift and the opposite sibling of the
input quarter suffice. Sharing the sibling brings the
modeled cost from 12.139 to **1.733** lane operations per
word at width 2,048. The original 119-operation core
already exceeds the allowance. With the proposed 109
core the new subtotal leaves 7.298 operations for all
other costs. A certified error bound is still required.

## Removing the projection of the other fields

Use $X^n=-1$, $Y=X^{n/4}$, $C=dS$, $T=qU$, $V_q=kU$.
Let $J$ multiply by X with the signed crossing. Let $c=x^2$
and let $c_0$ denote the q square after spreading its
evaluation at $\rho$ with the other three branches zero.
Express $c_0$ in the original scale of c. The full
provisional q transfer satisfies

$$
 kU v_q=dr+J(c_0-r)/S \pmod q .
$$

Indeed, the Montgomery input scale of the q row is
$R/(S k U)$, the transported r has the same scale, and
the final transfer has numerator $Cr+J(c_0-r)$.
The parity tag only adds multiples of a field prime.
Keep this provisional word in $W=\sum_i V_i v_i$. Thus
for $D=dr+J(c-r)/S$,

$$
 S(D-W)=J(c-c_0)\pmod q.
$$

Take $F(\rho)=0$, $FG=q$ and the
[packed estimate](gfn_discovery_lift_quarters.md#a-signed-word-for-the-missing-data)
s with $R=2^{32}$. For the same integer translation h as
in that estimate, the predicted and exact half lifts are

$$
 b=\operatorname{round}(Gs/R),\qquad
 2b^*=G((D-W)/T-\beta+2h).
$$

Multiplying by $SUF$ clears the denominator and gives
$2SUF b^*=J(c-c_0)\bmod q$. Use a root t of order $2w$
with $\mu=t^{w/4}=-\rho$. Write $L=n/w$ and $P_t$ for
reduction modulo $X^L-t$ over q. Then $P_t c_0=0$,
$F(\mu)\ne0$ and $G(\mu)=0$. In particular
$P_t b^*$ is independent of the translation h. With
$e=b-b^*$ the exact error projection is

$$
 \boxed{P_t e=P_t b-\frac{J_t(P_t x)^2}{2SUF(\mu)}} .
$$

Here $J_t$ sends the last coefficient to the first
multiplied by t. The trial corrected q row satisfies
$k(v'_q-v_q)=2Fb\bmod q$. Projecting this difference and
dividing by $2F(\mu)$ independently checks the first term
of the boxed formula. The projected square supplies the
second term. For a decoded group, subtract $2Fe/k$ from
the trial q row at the affected quartets and center before
emitting any new carry.

## Reusing the q input

For the emitted q plane $z=\sigma x\bmod q$, group four
words spaced by $n/4$ and use

$$
 A=z_0+\rho^2 z_2,\qquad B=\rho(z_1+\rho^2 z_3).
$$

The retained evaluation uses $A+B$. If its implementation
forms A and B, subtract once to get $A-B$, then sum the
$w/4$ siblings spaced by L against powers of t. This yields
$\sigma P_t x$ exactly. Absorb $\sigma^{-2}$ into the
projected square's terminal weight. Every subsequent input
can use the same rule with its emitted scale. Access to
the intermediates matters, since $Y-\rho$ vanishes at
$\rho$ and gives $-2\rho$ at the sibling.

## Accumulators and layout

Center the powers of t. A packed estimate has absolute
value at most $R/2$, giving $|b|\le M=\lceil\|G\|_1/2\rceil$.
The entire first fold fits a signed 64-bit sum by
$wM\lfloor q/2\rfloor$. Use canonical A and B for the
second fold, so their difference fits one signed word.
Eight sibling products sum to a signed 64-bit partial z
bounded by $B_8=8(q-1)\lfloor q/2\rfloor$. Split this
partial at bit 32 and accumulate

$$
 (z\bmod R)+[R]_q\lfloor z/R\rfloor
$$

with unsigned low word and signed high word. Here
$[R]_q$ is centered. The final absolute bound is
$(w/32)(R-1+|[R]_q|\lceil B_8/R\rceil)$. All three
columns of bounds below are rounded upward in units
of $10^{18}$.

| q | w | t | M | First fold | Eight products | Merged sibling |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,102,053,377 | 1,024 | 1,094,777,230 | 3,964,215 | 2.237 | 4.859 | 4.100 |
| 1,092,616,193 | 2,048 | 155,130,669 | 4,217,867 | 4.720 | 4.776 | 5.373 |

One possible layout assigns neighboring lanes to neighboring
offsets modulo L. For b, keep each lane on the same offset
for 32 words spaced by L within its quarter. The four
quarters can use four groups of eight lanes for the
existing quartic shuffles. For the sibling, process eight
quartets per lane at the same offset. Each stream emits
$n/32$ partials of eight bytes each in slabs of L, for
1 MiB combined at $n=2^{21}$. A merge per offset reads
each stream with one 64-bit add per b partial and one
wide add plus a high-word multiply-accumulate per sibling
partial. Reducing both final sums modulo q enters the
per-group allowance. The partial traffic is 2 MiB for
one write and one read. This schedule needs the quartet
layout and the input intermediates to be available where
the two folds run.

## Price and remaining gap

Count a wide multiply-accumulate or wide add as one
operation. The b fold costs $1+1/32$ per original word,
the sibling costs $2/4+2/32$, for $51/32$ combined.
At the [previous prices](gfn_discovery_lift_syndrome.md#price-and-fallback-frequency)
of 10,313,728 warp visits per field and 128 operations
per group for the check and lookup, the incremental
cost per word becomes $51/32+(157.375+128)/w$.

| w | Extra visits | Extra / word | Subtotal with 109 | Spare / word | Restore limit | Full replay limit |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 122,712 | 1.87244 | 110.87244 | 7.15881 | 6.065% | 0.3416% |
| 2,048 | 113,580 | 1.73309 | 110.73309 | 7.29816 | 6.183% | 0.3483% |

The limits spend all remaining visits on fallbacks priced
at 7,735,296 or 137,338,550 respectively. Charging one
extra instruction per fold MAC alone consumes another
1.28125 per word. Centering, obtaining canonical A and B,
any extra shuffles, correction, certification, memory,
conversion and synchronization also consume the allowance.
The operation count gives a condition for device testing.

The [two-error guarantee](gfn_discovery_lift_syndrome.md#result)
requires a certified bound on the sum of absolute errors
in each group. Under a bound of two, decode and correct.
If the bound is unavailable, or the check fails, restore
the omitted branches before accepting the output.
Changing the generator of the same order permutes signed
positions. In particular the earlier weight-five zero
examples persist. The quarter experiment's coherent input
also exceeds the two-error budget by a large margin.

## Replay

The [integer oracle](gfn_discovery_lift_folded.py) used
both archived plans, both q choices, both inverse word
conventions and $(n,w)=(32,8),(64,16),(128,16)$. Each
chain used multipliers 1, 3, 1 with a fresh input and two
steps using emitted q planes. It supplied the normalized
exact square rounded to binary64 to the 31-bit prediction
and checked clean and planted lifts at each step. The
planted errors were $+1,-1,-2,+1$ at $0,L,1,n-1$.
All 144 checks covered 5,376 emitted words and matched
the original repair, the independent q difference and
direct modular squaring. Omitting the square contribution
or negating the crossing sign failed in every case.

Eight additional sparse checks embedded the same errors
at physical n. These formed the exact half lift by
centering $J(c-c_0)/(2SU)$ modulo q, multiplying by G
and dividing exactly by q. Dense signed extreme tests
covered both full group widths and both signs of the
accumulator bounds. A pilot compared the entire trial
correction with the error term alone. The corrected
comparison uses the first term of the boxed equation.
These are transfer and arithmetic checks with planted
errors. Actual prediction error rates require separate
measurements.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_folded.py
~~~

The final single-threaded run used 1.78 CPU seconds,
1.81 elapsed seconds and 78,626,816 peak resident bytes.
Pilot runs were extra.
