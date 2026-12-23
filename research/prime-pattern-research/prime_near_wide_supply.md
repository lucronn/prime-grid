# Finite near-square supply at TF65 and TF66

Use the [TF64 supply calculation](prime_near_supply.md) with
the same distinct labels, a uniform start in \([0,2^{2040})\)
and \(S=2^{26}\) consecutive positions. At depth \(j=65,66\)
put \(B=2^j\). The active primes are \(p\le B\) in classes
1 and 7 modulo eight. Each forbids two start residues.
Write \(P_j=\prod_p(1-2/p),\ M_j=\sum_p2/p\) over these
primes, and \(X_j\) for the count left in the scan.

| Depth | Finite mean \( \mathbb E X_j \) | Survivors in the top eighth, in units of \(2^{2038}\) | Modeled half-odds trial cap |
| ---: | ---: | ---: | ---: |
| 65 | 3,093,202 to 3,095,268 | .9833 to .9840 | 1,990,770 |
| 66 | 3,046,335 to 3,048,370 | .9684 to .9691 | 1,960,607 |

The mean and full-band bounds are strict and use only
finite counts. The trial column assumes the earlier
independent prime-rate model on screened labels. The
historical estimates and prices through TF64 use their
original margins.

## Two-root product and number of active primes

Write \(s=43\log 2,\ t=j\log 2\), with natural logarithms.
For either class the error in \(\theta(x;8,a)\) about
\(x/4\) is at most \(2.072\sqrt x\) from the TF26 census
through \(2^{43}\). From \(2^{43}\) use \(x/(840\log x)\).
The latter uses the small-modulus bound for
\(3\le q\le10^4,\ x\ge8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2,
(1.10)–(1.12), and Theorem 1.9](https://arxiv.org/html/1802.00085)

With both partial-summation endpoints, two classes and two
roots, the [same calculation](quadratic_line_external.md)
now gives
\[
 \begin{aligned}
 |M_j-M_{26}-\log(j/26)|&\le E_1+E_2,\\
 E_1&=\frac{12(2.072)}{8192\cdot26\log2}<.000169,\\
 E_2&=\frac1{210}\left(\frac1s-\frac1t+
               \frac3{2s^2}+\frac1{2t^2}\right)<.000065.
 \end{aligned}
\]
The extra log-product tail is below \(2/(2^{26}-2)\).
Thus \(E=E_1+E_2+2/(2^{26}-2)<.000235\). Using the
[stored TF26 enclosure](quadratic_line_radius_strip_singular_grid_shortscan.md),
\[
 \begin{gathered}
  M_j<2.090594+.932+.000235<3.024,\\
 2.996<26P_{26}(1-E)\le jP_j
          \le26P_{26}/(1-E)<2.998 .
 \end{gathered}                                             \tag{1}
\]

For the count \(\pi_*(B)\) use
\[
 \left|\frac{\pi_*(B)}{B/(2t)}
       -\left(1+\frac1t+\frac2{t^2}+\frac6{t^3}\right)\right|
 <.000214 .                                                \tag{2}
\]
Indeed the theta endpoint now costs \(1/(210t)\).
On \([\sqrt B,B]\) the previous relative error .0015
still holds. The same three integrations and the initial
interval bound as in the [active-count proof](prime_near_supply.md)
give total error at most
\[
 \frac1{210t}+\frac{.0015}{t-4}
         +\frac{24}{t^4(1-10/t)}+.000003<.000214 .
\]
The multiplier of \(B/(2t)\) remains between 1.022 and
1.032. In particular \(\pi_*(B)<2^{60}\), which will
also bound finite-start rounding.

## Finite first and second moments

Use Bonferroni orders 31 and 32. For a single position or a
pair, a subset of \(r\) primes gives at most \(4^r\)
combinations of forbidden residues. Each combination has
one CRT class, whose empirical probability on the interval
of starts differs from its full-period value by at most
\(2^{-2040}\). Counting subsets gives total error at most
\[
  2^{-2040}\sum_{r=0}^{32}4^r\binom{\pi_*(B)}r
  \le \sum_{r=0}^{32}\frac{2^{62r-2040}}{r!}
  \le 33\,\frac{2^{-56}}{32!}<2^{-168}.
\]
For a single position the omitted full-period masses are
bounded by \(3.024^{32}/32!\) and \(3.024^{33}/33!\).
For a pair only the upper error is needed. Set
\[
 a=\frac{3.024^{32}}{32!}+2^{-168}<10^{-20},\qquad
 b=\frac{6.048^{33}}{33!}+2^{-168},\qquad
 b+2a<8\cdot10^{-12}.
\]
The [complete-period pair bound](prime_near_supply.md)
is \(S^2P_j^2+S\), including the diagonal. Consequently
\[
 |\mathbb E X_j-SP_j|\le Sa,\qquad
 \operatorname{Var}X_j\le S+S^2(b+2a)<67145000 .
\]
This permits the common allowances \(3\cdot10^{-18}\)
and \(1.62\cdot10^{-10}\) per position and ordered pair
used in the [nested calendar](prime_near_pipeline.md).
For the full multiplier band the interval length
\(J=\lfloor2^{2045}/6\rfloor\) exceeds \(2^{2040}\).
Its deterministic survivor count lies between
\(J(P_j-a)\) and \(J(P_j+a)\), giving the table by (1).

## Prefix and deadline allowances

The original model uses
\(q_j=C/(P_j\log N)\), \(3.6999<C<3.7003\) and
\(2^{H-1}<N<2^H,\ H=332192808\). The earlier upper
trial bound \(\lceil129400000/j\rceil\) still follows
from (1) and \(-\log(1-q_j)\ge q_j\). At the two new
depths the mean exceeds this cap by more than 1,085,728.
Using even the older variance allowance gives a specified
depth shortfall probability below
\[
             68000000/1085728^2<.000058 .
\]
Use this in place of .000055 for the two new direct
prefix checks. The execution-adjusted target
\(.502002/(1-.000060)\) needs at most
\(\lceil1.006\cdot129400000/j\rceil\) trials, since
\(-\log(1-.502002/(1-.000060))<1.006\log 2\).
Both mean gaps then exceed 1,073,960 and
\(68000000/1073960^2<.000060\).

For a scan shared across depths, every earlier survivor
set contains the TF66 set. The probability that any
stage lacks a full 2,200,000-position list is below
\(68000000/846335^2<.000095\). The concurrent schedule
uses its own actual launch count, nested-list adjustment
and shortfall charge. The finite supply arithmetic alone
does not measure throughput or establish prime yield.
