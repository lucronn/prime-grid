# Three or four recovered marks, one proof attempt

## Result and sampling law · 2026-12-19

The [affine row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md) permits a
conditional lower bound above **.5986589** after a .002002
debit, using a mixed moment of the prime and false counts.
Using just their means and the prime pair upper gives
**.5362466** after the same debit. Both calculations use
1.011 for the pair multiplier and assume Dirichlet GRH.
They require the exact recovery of every support through
size four within the stated reader and execution budgets.
Reducing the row length to \(3\cdot2^{25}\) permits a
three-weight alternative above **.5048056** after debits.

Use the [gap estimate and stride law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
with
\[
 \begin{gathered}
 n=2^{27},\quad X=2^{332981292},\quad D=2^{111490646},
       \quad Z=X/D,\quad K=Z/2^{50},\quad Y=Z/2^{300},\\
 W_0=Z/(32n),\quad C=\prod_{5\le p\le97}p,\quad
 W=W_0+C(1+2t),\\
 A=6D(n-1/2)W_0+5D-1+6Dk,\qquad N_i=A-6DWi,\quad0\le i<n.
 \end{gathered}
\]
Here \(k\) is uniform in \([0,K)\) independently of \(t\).
Both the uniform \(0\le t<Y\) law and the perturbed rational
grid in the gap estimate are covered. The primes of \(C\)
constrain the stride. At each position only two and three
are cleared by the label progression. All labels lie between
\(X/2^{31}\) and \(X/4\) and are seven modulo 24.

Let \(J\) count prime visits and \(F\) count **composite**
visits marked by the [ordinary coefficient
rule](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md).
Every prime is marked. Recover up to four marks, and choose
one uniformly among the recovered marks. Give no credit
to any larger support, even for a decode to a valid address.
The success function before proof exceptions is
\[
  g(J,F)=\begin{cases}
       J/(J+F),&1\le J+F\le4,\\
       0,&\text{otherwise}.
       \end{cases}
\]
All moment bounds below are for the original labels before
any scaling of the coefficient request.

## Three count bounds

Put \(\nu=3/\log(X/2^{33})\) and \(B=1.011\binom n2\nu^2\),
with natural logarithms. By the first moment and the
**gap-averaged** second moment,
\[
 \mathbb E J\ge(1-2^{-54000000})\,3n/\log X>1.7445597,
 \qquad \mathbb E\binom J2\le B<1.5384839.                   \tag{1}
\]
The pair multiplier is applied after summing all gaps.

Every false mark has the form \(N_i=q u^2\), \(q\) prime,
\(u>1\) coprime to six. The exact reciprocal-square mass is
\[
 S=\sum_{\substack{u>1\\(u,6)=1}}u^{-2}
   =(1-2^{-2})(1-3^{-2})\zeta(2)-1
   =\pi^2/9-1<.09662272 .
\]
At fixed \(t,i\), the \(K\) labels are consecutive terms
of a reduced progression of step \(6D\). For each
\(u\le U=2^{128}\) the possible \(q\)'s lie in one unit
class modulo \(6D\) on an interval of length \(6DK/u^2\).
The lower endpoint is above \(X/2^{289}\), allowing one
step for the endpoint convention. The
[explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
gives probability at most
\[
       \xi/u^2+2^{90}\sqrt X/(uK),\qquad
                   \xi=3/\log(X/2^{289}).
\]
For larger \(u\le\sqrt X\) count all multiples of \(u^2\).
There is at most one allowed class of \(k\bmod u^2\), so
their total probability is below \(1/U+\sqrt X/K\).
Consequently, for either law of \(t\),
\[
 \mathbb E F
  \le n\left(\xi S+
      \frac{2^{90}\sqrt X}{K}(1+\log U)+1/U+\sqrt X/K\right)
       <.1685643 .                                         \tag{2}
\]
The numerical upper here uses \(S=\pi^2/9-1\) before
rounding. For reproducing the displayed prices it suffices
to bracket \(\log 2\) by .69314718055994 and .69314718055995
and \(\pi\) by 3.14159265358979 and 3.14159265358980.

## A price independent of the mixed estimate

Both pointwise inequalities hold:
\[
  g(J,F)\ \ge\
     \frac{2J-\binom J2-2F}{3},\qquad
  g(J,F)\ \ge\
     \frac{9J-5\binom J2-6F}{13}.                           \tag{3}
\]
For \(J\ge5\) the right sides are nonpositive. For
\(J=1,2,3,4\) their numerators at \(F=0\) are
\((2,3,3,2)\) and \((9,13,12,6)\).
At \(F=1\) the resulting positive values are bounded by
\(J/(J+1)\) for \(J\le3\), with zero at \(J=4\).
At \(F=2\) only the second bound at \(J=2\) is positive,
giving \(1/13\le1/2\). Beyond these cases the bounds are
nonpositive, including \(J=0\).

For clarity let \(\mu=1.7445597,\ b=1.5384839,\ f=.1685643\)
be the rounded means and upper bounds from (1)–(2).
Taking expectations in (3) gives respectively
\[
    (2\mu-b-2f)/3>.5378356,\qquad
    (9\mu-5b-6f)/13>.5382486 .
\]
The latter is optimal using only the three rounded moment
inequalities. To see this, put masses on the following
count pairs and put the remaining mass on \((0,0)\):
\[
 \begin{aligned}
 \Pr(2,0)&=(9\mu-5b-6f)/13,\\
 \Pr(3,2)&=(\mu-2b+8f)/13,\\
 \Pr(4,1)&=(4b-2\mu-3f)/13 .
 \end{aligned}
\]
These numbers are nonnegative and sum to less than one.
The three moments attain the stated bounds and only
\((2,0)\) succeeds. This is a feasible count law for the
moment problem. Attainability by the arithmetic sampler
is a separate question.

## Controlling a prime and a false mark together

We prove the additional estimate
\[
             \mathbb E(JF)\le 1.006\,n(n-1)\nu^2 S .          \tag{4}
\]
This part uses the real-frequency transfer of the gap
estimate for the short draw. Its error will be paid once
per ordered pair. There is no independence assumption
between a prime and a false mark.

### Freeze the square-content position

First take \(t\) uniform. Fix distinct positions \(j,i\)
with \(j\) the possible false mark, \(i\) prime. Put
\(d=j-i,\ g=|d|,\ H=2nCY\), and
\(C_j=6D(n-1/2-j)W_0+5D-1\), likewise for \(i\).
With \(y=k-jC(1+2t)\) the relevant values are
\[
     N_j=C_j+6Dy,\qquad
     N_i=N_j+6Dd(W_0+C)+12DCd\,t .
\]
Enlarge to \(-H\le y<K,\ 0\le t<Y\). For the two signs
of \(d\) the second address lies in \([-2H,K+H)\).
The endpoint argument of the gap proof holds also with
this extra upper \(H\), since \(H/K<2^{-92}\).
All labels still exceed \(X/2^{33}\) and are below \(X\),
even with one adjacent step.

For \(1<u\le U,\ (u,6)=1\), require \(N_j=q u^2\).
If \((u,g)>1\), a prime dividing both also divides
\(N_i\), which is larger, so there are no hits. Otherwise:

* At each prime \(p>3\) dividing \(g\), \(N_i=q u^2\bmod p\)
  is a unit since the prime \(q\) exceeds \(p\).
* At \(p\mid C,\ p\nmid g\), the offset \(6DdW_0\)
  is a unit. If \(p\mid u\) this always gives a unit
  \(N_i\bmod p\). If \(p\nmid u\) it excludes exactly
  one nonzero residue of \(q\bmod p\).

Thus the admissible fraction of reduced \(q\)-classes
modulo \(C\) is \(\prod_{p\mid C,\ p\nmid gu}(p-2)/(p-1)\).
Count the \(q\)'s in these classes using modulus \(6DC\)
and an interval of length \(6D(K+H)/u^2\). For each such
\(q\) the other prime runs along \(Y\) terms of step
\(12DCg\) in absolute value. The same endpoint estimates
as in the gap proof bound the enlarged pair probability by
\[
    (1+2^{-90})\frac{\xi^2}{u^2}\,S_u(g),\qquad
    S_u(g)=[(u,g)=1]
       \prod_{\substack{p\mid C\\p\nmid gu}}\frac{p-2}{p-1}
       \prod_{\substack{p\mid Cg\\p>3}}\frac p{p-1}.         \tag{5}
\]
In detail the first per-class main upper is
\(\xi(K+H)/(u^2\varphi(C))\) and its error is at most
\(2^{90}\sqrt X/u\). The second main upper is
\(\xi Y\prod_{p\mid Cg,p>3}p/(p-1)\), with error
\(2^{90}\sqrt X\). The relative errors are below
\(2^{-54000000}\) even allowing \(u\le2^{128}\),
\(\varphi(C)<2^{130}\) and \(\xi>2^{-28}\).
The interval enlargement fits the remaining inflation.

### Averaging the new gap exclusions

Write \(c=(u,C)\), a squarefree integer. For a uniform
ordered pair of distinct positions let \(P_a=\Pr(a\mid g)\).
We have
\[
            1/a-1/(n-1)\le P_a\le1/a .
\]
The upper is the triangular gap bound. For the lower,
the sum of squares of the sizes of the \(a\) classes
is at least \(n^2/a\), and we remove the \(n\) diagonal
pairs. Consequently, for \((h,c)=1\), inclusion-exclusion
gives
\[
 \Pr(h\mid g,\ (g,c)=1)
     \le \varphi(c)/(ch)+2^{\omega(c)}/(n-1).                \tag{6}
\]
Only primes in \(c\) need to be excluded for an upper.
Drop the other coprimality conditions in (5) and use
\[
 S_u(g)\le [(g,c)=1]\,R_c\sum_{h\mid g}v_c(h),\qquad
 R_c=\prod_{p\mid c}\frac p{p-1}
     \prod_{p\mid C/c}\left(1-\frac1{(p-1)^2}\right).
\]
Here \(v_c\) is multiplicative on squarefree integers,
zero on nonsquarefree integers, with prime values
\(1/(p-2)\) on \(p\mid C/c\), \(1/(p-1)\) on
\(97<p<n\), and zero otherwise. In particular
every supported \(h\) is coprime to \(c\).
The main term in (6) cancels the factor \(c/\varphi(c)\)
and each remaining wheel factor cancels via
\((1-1/(p-1)^2)(1+1/(p(p-2)))=1\).
The resulting product over primes above 97 is below
1.00355 by the gap estimate. For the error in (6) use
\[
          R_c\sum_h v_c(h)=\prod_{5\le p<n}\frac p{p-1}<40
\]
by the [Rosser–Schoenfeld product
bound](quadratic_line_radius_strip_square_budget.md).
Finally \(\sum_{u\ge1}2^{\omega(u)}/u^2
\le\sum_{u\ge1}\tau(u)/u^2=\zeta(2)^2<3\).
After averaging and summing (5) over the small cofactors,
the upper for a mean ordered pair is
\[
       (1+2^{-90})\xi^2
                \left(1.00355 S+120/(n-1)\right).            \tag{7}
\]

### The short draw and the tail

Use the binary indicator of **all** labels \(q u^2\)
with \(1<u\le U\) at the frozen position on \([-H,K)\).
The form with prime \(q\) has a unique squarefree part,
so the count in (7) covers this indicator. Use the prime
indicator at the other position on \([-2H,K+H)\).
Both supports fit the cyclic interval \([-K,K)\),
and neither sign of \(d\) wraps on the frozen support.
The squared norms divided by \(K\) are at most
\((1+2^{-89})\xi S\) and \((1+2^{-89})\xi\), respectively,
by the same single-position estimates with the enlarged
lengths. The cyclic correlation transfer of equation (3)
in the [gap proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md) now charges
at most
\[
       2^{-38}(1+2^{-89})\xi\sqrt S < .000104\,\nu^2 .
\]
Here \(\xi/\nu<1.000001,\ 1/\nu<2^{28}/3\).
The tail \(u>U\) costs at most \(1/U+\sqrt X/K\)
per ordered pair under the **actual** stride law by
conditioning on \(t\) and ignoring the prime requirement.
This is below \(2^{-70}\nu^2\).
Since \(120/(n-1)<10^{-6}\), (7) and these two debits
sum to less than \(1.006\,S\nu^2\).
There are \(n(n-1)\) ordered pairs, proving (4).

## Stronger price and its sharpness

For \(J+F=r\), use
\[
    g(J,F)\ge\frac{2J-\binom J2-JF/2}{3}
                =J\,\frac{5-r}{6}.                          \tag{8}
\]
Indeed \(r(5-r)\le6\) for integers \(1\le r\le4\)
and the bound is nonpositive at \(r\ge5\).
Use the same conservative multiplier 1.011 in
(1) and (4), so \(\mathbb E(JF)\le2BS\). This yields
\[
        \mathbb E g(J,F)\ge
        \frac{2\mu-(1+S)b}{3}
        =\frac{2\mu-(\pi^2/9)b}{3}>.6006609 .
\]
This last price is optimal for the rounded bounds
\(\mathbb E J\ge\mu,\ \mathbb E\binom J2\le b,\
\mathbb E F\le f,\ \mathbb E(JF)\le2bS\).
Put mass \(bS\) on \((2,1)\), \(\mu-b-bS\) on
\((2,0)\), \((2b-\mu)/3\) on \((3,0)\) and the rest
on \((0,0)\). All are nonnegative, the false mean
is \(bS<f\), and equality holds throughout (8).

## Three geometric weights suffice on a shorter row

Take \(n'=3n/4=100663296\). Use \(n'\) in the intercept
and in the number of positions, while keeping the original
dyadic \(W_0=Z/2^{32}\), the same \(C,K,Y\), and the same
stride law. The lower endpoint bound uses \(W_0/2\)
minus the smaller stride perturbation. The upper bound
only decreases. Even the next value \(A-6DWn'\) is
negative since \(K<W_0/2-1\).
Thus the exact three reads, with \(z\) a primitive element
of the existing degree-28 binary field, are
\[
     [q^A]\,\frac{\mathcal X(q)^7}{1+z^s q^{6DW}},
                         \qquad s=1,3,5 .
\]
The same formula uses the scaled intercept and step when
applying the inert-square identity in the gap proof.
These three odd power sums give all six powers from one
through six by squaring. Two distinct supports through
size three would give a nonempty symmetric difference
of size \(h\le6\) with its first \(h\) powers summing to
zero. The Vandermonde matrix times the diagonal matrix
of its distinct nonzero tags is invertible, excluding this.
The [sparse decoder](theta_decode.py) can use three odd
moments. Algebraically a degree-27 field with a primitive
generator also has enough distinct nonzero elements.

All gap steps use \(n'\) in place of \(n\), with the
same upper on the product over primes. In (7) use
\(120/(n'-1)<.0000012\). This fits the same 1.006
multiplier after the transfer. The mean lower scales by
\(3/4\) and both ordered-pair budgets by at most \(9/16\).
For the success function \(g_3\) credit only \(1\le r\le3\).
Since \(r(4-r)\le4\) in that range,
\[
       g_3(J,F)\ge\frac{J(4-r)}4
                =\frac{3J-2\binom J2-JF}4 .
\]
With the conservative 1.011 multiplier this gives
\[
       \mathbb E g_3\ge
       \frac{(9/4)\mu-(9/8)(\pi^2/9)b}{4}>.5068076 .
\]
This calculation uses the same uniform selection of one
recovered mark, counting all larger supports as losses.
The shorter row and its bound were obtained independently
by two prime-researchers.

## One-attempt costs

| Available count bounds | Before other losses | After .002002 |
| --- | ---: | ---: |
| Original inequality in (3) | .5378356 | .5358336 |
| Optimal three-moment inequality | .5382486 | .5362466 |
| Mixed bound (8) | .6006609 | .5986589 |
| Three weights on the shorter row | .5068076 | .5048056 |

For a uniform choice among three recovered marks, reject
one of four two-bit values and repeat. A cap of 64 draws
costs \(2^{-128}\). The other positive sizes use at most
two bits without rejection. At fixed \(t,i\), the odd
\((N_i+1)/D\) advances by six and covers complete cycles
modulo \(D\) as \(k\) varies. The
[distance test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
therefore costs at most
\(n(4X/D^2+1)/(D/2)<2^{-1490600}\) by a union bound.
For \(w\) prior discoveries charge at most \(nw/K\)
in addition. The table assumes no such exclusions and
allows .002 for the reader and .000002 for other failures,
including sampling, distance and execution.

The [trace-four proof and independent
replay](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
use 86.06894–109.21294 modeled T4-days. Reserving
75 days and two setup and decoding hours leaves
15,612,801–17,612,443 T4 seconds for the field reads,
validation, retries and any setup overrun. Neither reader
has a measured production price. This argument
used the existing count bounds and paper arithmetic,
with no training, new arithmetic jobs or target trials.
