# One 48-bit word for several starts in the same interval

## Protocol · 2026-12-19

Change the [two-start draw](quadratic_line_radius_strip_singular_homogeneous_margin.md)
to independent starts with replacement on the same
interval given a common stride. Multiply the tags of
arm \(j\) by \(\alpha^{jn}\). Decode the sum only
when there are one or two prime visits over all arms,
including repeated labels, and charge every marked
composite. Retain one proof attempt and its replay.
Test whether conditional equality of the distributions
raises the single-word floor by a constant with one
geometric denominator. Charge every numerator term
and compare to evaluating all components separately.

At two arms try widths 3,730,190, \(2^{22}\) and
4,560,000. Predict more than .53, .54 and .54
respectively. Use the finite wheel bounds, condition
on each stride for the first moments, average the
within-arm pair budget, and compare to simply charging
all pairs across both starts. For 2, 3, 4, 8, 16
and 32 arms find a width near the half crossing,
including the preceding width. Price a total near
10,500,000 at each larger count. Check tag supply
and random input volume within the proposed schedules.

For the conditional inequality compress three or
more visits into mass at three. Compare the quadratic
payoff with the tangent in the pair debit, testing
both sides of the predicted threshold
\(1-1/\sqrt2\) times the mean. Enumerate probability
vectors of denominator 12 on counts zero through
five with mean at most one. Test sums of 2, 3, 4
and 8 independent copies by an independent truncated
convolution. Require failure of the unconstrained
tangent beyond its valid range.

At \(a=7,9\), then fresh 11 and 13 use the same
reduced wheel and four strides as the separate-arm
study, with four common starts. Enumerate two arms
of width five and three of width three, with all
repeats. Compare direct divisor counts with a single
field recurrence for the sparse numerator. Decode
every support through two on the 17-element circle.
Check both proof ladders and the centered test
against trial division on each distinct label. At
production tag degree test the ends of every arm
on the two-arm schedules and extreme tags of the
32-arm schedule. Use only small local integers.

## Result and acquisition target

**Two rows of \(2^{22}\) positions give a .542212891676
lower bound with one 48-bit answer.** At 32 rows of
328,125 positions the bound is .579549977669. These
are probabilities of selecting a genuine prime under
Dirichlet GRH, assuming correct, affordable acquisition.
There is no time estimate for acquiring that answer.
One deterministic proof and independent replay suffice
on every credited outcome.

Use the [shared-stride geometry](quadratic_line_radius_strip_singular_homogeneous_margin.md)
with
\[
 \begin{gathered}
 X=2^{332192807},\quad U=332192831,\quad
 D=2^{117510945},\quad m=3D P_{25},\\
 J=2^{166098000},\quad B=2^{166097000}.
 \end{gathered}
\]
Here \(P_{25}\) is the product of primes from five
through \(2^{25}\). Take \(C\) the first integer above
\(X\) congruent to \(-1\bmod D,\ 1\bmod3P_{25}\)
and \(T\) the first multiple of \(m\) above \(2X\).
Draw \(b\) uniformly in \([0,B)\) and \(r\) independent
uniform \(u_j\) **in the same interval** \([0,J)\).
Let \(S=T+mb\) and
\[
 N_{ji}=C+mu_j+iS,\qquad 0\le j<r,\quad 0\le i<n .
\]
Every arm draws from \(J\) starts. Each has \(n\)
different wheel survivors between \(X\) and \(2^U<D^3/4\),
all seven modulo 24. Coincident starts have probability
at most \(\binom r2/J\). Only identical starts and
equal position indices can repeat a label, since
\(mJ<S\). Retain repeated visits throughout.

Put \(M=S/24,\ A_j=(N_{j,n-1}-7)/24,\ A_*=\max_j A_j\).
Use \(E(q)=\prod_{i\ge1}(1+q^i)\), with the
[48-bit circle](quadratic_line_radius_strip_singular_one_word.md)
element \(\alpha\) of order \(2^{24}+1\). The new target is
\[
 \boxed{\displaystyle
 [q^{A_*}]\frac{E(q)^7\sum_{j=0}^{r-1}
                 \alpha^{jn}q^{A_*-A_j}}{1+\alpha q^M}
   =\sum_{j,i}\alpha^{jn+n-1-i}
                   \big(\tau(N_{ji})/2\bmod2\big).}
\]
Every geometric sum has exactly \(n\) terms. All
\(rn\le2^{24}+1\) tags are distinct, even at repeated
labels. If two tags \(x,y\) occur, conjugating their
sum gives \(xy=(x+y)/\overline{(x+y)}\). Their sum
cannot itself be norm one because the circle order
is prime to three. The roots and the position lookup
therefore recover any support of size one or two.
Verify the decoded tags and sum. Select one address
for proof and debit all larger supports. At dyadic
width the reciprocal can be truncated exactly to
\((1+\alpha q^M)^{2^{22}-1}\) up to the requested degree.

The earlier extension-field scheme returns separate
coordinates. Here the decoder receives only their
weighted sum. Larger supports can cancel or masquerade
as smaller ones. The success event explicitly covers
only total prime visits one or two with no extra marks.

## Conditional probability argument

Use the outward [moment and composite bounds](quadratic_line_radius_strip_singular_homogeneous_margin.md)
\(\ell,h,\epsilon=2^{-120},e<2.569\cdot10^{-15}\).
Write
\[
 l=n\ell,\qquad H=nh<1,\qquad
 c=\binom n2(h^2+\epsilon),\qquad
 y=\min(c,.292893218813452\,l).
\]
Here \(H\) is a rate bound. At fixed stride the
prime counts \(K_j\) are iid with conditional mean
\(l\le x\le H\). Over strides
\(\mathbb E\binom{K_j}2\le c\), using exactly the
same start interval as the first arm in the earlier
study. The pair estimate is used only after averaging.
Subtract \(rne\) for composite marks on the full draw.

At the fixed stride write \(p_i=\Pr(K_j=i\mid b)\),
\(z=p_0\), and
\[
 a=p_2+\sum_{i\ge3}i p_i,\qquad
 t=\tfrac13\sum_{i\ge3} i p_i .
\]
Then \(0\le a\le x,\ \mathbb E_b a\le c\),
\(p_1=x-2a+3t,\ p_1+p_2=x-a,\ z\ge1-x+a-t\).
Moving the tail to mass \(t\) at three, debiting
the extra probability from zero, can only decrease
the chance of one or two visits. For two arms,
\[
 \begin{split}
 F_2&=2z(x-a)+p_1^2\\
 &\ge 2x-x^2-2a+2a^2+(4x-10a)t+9t^2\\
 &\ge 2x-x^2+(4y-2)a-2y^2 .
 \end{split}
\]
For the last inequality the remainder is
\(2(a-y)^2+(4x-10a)t+9t^2\).
For \(a\le2x/5\) it is nonnegative termwise.
Otherwise its minimum over \(t\) is
\(2(a-y)^2-(10a-4x)^2/36\). It is nonnegative
because \(y\le(1-1/\sqrt2)x\) and the strongest
condition on \(a\le x\) occurs at \(a=x\).
Mass on zero and three attains this limiting case.
The decimal clamp rounds down. Averaging now gives
\[
 \boxed{\displaystyle 2l-l^2+(4y-2)c-2y^2-2ne .}
\]

This tangent also has an extremal interpretation.
In the abstract equal-rate model with \(c\le
(1-1/\sqrt2)x\), take
\((p_0,p_1,p_2)=(1-x+c,x-2c,c)\) at each stride.
Above the threshold mix that distribution at the
threshold with \(p_3=x/3,\ p_0=1-x/3\) on other
strides, weighting the latter by
\((c-y)/(x-y)\) at the exact clamp \(y\).
Choose positions uniformly given counts and draw
arms independently given the latent stride. The
conditional marginals and averaged pair budget
match and the ideal two-arm inequality is attained.
This is a sharpness example for the moment model.
An independent prime-researcher checked the tangent,
provided the clamped extension and this construction.

### Any number of equal arms

Put \(B_0=1-x\). The exact one-or-two probability is
\[
 F_r=r z^{r-1}(x-a)+\binom r2 z^{r-2}p_1^2 .
\]
Expand the first power about \(B_0\) through its
linear term and the second through its constant
term. All discarded terms are nonnegative. This gives
\[
 r B_0^{r-1}(x-a)+
 \binom r2 B_0^{r-2}\big[2(z-B_0)(x-a)+p_1^2\big].
\]
Both multipliers of the powers are nonnegative,
so first replace \(B_0\) by \(1-H\) in the powers.
The bracket is at least
\(x^2+(4y-2x)a-2y^2\) by the same quadratic argument.
Since \(4y-2H<0\), the resulting floor is
\[
 \boxed{\displaystyle
 r(1-H)^{r-1}(l-c)+
 \binom r2(1-H)^{r-2}
   \big[l^2+(4y-2H)c-2y^2\big]-rne .}
\]
An independent reviewer checked the order of these
substitutions. No independence between counts after
mixing over strides is required.

In the ideal equal-rate, vanishing-slot-probability
limit, let \(rx\to\lambda\) with \(r\) increasing
and \(c=O(x^2)\). The expression before debits tends
to \(e^{-\lambda}(\lambda+\lambda^2/2)\), maximized
at \(\sqrt2\). This limit follows from the moment
bound. It requires no Poisson assumption on actual
prime counts. Extra starting addresses still need
to be sampled, read and evaluated.

## Numerical projections and cost

All reported probabilities are rounded down.
The basic comparison uses \(2l-2c-H^2-2ne\)
from charging every unordered pair together.

| Width per arm, two arms | Basic | Conditional calculation |
| ---: | ---: | ---: |
| 3,730,190 | .499999940188 | .531249391813 |
| 4,194,304 | .492260294369 | .542212891676 |
| 4,560,000 | .475257455886 | .544924083196 |

The following are adjacent half crossings found by
bisection. The last column uses 10,500,000 total
visits across the listed arms.

| Arms | Width | Visits | Width minus one | At width | Larger draw |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 3,090,206 | 6,180,412 | .499999974636 | .500000039683 | |
| 3 | 2,056,876 | 6,170,628 | .499999962136 | .500000059558 | .528237158347 |
| 4 | 1,530,639 | 6,122,556 | .499999888773 | .500000024859 | .537363682294 |
| 8 | 752,075 | 6,016,600 | .499999831831 | .500000132221 | .559135948478 |
| 16 | 372,172 | 5,954,752 | .499999384861 | .500000019318 | .572439685258 |
| 32 | 185,082 | 5,922,624 | .499999588631 | .500000892978 | .579549977669 |

Each primary [centered Riesel proof](quadratic_line_radius_strip_singular_riesel_window.md)
and its independent implementation use at most
546,874,713 modular squares each. At 6.6899224 ms
per square, charge 84.69 days fused or 108.65 days
including 2,069,987,909 linear operations at 1 ms.
Reserve 75 days for setup, sampling, lookup, gap
tests, certification and retries. At 1 ms per visit,
two dyadic arms leave **15,660,524–17,730,512 seconds**
for everything needed to compute the answer. Separate
equal-priced evaluations have half that allowance
each. The random draws cost 62,286,625 bytes.
At 32 larger arms the allowance is
**15,658,413–17,728,401 seconds** or 489,325–554,012
seconds per component if evaluated separately, with
685,154,125 random bytes. These are T4 projections.
The shifted numerator, common section, field arithmetic
and extraction still need a feasible algorithm.
The output-size reduction gives no demonstrated
reduction in execution time.

## Controls

The [replay](quadratic_line_radius_strip_singular_homogeneous_iid.py)
used \(m=15D,\ C=8m+D(2D^{-1}\bmod15)-1\),
\(S=sm,\ s=17,18,19,20\) and all ordered choices
of starts in \(0\le u_j<4\). The recurrence injects
each shifted Euler bit with its own initial weight.

| Heights | Draws | Repeated starts | Visits | Distinct labels by height | Primes | Extra marks | Supports decoded through two |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 7, 9 | 640 | 352 | 5,888 | 100 | 23 | 1 | 392 |
| 11, 13 | 640 | 352 | 5,888 | 100 | 26 | 4 | 148 |

All coefficient, support and proof checks passed,
including 79 production endpoint supports. Independent
convolution confirmed 788 moment inequalities. Taking
\(y=x/3\) in the two-arm comparison failed for 40
of the 197 distributions. These are exact reduced
controls with no fitted parameters or extrapolation
of small-prime frequencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_homogeneous_iid.py
~~~

One low-priority M4 run used .25 CPU seconds, .27
wall seconds and 34,504,704 bytes peak RSS. No
production powers, accelerator, cloud or training.
