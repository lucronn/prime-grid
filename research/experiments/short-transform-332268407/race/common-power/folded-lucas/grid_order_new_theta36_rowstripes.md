# Several independent starts with a common slope

Four independent starts give a **50% lower bound at 2,588,665 long
tests** under the [unwrapped grid estimates](grid_order_new_theta36_rowjump.md).
Keep the 16,384 rows, 9,770 columns and \(2^{50}\) screen. The lowest
sufficient cap in a small width search was **2,587,346** at 256 starts
and 9,778 columns. That saves 0.333% against the earlier sufficient
cap of 2,596,000, combining a different draw with a sharper trimming
bound. Exhausting the new cap still costs 3,536.62 T4-years in the
[dense binary-write model](grid_order_new_theta36_rowjump.md#how-many-tests-are-necessary).
[Reproduction script](grid_order_new_theta36_rowstripes.py)

At the same screening depth a [sparse sample on one progression](grid_order_new_theta36_axis.md)
lowers the sufficient cap to 2,585,690. Its probability calculation
accounts for repeated proposals and rejected starts.

At width 9,770, combining first-strike ranking with shared full
Euler powers gives a one-year ceiling below 37.007% for four starts
in the explicit operand model. [Assumptions and bounds](grid_order_new_theta36_rowjoint.md)

| Starts | Full domain, width 9,770 | Short domain, width 9,770 | Best tested full-domain width | Cap at that width |
|---:|---:|---:|---:|---:|
| 4 | 2,588,665 | 2,589,918 | 9,768 | 2,588,662 |
| 8 | 2,588,026 | 2,589,511 | 9,771 | 2,588,025 |
| 16 | 2,587,697 | 2,589,302 | 9,774 | 2,587,687 |
| 32 | 2,587,530 | 2,589,195 | 9,776 | 2,587,509 |
| 64 | 2,587,446 | 2,589,140 | 9,778 | 2,587,416 |
| 256 | 2,587,383 | 2,589,097 | 9,778 | 2,587,346 |

Every cap suffices for a chance above 50% to find and certify a prime
on a fresh draw. The width search covered integers from 9,760 through
9,810, restricted to the increasing range of the bound below.
These are sufficient budgets. The numerical checks use Arb at 192
bits. For example, the lower bound at 2,587,346 is 0.50000001145.

## Draw and screening work

Use the [same q generation](grid_order_new_theta36_screenyield.md#choosing-the-progression)
and \(N=332192810,\ X=2^N,\ D=\lceil X/q\rceil,\ m=16384\).
For k starts take \(s=m/k\) rows per stripe. Use a single
\(V\) uniform in \([1,\lfloor D/2^{48}\rfloor]\). Each stripe j
draws an independent \(Z_j\) uniformly in \([0,D)\) and s independent
indices t uniformly in \([0,T)\) with replacement. The width is w.
All random draws are independent given q. The labels are
\[
             n=1+q(D+Z_j+tV+i),\qquad 0\le i<w .
\]
The full domain uses \(T=2^{24}\) and the short one \(T=2^{24}/k\).
Pool all surviving occurrences after screening through \(Y=2^{50}\),
including repeats. Test up to r survivors in a uniform random order
without replacement. At the first base-two Euler pass try the
[order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
with one independent random base, then stop.

For each trial prime p, compute \(-V\bmod p\) and
\(-q^{-1}-D\bmod p\) once. Subtract \(Z_j\bmod p\) for each stripe
and use the [column reporting algorithm](grid_order_new_theta36_rowjump.md#reporting-the-columns-directly).
The expected number of possible cells struck across the k rectangles
at fixed V is at most \(kTw(1/p+1/D)\), by uniform starts. Short
domains keep \(kT=2^{24}\), so the bound matches the original
one-start grid at the same width. Each p still needs k start
reductions and k separate searches. The table concerns long tests.

## Probability before trimming

Condition on a good q as in the [single-row proof](grid_order_new_theta36_rowgain.md#probability-that-one-row-has-a-prime).
Let H indicate that a row contains a prime, R count its survivors,
and \(F=E_tH,\ G=E_tR\) average over the T possible row indices at
one fixed start and slope. Write
\[
 a=1/(N\log2),\quad \mu=wa,\quad u=\mu(1+2^{-52}),\quad
 h=\mu(1-2^{-26})-12\mu^2 .
\]
For every fixed V and t the probability over the start lies in
\([h,u]\). The [cross-row calculation](grid_order_new_theta36_rowjump.md#correlations-between-rows)
gives
\[
 E F^2\le Q=(u+24\mu^2)/T+\mu^2(1+2^{-23})(1+18/w^2),\qquad
 \operatorname{Var}F\le v_F=Q-h^2 .
\]
The bounds apply to both domains. The difference of distinct row
indices stays below \(2^{24}\), the interval enlargement is at most
\(1+2^{-24}\), and the upper product bounding the excess decreases
when the domain shrinks.

Let \(g_l(x)=1-(1-x)^l\). For a random fraction A in \([0,1]\) with
mean \(b\ge h\), Taylor expansion gives
\[
 E g_l(A)\ge g_l(h)-K_l\operatorname{Var}A,\qquad
 K_l=\frac{g_l(h)-h g_l'(h)}{h^2}.
\]
Indeed the negative quadratic remainder coefficient is the integral
of \(-(1-t)g_l''((1-t)b+tA)\) over \(0\le t\le1\). It is largest
at \(b=h,\ A=0\), which gives \(K_l\).

Given V and the starts, the chance of missing every prime is
\(\prod_j(1-F_j)^s\le(1-\bar F)^m\) by the arithmetic-geometric
mean inequality. Conditional on V the \(F_j\) are independent with
mean at least h. Their average has conditional variance
\(\operatorname{Var}(F\mid V)/k\). Applying the preceding bound and
averaging over V gives a raw hit probability of at least
\[
                  p_0=g_m(h)-K_m v_F/k .
\]
Let J indicate that at least one sampled row in a particular stripe
has a prime, and \(p=p(V)=\Pr(J=1\mid V)\). The same Taylor bound
for one stripe and concavity give
\[
 E p\ge p_-=g_s(h)-K_s v_F,\qquad p\le p_+=g_s(u)<1/k .
\]
The second inequality holds for every V. This conditioning accounts
for the common slope.

## The survivor count when one stripe has primes

Let W indicate that exactly one stripe has any primes. Let S be the
total survivor count and \(S_j\) the count in stripe j. Conditional
on V the stripes are independent and identically distributed. Hence
\[
 E W\le b=k p_+(1-p_+)^{k-1},\qquad
 \operatorname{Cov}(W,S\mid V)
       =k c(p)\operatorname{Cov}(J,S_j\mid V),
 \quad c(p)=(1-kp)(1-p)^{k-2}.
\]
The first bound uses monotonicity up to \(1/k\). For the second,
conditioning on one stripe gives W conditional means \((1-p)^{k-1}\)
on \(J=1\) and \((k-1)p(1-p)^{k-2}\) on \(J=0\). Their difference
is \(c(p)\). We have \(0\le c(p)\le1,\ |c'(p)|\le2k\), so
\[
                  E c(p)\le c_* = c(p_+)+2k(p_+-p_-).
\]

Write \(C_x=\prod_{\ell\le x}(1-1/\ell)^{-1}\) over primes, with
\(C_-\le C_Y\le C_+\) from the [explicit bounds](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening).
Put \(U=w/C_Y,\ U_+=w/C_-\). The
[survivor moments](grid_order_new_theta36_rowjump.md#effect-of-limiting-the-long-tests)
give
\[
 E(G-U)^2\le v_G=U_+/T+18/C_-^2+2^{-700},
 \qquad E(S\mid V)\le\lambda=m U_++2^{-700}.
\]
For G the diagonal occurs with weight \(1/T\). For the fixed-V
mean, inclusion and exclusion requires rounding only the uniform
start coordinate. In a single stripe use the earlier variance with
s draws. Independence conditional on V and the law of total variance
then give, for \(A=S-E(S\mid V)\),
\[
 E A^2\le\sigma^2=\lambda(1+(s-1)/T)+18k(s/C_-)^2+2^{-700}.
\]
The slack absorbs the original per-event finite-box error below
\(2^{-820}\) over fewer than \(2^{56}\) position pairs.

### Centering on a smaller wheel

We need a uniform bound on \(E[H(R-U)_+\mid V]\). Use a smaller
screen through \(B=2^{25}\), with row count \(R_B\), complete-period
mean \(U_B=w/C_B\), and
\[
 U_B\le U_B^+=\frac{w}{e^\gamma\log B(1-0.2/\log^2 B)} .
\]
The [product estimate](grid_reciprocal_wide.md#draw-and-size-bounds)
applies at B. Let \(P_B\) be the primorial. For each dyadic
\(x\le B,\ x\ge2\), all primes in \((x/2,x]\) divide
\(\binom{x}{x/2}\le2^x\), so \(\log_2P_B<2B\).

At fixed V and t, reveal the start modulo \(P_B\). The remaining
consecutive lifts number at least \(2^{221243946-2B-1}\), since
\(D>2^{221243946}\). For each surviving column the candidate varies
in a reduced class modulo \(qP_B\). [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
bounds its prime probability by \(4.32\,a C_B\), using
\(2N(1+2^{-492})/(221243946-2B-1)<4.32\). Thus the conditional
probability of H is at most \(4.32\,a C_B R_B\).

On a complete period \(\operatorname{Var}R_B\le U_B\) by the
[row pair bound](grid_order_new_theta36_rowgain.md#trimming-a-crowded-grid).
Consequently \(E[R_B(R_B-U_B)_+]\le U_B(1+\sqrt{U_B}/2)\).
Each residue of the actual start has mass at most
\((1+P_B/D)/P_B\). Absorb the factor \(1+P_B/D\) into 4.32, with
slack from the preceding inequality. Using \(R\le R_B\) gives
\[
 E[H(R-U)_+\mid V]\le
 B_1=u(U_B^+-w/C_+)+4.32\mu(1+\sqrt{U_B^+}/2).
\]

### Covariance bound

At fixed V and stripe start, the s row draws are independent.
For a given row its presence can change J only when all the other
rows miss. Hence
\[
 \operatorname{Cov}_t(J,S_j)=s(1-F)^{s-1}E_t[H(R-G)] .
\]
Bound the inner term above by \(E_t[H(R-U)_+]+F|G-U|\).
Multiplying by \(c(p)\) and averaging costs at most
\(s(c_*B_1+\sqrt{Qv_G})\) by Cauchy–Schwarz. The covariance of
the conditional means \(g_s(F)\) and \(sG\) over the start contributes
at most \(s^2\sqrt{v_Fv_G}\) after averaging over V, since
\(g_s\) is s-Lipschitz and \(c(p)\le1\). Altogether
\[
 E[WA]=E[\operatorname{Cov}(W,S\mid V)]
       \le C=m\left(c_*B_1+\sqrt{v_G}(\sqrt Q+s\sqrt{v_F})\right).
\]

## From a survivor pool to a fixed cap

On a grid with a prime in exactly one stripe, missing every prime
when trimming requires missing one designated occurrence. Its
probability is at most \((S-r)_+/r\). With primes in two or more
stripes, missing two designated occurrences costs at most the square
of that bound by sampling without replacement. This reasoning counts
repeated occurrences separately, even if they have identical labels.

For \(d=\lambda-r\ge0\), \(S-r\le A+d\). Put \(M=\sigma^2+d^2\).
Using \(x_+=x+(-x)_+\), \(E A=0\) and \(E|A+d|\le\sqrt M\),
\[
 E[W(S-r)_+]\le bd+C+(\sqrt M-d)/2,\qquad E[(S-r)_+^2]\le M .
\]
Charge the same \(2^{-41}\) for setup, exceptional q, Euler false
passes and one missed proof witness. Each individual label still
uses a uniform start of length D and there are fewer than 200 million
raw positions. The resulting lower bound is
\[
             p_0-\frac{bd+C+(\sqrt M-d)/2}{r}
                 -\frac{M}{r^2}-2^{-41}.
\]
For \(d\ge\sigma\) the first numerator increases with d since
\(b>0.34\) and \((1-1/\sqrt2)/2<0.15\). Binary search on this
range finds the first integer cap passing the bound. The replay
checks that the preceding integer fails the numerical inequality.

## Checks

At \(q=11,\ D=17,\ 1\le V\le5\), three starts, two row draws
from three indices per start, and four columns, the exact replay
covered **17,907,885** equally weighted grids by grouping repeated
states. It verified the conditional covariance identity, probability
of exactly one stripe with a prime, and hypergeometric trim bound
with six tests after screening through five. The probability of
selecting a prime was \(80290004461/82734428700\).

The 181-bit replay used every k in the table, a shared slope,
512 total sampled rows and 12 columns. For each k it used domains
1,024 and \(1024/k\) with caps 430 and seven respectively. All
73,728 decisions through 3,001 matched independent primorial gcds.
There were 646 repeated row draws, 5,167 surviving occurrences
and 612 prime occurrences by FLINT. Eight of twelve grids required
trimming. The sampler made 74 Euler tests and returned eight proofs.
These small cases check the sampler and proof path. The large-grid
probabilities come from the arithmetic bounds above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowstripes.py
~~~
