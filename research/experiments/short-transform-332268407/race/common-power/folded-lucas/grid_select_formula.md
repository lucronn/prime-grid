# Can a fractional power pick out more primes?

At 100,000,001 digits the rule
\[
                       n_j=2\lfloor j^{16/15}\rfloor+1
\]
selects less than a \(2^{-20762048}\) fraction of the odd integers in
the window below. Even granting free screening through \(2^{84}\),
its prime probability for a uniform surviving index lies between
**\(4.50344654\cdot10^{-7}\)** and **\(4.50397797\cdot10^{-7}\)**.
That is at most **1.005174 times** the [reference Mersenne model](grid_scan_sanity.md#time-estimate).
The count for the fractional-power rule uses unconditional estimates.
The comparison rate of one in 2,231,746 for the Mersenne candidate is
a model. [Offline replay](grid_select_formula.py)

| Sampling rule after the screen | Necessary independent tests for 50% | Sufficient independent tests |
|---|---:|---:|
| Direct rule and analytic variants | 1,538,967 | 1,539,148 |
| Proth rule and analytic variants | 162,146 | Open |
| One entire linear strip of the direct rule | 336,338 | Open |
| One entire surviving linear strip of the Proth rule | 168,169 | Open |

For the first row the chance in 14 tests is under 0.00063056%.
Here independent tests mean uniform independent draws with replacement,
counting only screened survivors. The results are uniform in the
formula parameters chosen before each draw. Ranking positions from
their actual values or testing correlations between neighboring
outputs would require additional analysis. The direct rule has no
special low-cost proof in this calculation. The Proth rule below
supplies one precise modular condition.

## Exact strips at prize size

Put \(j=t^{15}+u\), with integers \(t\ge2,\ 0\le u<t^7\).
Taylor's formula with decreasing second derivative gives
\[
 0\le j^{16/15}-t^{16}-16tu/15\le 8u^2/(225t^{14})<1/15.
\]
The fractional part of \(16tu/15\) is a multiple of \(1/15\), hence
\[
         m=\lfloor j^{16/15}\rfloor=t^{16}+\lfloor16tu/15\rfloor .
\]
This bypasses the huge integer root on each entire strip.

* Direct rule. For \(t=3\cdot2^{20762049}\), take \(n=2m+1\).
  Steps of five in u advance n by \(32\cdot2^{20762049}\).
  The first 3,145,728 positions in each of five strips leave
  **1,818,373 of 15,728,640** after division by primes through 16,381.
* Proth rule. For \(t=37\cdot2^{10381020}\), set
  \(n=1+2^{166096406}(2m+1)\). Steps of 15 advance n by a multiple
  of 37. At \(u=2\bmod15\) **every label is composite**, because
  substituting \(u=2\) gives zero modulo 37. This covers more than
  \(2^{72667172}\) positions. To arrange \(n=17\bmod24\), retain
  one of every three positions in each progression. Steps of 45 now
  advance n by \(96t\,2^{166096406}\). The first 1,048,576 positions
  in each of these 15 strips leave **2,617,085 of 15,728,640**.
  Residue \(32\bmod45\) is the excluded strip.
  Every remaining label is prime exactly when
  \(3^{(n-1)/2}=-1\bmod n\), by quadratic reciprocity and Proth's theorem.

Interval arithmetic gives \(16\log_2t\) in \((332192809,332192809.5)\)
and \((166096403,166096403.5)\) respectively. The increment in m
is at most \(2t^8\). The digit and Proth conditions hold over the full
u range. The replay works on the actual unexpanded numbers. Reduction
of t modulo 15 times a test modulus preserves the floor calculation.
It checks four positions in each strip against the whole primorial.
The following SHA-256 digests use one byte per position, strips in
increasing order of their original residue modulo 5 or 15.

~~~text
direct dcad0727d76f6f9f014339ab3765985f3442f59dc6186db8d0a92672e50c8915
Proth  bb7db5a2e9b23ca3055a35718ff00ff41ceaea5337aee0db95b8cae8c7eb3047
~~~

The last two rows of the table concern uniform draws from an entire
strip of length approximately \(t^7/5\) or \(t^7/45\). The smaller
sieved prefixes serve as computational checks.

## Analytic variants and the prime count

Put \(\gamma=15/16\), \(X=2^b,\ Y=X/2\). Take
\(b=332192810\) for \(n=2m+1\), or \(b=166096404\) for
\(n=1+2^{166096406}(2m+1)\). In both cases \(Y\le m<X\)
gives \(2^{332192810}<n<2^{332192811}\). Define the inverse boundary
\[
 g(w)=w^\gamma(1+\eta\sin(\log w+\theta))+\lambda w+c,
 \qquad |\eta|\le2^{-12},\quad 0\le\lambda\le X^{\gamma-1},
\]
with arbitrary real \(\theta,c\). Keep m when
\([g(m),g(m+1))\) contains an integer j. Taking zero perturbations
recovers \(m=\lfloor j^{16/15}\rfloor\). Throughout the window,
\(0.9X^{\gamma-1}<g'<3X^{\gamma-1}\) and \(g''<0\). Thus the integer
count at m is zero or one. Write
\[
 w_m=g(m+1)-g(m),\qquad T=g(X)-g(Y)>0.4X^\gamma,\qquad
 A=\lceil g(X)\rceil-\lceil g(Y)\rceil=T+O(1)
\]
where the last error has magnitude at most one. The selection indicator
is \(w_m+\rho(g(m+1))-\rho(g(m))\), with
\(\rho(x)=\lceil x\rceil-x\).

For the direct rule weight each selected prime \(2m+1\) by its
natural logarithm. The smooth contribution differs from \(2T\) by
at most
\[
 2\max_{X-1\le v\le2X}|\vartheta(v)-v|\max_m w_m
       \le 0.6X^\gamma/\log^2(X-1).
\]
Indeed the prime increments are
\(\vartheta(2m+1)-\vartheta(2m-1)\), the weights decrease, and
\(|\vartheta(v)-v|\le0.05v/\log^2 v\) applies.
[Dusart, Theorem 5.2](https://arxiv.org/pdf/1002.0442)

We prove below that replacing both sawtooths by their mean \(1/2\)
costs less than \(2^{-1000}T\). Thus the log-weighted count is
\(2A(1+\epsilon)\) with \(|\epsilon|<2^{-54}\). In particular,
if M is the reciprocal of \(\prod_{p\le 2^{84}}(1-1/p)\), the screened
prime rate lies between
\[
 \frac{M(1-2^{-54})}{\log(2X)(1+2^{-450})}
 \quad\hbox{and}\quad
 \frac{M(1+2^{-54})}{\log X(1-2^{-450})}.
\]
The denominator estimate follows from the sieve below. The numerical
bounds use \(e^{\gamma_E}(\log z\pm0.2/\log z)\) for M at \(z=2^{84}\),
with Euler's constant \(\gamma_E\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## A quantitative exponential-sum estimate

Write \(e(x)=\exp(2\pi i x)\) within this section. For integers
\(1\le h\le X^{0.075}\), let
\(f(v)=h g((v\pm1)/2)\) and \(R=hX^\gamma\). Then
\[
 X^{0.9375}\le R\le X^{1.0125},\qquad
 2^{-10} R/X^2\le -f''(v),\ -2f''(v)-vf'''(v)\le R/X^2
\]
on \(X\le v\le 2X\), with both bounds applying to each derivative
expression. To see this write the sinusoid using \(w^{\gamma+i}\).
The coefficients of \(w^{\gamma-2}\) in the unperturbed
\(g''\) and \(2g''+wg'''\) have magnitudes
\(\gamma(1-\gamma),\gamma^2(1-\gamma)>0.05\).
In either expression the oscillatory coefficient has magnitude at
most \(8|\eta|\). Replacing w by \(v/2\) in the multiplier of
\(g'''\) changes this bound by at most \(4/w\). The displayed
estimates follow using \(X/3\le w\le2X\).

We use the following generous second-derivative estimate on an
interval of length at most L, \(L\ge1\). If
\(2^{-16}a\le|\phi''|\le16a\), then
\[
          \left|\sum e(\phi(j))\right|
             \le2^{50}(L\sqrt a+1/\sqrt a).
\]
For \(\mu=2^{-16}a\ge1/16\) use the length bound. Otherwise remove
the intervals where the monotone derivative is within
\(\sqrt\mu\) of an integer. There are at most \(2^{20}\mu L+3\)
such intervals of lengths at most \(2/\sqrt\mu\).
On each remaining component the sum costs at most \(4/\sqrt\mu\).
Indeed the consecutive phase differences are monotone between
successive integers with that margin. Telescope the exponential
differences using \(1/(1-e(t))\), whose real part is constant and
imaginary part monotone with magnitude at most \(1/(2\sqrt\mu)\).
Summing these estimates gives the inequality.

For the direct rule we claim
\[
 \left|\sum_{X<n<2X,\ n\ {\rm prime}}\log n\, e(f(n))\right|
             \le 2^{160}X^{0.92}. \tag{1}
\]
Use Vaughan's identity with \(U=\lfloor X^{0.2}\rfloor\), convolution
denoted by \(*\), Möbius function \(\mu\) and von Mangoldt function
\(\Lambda\). It follows from \(\log=\Lambda*1,\ \mu*1=1_{\{1\}}\):
\[
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
  -\mu_{\le U}*\Lambda_{\le U}*1+\mu_{>U}*(\Lambda_{>U}*1).
\]
The first term vanishes in the window. Put \(W=\log(2X)<2^{28}\).
For the two middle terms fix the short coordinate \(m\le U^2\).
Coefficients in \(\mu_{\le U}*\Lambda_{\le U}\) are bounded by W.
The sum on the other coordinate costs at most
\(2^{50}(\sqrt R+X/(m\sqrt R))\) before logarithmic weights.
Partial summation costs at most \(2W\). The combined total is below
\(2^{130}X^{0.907}\), since \(0.4+1.0125/2<0.907\).

For the last term split both coordinates dyadically into
\(m\in[M,2M),\ l\in[L,2L)\), interchanging them so \(M\ge L\).
Here \(X/4\le ML\le2X,\ M\ge\sqrt X/2\),
\(X^{0.2}/2\le L\le\sqrt{2X}\). Both coefficients are bounded by W.
For one box sum S take \(Q=\lfloor X^{0.16}\rfloor\le L\).
Apply Cauchy–Schwarz in m and the shift inequality in l,
extending each row by zeros. This gives
\[
 \frac{|S|^2}{W^4(ML)^2}\le\frac2Q+
 \frac4{QML}\sum_{1\le q<Q}\sum_l
 \left|\sum_{m\in I(l,q)}e(f(m(l+q))-f(ml))\right|.
\]
Indeed averaging the Q translates of each row and applying
Cauchy–Schwarz over at most \(L+Q\) positions gives diagonal and
off-diagonal weights at most \(2L/Q\) and \(4L/Q\). Sum over m
before taking absolute values. The inner interval enforces both
window constraints and both l positions must be in the box.

The derivative in l of \(l^2 f''(ml)\) is
\(l(2f''(ml)+ml f'''(ml))\). The mean value theorem gives the
second-derivative bound for the inner sum with \(a=Rq/(M^2 L)\).
The off-diagonal contribution is at most
\[
 2^{54}\left(\sqrt{RQ/L}/M+\sqrt{L/(RQ)}\right)
                         < 2^{59}X^{-0.16}.
\]
The exponents of the two terms are at most \(-0.16375\)
and \(-0.29875\) before their absolute constants. The resulting
box estimate \(2^{30} W^2 ML X^{-0.08}\), fewer than \(2^{60}\)
boxes, and a prime-power removal cost at most \(2^{60}\sqrt X\)
give (1).

## From phases to exact floors

Set \(\delta=X^{-0.0675}\), \(J=\lceil X^{0.0725}\rceil\).
Normalize
\[
  \left|J^{-1}\sum_{0\le j<J} e(jx)\right|^{64}
\]
to a positive kernel K of integral one. The normalizing integral is
at least \(2^{-32}/(4J)\) by restricting to \(\|x\|\le1/(8J)\).
Outside \(\|x\|\le\delta\) its normalized mass is at most
\(2^{34}J(2J\delta)^{-64}<\delta\). Its frequencies have magnitude
at most \(32J<X^{0.075}\).

For an interval on the circle convolve its enlargement by \(\delta\)
on each side with K and add \(\delta\). This majorizes the indicator
including endpoints. Do likewise with the complement. The discrepancy
for any nonnegative weights of sum V is at most
\(3\delta V+2\sum_{h=1}^{32J}|S_h|/h\), with \(S_h\) their exponential
sums at the relevant phases. Integrating interval indicators gives
the same estimate for \(\rho-1/2\), including exact integer arguments.
For prime weights \(V\le2X\), (1) makes the total sawtooth error
less than \(2^{-1000}T\).

## Residue classes and conditional bounds

For any single class of m modulo an odd \(d\le 2^{70000000}\),
the selected fraction differs from \(1/d\) by at most
\[
             2^{120}\left(X^{-0.005}/d+X^{-0.43125}\right).
\]
The smooth sum differs from \(T/d\) by at most \(\max w_m\) by
monotonicity. Each sawtooth uses the kernel above on at most
\(2X/d\) positions. The phase \(h g(m)\) or \(h g(m+1)\) on the
progression has the second-derivative bound with \(a=Rd^2/X^2\).
Thus each harmonic costs at most
\(2^{50}(\sqrt R+X/(d\sqrt R))\), proving the estimate after division
by A. Every odd d imposes one such class for divisibility of either
candidate formula.

Truncate inclusion–exclusion at 127 and 128 primes for survival through
\(Z=2^{84}\). The products are below \(Z^{128}=2^{10752}\) and
each occurs once. The total progression error is less than \(2^{-1000}\).
The omitted ideal terms cost at most \(4^{128}/128!\) since
\(\sum_{3\le p\le Z}1/p<\log(M/2)<4\). Thus survival equals
\(2/M\) up to relative error below \(2^{-450}\).

For the Proth upper bound use the Selberg square with odd squarefree
indices through \(D=2^{35000000}\). Its weights have magnitude at
most one and its main term is at most \(2/\log D\).
The progression errors above sum to less than \(2^{-1000}\) because
\(\sum_{a,b\le D}1/[a,b]\le(1+\log D)^3\) by splitting off the gcd,
and \(D^2 X^{-0.43125}<2^{-1500000}\). Dividing by survival proves
the second row. [Square and harmonic estimate](grid_scan_walsh.md#two-joint-probabilities)

On an entire linear strip each joint divisibility class costs at most
one endpoint, so the square error is at most \(D^2\) divided by strip
length. Use \(\log_2 D=72600000\) for the direct strips and 36300000
for the Proth strips. Any prime dividing the step has a fixed residue.
Discard a strip blocked by such a prime. The odd primes dividing a
remaining step are at most 37. Omitting them multiplies the main
upper bound and ideal survival by the same factors \(p/(p-1)\).
The endpoint errors remain below \(2^{-1000}\), giving the last rows.

## Independent small controls

At \(X=2^{18}\) the replay compared the inverse rule to exact fifteenth
roots for \(c=0,1/3,2/3\). It then used FLINT primality on both direct
and Proth labels, checking the base-three test on the eligible class.
The three phase samples can overlap.

| c | Outputs per family | Direct primes | Proth primes |
|---|---:|---:|---:|
| 0 | 57,436 | 8,881 | 4,383 |
| 1/3 | 57,436 | 8,943 | 4,369 |
| 2/3 | 57,436 | 8,898 | 4,319 |

The local linearization passed 6,146 exact checks, including indices
next to \(t^7\). The Vaughan decomposition matched all 8,191 reduced
coefficients individually and six signed exponential sums using
the sinusoidal perturbation. The large-grid tests cover the screen
and size calculations. No prize-sized primality test was run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_select_formula.py
~~~
