# One missing middle slice across all guarded quartets

## Protocol · 2026-12-20

On the [guarded linear draw](prime_norm_window_strips.md) give
a selector every accepted wheel word. In each of the 56 independent
high words expose every bit except a fixed contiguous slice of
\(h=128\) bits and give all relative differences of the slices
modulo \(2^h\). Allow unlimited training on independent data,
precomputation and arbitrary inference on this information.
Test whether *one* chosen slot has unconditional prime probability
strictly below one half, even with free acquisition and proof.

* Verify that each slot is still uniform on a full progression
  of \(2^h\) terms after this observation. Test complete small
  ensembles, a selector depending on all revealed words, wraps,
  and a broken control giving ordinary signed differences.
* Apply the [Selberg square](selector_sieve.md) with squarefree
  divisors supported above \(2^{25}\) and cutoff \(D=2^z\) near
  \(z=65\). Keep the prime and two-prime terms of the normalizer.
  Use a cumulative lower bound from the reciprocal prime product
  and a positive expansion for the integral over pairs.
  Bound rounding with the actual absolute divisor weights.
  For \(d>D/2^{25}\) the complementary divisor is forced to one.
  Count the remaining primes and products explicitly by upper
  estimates for prime counts and reciprocal sums.
* Check the exact square expansion, normalizer, weights, rounding
  and incidence counts on miniature progressions. Require errors
  from treating every large-prime divisor weight as \(1/G\)
  when smaller divisors have additional terms. Compare the
  costs of the full divisor square and the weighted count.
  Sweep nearby integral hidden widths and quarter-bit or finer
  cutoffs. Report crossings only for the stated bounds. A
  missed certificate gives no success guarantee.

Keep all arithmetic local and offline on one low-priority thread.
Use symbolic physical exponents and tiny exact controls, no
candidate tests, GPU, Colab or predictive holdouts.

### Refinement after the first square

The uniform square certified 126 through 129 hidden bits.
The best upper bound at 125 bits on the first cutoff grid
was above .5026. Now taper the diagonal coefficients by
\(1-d/D\) and set \(D^2=98\cdot2^h\). On the large divisors
retain the signs of the prime versus two-prime terms when
bounding integer rounding. They have coprime denominators
across the two classes. Use 512 equal CDF bins and a positive
kernel to price the cross term. Check the bound on the same
toy rows and require a nonzero improvement from the sign.
Try 124 through 128 bits. Use interval arithmetic and keep
the earlier signed-difference failure control.

### Independent arithmetic check

The tapered certificate at 125 bits cleared the threshold
by about .000103. For 125 and 128 bits sum every pair of
bins again using integers rounded upwards on an 80-bit grid,
independently of the prefix and reciprocal suffix algorithm.
Require the two cross terms to agree within \(2^{-60}\).

## Result

Hiding **128 bits in total** after the modular differences are
given limits the prime probability of any one selected slot to
**less than .491509428**. Hiding 125 bits still gives a bound
below .499896860. Both hold for each permitted observation, with
no GRH, fitted model or independence assumption about primality.
The untapered square alone already gives .494257112 at 128 bits.
The calculations grant free scoring and count selection of a
prime as success before proof, verification and calendar losses.

## Conditional progression

Write \(B=2^{25},\ A=2^{110730963},\ K=AWJ\) with the
[guarded wheel](prime_norm_window_translates.md) and no prior
exclusions. The 56 high words are independent uniform integers
in a power-of-two box conditional on the passing wheel words.
Fix a contiguous \(h\)-bit slice in each high word, with a
possibly different predetermined starting bit \(b_j\) in each.
Write \(m_j\) for the slice value and \(X=2^h\). Reveal
everything else in the input, together with all
\(m_j-m_1\bmod X\).

Exactly \(X\) equally likely vectors remain. Each \(m_j\)
runs once over \(0,\ldots,X-1\). Condition also on any independent
random coins or training data. The chosen quartet, rank and
translate are now fixed. Reorder the possible values by that
quartet's own slice, including its wrap. Its label runs through
\[
                     c+72K\,2^{b_j}m,\quad 0\le m<X.
\]
Every prime factor of the step is at most \(B\). Every label
exceeds all the cutoffs used below. The count applies to the
slot chosen from 7,340,032 positions with no union over slots.
A further answer depending on the unrevealed common increment
would change the conditioning. In particular signed differences
can leave a single completion.

## The square and its rounding

Use \(D=2^z,\ 50<z<75\), possibly nonintegral. Let
\(\mathcal D\) contain 1 and all squarefree integers at most
\(D\) supported on primes above \(B\). Every nonunit member
is a prime or a product of two distinct primes. For
\(0\le y_d\le1\) put
\[
 G=\sum_{\mathcal D}\frac1{\varphi(d)},\qquad
 J_*=\sum_{\mathcal D}\frac{y_d}{\varphi(d)},\qquad
 w_d=\frac{\mu(d)d}{\varphi(d)}
        \sum_{dc\in\mathcal D}\frac{y_{dc}}{\varphi(c)} .
\]
Then \(w_1=J_*\), and \(|w_d|\le G\) by expanding
\(d/\varphi(d)=\sum_{f\mid d}1/\varphi(f)\). The products
\(fc\) in the expansion are distinct since \((d,c)=1\).
For \(d>D/B\) the inner sum is exactly \(y_d\).

The prime indicator is bounded above by
\((\sum_{d\in\mathcal D,\ d\mid N}w_d)^2/J_*^2\). By Möbius
cancellation \(\sum_{r\mid d}w_d/d=\mu(r)y_r/\varphi(r)\),
where the sum ranges over multiples of \(r\) in \(\mathcal D\).
Expanding \(\gcd(d,e)\) as a totient sum gives
\[
   \sum_{d,e}\frac{w_dw_e}{[d,e]}
              =\sum_{r\in\mathcal D}\frac{y_r^2}{\varphi(r)} .
                                                               \tag{1}
\]
The count for each least common multiple \(q=[d,e]\)
differs from \(X/q\) by less than one, since the progression
step is invertible. The usual additive rounding charge is
\((\sum |w_d|)^2/X\) before normalization. When \(w_dw_e<0\),
even a zero count can increase the upper bound by at most
\(|w_dw_e|\min(1,X/q)/X\). This sign will matter.

## Normalizer from the two-prime terms

Let \(L=\log 2\) with natural logarithms and
\(S(t)=\sum_{B<p\le2^t}1/(p-1)\). Use the earlier
[wheel product enclosure](prime_norm_split.md)
\(.03240017066179<V_B=\prod_{p\le B}(1-1/p)<.03240017180909\),
and write \(V_-,V_+\) for its endpoints. For \(t\ge25\),
\(l=tL\), use
\[
 \begin{aligned}
 S_-(t)&=\log\!\big(V_-\,1.781\,(l-1/(2l))\big),\\
 S_+(t)&=\log\!\big(V_+\,1.782\,(l+1/(2l))\big)+1/B .
 \end{aligned}
\]
These enclose \(S(t)\) by the reciprocal Mertens product
bounds and \(1.781<e^\gamma<1.782\). The difference between
the prime weight and \(-\log(1-1/p)\) is between zero and
\(1/(p(p-1))\), summing to at most \(1/B\). We also use
\(x/\log x\le\pi(x)\le x(1+1.5/\log x)/\log x\) at the
large arguments below. [Rosser and Schoenfeld, Theorems 1 and 8](https://doi.org/10.1215/ijm/1255631807)
· [product constants](quadratic_line_radius_strip_square_budget.md)

Take \(a=25.044\). The replay checks
\(aV_-\,1.781 L(1-1/(2(25L)^2))>1\). Thus
\(S(t)\ge\max(0,\log(t/a))\) for \(t\ge25\).
For a nonnegative decreasing integrand, larger cumulative
mass gives a larger integral by partial summation. Apply this
in each variable to the indicator of \(t+u\le z\) using the
prime weights. Subtract the possible diagonal, bounded by
\(\sum_{n>B}1/(n-1)^2\le1/(B-1)\). This proves
\[
 G\ \ge\ 1+S_-(z)-\frac1{2(B-1)}
       +\frac12\iint_{t,u\ge a,\ t+u\le z}\frac{dt\,du}{tu}.
\]
At a fixed sum \(s=t+u\) the integral with its factor one
half is \(\int_{2a}^z\log((s-a)/a)\,ds/s\). With
\(u_*=1-2a/z\), expand the logarithm and geometric series.
Keep the positive lower sum
\[
 \sum_{j=2}^{20}\frac{2u_*^j}{j}
              \sum_{1\le k\le j-1,\ k\ {\rm odd}}\frac1k .
\]
Call the resulting normalizer lower bound \(G_-\).

## Counting the divisor weights

Define bounds \(P(z),Q(z)\) for the prime count and for
one plus the two-prime count in \(\mathcal D\), each divided
by \(D\). With \(l=zL\) use
\[
 \begin{aligned}
 P(z)&=(1+1.5/l)/l,\\
 Q(z)&=\frac{1+3/l}{l}
 \left[\log((z-a)/a)+2(S_+(z/2)-\log(z/(2a)))\right]
       -\frac{2}{l^2}+2^{50-z}.                              \tag{2}
 \end{aligned}
\]
For the uses of (2), \(z/2>a\). For each smaller prime
\(B<p\le\sqrt D\), count \(\pi(D/p)-\pi(p)\).
The positive term divided by \(D\) is at most
\((1+3/l)/(pL(z-\log_2 p))\).
Replace \(1/p\) by \(1/(p-1)\) and integrate against \(S\)
by parts. Use its upper endpoint bound and subtract the
integral against its lower cumulative bound. This gives
\[
 \int_{25}^{z/2}\frac{dS(t)}{z-t}
 \le\int_a^{z/2}\frac{dt}{t(z-t)}
    +\frac2z(S_+(z/2)-\log(z/(2a))).
\]
For the subtracted term use
\(\sum_{B<p\le\sqrt D}\pi(p)
 =(\pi(\sqrt D)(\pi(\sqrt D)+1)-\pi(B)(\pi(B)+1))/2\).
The loss from the lower endpoint and the extra divisor one
together are at most \(B^2\). This proves (2).

Put \(c_*=(1+1/B)^2\), so \(d/\varphi(d)\le c_*\).
For \(y_d=1\) the principal term is \(1/G\) by (1).
Split at \(D/B\). The normalized absolute weight divided
by \(D\) is at most \(1/B+c_*(P+Q)/G_-\), giving the ceiling
\[
         1/G_-+\frac{D^2}{X}
                   \left(1/B+c_*(P+Q)/G_-\right)^2.           \tag{3}
\]
At 128 bits and \(D=2^{66}\), \(G_->2.0407673230671\).
The principal term is below .490011767 and the rounding
charge below .004245346. The full \(D^2/X\) charge would
have been 16.

## Taper and signed rounding

Set \(D^2=\rho X,\ \rho=98,\ y_d=1-d/D\). Now
\(J_*\ge J_-=G_--c_*(P+Q)\). Form two positive measures on
\(x=d/D\in(0,1]\) giving weight \(d/(D\varphi(d))\) to
each eligible prime or two-prime product, respectively.
Call them \(\nu_p,\nu_q\) and put
\[
 p_*=\int(1-x)d\nu_p,\qquad q_*=\int(1-x)d\nu_q,\qquad
 C_*=\iint(1-x)(1-y)\min(1,1/(\rho xy))\,d\nu_p(x)d\nu_q(y).
\]
The principal numerator (1) is
\(J_*-p_*-q_*-y_1/D\). For \(d,e>D/B\) with opposite
signs, one is a prime and the other a two-prime product.
They are coprime since a multiple of the prime by a factor
above \(B\) would exceed \(D\). Use the improved rounding
charge after (1) on these pairs. Dropping the lower cutoffs
in this positive majorant gives
\(\rho(p_*^2+q_*^2+2C_*)\).
Smaller divisors have total absolute weight divided by \(D\)
below \(3/B\) since \(G\le1+S_+(z)+S_+(z)^2/2<3\).
Their cross and square charges are bounded by
\(\eta=\rho(3/B)(2(p_++q_+)+3/B)\) using upper bounds below.
Thus the result is bounded by \(1/J_-+\max(0,E)/J_-^2\)
where
\[
 E=\max_{p\in[0,p_+]}(\rho p^2-p)
   +\max_{q\in[q_-,q_+]}(\rho q^2-q)+2\rho C_++\eta .
\]
Both maxima occur at endpoints by convexity.

### Monotone integration

At \(x=j/512\), \(1\le j\le512\), the two cumulative masses
are bounded by \(c_* x P(z+\log_2 x)\) and
\(c_* x Q(z+\log_2 x)\). These cutoffs all exceed 50 bits.
Start at zero and assign successive differences of each
upper bound to the **left** endpoints. The replay checks
monotonicity. The resulting measures dominate every cumulative
mass in each bin. All three integrands are nonnegative and
decreasing in each argument, so summation against the new
measures yields \(p_+,q_+,C_+\). The kernel uses one at the
axes for the minimum. Prefix and reciprocal suffix sums
evaluate its cross term in linear work in the number of bins.

For \(q_-\) retain \(1/4\le x\le1\) and smaller primes only
through \(2^t=\sqrt D/2,\ t=z/2-1\). The count of second
primes is at least
\(xD/(p(z-25)L)-\pi(p)\). The total subtraction is at most
\(\pi(2^t)^2\). Integrating this lower count divided by \(D\)
from \(1/4\) to one gives
\[
 q_-=\frac{15(S_-(t)-1/B)}{32(z-25)L}
            -\frac3{16}\left(\frac{1+1.5/(tL)}{tL}\right)^2 .
\]
Here \(d/\varphi(d)\ge1\) and \(1-x\) integrates the cumulative
mass. At 125 bits the replay gives \(J_->2.00317878\) and
\(E<.002769968\). At 128 bits it gives \(J_->2.03705409\)
and \(E<.002508208\).

## Replay and interpretation

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B prime_norm_window_hidden_slice.py
~~~

The [replay](prime_norm_window_hidden_slice.py) used 150-bit
Arb enclosures. The untapered column minimizes (3) over
\(63\le z\le67\) in steps of \(1/32\), checking every
comparison by interval arithmetic. All ceilings round up.

| Hidden bits | Best grid \(z\) | Uniform square | Tapered square |
| ---: | ---: | ---: | ---: |
| 124 | 63.96875 | .505503898 | .502755214 |
| 125 | 64.46875 | .502646296 | .499896860 |
| 126 | 64.9375 | .499818249 | .497070232 |
| 127 | 65.4375 | .497019238 | .494274609 |
| 128 | 65.9375 | .494249031 | .491509428 |

At 124 bits these upper bounds leave half odds open.
The same limit applies if a longer hidden slice is reduced
to 125 bits by additionally giving each slice's low bits.
After those bits are known, the modular differences of the
shorter high slices follow with the appropriate borrows.

Exact fractions checked 59 divisors, 96 progressions and
5,712 terms at wheel cutoffs 5 and 7, including 2,334 primes.
Ignoring the complementary sum missed four nontrivial tails.
The finite average exceeded the principal term 33 times,
and all eight signed rounding comparisons improved strictly.
Enumeration of 5,020 miniature hidden vectors gave 370
conditional cells, each uniform in its selected slice,
with 3,100 wrapped differences.
Using ordinary signed differences created 164 singleton cells.

The direct 80-bit fixed-point check summed all 524,288
ordered bin pairs across 125 and 128 bits. Both upper sums
agreed with the prefix calculation to within \(2^{-60}\).
The three low-priority M4 runs used .11, .14 and .21 CPU
seconds, with .18, .18 and .22 wall seconds. Totals were
.46 CPU and .58 wall seconds, peak RSS 30,048,256 bytes.
The physical claims use explicit inequalities, independent
of the miniature labels. There were no fitted predictions,
production tests, GPU use or cloud costs.

The [current schedule](prime_norm_window_radix.md) charges
one proof and independent replay at projected 2,444,125.94 and
2,555,016.36 T4 seconds, with 19,018,314.47 seconds left for
the 23 answers and remaining work. The bound above already
falls below one half with all costs removed if selection uses
only the specified observations. The schedule's conditional
odds rely on actual answers that can reveal more information.
The [direct estimate](prime_norm_window_reciprocal.md) remains
about 138,222 years for 50% on one T4 and a concurrent M4
thread. A next test is to allow additional replies depending
on the common increment and price the actual hidden-slice
information they supply.
