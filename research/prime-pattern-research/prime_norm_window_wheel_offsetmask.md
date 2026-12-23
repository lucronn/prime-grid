# A shared slope and intercept with independently rounded offsets

## Protocol · December 20, 2026

Match the [shared-slope producer](prime_norm_window_wheel_shared.md)
on its 20-bit odd address, fixed wheel through \(2^{25}\),
one guarded base-3 proof, independent base-6 verification,
and all existing costs and probability charges. Try to
replace all the polynomial intercepts by one shared
uniform \(v<V\), one shared slope \(w=1+2t\) with
\(t<R\) uniform, and independent rounded offsets
from the [two-band sampler](prime_norm_window_wheel_twobands.md).
Test both a common prime denominator and independent
denominators in \((2^{63},2^{64})\). For the latter
predict that averaging the prime-denominator multiplier
before squaring permits the first absolute moment error.

1. Pad the live ranks to \(\max(S,M)\) with dummies.
   Use a uniform subset of \(K\le M\) and a cyclic
   comparison. Try
   \(M=\lceil l S_++j\sqrt{v_*}\rceil\), clipped to
   \([1,l]\), \(j=-4,\ldots,4\), where \(v_*\) is
   the anchored variance cap. For \(b=25\) take a
   fixed unmasked prefix. Charge the whole raw list,
   all tail events and at most \(K\) actual calls.
   Derive the inclusion and pair costs from the
   common slope, then handle conditional iid stopping
   with a weighted continuation bound. Reject plain
   multiplication of marginal failure rates.
2. Maximize seconds available per later coefficient
   over \(16\le g\le256\) and \(25\le b\le40\).
   Check (35,34), including the 115,372-rank control,
   (50,36), the best unmasked and masked cells, and
   the predecessor of each reported minimum cap.
   Use exact or high-precision checks on the final
   boundaries. Compare with the existing independent
   price at its own measured grid cells. Also test
   doubling the batch price. Accept a price improvement
   only at net .50 with all losses charged.
3. Charge all 4,096 denominator trials, numerator
   rejection, rounding, 128 bits per original rank
   for the subset, 1 GB/s seed generation, 320 GB/s
   transfers, one microsecond per rank for list work
   and another for subset selection. Include all prior
   proof, setup, reserve and original slot charges.
   Use full 65,536-prime batches at the old 8.015529 s,
   three additional wide reductions at 9.622 µs
   per prime and one extra µs per panel per prime.
   Price empty lists, inactive ranks and failed proofs.
4. Test short-quotient residues including rounding
   boundaries, anchored inclusion against exact small
   panels on disjoint ranges, all small padded subsets,
   the geometric bound on correlated mixtures, and
   a failure of the unconditional independence law.
   No production labels, training, GPU or cloud.
   Use a low-priority single M4 thread, small exact
   domains and symbolic physical exponents.

## Result

Two long random integers suffice for the whole draw.
At 32 panels and a 36-bit early sieve the allowance
is **5.167381 seconds per retained coefficient**, with
3,703,296 charged coefficients and net probability
above .50000224 if the aggregate meets that price.
With the same selection rule, panel dimensions and
update price, giving each panel fresh long inputs
allows 4.610862 seconds. At this latter service rate
the projected saving is 2,060,955 seconds, **6.53%
of a year or 1.06987×**. The arithmetic giving the
later coefficients at either price remains open.

### Draw and small residues

Use the [long independent-draw parameters](prime_norm_window_wheel_buchstab.md)
\(V=2^{173058884},\ R=2^{173058804},\ Y=2^{25}\),
\(D=2^{110730965},\ P=\prod_{5\le p\le Y}p\) over
primes, \(X=2^{332192808}\). Fix \(0\le c<P\) with
\(X+D(3+18c)=0\bmod P\). Draw one uniform \(v<V\)
and independently one uniform \(t<R\) for the entire
experiment, with \(w=1+2t\). Use panels of length
\(l=\lfloor2^{23}/g\rfloor\). Write
\[
 N(y)=X+1+D(3+18(c+Py)),\qquad N_{j,i}=N(v+a_j+iw).
\]
For each panel independently take a uniform prime
\(2^{63}<q_j<2^{64}\) and uniforms
\[
 x_j<(q_j-1)/2,\quad y_j<(q_j+1)/2,\quad u_j<q_j,
 \quad h_j=1+x_j+y_j,\quad
 a_j=1+\lfloor(h_jR+u_j)/q_j\rfloor .
\]
All discrete uniforms start at zero. In the common
denominator control share \(q\) alone across these
offsets. The spacing \(R/q_j\) ensures \(0<a_j<R\).
All shifts \(a_j+iw<2^{20}R\). At fixed slope and
offset the uniform \(v\) supplies over \(2^{173058861}\)
prime lifts per rank under the same Dirichlet GRH
assumptions. Labels are 17 modulo 72 and 1 modulo
\(P\), with 100 million decimal digits. The wheel
information is identical for all methods.

Let \(e_j=(h_j(R\bmod q_j)+u_j)\bmod q_j\).
At each sieve prime \(Y<p\le2^{40}\) use
\[
      a_j\bmod p=1+(h_j(R\bmod p)+u_j-e_j)q_j^{-1}
          \pmod p .
\]
Here \(p<q_j\), so the inverse exists. Precompute
the small \(e_j\)'s, use modular powering for the
known power of two, two wide reductions for \(v,t\)
and the fixed line constants to get the per-panel
start and common step. A nonzero step has at most
one hit because \(l<p\). Handle a zero step by
testing the start, including the all-hit case.
The early stage need not expand a long offset per
panel. The later price must cover any such expansion.

### Padded selection and the address

Take \(25<b\le40\), and let \(S\) count ranks with
no strike through \(2^b\). Add dummies to reach
\(\max(S,M)\) and choose \(K\le M\) slots uniformly
without replacement. Discard dummies, keeping the
order of the retained list. A cyclic interval of \(K\)
from a uniform start is a comparison. The reference
selection probabilities of one live rank and two
distinct live ranks have respective ceilings
\[
     \gamma=K/M,\qquad
     \beta=K(K-1)/(M(M-1))
\]
for the subset. Use \(\beta=\gamma\) for the cycle.
The unmasked control \(b=25\) simply takes the first
\(K\) original ranks.

Read the [20-bit norm-count address](prime_norm_window_wheel_repack.md)
with the polynomial having roots \(0,2,4,8,16,32\),
normalized by its odd value at one. Feed it
\((1*\chi_{-8})(N)/2\). Give retained slot \(j\),
from zero, tag \(2j+1\). On the first odd sum
modulo \(2^{20}\) nominate its integer half rounded
down when in range. A spurious out-of-range reply
can abort. An empty or even sum continues. Credit
only the event that the first panel with a retained
prime has exactly one. On the good event the
aggregate sums just the prime tags. The credit allows
an even collision to consume the chance of success,
even though the reader skips it.

Use the [anchored mask calculation](prime_norm_window_wheel_repack.md)
with \(\epsilon=2^{-120}\),
\[
 S_\pm=\frac{25}{b}\frac{1\pm1/(2\log^2Y)}
                          {1\mp1/(2\log^2(2^b))},
 \quad m_*=1+(l-1)(S_++\epsilon),\quad
 v_*=(l-1)S_-(1-S_-)+3l^2\epsilon.
\]
Here \(S_->1/2\). Indeed for any fixed offset and
prime anchor \(N(y)\), every \(t\) is available over
\(2^{20}R\le y<V\). The anchor has mass at least
\(p_--2^{-60}\), using the [prime endpoints](prime_norm_window_wheel_buchstab.md)
\(p_-=(1-10^{-6})13404079617/10^{17}\),
\(p_+=(1+10^{-6})13404080092/10^{17}\). At a
sieve prime any \(k=1,2\) other ranks exclude
exactly \(k\) slope residues. The CRT estimate
through orders 127 and 128 therefore bounds the
anchored mean and variance by \(m_*,v_*\). These
moments use the random common slope **before**
conditioning the stopping rule on it.

Use \(M=\lceil l S_++j\sqrt{v_*}\rceil\) clipped
to \([1,l]\), \(j=-4,\ldots,4\). Since \(\max(S,M)=
M+(S-M)_+\), Cauchy bounds its mean by
\[
    B=M+\tfrac12\left(m_*-M+
               \sqrt{(m_*-M)^2+v_*}\right).
\]
Jensen gives a lower inclusion probability \(K/B\).
For any two raw ranks, translate to the first lift
and enlarge its interval by at most \(2^{20}R\).
The other rank advances in the free slope at step
twice the rank gap, giving a joint prime upper
\(\lambda p_+^2\) with \(\lambda=1+2^{-59}\).
Thus the expected singleton probability is at least
\[
    s_0=l(p_--2^{-60})K/B-l(l-1)\lambda p_+^2\beta .
\]
In the unmasked control use \(Kp_- -
K(K-1)\lambda p_+^2\). Multiple primes can cost at
most twice their unordered pair count in lost prime
mass. No independence of two selected ranks is needed.

### Why the individual denominators help

Let \(f(y)\) be the prime indicator on the enlarged
interval \([0,V+2^{21}R)\), extended by zero to
all integers. Its squared norm is at most
\(V\lambda p_+\). For the rounded offset use the
[two-band Fourier estimate](prime_norm_window_wheel_twobands.md)
with \(Q=2^{63}\) and
\[
 C=2Q/\log(2Q)-1.25506Q/\log Q,\quad
 W=1.00001\lfloor(173058804+64)/63\rfloor/C .
\]
For any real frequency, if \(A_q\) denotes the offset
multiplier and \(A_*\) the reference with two
independent uniform summands below \(R/2\), then
\[
  E_q|A_q-A_*|\le2W+5/Q<3.645\cdot10^{-11},
  \qquad\|A_q-A_*\|_2\le2\sqrt W+5/Q<8.538\cdot10^{-6}.
\]
The reference includes the same deterministic
translation. Its mean prime flag at every legal
start is in \([p_-,p_+]\) by fixing one summand
and averaging the other. The \(R/2\) window exceeds
the [earlier minimum length](prime_norm_window_wheel_twobands.md)
\(2^{166096531}\) by more than six million bits
in its exponent, and stays in the permitted label
range.

With independent denominators condition only on
\((v,w)\). Each panel then averages over \(q_j\)
as well as its numerator variables. Plancherel for
the convolution error uses the square of
\(\left|E_q A_q-A_*\right|\), bounded by the square
of the **first** estimate. With a common \(q\)
condition on \((v,w,q)\) to ensure conditional iid
panels. Now one must average the squared error over
the denominator and use the second estimate.
Translation by \(iw\) preserves the norm, and
restriction back to the allowed \(v\)'s can only
decrease its square sum.

Write \(U\) for the conditional mean number of raw
primes in a panel. Summing the per-rank norms gives
\[
   x=lp_+,\qquad \|U-x\|_2\le \sigma
      =l(p_+-p_-+\delta\sqrt{\lambda p_+}),
\]
with the appropriate \(\delta\) above. For an
unmasked prefix replace \(l\) here by \(K\), and
put \(\gamma=1\). If \(s,h\) are the conditional
singleton and nonempty probabilities among the
retained primes, then \(s\le h\le\gamma U\),
\(Es\ge s_0\) and \(\|s\|_2\le\gamma(x+\sigma)\).
Consequently
\[
  \frac{E[sh]}{Es}\le
  \gamma\left(x+\frac{\sigma\gamma(x+\sigma)}{s_0}\right)=T .
\]
For \(L_g(z)=\sum_{j=0}^{g-1}(1-z)_+^j\) with unit
constant term, conditional independence and Jensen
under the weight \(s/Es\) now give
\[
               E[s L_g(h)]\ \ge\ s_0 L_g(T).
\]
This avoids alternating truncation across panels.
The unweighted marginal substitution failed in 36
of 100 miniature mixtures.

### Search and monotonicity

At fixed \(g,b,M\), write \(s_0=K A(K)\),
\(A(K)=a-d(K-1)\), and \(T=K(X_0+Y_0/A(K))\)
with \(X_0=x/M\), \(Y_0=\sigma(x+\sigma)/M^2\).
For the cycle absorb the linear pair charge in \(a\)
and set \(d=0\). For an unmasked prefix \(X_0=p_+\)
and \(Y_0=(\sigma/K)(p_++\sigma/K)\). These
coefficients are constant as the cap changes.
On the grid \(M>.61l,\ B<1.025M\) for masked rows.
The pair coefficient satisfies
\(Kd/X_0\le l\lambda p_+ M/(M-1)<.071\),
and the cyclic deduction is also below \(.071X_0\).
It follows that \(A/X_0>.904\),
\(Kd/A<.08\), \(Y_0/X_0^2<.0246\),
\(T<.073,\ gT<1.16\). The unmasked rows satisfy
the same bounds.

The elasticity \(-T L'_g(T)/L_g(T)\) is bounded
by \(T(g-1)/(2(1-T))<.626\), since the weighted
mean exponent in the sum is at most its middle
exponent. The log derivative with respect to
\(\log K\) of the gross floor therefore exceeds
\(.92-1.08(.626)>.24\). Unmasked repeat charges
increase with \(K\), but the gross derivative
is greater than \(.24(.904)p_+g\exp(-1.16/.927)\),
above the repeat slope. The masked repeat charge
is fixed. The [replay](prime_norm_window_wheel_offsetmask.py)
screens by binary floats and rechecks both sides
of every reported boundary in 65-digit decimal.

### Proof, seed and price

Use the [previous proof and execution debits](prime_norm_window_wheel_buchstab.md)
\(.002002+13404080092/10^{17}+2^{-59}+2^{-259}
+2^{-27}+2^{-215}+2^{-70}+2^{-1000}+10^{-32}\).
Charge the [positive norm repeat bound](prime_norm_window_wheel_repack.md)
\(.000414(2^{-b}+2^{-8192})+2^{-60}+2^{-8192}\)
on all \(gl\) raw positions or \(gK\) unmasked
prefix positions. At fixed \(a_j,w\), the uniform
\(v\) gives the same quotient intervals as before.
The [guard](prime_norm_window_translates.md) skips
remainders \(((N-1)/D)\bmod D\le2^{110730879}\).
These odd residues have complete periods, so the
per-rank guard loss is \(2^{-86}\). At either base
3 or 6, a guarded Euler pass is a deterministic
proof on this class. Use separate computations.
The low \(s_v=173058884\) bits of \(1+9(c+Py)\)
are uniform at each rank. The word lies below
\(18\cdot 2^{s_v+48402918}\); the shifted window
has mass at most \(24/2^{s_v}\) per value. The
[overlap estimate](prime_norm_window_wheel_twobands.md)
at excess 180,000 still gives the \(2^{-259}\)
union charge. Price 110,910,907 small products
and 332,192,807 squares per power.

For each required denominator allow 4,096 independent
62-bit indices among odd candidates and use the
[13-base deterministic test](prime_norm_window_guarded_rows.py).
Generate the three numerator uniforms by keeping
complete residue periods from three 166-bit words,
aborting on a leftover tail. Together with all the
guard skips the failure charge is bounded by
\[
  256\left((1-2C/Q)^{4096}+3\cdot2^{-102}\right)
      +2^{23}2^{-86}<2^{-59}.
\]
Implement the partial Fisher–Yates shuffle with fresh
128-bit multiply-high choices. Up to \(n=gl\) choices
of ranges at most \(l\) cost at most
\(nl/2^{128}\le2^{-86}\) in total variation,
charged separately even for the cyclic comparison.
Use one 128-bit word per panel for a cyclic start.
In bytes the subset tape is
\[
 \left\lceil\frac{173058884+173058804+
          n_q\,4096\cdot62+498g}{8}\right\rceil+16n,
\]
where \(n_q=g\) or 1. The unmasked fixed prefix
does not draw a subset.

From 31,557,600 seconds deduct 75 reserve days,
\(9400g\) setup seconds, .0010003 per original
\(2^{23}\) positions, 2,444,166.9146681768 s
for the base-3 primary and 2,555,077.8216681768 s
for independent base-6 verification including
handoffs, and one further CPU second. Charge the
full reserve on failed and cancelled draws. For
tape \(T_b\) bytes charge \(T_b/10^9\) for generation,
\((T_b+8n+\lceil n/8\rceil+3g)/(320\cdot10^9)\)
for a transfer, and one microsecond per raw rank
for indexing plus one more for a subset. For
\(b>25\) add \(g\) seconds for handling and
\[
 J\left(8.015529+65536(3\cdot.000009622
                      +g\cdot.000001)+T_b/(320\cdot10^9)\right).
\]
Here \(J\) is the count rounded up to full batches
of 65,536 primes after \(Y\), using the
[previous prime counts and pilot](prime_norm_window_wheel_livework.md)
at 26, 27, 28, 32 bits and the upper count
\(1.25506\,2^b/(b\log 2)\) otherwise. The price
includes the full earlier pilot plus three wide
reductions and a microsecond per panel per prime
for the short offset, modular inverse, root and
bitmap updates. Sustaining these rates with the
new offsets is a projection. All costs of producing,
checking and decoding the aggregate and recovering
from failures must fit the remaining per-index sum.

### Grid and matched controls

The main grid uses independent denominators and
uniform subsets. The following are per-panel caps.
The prior net reduces \(K\) by one at the same padding.

| Panels | Bits | \(M\) | \(K\) | Prior net | Net | Seconds/index |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 34 | 176,684 | 111,822 | .499999670399 | .500002676115 | 5.000538 |
| 50 | 36 | 116,797 | 73,494 | .499995928484 | .500000547382 | 5.144623 |
| 39 | 25 | 215,092 | 135,746 | .499999370877 | .500001856181 | 3.721761 |
| 32 | 36 | 182,495 | 115,728 | .499999348780 | .500002243617 | 5.167381 |
| 32, double batch price | 35 | 187,717 | 119,034 | .499998104432 | .500000918922 | 5.019216 |

The 35-panel 115,372-rank control gives .51054342.
The winner has \(j=0,\ s_0=.02177161823\),
\(T=.02228259655\), 178,500,239 seed bytes,
52,709 batches costing 632,771.59714 s and
16.95649 s for the other tape and list charges.
After the 32 handling seconds and original
calendar costs, 19,136,342.58545 s remain.
At that same panel count and depth a common
denominator needs 117,063 positions per panel
and allows 5.108452 s per index. A cyclic window
with individual denominators needs 117,979 and
allows 5.068798 s per index.

For a matched independence control keep the
winning \(g,b,K,M\), uniform selection, per-panel
update and list charges, and use fresh \(v,t\)
on each panel with no rounded offset. Here the
unconditional singleton bound is unchanged and
the continuation requires no multiplier penalty.
It therefore clears the same .50 floor. The
1,518,688,480-byte tape and \(2g+1\) wide reductions
leave 17,075,387.37875 s. At its 4.610862 s per
index, the saving is 6.53077% or 1.06987×.
Against the [previous best independent masked grid](prime_norm_window_wheel_repack.md)
at its 4.706658 s per index, the projected saving
is 1,706,195 s, 5.4066% or 1.05716×. Against its
best unmasked cell the figure is 5,291,461 s,
16.7676% or 1.20146×. These are conditional annual
budget comparisons. The [direct .50 projection](prime_norm_window_reciprocal.md)
remains about 138,222 years on one T4 with a concurrent
M4 thread.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_offsetmask.py
~~~

The script checked 1,776 small quotient residues
including 48 exact boundaries, 2,251 padded subsets,
375 prime anchors from two disjoint ranges and 100
conditional mixtures. A separate common-denominator
control confirmed a strict difference between the
mean square and square of the mean. The main run
and targeted matched check used .74 CPU and .77
summed wall seconds, peak RSS 32,374,784 bytes.
No production samples, GPU, fitting or cloud.
The next physical test is the measured cost of the
new one-word quotient and root update including
failed calls on the same prime windows.
