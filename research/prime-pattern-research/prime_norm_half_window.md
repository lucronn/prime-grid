# Loss from a complete prime screen stopped below the square root

## Protocol · 2026-12-19

Take the [fixed TF25 progression](prime_norm_prefix.md) with
label class three at seven, two at five and all other odd
wheel classes one. Assume Dirichlet GRH. At every fixed
slot and slope bound the probability over the uniform
anchor that \(N=pq\) with \(p,q>2^{k-b}\) prime. Use
\(b=14,100000,200000\) and locate the threshold of the
bound through \(b=225000\). Charge a union over all
5,352,000 raw positions against the
[prime-only floor](prime_norm_single.md) .50394147014.
The target is at least .502. Include overflow, proof and
the cost of acquiring the complete truncated screen.

Use a partition of unity by narrow log tents on each
prime axis, with a smoothed overmajorant on the product.
Upper bound the principal term by direct partial summation
and use the [character argument](prime_norm_half_orientation.md)
for the twists. Require a uniform explicit error smaller
than the rounding margin. Test finite tent partitions,
interval endpoints, the one-order count, the convolution
overmajorant and principal/nonprincipal separation on
a small progression with the same seven-class. Include
a failed shortened *divisor sum* as a scope control.
Check the numerical constants with rational bounds and
recompute the calendar floor from its input constants.
Record CPU, wall time and peak RSS. No full-size labels.

## Result and scope

Put \(k=166096420,\ X=2^{2k},\ K=2^{k+400},\,
T=2^{k-b}\) with \(14\le b\le225000\).
The screen keeps exactly the labels having **no prime
divisor through \(T\)**. Every label exceeds \(X/2^{27}\)
and is below \(X<T^3\). Thus every prime survives and a
surviving composite has exactly two prime factors, both
above \(T\). They are distinct since the labels are three
modulo four. Each such label is charged once through its
smaller prime. The bound includes labels later rejected by
other public checks. It needs no model of independence
between errors.

Use natural logarithms, \(h=2^{-24}\),
\(V_0=.03240017066179\) from the
[wheel calculation](quadratic_line_radius_strip_singular_one_word.md)
and \(L_b=(k-b)(k+b-27)(\log2)^2\).
At every fixed slope and slot the missed-composite
probability over the uniform anchor is at most
\[
 U_b(d)=\frac{(1+2^{-38})(b\log2+3h-d)}{V_0L_b}
                +2^{-100},\qquad d=0.                 \tag{1}
\]
In fact one may take \(d=\tfrac12\log(X/B_i)\)
where \(B_i\) is the exclusive upper endpoint of the slot.
An additional calculation after the protocol gives mean
\(d>.49999\) in each row. The common and averaged union
charges below multiply (1) by 5,352,000. The last column
subtracts the averaged charge from .50394147014 using
unrounded values. Probability bounds are rounded outward.

| \(b\) | Uniform per slot, upper | Uniform union, upper | Averaged union, upper | Conditional floor, lower |
|---:|---:|---:|---:|---:|
| 14 | \(2.259616887\cdot10^{-14}\) | .0000001209346958 | .0000001147036818 | .5039413554363182 |
| 100000 | \(1.6140126171777\cdot10^{-10}\) | .0008638195527135 | .0008638133216972 | .5030776568183028 |
| 200000 | \(3.2280287442875\cdot10^{-10}\) | .0017276409839427 | .0017276347529196 | .5022138353870804 |
| 224754 | \(3.6275632444205\cdot10^{-10}\) | .0019414718484139 | .0019414656173884 | .5020000045226116 |

The uniform floor at \(b=224753\) is at least
.5020000069298260 and the same calculation at 224754
returns .5019999982915861. Averaging raises the last
certified integer to **224754**. At 224755 the averaged
calculation returns .5019999958843717. These are thresholds
of this bound. It increases in risk with \(b\), since the
numerator increases and \((k-b)(k+b-27)\) decreases.

A shortened [signed divisor sum](prime_norm_half.md) can
lose cancellations on a label that the prime screen would
delete. For example \(29\cdot43\cdot13121=16361887\)
is 2047 modulo 3360. With cutoff 512 it loses the lower
divisor \(29\cdot43\). All four lower divisors have
residue one modulo seven, so the complete mark is zero
and the shortened one is one modulo six. The semiprime
bound requires a complete prime screen or an equivalent
predicate.

## Proof at each fixed slot and slope

The [progression parameters](prime_norm_prefix.md) give
\(2^{k-458}<m<2^{k-456}\) and \(s=m\Delta\). Changing
the class at seven keeps \(m\) fixed and the label
class \(c=A_0\bmod m\) reduced. Put
\[
 A=A_0+is,\quad D=mK,\quad B=B_i=A+D,\quad R=\sqrt B.
\]
The progression is exactly the class \(c\bmod m\) in
\([A,B)\), with \(X/2^{27}<A<B<X\) and
\(2^{-58}<D/X<2^{-56}\). In particular
\(\log(B/A)<2^{-29}\). Use
\(d=\tfrac12\log(X/B)\) for now.

For \(N=pq\) as above, take \(T<p<q,\ p<R\). Its weight
\((\log p)(\log q)\) is at least \(L_b\). Indeed put
\(a=\log T,\ u=\log p,\ v=\log q\) and use
\((u-a)(v-a)\ge0,\ u+v\ge(2k-27)\log2\).
An upper count may drop the restriction \(p<q\)
while retaining the upper cutoff \(R\) on the first
axis. This avoids a factor of two over the wide
unbalanced part of the window.

### Smooth overmajorant

Let \(w_l(y)=(1-|y|/l)_+\), \(\eta=2^{-100}\) and
\[
 G(y)=\frac1\eta\int_{\log A-\eta}^{\log B+\eta}
                  w_\eta(y-v)\,dv.
\]
It lies between zero and one, equals one on the full
closed log interval, and is supported between
\(\log A-2\eta\) and \(\log B+2\eta\).
For the first axis use centers
\(x_j=R e^{-jh}\) for
\(0\le j\le\lceil\log(R/T)/h\rceil\). The sum of
\(w_h(\log(p/x_j))\) is one on \([T,R]\), at most one
everywhere and supported on \([Te^{-2h},Re^h]\).
For the second use \(y_l=2^k e^{lh}\) for all integers
\(l\), giving an exact partition of unity on positive
arguments.

Count the prime pairs in the class \(pq=c\bmod m\)
with weight
\[
  (\log p)(\log q)\,G(\log(pq))
       \sum_{j,l}w_h(\log(p/x_j))w_h(\log(q/y_l)).
\]
The desired probability is at most this sum divided by
\(K L_b\). A pair of centers can contribute only for
\[
 \log A-2\eta-2h\le \log(x_jy_l)
                     \le\log B+2\eta+2h.
\]
There are fewer than \(2^{42}\) choices of \(j\) and
at most six choices of \(l\) for each, because the
displayed interval has length less than \(5h\).
Only these pairs need be kept before Fourier inversion.
Each has \(x_jy_l<2X\). These are proof bounds on
analytic sums, with no proposal to enumerate the
windows in a search.

### Nonprincipal characters

Expand the product class by orthogonality modulo \(m\).
For each nonprincipal character and either axis center
\(z\) we have
\[
 \left|\sum_p(\log p)\chi(p)p^{it}w_h(\log(p/z))\right|
 \le 2^{92}\sqrt z(1+2^{-26}\log(4+|t|)).           \tag{2}
\]
This follows by the [shifted Dirichlet-series proof](prime_norm_half_orientation.md)
with no excluded primes. The centers lie below \(X\).
The only change to that proof is the narrower tent.
Its Mellin majorant \(2\min(h,4/(hu^2))\) still
integrates to less than four against \(du/(2\pi)\).
With an extra \(\log(4+|u|)\) it gives at most
\((4\cdot18+4\cdot19)/\pi<64\), splitting at
\(2/h=2^{25}\). Thus the constant term in (2), after
dividing out \(\sqrt z\), is at most
\(36\cdot2^{56}(4\cdot2^{27}+64)+6\cdot2^{28}<2^{92}\).
The coefficient of the logarithm is still below \(2^{66}\).

Let \(F_\eta(it)\) be the transform of the tent, equal to
\(4\sin^2(\eta t/2)/(\eta t^2)\), extended continuously
at zero. It is nonnegative and has integral one with
measure \(dt/(2\pi)\). Convolution gives
\[
 |\widehat G(t)|\le
 \frac{\log(B/A)+2\eta}{\eta}F_\eta(it)\le2^{100}F_\eta(it).
\]
Against the tent transform the squared multiplier in (2)
has integral less than four. On \(|t|\le2/\eta=2^{101}\)
it is below two. Bound the tail by \(4/(\eta t^2)\)
and set \(|t|=2^{101} e^v\), giving at most
\[
 \frac2\pi\int_0^\infty e^{-v}
       (1+2^{-26}(102+v))^2\,dv<2 .
\]
The normalized sum over nonprincipal characters is
bounded by the maximum absolute bound for a single
character. Multiplying the two estimates (2) at the
common frequency, summing over at most \(2^{45}\)
center pairs and using \(\sqrt{x_jy_l}<2^{k+1}\),
the weight error is below \(2^{184+102+45+k+1}\).
After dividing by \(K L_b>2^{k+400+52}\) this is below
\(2^{-120}\). We allow \(2^{-100}\) in (1).

### Principal character

The principal term is at most \(1/\varphi(m)\) times
\[
 \sum_{Te^{-2h}\le p\le Re^h}(\log p)
 \sum_{Ae^{-2\eta}/p\le q\le Be^{2\eta}/p}\log q .
\]
Throughout these endpoints the Chebyshev function
\(\theta(t)\) differs from \(t\) by at most \(2^{-500}t\),
including the left limit at each endpoint. For example
apply the [explicit prime-count estimate at modulus one](quadratic_line_radius_strip_grh.md)
and partial summation to
\(\pi(t)\log t-\int_2^t\pi(u)\,du/u\).
The integral and endpoint errors, lower endpoint constant
and possible endpoint prime are below \(2^{65}\sqrt t\)
for the indicated range \(2^{k-225002}<t<X\).
This uses Dirichlet GRH including the Riemann zeta function.

The inner length is at most
\((D+8\eta X)/p\le(D/p)(1+2^{-39})\).
The two endpoint errors together cost less than
\(2^{-440}D/p\). Partial summation of \(\theta(t)\)
against \(1/t\) on the outer range yields
\[
 \sum\frac{\log p}{p}\le b\log 2-d+3h+2^{-480}.
\]
Indeed the log length is \(b\log2-d+3h\).
The integral and two endpoint errors sum to at most
\((2+b\log2-d+3h)2^{-500}\).
The log length exceeds \(\tfrac12\log2\) for all
the allowed \(b\). The combined relative inflation is
less than \(2^{-38}\). Since
\(D/(K\varphi(m))=m/\varphi(m)<1/V_0\), this proves (1).

## Averaging, calendar and cost

For a row of length \(n\) here, \(A_0+D<X/2^{26}<X/n\)
and \(s/X<255/(256n)+2^{-88}<1/n\).
Thus \(B_i/X<(i+1)/n\). The bound
\(\log(n!)\le n\log n-n+1+\log n\), by integrating
\(\log x\) and adding the last term, gives
\[
 \frac{1}{2n}\sum_{i=0}^{n-1}\log(X/B_i)
 \ge \frac12\left(1-\frac{1+\log n}{n}\right)>.49999.
\]
This applies to all three row lengths and every allowed
slope. Formula (1) is affine in \(d\), so this deterministic
saving is available prior to averaging over slopes.

Use the [prime-only 22-reply schedule](prime_norm_single.md)
with zero prior exclusions. For example ask whether the
survivor count in an interval is nonzero modulo three.
Off the charged union of semiprime events, every answer
is the prime-only answer and public deletions have zero
weight. The prime-only floor from the single- and pair-rate
bounds is above .503941470140190 after the public overflow,
execution and proof-distance charges. The arithmetic
already budgets deterministic proof and signed independent
replay on the chosen label. No further square-cofactor
charge is needed for this predicate.

The [high public sieve price and reserve](prime_norm_half.md)
leave just 2.98–3.27 seconds per raw position for all
remaining preparation, acquisition and recovery including
any repeated passes. The interval \(T/2<p\le T\) alone
contains more than \(.49T/\log T>2^{k-b-28}\) primes
by the same \(\theta\) estimate. An explicit pass moving
even one bit per such prime at 320 decimal GB/s exceeds
\(2^{k-b-95}\) years, since the annual traffic is below
\(2^{67}\) bits. At \(b=224754\) the bound is
**over \(2^{165871571}\) years** even sharing that pass
across the whole schedule. The probability floor assumes
the acquisition fits. The explicit method fails this
condition, leaving the [direct projection](prime_near_fraction.md)
in force. No feature training or model inference enters
these bounds.

## Small controls

Run the [rational replay](prime_norm_half_window.py) with
unfiltered timing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_half_window.py
~~~

The replay encloses \(\log2\) by 24 terms of
\(2\operatorname{atanh}(1/3)\) with a geometric tail.
The finite partition and convolution checks covered
177 grid positions including endpoints, with 32 failures
when the extra shoulders were omitted. At \(k=12,b=3\)
the progression of 128 labels starting at 8,391,967
with step 3360 had 53 survivors, 33 primes and 20 missed
semiprimes. The direct two-order product count was 40.
Restricting the first prime to \(2^{12}\) or below
while dropping the ordering gave an upper count of 25.
The exact sum over 768 characters in the 24th cyclotomic
ring gave \((13820+5380)/768=25\). Separate direct
enumeration reproduced those counts. The toy calculation
checks normalization and the sign of the inequality.
No observed small-label rate enters the physical bound.

Two low-priority M4 runs used .20 CPU seconds, .23
summed wall seconds and 17,629,184 bytes peak RSS.
No cloud, GPU or full-size prime work. The proof depends
on Dirichlet GRH. An independent prime-researcher audit
checked the two tent estimates, endpoint errors and
normalized character remainder. It recovered the
averaged union .00194146561738837757 at 224754 and
the two adjacent averaged floors. A decisive next step would be
a way to evaluate the complete truncated predicate on
a requested interval cheaply without visiting every
screening prime.
