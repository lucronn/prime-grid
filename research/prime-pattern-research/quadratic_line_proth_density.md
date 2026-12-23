# Density and direct cost on the Proth line

## Protocol · 2026-12-18

Set \(k=83048208,\ K=2^k,\ X=2K^2,\ A=X-1\).
Use \(B=2^{20}\), the product \(L\) of odd primes through
\(B\) splitting two, and \(Z=KL\). Take the unique odd
\(0<t_0<18\) with \(Zt_0=2\bmod9\). On
\(0\le i<R=2^{k-\lceil\log_2 L\rceil-6}\) put
\[
 t=t_0+18i,\qquad N=A^2-2Z^2t^2=1+X(X-2-L^2t^2).
\]

* Independently census the small wheel, its two split
  classes and its logarithmic width. Check splitting by
  Euler's criterion, every small divisor exception of
  \(A\) by modular powering, and the index width by
  interval arithmetic. Compare the
  [projective product](quadratic_single.md) with its
  cancellation to split primes alone.
* Test whether the modeled mean per \(W=2^{23}\)
  fits the two prespecified bands .87–1.05 and .88–1.04.
  Include the [fixed-coordinate corrections](quadratic_line_cubes.md),
  the known divisor-order bound on \(A\), the full log-height
  interval and the cost of optional gcd rejection. Bound the
  fraction lost to extending the wheel through \(2^{25}\)
  using the measured absence of divisors of \(A\) there.
  Check consistency with the old line on this same extra sieve.
  Separate modeled prime density from exact divisibility facts.
* On small lines at \((k,B)=(12,7),(15,7),(18,7),(15,17),
  (18,17),(21,17)\), check all indices for wheel survival,
  the multiplier, modulus-nine class, signed size bounds,
  and the actual base-two quarter-exponent operation counts.
  Use base three as a separate arithmetic check. Verify every
  root count at odd primes through 127 including shared factors.
* Charge binary powering, one proof and independent replay,
  75 reserve days and 1 ms per generated position. Use 6.6899224
  ms per square and the previous three doubling prices. Reject
  direct testing as a one-year solution if even a free doubling
  leaves the modeled 50% work above a year.

Use one low-priority local thread. No target candidate powers,
new predictive labels, GPU or cloud.

## Census and local model

The [replay](quadratic_line_proth_density.py) found 82,024
odd primes through \(B\), of which 20,453 are one modulo eight
and 20,550 are seven. The other two classes, three and five,
contain 20,522 and 20,499 respectively. The prime count and sum
agree with an independent quotient sieve. Euler's criterion
agrees with all 41,003 split classifications and all 41,021
inert ones. Direct reduction found no divisor of \(A\) here.
Summing logarithms with 128-bit balls gives
\[
 755449.61765832646 < \log_2 L < 755449.61765832648,
 \qquad \log_2 R=82292752 .
\]
Both \(L\) and \(Z\) are five modulo nine, giving \(t_0=13\).
The small sieve and index length are finite calculations.

Write \(\chi(q)=(2/q)\) at odd primes and
\(\ell=\log(1+\sqrt2)/\sqrt2\). The inverse small-prime
survival factor and the [projective tail](quadratic_single.md)
are 24.692296375961227 and 1.000133699715538 respectively.
Their product agrees with the split-only calculation
\[
 C_B=
   2\prod_{3\le q\le B}\frac{q}{q-1}
   \frac{\pi^2}{8\ell}\prod_{3\le q\le B}(1+\chi(q)/q)
 = \frac{\pi^2}{4\ell}
   \prod_{\substack{q\le B\\\chi(q)=1}}\frac{q+1}{q-1}
 =24.695597728962664\ldots .
\]
Here and below Euler products range over primes. All candidates
avoid the small primes. At three, \(N=2\bmod9\). At larger
inert primes the two coordinates cannot vanish simultaneously
since every divisor prime of \(A\) splits for two. At split primes
in the wheel the norm reduces to \(A^2\).

For \(q>B\), stepping by \(18Z\) permutes residues. The ratio
of the fixed-line local factor to the projective \(q/(q+\chi(q))\)
is one at inert primes. It is \(1-2/(q(q-1))\) at a split
prime outside \(A\) by the two distinct roots, and \(1+1/q\)
at a prime of \(A\) by the single root. Bound the total loss
by summing \(2/(n(n-1))\) over all integers \(n>B\).
The [order bound](quadratic_dyadic_choice.md) still gives
\(\sum_{q\mid A}1/q<.00003714\), since it concerns the same
integer \(A\), which has no prime factor through \(2^{25}\).
Using \(2^{4k+1}<N<2^{4k+2}\), the model endpoints are
\[
  p_-=\frac{C_B(1-2/B)}{(4k+2)\log2},
  \qquad
  p_+=\frac{C_B\exp(.00003714)}{(4k+1)\log2}.
\]

The projected prime rates are \(1.0725140573\) to
\(1.0725559402\) times \(10^{-7}\) per raw index. The
corresponding means per \(W\) are **.89969000–.89972514**,
inside both sensitivity bands. These endpoints describe a
local product and height variation. The finite line's actual
prime fraction is unmeasured. Neither .88–1.04 nor .87–1.05
has an empirical confidence level here.

### Two explicit losses

* Each prime of \(A\) removes one class of \(i\) if
  \((A,t)=1\) is required. The lost fraction is at most
  \(.00003714+\omega(A)/R<.00003714+2^{-100}\).
  This is fewer than 311.553 expected discarded inputs in
  \(W\) uniform positions. Each failed gcd forces a composite,
  so conditioning would put the modeled mean below .899759.
  The direct cost below charges every raw input.
* Extend the sieve from \(2^{20}\) through \(2^{25}\).
  There are exactly two forbidden residues at each split
  prime in the added range. The [split-prime interval
  estimate](quadratic_line_triple_sum.md) bounds the sum
  of their fractions between \(s_\pm=\log(25/20)\pm
  12(2.072)/(\sqrt B\log B)\). The complete survival product
  lies between \(\exp(-s_+/(1-2/B))\) and \(\exp(-s_-)\).
  Bonferroni orders 11 and 10 cost at most \(s_+^{11}/11!\)
  in either direction. The extra finite-length error is below
  \(2^{-100}\), since fewer than \(2^{22}\) forbidden residues
  occur and each CRT term costs one endpoint. Thus **.79859966
  to .80140245** of the line survives this additional sieve.
  Rescaling the raw model gives \(1.33829\) to \(1.34305\)
  times \(10^{-7}\) per survivor, covering the old rounded
  reference \(1.34042580\cdot10^{-7}\). This comparison
  credits only the extra sieving.

## One-T4 model

For uniform independent draws with replacement at a fixed
prime fraction \(p\), the hit probability after \(m\) trials
is \(1-(1-p)^m\). The two model endpoints require **6,462,574
to 6,462,826** attempts for half odds. Testing all \(W\) would
give 59.3304% to 59.3319%. Supply is ample relative to the
trial count. The probability of any repeated index in these
\(W\) draws is below \(\binom W2/R\).

With \(E=(N-1)/4\), binary powering uses
\(4k-1=332192831\) squares after the leading bit. The last
\(2k-1\) bits of \(E\) are zero, leaving at most
\(2k=166096416\) modular doublings. Use the
[previous T4 scenario](quadratic_line_cubes.md) of 6.6899224 ms
per square. A path includes a complete deterministic test.
Charge \(m+1\) paths at the median, including an independent
replay of the success, 1 ms per position and 75 reserve days.
The remaining time in the last two columns instead charges
all \(W\) positions in a single 365-day year. The remaining
days allow one proof and one replay. The maximum attempt
count reserves one replay and spends every other available
day on full paths.

| Doubling price | Days per path | Direct T4-years, rounded | Days left for selection | Maximum attempts |
| --- | ---: | ---: | ---: | ---: |
| Free | 25.72158 | 455,418–455,436 | 238.460 | 10 |
| 1 ms | 27.64399 | 489,456–489,475 | 234.615 | 9 |
| One square | 38.58237 | 683,127–683,154 | 212.738 | 6 |

Even ten random attempts have modeled probability below
.000108%. The reserve must cover wheel generation, random
indices, discarded inputs, reconstruction, proof validation
and retries. The hardware rates and sufficiency of the reserve
are unverified here. No learning, inference or additional
coefficient acquisition is credited. Direct testing fails
the one-year criterion at both rate endpoints.

Run [the program](quadratic_line_proth_density.py) with the
[one-thread command](quadratic_line_supply.md), substituting
its filename. The six miniature lines gave 876 positions,
including four imprimitive inputs. All quarter powers and
the independent base-three Proth congruences agreed. All
180 local root counts matched, including one merged root.
The final M4 run used .27 CPU seconds, .29 wall seconds and
37,437,440 bytes peak resident memory. The initial check
used a further .27 CPU seconds. No target integers were built.
