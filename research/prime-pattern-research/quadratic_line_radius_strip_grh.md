# A fixed progression below the square-root error threshold

## Protocol · 2026-12-18

Replace the unmeasured mean of the
[dense interval plan](quadratic_line_radius_strip_dense.md)
by a finite implication of Dirichlet GRH. Use
\(X=3^{209590328}, D=3^{69863443}, D^3=3X\),
\(m=8DP_{25}\) and a unit residue \(C=5\bmod8,\)
\(C=1\bmod D,\ C=2\bmod7\). Use every label in
\((X/2,X)\) in that class. Apply an explicit
Chebotarev estimate in the cyclotomic field at
both endpoints. Fix the full class before the
draws. Price the [shorter known divisor](quadratic_line_radius_strip_third.md)
including the terminal discriminant, proof and
independent replay. Give no density credit if
either endpoint is outside the theorem, and
compare the original larger modulus.

* Use the proven TF25 Euler product bounds,
  a Selberg level of \(2^{86000000}\) and a
  union budget of \(10^{-7}\) for composite
  marks. Check all dyadic window widths from
  1 through \(2^{22}\) using all groups that
  fit in 23 replies. Require a certified floor
  above one half. Test the next larger width,
  the independent control, and sensitivity to
  the supplied prime density. Compare the
  modeled number of years by direct tests.
* Validate on fresh miniature progressions
  \(X=3^{3a-1}, D=3^a,\ a=5,\ldots,9\) with
  \(P=35\) and every unit class at five. Check
  the finite interval edges, all legal widths
  through eight, prime and mark totals, ordered
  pair bounds from the exact data, prime
  density and every discriminant verdict by
  trial division. Do not extrapolate the
  miniature means. Restrict to one local thread
  and small integers.

Before the first run, the full positive-square
control at height nine would take over a hundred
billion point visits. Retain the four classes and
all widths, and append successive wheel primes
11, 13 and 17 at heights seven, eight and nine
respectively. Fix the additional residues to one.
Count marks by trial prime exponents with a
direct representation control at both extremes
of each population and throughout heights five
and six. Keep all labels on the resulting lines.

## A finite conditional density for each class

Write \(P_{25}=\prod_{5\le p\le 2^{25}}p\) and
\(V=\varphi(m)/m\). The [quotient sieve](quadratic_line_radius_strip_ternary_line.md)
gives \(48000000<\log_2 P_{25}<49000000\)
and \(.03225094861<V<.03247138845\).
The sharper rational bounds are used in the
[replay](quadratic_line_radius_strip_grh.py).
Other than the three prescribed residues, every
unit class can be chosen freely. Choosing one
modulo every remaining wheel prime is a simple
deterministic example.

Here \(332192810<\log_2 X<332192811\),
\(110730937<\log_2D<110730938\), and
\(158730940<\log_2 m<159730941\).
The number \(H\) of labels equals \(X/(2m)\)
within one, so \(2^{172461868}<H<2^{174000000}\).
For the strict lower bound use
\(\log_2 P_{25}<48574161\) before rounding.
Every label exceeds \(10^{99999999}\). The
upper endpoint is a power of three outside the
unit class and the lower endpoint is nonintegral.

Assume GRH for Dirichlet \(L\)-functions. Apply
the explicit Chebotarev bound of Grenié and
Molteni to \(\mathbb Q(\zeta_m)\), using a
singleton Frobenius class. Dirichlet GRH includes
the required zeta hypothesis by the cyclotomic
factorization. The degree is \(\varphi(m)\)
and \(\log|\operatorname{disc}|/\varphi(m)\le\log m\).
For \(y=X/2,X\), equation (39) gives
\[
 \left|\pi(y;m,C)-\frac{\operatorname{Li}(y)}{\varphi(m)}\right|
 \le\sqrt y\left[\frac{\log y}{8\pi}+\frac1{4\pi}
    +\frac6{\log y}+
    \left(\frac1{2\pi}+\frac3{\log y}\right)\log m\right]
 <\sqrt X\log X .
\]
This version holds at \(y\ge2\). A prime-researcher
independently checked the equation and its
specialization. [Lee, Appendix A, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24)

Bound the logarithmic integral difference by
\(X/(2\log X)\) and \(X/(2\log(X/2))\).
The combined error relative to the smaller main
term is below \(4m\log^2 X/\sqrt X<2^{-6000000}\).
Rounding \(H\) costs still less. With
\(\epsilon=2^{-120}\), the true fraction \(\rho\)
of primes in **any fixed admissible class** satisfies
\[
  \rho_-=\frac{1-\epsilon}{V_{\rm hi}\log X}
   \le \rho\le
  \rho_+=\frac{1+\epsilon}{V_{\rm lo}\log(X/2)},\qquad
  1.1219496<2^{23}\rho<1.1296183 .
\]
Here the logarithms in the numerical bounds
are rounded outwards as well. This is conditional
on GRH. It requires no hypothesis about the
locations of primes within the class. On the
[original progression](quadratic_line_radius_strip_ternary_line.md)
the modulus already exceeds \(\sqrt X\), so the
same error bound gives no positive lower estimate.

## Pooled consecutive intervals

The [Selberg and sampling proof](quadratic_line_radius_strip_dense.md)
applies with \(z=2^{86000000}\). The endpoint cost
is below \(\epsilon\) since
\(2\cdot86000000+54+120<172461868-1\).
Every positive index gap tested is below \(2^{25}\).
The joint prime probability at any two distinct
offsets is bounded by
\(c=2(31/\log z)^2+\epsilon<5.409\cdot10^{-13}\).
The single-position upper bound follows directly
from \(\rho_+H/(H-n+1)\).

The composite charge simplifies because every
\(f\) in a marked composite \(pf^2\) satisfies
\(f<\sqrt X<H/2^{120}\). For \(f\le2^{60}\)
use the same reduced progression and 48 allowed
classes modulo 210 as on the squared wheel,
with \(172461868-120\) in the logarithmic
denominator and cutoff \(2^{25}\). Above that
sum \(H/f^2+1\) to the square root. The union
bound, with window edges included, is below
\(2.965\cdot10^{-8}\) over \(2^{23}\) planned
slots. Charge \(10^{-7}\).

For width \(n=2^b\) and \(23-b\) independent
groups of successively halved sizes, use
\(g=n(\rho_- -\epsilon)-n(n-1)c\) in the odd
probability formula. A nonpositive value gives
no certificate. Each start takes 174,000,128
random bits with rejection of the incomplete last
multiple. Charge \(2^{-104}\) overall. The
following floors use upward rounding of misses
on a \(2^{-100}\) grid. The singleton column
also uses parity grouping and descent.

| Lower mean per \(2^{23}\) | Largest passing width | Floor | Next width floor | Singletons |
| ---: | ---: | ---: | ---: | ---: |
| .87 | 8,192 | .51299335 | .49925584 | .52616103 |
| 1.10 | 65,536 | .50090352 | .36777548 | .59581950 |
| GRH bound | 65,536 | .50894621 | .37915275 | .60160597 |

The first sufficient mean on a millionth grid
for width 65,536 is 1.097568. Seven groups use
127 starts, 8,323,072 slots and 2,762,252,032
random bytes. An odd reply followed by bisection
costs at most 23 answers in all. Counting each
interval individually, including descents, requires
at most **143 visits**. This reduces the earlier
2,059 visits under the stated density assumption.

## Price and replay

Use the [sum ladder and centered check](quadratic_line_radius_strip_third.md)
then an independent difference ladder. The cost
below conservatively computes one extra square
in the forward ladder and uses the full binary
index for replay. At 6.6899224 ms per square
and products costing one to two squares, these
paths cost 45.1144–50.5239 days and 51.4432
days respectively with fused linear work.
Reserve 75 days for the sieve, class construction,
initialization, random draws, extra integer
certificate, retries and validation, and 1 ms
for each of \(2^{23}\) slots. This leaves
705,984–726,305 seconds per answer or
113,550–116,818 seconds per interval. A direct
uniform search on this population takes a
conditional 5,147,349–5,182,532 trials at half
odds. Including the independent replay and
reserve gives **636,219–717,376 T4-years**.
The hardware rates and affordable acquisition
of even the first parity remain open.

Across 20 small classes the replay tested 3,537
labels, 792 primes, 24 composite marks and four
discriminant exclusions. It checked 1,430
positive-square counts and 13,928 legal windows,
with 11,792 ordered prime pairs and 5,293
odd prime counts. Composite marks changed 338
of the toy answers. All full verdicts matched
trial division. The first run stopped because
the displayed rounded 1.12195 slightly exceeded
the lower endpoint 1.121949608345. The final
test uses outward bounds. Both M4 runs together
used 1.74 CPU seconds, 1.78 summed wall seconds
and up to 27,262,976 bytes RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_grh.py
~~~

The next calculation varies the step as well
as the starting index, while keeping an entire
group inside the population. At fixed earlier
index the later prime then runs along its own
progression. Apply the same GRH error bound to
these shorter progressions before assigning any
pairwise saving.
