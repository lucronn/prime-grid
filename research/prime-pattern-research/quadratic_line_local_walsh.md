# Grouping by the sampled field span before contraction

## Protocol · 2026-12-18

The [global estimate](quadratic_line_walsh.md)
allows a sparse list depending on the nonconstant
coefficients. One could instead group all ambient
modes with the same action on one sampled affine
image. Test this for the degree-three and degree-five
[polynomial draws](quadratic_line_bch.md). The
available output at each local frequency is the exact
Walsh coefficient of the flag **restricted to that
affine image**. Account for how to acquire this object.
Use either an ordinary odd-coordinate mark or the true
prime. Preserve the entire original sieve.

* Shorten the field degree to 21. Use \(v,v^3\)
  or \(v,v^3,v^5\), with ambient tag bits 42 or 63.
  Verify all ranks on the real first scan sets,
  including 1,951,424 and a full \(2^{21}\). Price
  a four-scan schedule with full sizes \(2^{21},
  2^{21},2^{20},2^{20}\), checking both the earlier
  moment estimates and actual address capacity.
  Include the affine degree-one control on a full
  address field, where grouping leaves only one mode.
  Verify the polarity bound for the short field.
* Test an apparent shortcut in which most local
  coefficient energy concentrates in a few buckets.
  Remove the largest \(2^{67}\) global Walsh modes
  analytically and use the Selberg projection bound
  to pay for them. For the remainder bound the expected
  fourth-power sum of the **entire local spectrum**
  by a constant times \(p^2/2^r\), with \(r=42,63\)
  relevant local bits. Treat every rank defect of
  \(L(u,v,w)=a_1u+a_2u^2+a_4u^4+a_3v+a_5w\),
  including repeated directions, the last partial
  output field and the exceptional collinear pairs.
  Test failure when all local directions are assumed
  to give independent global increments.
* Allow arbitrary choice of frequencies from the
  *affine coset* including the entire list of coefficient
  magnitudes. Keep a free translation inside that coset.
  Compare the number of local modes needed for a
  relative count approximation, a rounded parity, and
  any binary estimator with that local support bound.
  Use a full first block and the six-million prefix.
  Include the actual density uncertainty, upper tail
  of false hits and any additional pricing or modeling
  assumptions. Test the effect of allowing the choice
  to use the free translation as well.
* Compare with exact direct enumeration over the small
  eight-element field, using arbitrary binary values
  on the eight output indices. Check all direction
  classes and complete polar support. Test the
  fourth moment by a second calculation summing over
  affine parallelograms and literal transformed values
  on a smaller complete law. Include nonzero heavy
  modes, constant functions, a structured subset and
  a seeded irregular subset. Require an explicit
  example of an invalid independence claim. Use
  field and rank controls with seed 20261218.

Use a single low-priority CPU thread, no large arrays,
new training labels, GPU, cloud or target powers.
Treat any local expansion that needs all the unknown
labels as an unpaid summation.

### Tightening after the first replay

The first bound used 4.08 for the fourth moment.
Check the prime-researcher's improvement to 4
by retaining the energy in the removed modes,
including DC. Verify the explicit affine full-cube
control on all three-bit linear maps and offsets.
Test selecting just one binary character after the
translation on a nonconstant four-wise query. Check
the two-bit field at zero for positive exponents
divisible by the multiplicative order.

## Grouping the unknown coefficients

Put \(q=2^{21},\ r=k/2,\ N=q^r\) for \(k=4,6\).
The field modulus is \(X^{21}+X^2+1\).
Use \(z(v)=(v,v^3)\) or \((v,v^3,v^5)\) and
\[
 L(u,v,w)=a_1u+a_2u^2+a_4u^4+a_3v+a_5w
\]
independently in each output word. Omit the last
coordinate and the terms of index above three for
\(k=4\). Truncate the last word. Take a uniform
ambient word \(A\) and an independent uniform
\(r\)-tuple \(\tau\). The actual intercept
\(A+L\tau\) is uniform independently of the map.
Set \(F(z)=f(A+Lz)\). The count on a fixed address
set \(S_0\) of size \(n\) is
\[
 C(\tau)=\sum_{\omega}\widehat F(\omega)W_\omega
             (-1)^{\omega\cdot\tau},\qquad
 W_\omega=\sum_{v\in S_0}(-1)^{\omega\cdot z(v)} .
\]
Each nonzero increment has uniform output by a nonzero
field coefficient, so the chance that \(L\) has a kernel
is at most \((N-1)2^{-83388608}\). The formula also
holds on that event, with repeated entries. Allow
selection from all local coefficients after \(A,L\)
are fixed and before \(\tau\). These coefficients
are exact sums over the entire image with multiplicity.

The [polar bound](quadratic_line_walsh.md) gives
\(|W_\omega|\le U=2048,4096\) respectively for
nonlinear phases on the complete field. For prefixes
sum the smaller of the cube length and the same cap
on each dyadic piece. Also try the full field minus
the suffix. The smaller upper bounds at \(n=1951424\)
are 10,560 and 18,752. Linear phases including the
constant have \(\sum W_\omega^2=qn\) by orthogonality.

## Fourth moment under restriction

Write \(p=\mathbb E f,\ H=\min(64N,2^{67})\).
Project \(f\) onto the \(H\) largest ambient
coefficients including DC, obtaining \(h\). Put
\(g=f-h,\ \sigma=\|h\|_2^2/p\). The
[global bound](quadratic_line_walsh.md) gives
\(p\le\sigma\le\epsilon=.000056\).
For \(G(z)=g(A+Lz)\), consider
\[
 \mathbb E_{A,L}\sum_\omega\widehat G(\omega)^4
 =\mathbb E_{A,L,z,s,t}
   G(z)G(z+s)G(z+t)G(z+s+t).
\]
Absorb \(Lz\) into \(A\). Classify the ordered
increment pairs \((s,t)\).

* Independent coefficient vectors give independent
  uniform ambient increments, even after truncation.
  The product average is \(\sum\widehat g^4\le
  p^2\sigma/H\) since every retained tail coefficient
  has square at most \(p\sigma/H\).
* Exactly \(3(N-1)\) pairs have a zero increment or
  two equal nonzero increments. Their average is
  \(p^2(1-\sigma)^2\). Distinct nonzero proportional
  coefficient vectors require both first coordinates
  zero, since scaling \(u,u^2\) by the same nonzero
  scalar forces that scalar to equal one for \(u\ne0\).
  There are
  \((q^{r-1}-1)(q-2)\) such ordered pairs. Cauchy
  bounds their contribution per pair by the same
  amount, grouping the two edges in one nonzero
  direction. Each edge has independent endpoints.
* The zero pair has mean \(\mathbb E g^4\).
  Expand the fourth power using \(f^2=f\),
  \(\mathbb E fh=p\sigma\) and
  \(\|h\|_\infty\le\sqrt{Hp\sigma}\). This gives
  \[
   \mathbb E g^4\le p(1+2\sigma)
        +4p\sigma\sqrt{Hp\sigma}+Hp^2\sigma^2 .
  \]

Write \(B_0=[3(N-1)+(q^{r-1}-1)(q-2)]/N\),
\(a=1/(Np_{\min}),\ b=H/N,\ p_{\min}=1.10/2^{23}\).
In units of \(p^2/N\) the three bounds together give
\[
 \sigma/b+B_0(1-\sigma)^2+
 a+\sigma(2a+4\sqrt{b\epsilon a}+b\epsilon)<4 .
\]
The parentheses are below .004, \(B_0(2-\epsilon)-1/b>7\)
and \(B_0+a-6p_{\min}<4\) for both sizes. This is
the prime-researcher's refinement of the initial 4.08.

## Captured variance and error

Give the selector all linear phases including local DC,
plus up to \(m\) nonlinear modes per coset. Each
centered restricted coefficient has second moment
\(p(1-p)/N\) by independence at distinct inputs,
where for DC we subtract \(p\). Hence the linear
part contributes at most \(npq/N\). The same
argument for the centered heavy projection on all
modes gives at most \(np\sigma\) by
\(\sum W_\omega^2=Nn\). For any chosen \(m\)
nonlinear terms, Cauchy gives expected energy at
most \(U^2p\sqrt{4m/N}\) from the tail. Combining
the nonlinear parts by the triangle inequality in
mean square, the total captured variance about \(np\)
is at most
\[
 V\le np\left[\frac qN+
 \left(\sqrt\epsilon+
    \sqrt{\frac{U^2}n\sqrt{\frac{4m}N}}\right)^2\right].
\]
For relative mean-square count error at most
\(\delta^2\) in units of the count variance, one needs
\(V\ge(1-\delta^2)np(1-p)\) by orthogonality. For
relative RMS measured against the count mean, use
\(V\ge np(1-p)-\delta^2(np)^2\).

Take \(p_{\max}=1.300387/2^{23}\),
\(d=1/2-np_{\max}\), and \(y\) the
[order-\(k\) odd floor](quadratic_line_bch.md)
at \(p_{\min}\) less .0003306. Using the same
allowance across all four comparisons, nearest
rounding of the projected count needs \(V\ge yd^2\)
by Chebyshev. A Boolean estimator with that support
needs \(V\ge y(2d+y)\) by the count versus Boolean
Cauchy bound. Solving for \(m\) gives the following
strict lower bounds on the number of nonlinear modes.

| Order | Positions | Tag rank | Rounding needs more than | Boolean needs more than |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 1,951,424 | 42 | 184,637 | 49,539,533 |
| 4 | 2,097,152 | 42 | 87,108,772 | 34,644,733,306 |
| 6 | 1,951,424 | 63 | 38,997,979,797 | 10,467,293,455,643 |
| 6 | 2,097,152 | 63 | 11,439,881,960,081 | 4,552,401,494,180,448 |

These are necessary counts when exact local coefficients
are supplied free. A lower bound on their acquisition
cost needs an implementation model. A pass generating
one full raw index for each local entry costs at least
1,658.108 days or 3.4773 billion days at 320 GB/s.
Just one bit per entry costs 1.718 seconds or 41.70
days. The 22-bit field prefix instead has ranks 43
and 65. Selecting a different mask after inspecting
\(\tau\) falls outside the bound. In the miniature
four-wise example the answer has support 29 but a
single nonconstant character chosen at each translation
can match that particular answer.

## A smaller group and the price of obtaining it

For the degree-one draw \(z(v)=v\), all weights except
DC vanish on a full field. The local DC is the
mean of the unknown flags on that flat. The four
lengths \(q,q,q/2,q/2\) fit the 23-call caps, and
every bisection stays an affine flat. At 6,291,456
slots the earlier pair, four-wise and six-wise floors
are .50173137, .51826393 and .51850330 including
ordinary contamination. The [affine moments test](quadratic_line_affine_moments.md)
improves the first of these using the actual prime set's
additive structure. This reduces the question to one
local sum per flat. A direct table still acquires
every mark.

## Replay

Run [the program](quadratic_line_local_walsh.py) in
the [one-thread environment](quadratic_line_supply.md).
There were 4,096 full affine checks and 98,304
restricted spectra in 24 complete-law comparisons.
The independent increment substitution changed
four results. Over the eight-element field the two
orders had 42 and 378 exceptional proportional
pairs. The three-bit nonlinear phases can also
collapse to linear ones. In the 21-bit trials the
24 cubic phases had radical dimension one, and
the 24 quintic phases had 21 of dimension one
and three of dimension three.

The [field check](theta_check.py) verified all 13
moduli, including the new degrees 2, 3 and 21.
The zero-base check caught an order reduction issue
for a positive exponent divisible by the multiplicative
order. The shared [power routine](theta_decode.py)
now returns zero in this case. The M4 final run took
1.83 CPU seconds, 2.02 wall seconds and 85,229,568
bytes peak RSS. Earlier work used 1.61 CPU seconds
and the field trials .03 and .04 CPU seconds. No
target arrays, GPU, Colab or fresh predictive labels.
