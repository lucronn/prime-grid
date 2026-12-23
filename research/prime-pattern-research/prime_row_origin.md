# Starting below the first stride

## Protocol · 2026-12-19

Test removing the entire lower spill interval from
the [guarded progression](prime_row_guard.md). Increase
the physical height by 32 bits, choose a short random
anchor below one stride and spend the entire extra wheel
on the upper boundary. Keep the [nine-byte response](prime_moment_row.md)
and require exact coefficient equality on every accepted
draw. Count strips, prime supply, guard failures, proof
cost, arithmetic and dependencies for every input.
A covered annulus is useful only with an affordable way
to read the product.

Put \(H=332192840,\ k=H/2,\ X=2^H\). Use 1,980,000
distinct inert primes in \((2^{25},2^{27})\), the wheel
through \(2^{20}\), and \(l=9500000\) consecutive
positions. Set \(K=2^{k+400},\ J=K/2^{32}\). Use a
uniform integer slope over \(J\) values starting at
\(\lfloor255X/(256lm)\rfloor\) with fixed negative
CRT correction, and \(A_0\) just above \(X/2^{27}\).
Condition on all assigned multiples having valuation
one, with at most 64 independent draws. Use the
three-prime minorant and inclusion and exclusion
through five and four terms in the two counts.
Compare the original signed proof charges at the
longest possible bit length. Require a conditional
floor above .50 and a separately priced reader before
giving wall-clock credit.

For small tests use the two-guard example at
\(A_0=3367,\ m=4488,\ s_0=1464,\ l=8\) on the
first eight anchors and four slope increments. Test
the adverse lower spill at \(a=3,\Delta=0\).
For a one-sided test use a step divisible by 24,
\(l=8,16,80\), and the two guard primes 83 and
89. Prescribe \(A\equiv g,\ s\equiv-1\bmod p_g\),
\(A=7\bmod24\), for \(g=l,l+1\). Check zero and
nonzero guard valuations, the single gcd check,
the full binary polynomial and a direct norm oracle.
Require failures when guard valuations or the tag
normalization are dropped. For the product, reduce
the polynomial of actual windings only at the read
residue. Check clipping at the actual lower and upper
bounds using integer arithmetic. No physical search.

## A five-product construction

Write \(h=1980000,\ l=9500000,\ W_0=\prod_{3\le p\le2^{20}}p\)
over primes. For \(l\le g<l+h\) assign in increasing
order the first \(h\) primes \(p_g=2\bmod3\) above
\(2^{25}\). The [explicit progression estimate](prime_cache_span.md)
under Dirichlet GRH gives more than 2,651,136 choices
below \(2^{27}\). This uses the integral lower bound
\((2^{27}-2^{25})/(54\log2)\) less the two errors
\(.11\sqrt y\log y\). Let \(P=\prod p_g,\ W=W_0P\),
\(w=\operatorname{bits}(W),\ \ell\) the least odd
integer at least \(w+457\), \(d=k-\ell,\ D=2^d,\ m=2DW\).
Then \(w\le54970927,\ \ell\le54971385,\ d\ge111125035\)
and \(2^{k-458}<m<2^{k-456}\).

Let \(0<c_0<2W\) be odd with \(Dc_0-1\) one at
the old odd wheel primes except two at five, and
\(g\bmod p_g\) at the new primes. Let \(0<t<m\)
be zero modulo \(2DW_0\) and one modulo \(P\).
Choose
\[
 \begin{aligned}
 A_0&=m\lceil X/(2^{27}m)\rceil+Dc_0-1,\\
 A&=A_0+ma,\quad 0\le a<K,\\
 s&=m\Delta-t,\quad L\le\Delta<L+J,\qquad
 L=\lfloor255X/(256lm)\rfloor .
 \end{aligned}
\]
The independent draws are uniform. Here
\(mK/X<2^{-56},\ mJ/X<2^{-88}\), so
\[
 X/2^{27}<A<X/2^{26}<X/2^{24}<s,\qquad
 b=A+(l-1)s<511X/512 .
\]
The last estimate uses \(ls<255X/256+lmJ\).
Even the smallest label exceeds \(2^{332192813}\),
which exceeds \(10^{100000000}\). All labels clear
the digit requirement. Their bit lengths can vary
by up to 27 bits. They are distinct, seven modulo
24, two modulo five, and are units at every prime
of \(m\) since \(0<g-i<2^{25}<p_g\) for \(0\le i<l\).

At guard \(g\) the label \(N_g=A+gs\) is zero
modulo \(p_g\). Accept the draw only when none are
zero modulo \(p_g^2\). Use the [single gcd test](prime_row_guard_price.md)
with \(G\equiv g\bmod p_g^2\) and \(Z=(A+Gs)\bmod P^2\),
requiring \(\gcd(Z/P,P)=1\). Overshooting \(X\)
at a guard causes no issue. Every such label has
no representation by \(4x^2+3y^2\), since \(p_g\)
would have to divide both coordinates. This argument
applies even to a fragment of the diagonal.

Partition \(0\le u<b\) into intervals \([c,e)\)
of width at most \((h+1)s\). At every interval take
positive odd coordinates satisfying
\[
           c\le4x^2<e,\qquad 0<3y^2\le b-c .
\]
Any matching sum congruent to \(A\bmod s\) equals
\(A+is\) with \(i\ge0\) by positivity and \(A<s\).
It is less than \(b+(h+1)s\), so \(i\le l+h-1\).
The guards remove all indices at least \(l\), and
every true interior pair occurs exactly once.
Since \(b/s=l-1+A/s\), the number of strips is
exactly five at the maximum width. This is the
reason to move the entire population up by 32 bits
and reduce the relative height of the anchor.

Use exponents \((4x^2-4)/8,(3y^2-3)/8\) and the
public binary product modulus \(g_*(z^{s/8})\) where
\(g_*\) is the [degree-72 polynomial](prime_moment_row.md).
XOR the five products at the one residue \((A-7)/8\)
modulo \(s/8\), reading all 72 turns. The result is
exactly \(\sum_{i<l} f(N_i)T^i\bmod g_*(T)\).
No initial turn correction occurs. The same calculation
works with the smaller period \(s/96\), keeping only
\(3\nmid x,\ y=\pm3\bmod16\) and using
\((4x^2-4)/96,(3y^2-27)/96,(A-31)/96\).
Indeed \(A=31\bmod96\), and every actual pair has
\(4x^2=4,\ 3y^2=27\bmod96\). These restrictions
are necessary for all targets.

## Probability with guard rejection

Let \(\sigma=h/2^{25},\ \eta=\prod_g(1-1/p_g)\)
and \(E\) mean guard acceptance. At fixed slope one
residue of \(a\bmod p_g\) fails each test. By CRT
the fraction over a complete period is \(\eta\).
Thus \(|\Pr(E\mid\Delta)-\eta|\le P/K<2^{-300}\).
In particular \(\Pr(E)\ge a_*:=1-\sigma-2^{-300}>
.9409914\). Redraw both variables up to 64 times.
The exhaustion risk is below \(2^{-240}\).

The [conditional pair proof](prime_row_guard.md)
applies on the enlarged range with minor changes.
Put \(\rho=m/(\varphi(m)\log X)\). For each fixed
slope, a subset of failed guards with product \(V\)
forces one anchor class modulo \(V\). The prime
count has step \(mV\) and totient \(V\varphi(m)\).
Use the same physical endpoints in each logarithmic
integral. Inclusion and exclusion through five
failures gives an unconditioned lower main factor
\(\eta-\sigma^6/720\). For \(i<j\) at fixed
\(x=a+i\Delta\) with first label prime, failures
force one slope residue modulo \(V\) since \(g-i\)
is a unit. The second label runs through a reduced
class modulo \(m(j-i)V\), and the gap adds a local
factor at most \(1+2^{-20}\). Use four failures for
the upper main factor \(\eta+\sigma^5/120\).
Sum the admissible interval lengths over first-prime
hits by returning to fixed slopes. There are fewer
than \(2K\) possible \(x\) since \(lJ<K\).
The integral density upper is \(H/(H-27)\) times
the lower, for both positions.

The [GRH endpoint error](quadratic_line_radius_strip_grh.md)
is below \(2^{29}\sqrt X\) for these moduli and
endpoints. Summing the errors before conditioning
costs less than \(2^{-260}\) and \(2^{-250}\)
respectively since
\((h+1)^5 2^{29-400}<2^{-260}\) and
\(2(h+1)^4 2^{29-368}<2^{-250}\).
The first-prime count in the pair main term has
its own error at most \(2^{29-400}\).
Thus the conditional rates are at least \(c_1\rho\)
and at most \(c_2\rho^2\) for singles and pairs, where
\[
 \begin{aligned}
 c_1&=1-\sigma^6/(720a_*)-2^{-180},\\
 c_2&=(H/(H-27))^2(1+2^{-20})
               (1+\sigma^5/(120a_*))+2^{-180}.
 \end{aligned}
\]
The same single bound holds at every fixed slope.
Each slot has more than \(2^{k+374}\) distinct
accepted prime anchors at each slope, before and
after the negligible proof-distance loss.

Write \(\mu=l\rho\). The old wheel bounds adjusted
to the new height, and \(1\le1/\eta\le1/a_*\),
give \(1.01875407<\mu<1.08263909\). The
[ordinary cofactor estimate](prime_cube_wheel.md)
uses \(H-283\) in the lower logarithm for cofactors
through \(2^{128}\), and \(\sqrt X/K=2^{-400}\)
for larger cofactor rounding. Every square cofactor
is coprime to the whole wheel. Conditioning by
\(a_*\) gives an extra-mark charge below .000001098.
For \(Z\) genuine primes retain \(Z(4-Z)/4\), a
minorant for \(1\le Z\le3\). The conditional floor
after charges exceeds
\[
 \min_{\mu}\{(3c_1\mu-c_2\mu^2)/4\}
       -.000001098-.002002-2^{-60}>.50259719 .
\]
The minimum uses the two endpoints of the interval.
An independent prime-researcher audit using looser
bounds obtained .50219. Both assume Dirichlet GRH,
zero prior exclusions and correct affordable reads.
There is no independent-prime assumption here.

## Proof, costs and controls

At fixed slope \((N_i+1)/D\) is uniform on odd
residues modulo \(D\) before guard rejection. Use
the [distance threshold](prime_cube_certificate.md)
\(2^{H-2d}\), valid up to \(511X/512\) since
\(D>512\). Its union loss is below
\(l\,2^{H-3d+1}/a_*<2^{-1182239}\).
With the sampler cap it fits the \(2^{-60}\)
allowance. At the actual selected label require the
threshold and the deterministic [trace-three
proof and separate signed replay](prime_cube_compact.md).
The maximum counts per path are 553,260,641 squares
and 774,328,445 linear operations. Shorter labels start
at their actual leading bit.

At the projected .0066899224 T4 seconds per square
and zero to .001 per linear operation, use 75 reserve
days, 7,200 setup seconds and 12–60 seconds for the
two proof inputs. This leaves **16,097,541–17,646,246
seconds** for all remaining work. Each draw uses
41,524,201 bytes, with at most 2,657,548,864 bytes
across the 64 attempts, which can reuse storage.
The CRT representative \(G\) takes at most 13,365,000
packed bytes. Charge prime generation, all tree products
and CRT, random generation, division, gcds, guard retries,
strip evaluation, decoding, proof input overruns and
memory traffic to this allowance. At the high price
the maximum average is 3,219,508 seconds per strip
before other charges. One dense normalized product
alone would need \(72s/96>2^{332192815}\) bits. Even
the unfiltered first series over the five strips
has more than \(2^{k-4}\) terms. The time of an
implicit product remains unknown.

The [replay](prime_row_origin.py) used 32 two-sided
draws and 18 one-sided draws. All 26 and 16 accepted
draws respectively matched direct norms, across 421
strips including rejected draws. Four leaked points
changed four rejected two-sided words. Omitting turn
normalization changed 24 of the two-sided words.
The one-sided tests checked 516 single-prime classes.
All 624 one-sided and 256 two-sided labels had the
correct interior point sets even on rejected rows.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_row_origin.py
~~~
