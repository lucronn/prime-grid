# Summing all prefixes by a trace after the wheel section

## Protocol · 2026-12-18

Keep the [shared binary section](quadratic_line_radius_section.md),
the [complete radius](quadratic_line_radius.md) and its 32-bit twist.
Try to put all point cancellations into a single polynomial before
drawing a multiplier. Start with a 28-bit Hasse filter on the actual
section and one trace of an odd cycle. Test two ways to remove all
derivatives. Try 18 high intervals packed into one odd cycle, then
restrict the input to odd-square indices and take the square root
of the exponent. Preserve the full phase even at singular multipliers.
Test a fixed Mersenne cycle if individual root fields are too large.

* Require exact agreement at every nonempty batch for \(k=4,\dots,9\),
  \(L=1,7\), odd \(u\le11\) using the positive dyadic histogram and
  independent ideal counts. Compare the full Hasse filter to half
  precision and to omitting the multiplier in the phase. Check the
  common square input on a fixed odd period and a deliberately
  shortened one. Use actual finite-field roots for small periods
  dividing 4,095. Include a singular phase of order seven.
* For each miniature height and wheel also use \(n=2^r,\ 1\le r<k\)
  with all odd multipliers in the enlarged complete-radius intervals
  defined below. Build the packed polynomial once per interval.
  Check the raw records before their parity sum. Compare one interval
  with all eighteen and require a wrong word when merging. Verify the
  exact target margins and the necessity of the eighteenth interval
  for the unfiltered continuous-bin rule using small rational bounds.
* Try to group the primitive roots by the \(2^{32}\)-power map.
  Require a finite bound on the exceptional probability of a small
  extension at the target and count the active orbits in the fixed
  cycle. Charge all common inputs, discarded cells and the proof
  paths. One short CPU replay, no predictive data, GPU, cloud or
  target-sized powers.

## One trace on the shared input

Let \(F=\mathbb F_{2^{32}}\) with the [order-65,537
element](quadratic_line_radius_code.md) \(\alpha\). Put
\[
 C=2^{28},\quad X=2^{166096417},\quad A=X-1,\qquad
 H_0=\lfloor (X-2)/L^2\rfloor,\qquad M=X/(CL^2).
\]
Use the positive odd binary theta coefficients
\[
 b_j=[q^{A^2-XL^2j}]\Delta(q)^9,\qquad
 B(z)=\sum_{j=1}^{H_0} b_j z^j .
\]
This sums **all** low prefixes, including their cancellations, before
the multiplier is known. For \(m=u^2\), the requested word is
\[
 W(u)=\sum_{1\le t<2^{14},\ t\ {\rm odd}}\alpha^{t^2} b_{mt^2}.
\]
For any odd \(d\), write \(\mathcal T_d\) for the algebra trace from
\(F[z]/(z^d-1)\) to \(F\), allowing negative exponents since \(z\)
is a unit. Multiplication by \(z^j\) permutes the monomial basis.
Its trace is one for \(d\mid j\) and zero otherwise. Equivalently
sum the values at the \(d\) distinct roots of unity.

### The initial 28-bit filter

Let \(f(a)=\alpha^a\) for odd squares in \([0,C)\), zero otherwise.
For \(0\le l<C\), take
\[
 d_l=\bigoplus_{r\subseteq l} f(rm^{-1}\bmod C),
\]
where inclusion means containment of binary digit sets. Subset
summation is its own inverse in characteristic two. By Lucas,
\(\binom jl\bmod2\) selects \(l\subseteq(j\bmod C)\). Thus for
Hasse derivatives defined by \(B(z+w)=\sum_l B^{[l]}(z)w^l\),
\[
 W(u)=\mathcal T_m\left(\sum_{l<C}d_l z^l B^{[l]}(z)\right).
\]
Indeed on the multiples of \(m\) retained by the trace,
\(j/m\le H_0/m<C\). This makes the quotient test exact. A full
array of \(C\) 32-bit weights costs one GiB before the derivatives
are evaluated. The earlier [annulus jet](quadratic_line_gauss.md)
selected a winding on a different line. The [tag derivatives](quadratic_line_radius_code.md)
acted on the last theta after restricting the slopes. Here the
test acts on the original shared wheel section before choosing squares.

## Removing all derivatives

The [high-word bound](quadratic_line_radius_reciprocal.md) gives
\[
 M<m<M(1+139/C),\qquad
 138.87648354<C(m_{\max}/M-1)<138.87648356 .
\]
For \(j\equiv1\bmod8\), recover \(t=\lfloor\sqrt{j/M}\rfloor\).
Keep only positive odd \(t<2^{14}\) with
\(M\le j/t^2<M(1+139/C)\). For \(j=mt^2\) the intended \(t\)
is recovered because \(139t^2/C<2t+1\). Define
\[
 s(a)=\left\lfloor \frac{C(a-M)}{8M}\right\rfloor,\quad
 R(z)=\sum_{j\ {\rm kept}} b_j \alpha^{t^2}
                       z^{19j+s(j/t^2)} .
\]
All eighteen slots \(s=0,\ldots,17\) fit below the odd radix 19.
The exact answer is
\[
 \boxed{ W(u)=\mathcal T_{19m}\big(z^{-s(m)}R(z)\big) . }
\]
Divisibility first forces \(s(j/t^2)=s(m)\) and then \(m\mid j\).
The common slot gives
\[
 |j/m-t^2| < \frac{8Mt^2}{Cm}<8 .
\]
Both integers are one modulo eight. Hence \(j=mt^2\).
Conversely every desired index passes. This uses only rational
intervals, two low-word conditions and the trace. It never divides a
phase by \(u\), so it works also when \(65537\mid u\). It is equivalent
to selecting one of eighteen polynomials and using \(\mathcal T_m\).

**Why eighteen slots arise.** For unrestricted binary input,
seventeen contiguous bins spanning \([M,m_{\max}]\) cannot suffice
with this same test. Some interval has width exceeding
\(8.16 M/C\). The gap between consecutive squared multipliers,
including the gap from \(M\), is below \(2^{-100}M/C\) by the
radius bounds. Choose the first multiplier square \(m\) inside
that interval. At \(T=2^{14}-1\) the false index \(j=m(T^2+8)\)
gives
\[
 C(j/T^2-m)/M = 8Cm/(MT^2)<8.01 .
\]
It stays in the same interval, has the required residue and gives
the same recovered \(T\). It fits below \(H_0\) since
\((1+139/C)(T^2+8)<C-1\). Setting just that bit exposes the alias.
This necessity concerns the interval rule before actual theta
cancellation. The miniature replay below also tests real inputs.

### A smaller odd trace by changing the exponents

Alternatively, retain only \(j=v^2\) among the kept terms, with
\(v>0\), and put
\[
 P(z)=\sum_{v^2\ {\rm kept}} b_{v^2}\alpha^{t(v)^2}z^v,\qquad
 t(v)=\lfloor\sqrt{v^2/M}\rfloor .
\]
Then
\[
 \boxed{W(u)=\mathcal T_u(P(z)).}
\]
Indeed \(u^2\mid v^2\) is equivalent to \(u\mid v\), including
all repeated prime powers. For a retained multiple, \(v/u\) is odd,
positive and below \(2^{14}\). Its square times \(m\) yields the
precomputed slope. This contracts the trace dimension from \(19u^2\)
to \(u\). The square-index input can be generated directly by
enumerating \(v\), avoiding a square test on every \(j\).

## Can Frobenius make either trace affordable?

At a primitive \(u\)-th root the field degree over \(F\) is
\(d=\operatorname{ord}_u(2^{32})\). The primitive degrees for
\(u^2\) and \(19u^2\) are multiples of \(d\). For a uniform draw
of the actual \(I=82,292,722\) seed bits,
\[
                 \Pr(d\le 2^{256})<2^{-156024}.
\]
To see this, every prime of an exceptional \(u\) divides
\(\prod_{a=1}^{2^{261}}(2^a-1)\), since \(32d\le2^{261}\).
Its set \(S\) of prime divisors has fewer than \(2^{522}\) members
by the binary length. With \(s=521/522\), the sum of \(p^{-s}\)
over \(S\) is at most \(\int_1^{2^{522}}x^{-s}dx=522\), bounding
by the first integers starting at two. All these primes are odd,
so \(p^{-s}<1/2\). Hence
\[
 \log\prod_{p\in S}(1-p^{-s})^{-1}<1044<1600\log2 .
\]
Since \(u<2^E,\ E=82,292,746\), weighting each supported integer
by \((2^E/u)^s\) bounds the probability by
\(2^{E-I+1600-E/522}\), with exponent below \(-156024.93\).
Even all 1,024 draws cost only ten further bits in a union bound.
Thus an explicit dense element of even one primitive field would
usually require more than \(2^{258}\) bytes. This prices a root
implementation. Traces can also be taken without adjoining roots.

### Trading field size for the number of evaluations

Use the fixed period \(D=2^e-1,\ e=82,292,768\), and put
\[
 P_0(z)=\sum_{\substack{v>0\ {\rm odd}\\v^2\le H_0}}
            b_{v^2} z^{(v-1)/2},\quad
 K_u(z)=\sum_{t=1,3,\ldots,16383}
                       \alpha^{t^2} z^{(ut-1)/2}.
\]
Then \(W(u)=\mathcal T_D(P_0(z)K_u(z^{-1}))\).
The 755,450-bit wheel gives \(H_0<2^{164585519}\), so both
degrees are below \(2^{82292759}<D\), excluding cyclic aliases.
This puts all the roots in \(\mathbb F_{2^e}\), just 10,286,596
bytes per dense element. Each orbit over the decoder field has
at most \(e/32=2,571,649\) elements. A nonzero \(P_0\) and the
nonzero mask \(K_u\) together can remove fewer than
\(2^{82292760}\) roots by their degrees. Thus over \(2^{e-1}\)
roots have nonzero product, in more than \(2^{82292745}\)
orbits. A nonzero answer requires \(P_0\ne0\). This counts live
products before summation. Traces on individual orbits can still
vanish.

## Reproduction and cost

Run [the replay](quadratic_line_radius_jet.py) in the
[single-thread environment](quadratic_line_supply.md). At miniature
height use \(2^a>H_0/m\) minimal for the initial jet. For the
interval comparison enlarge the original draw to every odd \(u\)
with \(M<u^2<M(1+139/C)\) and \((2n-1)^2u^2\le H_0\), where
\(C=4n^2\). This retains every intended slope. In these wider
miniature ranges the last inequality guarantees that the floor
recovers the slope, since \(t^2(u^2/M-1)<2t+1\) holds first at
the largest slope and therefore at every smaller one.

The M4 replay used .84 CPU seconds, 1.02 wall seconds and
88,195,072 bytes peak RSS. From 1,397,760 lift cells it retained
713,127 shared positions and 815 odd square inputs, 153 of them
nonzero. Every word matched the independent ideal counts on 1,528
labels in 65 batches, including 40 nonzero words. Of the 899,702 jet
cells, using only the first half per batch changed 37 words.
Omitting the factor \(m\) in the low residue changed 33. A fixed
cycle of length seven changed 40. Literal root sums on 32 binary
channels checked 55 periods \(u\) and 24 periods \(u^2\). A toy
phase of order seven became constant on \(v^2\) when \(7\mid u\),
giving four wrong answers in ten. The packed construction built
177,118 records on 20 intervals, ten with multiple draws. All 87
batches and 236 labels agreed. Merging every bin changed six words
and omitting the shift \(s(m)\) changed sixteen.

The complete common histogram in this implementation starts with
\(2X\) lift cells. Explicitly scanning \(B\) costs at least
\(2^{164585517}\) bits. Even constructing just the packed records
for \(t=1\) visits over \(2^{164585465}\) indices one modulo eight
in \([M,M(1+139/C))\). The direct square method visits over
\(2^{82292757}\) odd \(v\) before restricting to the intervals.
Restricting even to exact draw locations gives \(2^{I+13}\)
distinct coefficient inputs by the [disjointness proof](quadratic_line_radius_section.md).
At one streamed bit apiece and 320 decimal GB/s, this last pass
alone exceeds \(2^{82292668}\) years. A fixed-cycle sweep at one
bit per live orbit exceeds \(2^{82292678}\) years. These charges
grant all large integer arithmetic, unused coefficients, working
storage and field operations for free.

No predictive labels or training were used. The [conditional
floor](quadratic_line_radius.md) of .50539735 still needs affordable
acquisition and the unverified mean prime count. Setup, selection
and recovery must fit 17,950–20,120 seconds per batch after the
reserved time, slot charge, rigorous test and independent replay.
The projected direct price remains 455,418–683,154 T4-years.
The next test would need an implicit trace of the square-index
series for one known \(u\), with the cost of obtaining its inputs
included. Neither literal root summation nor the common input
scan supplies that step.
