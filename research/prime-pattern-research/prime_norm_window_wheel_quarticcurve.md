# A terminal obstruction for the whole occupied curve

## Protocol · December 20, 2026

The [occupied-position proof](prime_norm_window_wheel_quarticoccupied.md)
generates many primitive terms with
\(x=1+vX^2/2-3W^4/8-U^2/2\) and
\(y=U(1-3W^2/4)+W^3\), where \(X=2^a\). Its
parameter interval stopped well short of the target.
First proposal was to exclude larger parameters by odd
prime residue tables. The prime-researcher agent found
a two-adic approach that could cover many choices of
\(W\) as well as **every** integer \(U\) without a table.

Require a proof that for \(a\ge540,\ |v|\le239,\ t=\pm1\),
the curve never gives \(x^2+y^2=N=X^4+tX^3+vX^2+1\)
whenever \(2^{d_0}\mid W\) with
\(d_0=\lceil(24a+184)/50\rceil\). Include \(W=0\),
negative \(W,U\), \(d=\nu_2(W)>a/2\), and the
simple root near \(U=-3W\). Check all divisions by
powers of two and the exact integer in the last
cancellation. Require explicit constants in the height
bound. A negative result for this curve may certify a
whole family of terms removable at once, even when
literal prefix construction has a prohibitive output.

* Independently expand the transformed polynomial over
  the rationals at a small fixed grid. Verify the
  valuation cases using aligned and deliberately
  misaligned \(U,W\). At synthetic heights around
  540 and 810, include the threshold, all six residue
  classes of \(a\), and the four possible negative
  exponents of \(X/2^{2d}\). Include maximal and
  minimal odd parts, multiple signs and multipliers.
  Force the leading congruence rather than relying on
  random inputs. Require exact residual divisibility,
  then failure at the next obstruction on candidates
  inside the claimed height. Check that near-solutions
  beyond the height can defeat that intermediate cut.
* Check the small and refined curves from the earlier
  study are covered at both physical endpoints and
  uniformly across the strip. Derive the number of
  possible \(W\)'s bypassed for every eligible exponent.
  Look for a counterexample to extending the claimed
  exclusion to unrestricted parameters, by tiny exhaustive
  controls only. Distinguish exhaustion of this family
  from a full primality decision.

One low-priority local CPU thread. No physical powers,
new sieve, GPU, cloud or target labels. Price any actual
calendar impact and keep failed approaches visible.

### Second test after the first congruence held

The agent found another consequence of the same integer
equation. For \(a\ge1000\) try lowering the threshold
to \(\lceil(18a+133)/38\rceil\). At smaller \(d\)
one more multiple of the large power of two could fit
the first bound. Eliminate its quotient by multiplying
by the small odd parameter and replacing its cube.
Test the second congruence on actual three-block lifts
at \(a=1000,\ldots,1011\), including the new threshold
and both sides of the small-ratio boundary. Require
the integer identity with its residual term, and the
new constants for all heights on the physical panel.

### Third test after reviewing the residual

The agent proposes \(\lceil(15a+118)/32\rceil\) for
\(a\ge1000\) by removing the part independent of \(B\)
from the product in (4). Independently check four-block
lifts on the new boundary at \(a=1000,\ldots,1011\),
around \(Q=2^{28}\) and at near-equal powers of two
in the last cancellation. Require the exact valuation
with both possible leading terms, explicit height bounds
and coverage of the earlier curve throughout the panel.

## All parameters in the stated family give zero terminal terms

Let \(X=2^a,\ N=X^4+tX^3+vX^2+1\),
\(t=\pm1,\ |v|\le239\). For an integer \(W\) consider
\[
 x=1+vX^2/2-3W^4/8-U^2/2,\qquad
 y=U(1-3W^2/4)+W^3 .
\]
There is **no rational \(U\)** with \(x^2+y^2=N\)
if \(W\) is divisible by \(2^{d_*}\), where any
of the following thresholds suffices.
\[
 d_*=\left\lceil\frac{24a+184}{50}\right\rceil
       \quad(a\ge540),\qquad
 d_*=\left\lceil\frac{18a+133}{38}\right\rceil
       \quad(a\ge1000),\qquad
 d_*=\left\lceil\frac{15a+118}{32}\right\rceil
       \quad(a\ge1000).
\]
This includes both choices of the
[occupied curve](prime_norm_window_wheel_quarticoccupied.md)
at every physical exponent. Even allowing the whole
unrestricted parameter on each curve contributes zero
at the requested index. For the physical \(v<0\) rows
one can already exclude every real \(U,W\), since
\(v\le-4\) gives \(x\le1-2X^2\).

Here is the prime-researcher agent's argument with the
successive bounds. Since \(W\) is even, four
times the norm difference is a monic polynomial in \(U\)
over the integers. Any rational root is integral.
For \(W=0\) the equation becomes
\((U^2-vX^2)^2=4X^3(X+t)\). Odd \(a\) fails by valuation.
Even \(a\) would require \(X-1\) or \(X+1\) square,
impossible for these heights. Otherwise a real solution
requires
\[
 U^2/2+3W^4/8\le1+119.5X^2+\sqrt N<121 X^2,
 \quad |U|<16X,\quad |W|<5\sqrt X .
\]

### Expand at the two roots of the lowest block

Write \(W=2^d B,\ B\) odd, \(r=(U-W)/2^d\),
\(\lambda=2^{a-2d}\), and
\[
 \mu=\min(0,4+3(a-2d)),\qquad p=2d+\mu,\qquad
 Q=\max(1,\lambda).
\]
Here \(p\) denotes a bit count. Set
\[
\begin{aligned}
 C&=2^{-\mu}(7B^6-8v\lambda^2 B^2-16t\lambda^3),\\
 D&=2^{-\mu}(6B^5-16v\lambda^2 B),\\
 E&=2^{-\mu}(15B^4-8v\lambda^2),\\
 F&=2^{-2\mu}((4v\lambda^2-3B^4)^2-64\lambda^4).
\end{aligned}
\]
These are integers and \(C\) is odd. For \(d\le a/2\)
this follows directly. Otherwise \(1\le2d-a\le4\)
by the real bound. At \(2d-a=1\) the leading odd term
of \(C\) is \(7B^6\). For the other three choices the
term \(-16t\lambda^3\) has uniquely lowest valuation
\(\mu\). The other denominators clear as displayed.

Dividing the norm difference by \(2^{4d-4}\) gives
the exact equation
\[
 4r^3(4B+r)+2^p(C+Dr+Er^2)+2^{2p-2}F=0. \tag{1}
\]
If \(r\ne0\) has valuation at most zero, the first
term has valuation \(2+4\nu_2(r)\), strictly less
than those of the other terms. For even \(r\) the last
two terms together have valuation exactly \(p\).
Thus \(r=0,-4B\) are impossible. Valuation one for
\(r\) would give six for the first term, too small.
Valuation two would force
\(\nu_2(U+3W)=d+p-8>a+5\), contradicting the real
bounds on this nonzero integer. The remaining case
requires \(4+3\nu_2(r)=p\).

Consequently \(H^3=2^{p-10}\) is an integer cube,
\(r=4Hh\) with \(h\) odd, and
\[
 |h|<136 Q\sqrt H .
\]
Indeed \(|U-W|<17X\) and
\(2^d=32 H^{3/2}2^{-\mu/2}\), with
\(\lambda 2^{-\mu/2}\le Q\). Substitution into (1)
and division by \(2^p\) gives
\[
 B h^3+C+H(h^4+4Dh)+16H^2 E h^2+256H^3 F=0 . \tag{2}
\]

### First contradiction

Set \(z=(B h^3+C)/H\), an integer by (2), odd by
dividing (2) by \(H\). With \(K=C-4BD\) we have
\[
 Bz-Kh=-H(hz+16B E h^2+256B H F).
\]
The parenthesis is odd. The left side therefore has
absolute value at least \(H\). Yet
\[
 |Bz-Kh|\le |B|^2|h|^3/H+|BC|/H+|Kh|
             <2^{28} Q^4\sqrt H . \tag{3}
\]
For the constants, \(|B|<5\sqrt\lambda\),
\(\lambda^3 2^{-\mu}\le Q^3\), so
\(|C|<2^{18}Q^3,\ |K|<2^{20}Q^3\).
Then \(25\cdot136^3+5\cdot2^{18}+136\cdot2^{20}<2^{28}\).
This excludes \(H\ge2^{56}Q^8\). When \(d\le a/2\)
the latter holds already at \(50d\ge24a+178\), slightly
stronger than the first protocol threshold. For \(d>a/2\)
it holds directly since \(\mu\ge-8\) and \(Q=1\).

### Another equation lowers the threshold

It remains to take \(d\le a/2,\ a\ge1000\) and
\(38d\ge18a+133\). Then \(Q=\lambda\),
\(H\ge2^{41}Q^6\) and \(H\ge2^{280}\).
By the first contradiction one only needs \(Q\ge2^{29}\).
Put \(T=(Bz-Kh)/H\), \(P=K+16B^2 E\).
The preceding identity gives
\[
 (B+Hh)T=-P h^2-256B^2 H F .
\]
Multiply by \(Bh\) and use \(Bh^3=Hz-C\). Hence
\[
 B^2 hT-PC=-H(Pz+B h^2T+256B^3Fh). \tag{4}
\]
Here \(P=223B^6-72v Q^2 B^2-16tQ^3\) and
\(|P|<2^{22}Q^3\). By (3) the left side is bounded
in absolute value by
\((25\cdot136\cdot2^{28}+2^{40})Q^6<2^{41}Q^6\).
It must be zero. But \(PC\) is coprime to \(B\), since
both \(P,C\) equal \(-16tQ^3\) modulo the odd \(B\).
Thus \(B=\pm1\). In that case
\[
 |PC|>225Q^6,\qquad |hT|<136\cdot2^{28}Q^5<225Q^6,
\]
using \(Q\ge2^{29}\) and \(|v|\le239\).
This contradicts the forced equality and finishes
the second exclusion.

### The residual has an exact low bit

Suppose instead that \(32d\ge15a+118,\ d\le a/2\)
and \(a\ge1000\). This gives \(H\ge2^{36}Q^5\)
and \(H\ge2^{280}\). The first contradiction applies
for \(Q<2^{28}\). For larger \(Q\), use (4) to write
\[
 M=(B^2hT-PC)/H=-(Pz+B h^2T+256B^3Fh).
\]
Modulo four, \(P\equiv C\equiv3\), \(Bh^3\equiv1\)
and \(z\equiv-1\) by (2). The expression for \(T\)
then gives \(T\equiv h\), so \(M\equiv2\bmod4\).
Expand \(PC=B^2R+256Q^6\) with
\[
 R=1561B^{10}-2288vQ^2B^6-3680tQ^3B^4
      +576v^2Q^4B^2+1280tvQ^5 .
\]
Consequently \(B^2(hT-R)=HM+256Q^6\). The two
orders on the right are distinct. The first is odd
because \(3\log_2 H=2d-10\), while the second is even.
Since \(B\) is odd, the largest power of two dividing
\(hT-R\) is exactly \(\min(2H,256Q^6)\ge2^{36}Q^5\).
In particular the difference cannot vanish. But the
real bounds on \(B,h\) and (3) give
\[
 |R|+|hT|<(24,613,538,945+136\cdot2^{28})Q^5
             <2^{36}Q^5 .
\]
This proves the third exclusion.

## Finite checks and practical scope

The [replay](prime_norm_window_wheel_quarticcurve.py)
matched the scaled norm expansion on 13,230 rational
tuples. Another 3,000 curves gave 24,000 exact valuation
checks, covering both thresholds of the root split and
all four negative exponents of \(\lambda\). Among
1,000 forced leading roots, 12 centered representatives
were within the height bound and failed the next
necessary condition. All 1,000 second lifts passed
that intermediate condition outside the height bound.
The stronger replay constructed 1,024 roots through
three blocks and checked the exact residual in (4).
The agent's independent calculation checked 270 residual
identities at six further heights. An independent
convexity and bisection check bracketed 15,264 real
branches on reduced versions of the two original
families and recovered 240 planted integral solutions
with changed right sides.

Newton lifting through four blocks checked 1,408 further
roots. The two possible low bits occurred 256 and 1,152
times respectively. The agent independently verified
1,008 four-block lifts in 0.32 CPU seconds, at the same
12 heights across all admissible divisibilities from the
new threshold to half-height.

The unrestricted small control gave five hits among
377,302 trials at \(4\le a\le8\). For example
\(a=5,v=4,t=-1,W=2,U=78\) works. These examples
disprove universal exclusion at all heights.
They do not settle the low-divisibility region at
production sizes.

For all 106,496 physical exponents the earlier constructions
have \(d\ge\lceil a/2\rceil-12\), exceeding all bounds.
At the first and last heights the final thresholds
are 38,928,849 and 38,978,768. Already the multiples in
\(0<W\le2^{\lfloor a/2\rfloor}\) give
\(2^{2595252}\) and \(2^{2598580}\) distinct parameters
respectively. The proof removes the whole family with
one inequality, including the exponentially many earlier
positions. The structure of the curve is essential.
A general representation of the endpoint need not
have this parametrization. The [joint box](prime_norm_window_wheel_quarticjointbox.md)
still visits all its low classes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcurve.py
~~~

Three parent runs cost 3.20 CPU and 3.60 wall seconds on
one M4 thread, peak 56,442,880 bytes. No new cloud or GPU work,
target verdict or measured end-to-end saving. Retain the
[paired projection](prime_norm_window_wheel_quarticturn.md)
of 269,031.04 years at .500091001. Next test whether the
two-block cancellation constrains an arbitrary endpoint
pair directly, using the actual two-adic order of its
even coordinate without assuming the curve equation.

