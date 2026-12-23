# Direct center construction and the first three children

## Protocol · 2026-12-19

Replace the sufficient constraint \(3v^2<p\) in the
[unique correction](quadratic_line_radius_strip_odd_sieve.md)
by \(0<v<p/2\). Test whether this makes an ordinary CRT
representative short enough even at \(A=p^{10}(p+3v^2)\).
Require \(3X/4<A<X\), no surviving divisor through
\(2^{24}\), actual labels on the square step, and the
odd child at \(N=1\bmod27\). Verify the exact auxiliary
prime congruences and price the trial supply. Check whether
the source term itself can be used in the intended band.

* For every prime \(p=13\bmod24\) through 401 and every
  odd \(v<p\), count the pairs \(3w^2+p y^2=p+3v^2\).
  Test the new bound, seek failures beyond it, and test
  the scaled equation after a power of \(p\). Compare
  the first three child parities with a direct census
  on small centers beyond the old \(3v^2<p\) bound.
* For each prime \(11\le q\le251\) check all unit
  classes of \(p\) for the degree-ten center. Check
  the exceptional primes 5 and 7 separately. At 7
  impose exact valuation six and retain the root for the
  prescribed label. Test every residue digit at a
  nonlifting boundary and both signs. Count construction
  attempts and the possibility of a small-modulus
  auxiliary class. Test a whole period of the miniature
  surviving-parameter conditions.
* For the target exponents use integer and rational
  size bounds. Include the exact number of CRT bits
  before the optional lift, the price of finding the
  auxiliary prime and the term count still needing
  localization. Reject any extrapolation based solely
  on the toy prime frequencies. One low-priority thread
  and no target powers.

## The correction has a longer uniqueness range

In the pair equation
\[
                3w^2+p y^2=p+3v^2
\]
all variables are positive odd. We have \(w\le v\) and
\(w=\pm v\bmod p\). Thus \(v<p/2\) suffices to force
\(w=v,y=1\), even with \(3v^2\) much larger than \(p\).
The first [replay](quadratic_line_radius_strip_wide_center.py)
also found no failures for \(p/2<v<p\). Indeed by parity
\(w=\pm v\bmod 2p\), so the same result holds for
**every \(0<v<p\)**. This range is sharp for odd inputs.
At \(v=p+2\) the additional pair is \((p-2,5)\).
At \(v=p+4\), a unit at three for \(p=13\bmod24\),
the additional pair is \((p-4,7)\). In both cases the
two roots exhaust \(0<w\le v\) for \(p\ge13\).

This removes the square-root constraint in the
[short representative problem](quadratic_line_radius_strip_short_center.md).
For example, with \(2^{43000000}<p<2^{43000001}\),
\(e=3\), every \(v\) satisfying
\(.51\sqrt X<p^e v<.54\sqrt X\) is below \(p/2\), and
the interval has length over \(2^{37096396}\).
A single CRT class modulo \(24P_{24}\) then has more
than \(2^{12418127}\) representatives. A prime-researcher
independently audited this extension. The following
construction uses a smaller auxiliary prime.

## Tenth power with the seven screen

Keep \(P_j=\prod_{5\le q\le2^j}q\) over primes and the
[original \(X,C,W\)](quadratic_line_radius_strip_square_budget.md).
Take
\[
 2^{28000000}<p<2^{28000001},\qquad
 p=1\bmod27P_{23},\quad p=5\bmod16,\qquad p\ {\rm prime}.
\]
In particular \(p=13\bmod24\). A sufficient interval is
\[
 .51\sqrt X<p^5v<.54\sqrt X,\qquad
 v=1\bmod8,\qquad 3\nmid v.
\]
The upper endpoint is below \(p/2\). With \(t=p^5v\),
\[
 A=p^{10}(p+3v^2)=p^{11}+3t^2,\qquad
 .7803X<A<(.8748+2^{-24192799})X.
\]
Here \(p^{11}<2^{-24192799}X\) by the bit bounds.
Also \(A=4\bmod9,\ A=8\bmod16\).

Write \(N=A-3u^2>0\) for odd positive parameters \(u\).
Impose the following by one CRT, with these choices of \(v\)
depending only on the auxiliary prime and optional known
representation data.

1. At 7 choose one of \(v=\pm3\bmod7\). Lift
   \(p+3v^2=0\bmod7^6\) using the unit derivative and
   choose any of the six nonlifting next digits. Remove
   \(7\mid u\). The surviving labels are prime to seven.
   The target \(C=2\bmod49\) is possible at \(u=\pm9\bmod49\).
2. At \(q\mid P_{23}\) other than seven choose \(v\ne0\bmod q\)
   with \(3+9v^2\) nonsquare. Because \(p=1\bmod q\), this
   forces \(3A\) nonsquare and \(3(A-C)\) a nonzero square.
3. At each \(2^{23}<q\le2^{24}\) use the
   [two-character local test](quadratic_line_radius_strip_short_center.md)
   with \(F=9v^2+3p,\ G=F-3C p^{-10}\) in \(\mathbb F_q\).
   Require \(F\) nonsquare and \(G\) a nonzero square.
   The same bound gives more than \(3q/16\) choices regardless
   of \(p\bmod q\). These too force the two indicated signs.
4. At three use any fixed unit class modulo nine, or a
   prescribed lift through \(3^{880000}\). With \(v=1\bmod8\)
   this determines the remaining CRT requirements.

Every \(q\ne7\) in the wheel now has no root for \(N=0\bmod q\)
and has two simple roots for \(N=C\bmod q\), lifting to
\(q^2\). All retained labels pass TF24. At three the unit
\((A-C)/3\) is one modulo three and has exactly two roots
at every power. Modulo eight the class is automatic.

For the smallest primes the eligible classes can be found
by direct search. At \(q>251\) sample a uniform residue
and test both characters by modular arithmetic. The success
probability exceeds \(3/16\) there, also for the simpler
test at \(q\le2^{23}\). The expected number of local trials
is below six per prime. At 512 trials per prime the chance
of any exhaustion is at most \(2^{21}(13/16)^{512}<2^{-130}\).
This includes no estimate of actual implementation speed.
One can reduce \(p\) by a product tree, apply CRT using a
tree of coprime products, then choose the first representative
in the interval by integer division. A direct bound per
tree with fast arithmetic is \(O(M(n)\log^2 n)\) bit
operations for total size \(n\) bits and multiplication
cost \(M(n)\), including modular inverses. One integer
square root of \(X\) to sufficient accuracy prices the
endpoints. The large three-adic lift, if used, is additional.

The length of the \(v\)-interval exceeds \(2^{26096394}\).
Even allowing the full optional lift, the combined modulus
is at most
\[
              8\cdot7^6\cdot3^{880000}P_{24}
                      < 2^{26073051}.
\]
Thus over \(2^{23342}\) distinct choices remain in each
constructed class. No global rejection sampling of \(v\)
is needed. Choosing \(v\bmod3^{880000}\) to place a
particular crossing uses more of this modulus than the
parity proof itself requires.

The auxiliary prime class is a convenient choice for pricing.
The local construction also works if only
\(p=1\bmod27\cdot5\cdot7,\ p=5\bmod16\) is required within
the same size range. At \(11\le q\le251\) use the explicit
residue check for every nonzero \(p\bmod q\). At larger
\(q\) apply the fourth-degree bound in step 3. The same
stronger density estimate for the auxiliary prime is used
only on the full \(P_{23}\) class.

## What the parity proves

The [twisted Hecke identity](quadratic_line_radius_strip_hecke_children.md)
at exact seven-valuation six, with \(e=5\), gives
\[
 \bigoplus_{\substack{u>0\text{ odd},\ (u,21p)=1\\
                       N=A-3u^2>0,\ N=1\bmod27}}
          f(N)=1 .
\]
The two other \(u\) sign classes modulo nine have parity
zero. The selected class is \(u=\pm p^5v\bmod9\), since
\(p^{11}=1\bmod27\). All target labels occur in this
child. As in the [original step census](quadratic_line_radius_strip_odd_sieve.md)
there are over \(2^{7086800}\) distinct actual labels
inside the band on this one curve. Here every solution
of \(N=C\bmod 8W^2\) automatically has \(3,7\nmid u\).
Before excluding \(p\mid u\), the other wheel classes
and smaller sizes also occur. Among all odd parameters
below \(\sqrt{X/12}\), restricting to \(u=\pm p^5v\bmod9\)
and \((u,7p)=1\) retains over \(2^{166096398}\) positions
by counting complete periods modulo \(126p\). They all
give \(N>X/2\). The complete odd answer is larger still.

Crucially, the square correction at \(u=p^5v\) has
\(N=p^{11}<X/2\). Let \(H\) be the largest allowed
parameter for \(N>X/2\). In the exact inclusion-exclusion
at \(p\), the upper sum cut at \(H\) and the lower sum
cut at \(\lfloor H/p\rfloor\) have **no** correction
between them. The known bit is from the full sums.
The [explicit crossing](quadratic_line_radius_strip_crossing.md)
suggests a different way to select a representation
inside the band. Its whole row still needs checking.

## Finite price

The modulus \(432P_{23}<2^{12349280}\) admits a prime
in the indicated interval under the
[explicit Dirichlet GRH bound](quadratic_line_radius_strip_grh.md).
Writing \(L=2^{28000000}\), endpoint errors relative to
\(L/(\varphi(432P_{23})\log(2L))\) are at most
\(4(432P_{23})\log^2(2L)/\sqrt L<2^{-1600000}\).
The odd class has inverse wheel density between
\(1.781\cdot23\log2(1-\epsilon)\) and
\(1.782\cdot23\log2(1+\epsilon)\) with
\(\epsilon=1/(2\log^2(2^{23}))\). Use the two log
endpoints and a \(2^{-120}\) relative allowance for
all count errors. The rational replay gives
**472,601–474,730 tests** for half odds at the auxiliary
prime alone under independent uniform draws, about
8.43 million digits per candidate.

The same streaming assumption of a complete dense Euler
test with one read and write per round at 320 GB/s now
costs at least 612.49 seconds for 27,999,900 rounds
at 27,999,900 bits. This alone exceeds **9.17 T4-years**
at half odds. It excludes auxiliary proof, representation
recovery, the CRT trees, any localization, retries, and
the final proof and independent replay. Supplying such
a prime by another method changes this charge. The
[earlier 90.23–101.97 day proof model](quadratic_line_radius_strip_square_budget.md)
requires the full narrow-step hypotheses. The new odd
bit gives no calibrated chance of finding an eligible prime.

## Checks

The [two replays](quadratic_line_radius_strip_wide_center.py)
agree on all 1,086 odd \(v<p\) across the tested primes,
including 501 below \(p/2\) outside the earlier range.
After the first run, add \(v=p+2,p+4\) to demonstrate
the obstruction. All 22 additional equations had two pairs.
All 60 scaled comparisons passed. The 17 direct child
comparisons covered 8,163 positions. In 14 the raw sums
changed the answer from the correction alone. The sixth
power gave the predicted single class even for the larger
offset. The 6,018 local classes included 91 singular
second polynomials. At seven, all 588 nonlifting choices,
4,802 parameters, 4,116 survivors and 196 target residues
matched. This tests valuation, scale and CRT arithmetic.
The full tenth power is handled by the operator identities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_wide_center.py
~~~

Two M4 runs used .26 and .12 CPU seconds, .37 and .14
wall seconds, peak 29,294,592 bytes RSS. No production
powers, model training, GPU or cloud work. A further
test must retain the odd child after the size cut or
extract a useful row from a projected representation.

## How far can a single image be lifted?

The [crossing lift](quadratic_line_radius_strip_crossing_lift.md)
works for each \(e\) with \(p^{11},p^5v\) replaced by
\(p^{2e+1},p^ev\). Require the same congruences on
\(p,v\), including the seventh-prime screen. For
\(2^b<p<2^{b+1}\) take \(b=\lceil166096407/(e+1)\rceil\).
This ensures \(v<p/2\) for the entire interval
\(.51\sqrt X<p^ev<.54\sqrt X\). Its length exceeds
\(2^h\) with \(h=166096405-e(b+1)-6\). Each interval
for \(p\) is still inside the positive GRH supply range
for modulus \(432P_{23}\), since \(b/2>12349280+1400000\).
Also \(p^{2e+1}/X<2^{-24000000}\), so the same
\((.585X,.657X)\) placement holds.

For a tighter period bound use the [prime first moments](cf_sieve.py).
Write \(j=\lceil\log_2 q\rceil\) and
\(d=\sum_{q\mid P_{24}}(1-q/2^j)\). The secant and tangent
bounds on \(\log_2(q/2^j)\) give
\[
 24135344<24678263-2d\le\log_2P_{24}
 \le24678263-d/\log2<24286631 .
\]
Allow 20 further bits for \(8\cdot7^6\) and reserve
\(2^{1024}\) distinct representatives in one CRT class.
The [rational check](quadratic_line_radius_strip_wide_center.py)
gives these simultaneous guarantees. Column \(s\) sets
the precision of the Hensel root and guarantees
\(N_*=1\bmod3^{s+1}\) for that particular representation.

| Center power \(2e\) | \(b\) | \(h\) | \(s\) |
| ---: | ---: | ---: | ---: |
| 2 | 83,048,204 | 83,048,194 | 37,073,759 |
| 4 | 55,365,469 | 55,365,459 | 19,607,897 |
| 6 | 41,524,102 | 41,524,090 | 10,874,966 |
| 8 | 33,219,282 | 33,219,267 | 5,635,206 |
| 10 | 27,682,735 | 27,682,719 | 2,142,033 |

For \(e\ge6\), even \(v<p\) and \(p^ev<\sqrt X\)
give \(v<X^{1/14}<P_{24}\). Thus a whole CRT period no
longer fits. The short-interval character estimate is an
alternative counting tool on a partially chosen wheel.

There is a further limitation independent of the wheel.
For every \(e\ge1\), the same two inequalities imply
\(v<X^{1/4}\). For one fixed \(p,e\) and signed primitive
\(x\), the full requirement \(N_*=1\bmod3^{69863443}\)
selects a **single** residue of \(v\bmod3^{69863442}\)
by the unit derivative. Since \(4\cdot69863442>209590328\),
that period exceeds \(X^{1/4}\). Consequently **at most
one** offset in the entire range can reach even the
minimal ternary proof condition for this signed image.
This counts possible outputs for a fixed auxiliary prime.
It gives no distributional assumption on the lifted root
as \(p\) varies, and does not restrict other representations.

The preliminary bound and final replay used .06 and .17
additional CPU seconds, .08 and .25 wall seconds and peak
30,883,840 bytes RSS. The larger exponent in the first
row requires a larger auxiliary prime. None of the rows
supplies the full proof criterion or a prime certificate.


