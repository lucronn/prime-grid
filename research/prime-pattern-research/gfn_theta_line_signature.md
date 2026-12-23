# Reducing the common wheel by checking square classes

## Protocol before checking · December 21, 2026

The [unique short lift](gfn_theta_line_lift.md) uses over
24 million common odd bits. Test replacing them by the
prime powers through \(K=16259998\) at odd primes from
5 to 4096, with one *extra* copy of each prime through
401. The crucial implication is that two different short
solutions force \(-uv\) to be a square over the integers.
After dividing the differences u and v by their gcd, each
magnitude is \(3^a r\) with r equal to one or a single
prime above 4096. Normalize r modulo eight by multiplying
by one of \(1,3,-1,-3\). Predict all these normalized
values have distinct quadratic character vectors modulo
primes from 5 through 311. Reject on any collision, keep
the actual shortest working prefix and its preceding
failure. Include a smaller projection with only a zero
test against the all-square vector. This weaker check
should suffice for the central locator since the first
digit is at most \(\sqrt K\). Check full vectors with a
separate implementation eliminating the two twists by
odd-prime pivots, which may require more characters.

Check the new size directly by putting the upper wheel
primes above \(2^{25}\) into J and the lower ones in T.
Use binary shifts of 117 million in each. Compare to the
original 85 million, including random starts, the direct
quotas, charging scalar triples, and the case of cheap
triples. Require the same panel and modeled net floor.
Do not infer any physical timing from an operation bound.

A second check uses the fixed part of T on the final
product, permitting a bilinear constraint. Predict that
for two actual pairs even on *different* starts,
\(u=x'-x,\ v=y'-y\) have equal truncated valuations
at every prime of the fixed part of T. Test whether this
guarantees uniqueness across both branches when the
unbalanced digit is below \(2^{25}\). Retain all lower
residues that cannot be resolved by this argument.
Compare to signed character separation in the linear
locator. Use one low-priority M4 thread, target under
two CPU seconds for the parent checks. No GPU, cloud,
target labels or training.

### Width challenge before the first run

Extend just the comparison to one through \(2^{26}\).
If it passes, use primes through 8192 instead of 4096
in the common wheel, with exponents through \(2^{26}\).
Try reducing J by a factor of two and keeping \(H\)
in its original interval. This gives \(T<4J\), central
digits satisfying \(xy<4K\), and \(x\le8192\).
Test both the original and the halved scale, including
digit counts on small boards with T larger than J.

## From two digits to twenty characters

For the original square use \(U=16259998,\ L=4096\).
For the wider rectangle use \(U=2^{26},\ L=8192\).
Require \(|v|\le U\) and in the rectangle \(|u|\le L\).
Let the odd part of C include \(p^{\lfloor\log_p U\rfloor}\)
for each prime \(5\le p\le L\), with one extra copy of
each test prime. Keep the [binary size condition](gfn_theta_line_lift_audit.md#short-digits-are-unique)
with U in place of K. For two distinct solutions let
\(u,v\) be the changes in x and y. The original linear
relation gives \(g=(u,C)=(v,C)>0\) with nonzero u,v.
Writing \(u'=u/g,\ v'=v/g\), the equation together
with \(AB=1\bmod C\) gives
\[
                 -u'v'=(v'A)^2\bmod C/g .
\]
The modulus retains eight and every test prime. Both
magnitudes now have the form \(3^a r\) with r either
one or a prime above L since \((L+1)^2>U\). In the
rectangle the first r is always one.

For odd r choose \(\epsilon(r)\) from \(1,3,-3,-1\)
so \(\epsilon(r)r=1\bmod8\). These four twists have
distinct residues and each is its own inverse there.
Consequently the sign and power of three multiplying
the residual product rs in \(-u'v'\) have the same
square class as \(\epsilon(r)\epsilon(s)\), by the
congruence at eight. The character words
\[
                 \left(\frac{\epsilon(r)r}{p}\right)_{p}
       \quad\text{and}\quad
                 \left(\frac{\epsilon(s)s}{p}\right)_{p}
\]
must coincide. When the tested words distinguish the
allowed residuals, \(r=s\), the signs are opposite,
and the remaining exponent of three is even. Thus
\(-uv\) is an ordinary square, including when r and s
are the same prime. The [last step using the product
precision](gfn_theta_line_lift.md#the-short-and-the-unbalanced-branches)
proves uniqueness on the whole tested box.

The [primary enumeration](gfn_theta_line_signature.cpp)
normalized by eight and sorted all 62-bit words for
the square. For the extra rectangle it stopped at the
first negative character. The [independent checker](gfn_theta_line_signature_audit.md#exhaustive-results)
used two odd-prime pivots and a separate segmented
enumeration for the rectangular checks. Both agree.

| Constraint | Entries | Last collision or residual | First sufficient prime |
| --- | ---: | ---: | ---: |
| Full square, twists removed by odd pivots | 1,046,197 | 2,066,081 and 3,264,433 | 181 |
| Full square, normalized modulo eight | 1,046,197 | 9,873,817 and 10,182,023 | 173 |
| Compare to one through K | 1,046,196 | 8,687,197 | 67 |
| Compare to one through \(2^{26}\) | 3,956,781 | 54,291,163 | 79 |

In the last row \(3\cdot54291163\) is a square at
all 19 primes from five through 73 and a nonsquare
at 79. Thus the first 20 suffice, with the preceding
19 insufficient for this implication. These tests
certify the fixed wheel once. There is no charge for
running 20 tests at each target residue. The aliases
are collisions of the character condition alone.

## A shorter common table

Use the rectangle with the 20 test primes, \(t=117000000\)
and \(C=2^t\) times the specified odd part. For
\(h=166096404\) or \(166096403\) use
\[
 J_0=C\prod_{2^{25}<p\le2^{26}}p,\qquad
 T_0=C\prod_{8192<p\le2^{25}}p .
\]
Pad J by the [same smooth construction](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
to between \(2^h(1+2^{-26})\) and that value times
\(1+2^{-30}\), and set \(T=T_0w,\ H=JT\) with H in the
unchanged interval and residue class. C has fewer
than \(1026\cdot26+20\cdot7=26816\) odd bits by the
prime count through 8192. The previous product bounds
give \(\log_2 J_0<165611610\), \(\log_2 T_0<165429735\).
They leave over \(2^{666638}\) starts for the first h
and over \(2^{666639}\) for the second. The lower
binary exponent in the uniqueness check is 233,999,972,
and the upper size is below \(2^{166096460}\).

Write \(b=2^{332192808-2h}\), either one or four.
Then \(T<bJ\). On the central branch
\[
              1\le x\le y,\qquad xy<bk\le4K<2^{26}.
\]
Thus \(x\le8192,\ y\le2^{26}\). One short solution
still suffices, using the same floor sums with the
new upper bounds. The smaller h **halves the group
width** of the first lift to within the padding errors.
It is about 8,064.74 times narrower than the initial
direct smaller-divisor interval. Even this width
exceeds \(2^{166096403}\), before eliminating nonunits.
For example, primes between \(2^{166096402}\) and
\(2^{166096403}\) are all units at J.

For \(d\ge bJK/2^{26}\) the unbalanced partner is
also below \(J2^{26}\), since \(1+Hk<J^2bK\) for
the physical bounds. Only one short pair total can
then contribute, even allowing all starts at once.
The thresholds as fractions of J are .242293 and
.969172 rounded up. Groups below them still require
separate treatment of the long partner. A different
constraint holds on every actual pair across starts.
Subtract the exact products to obtain
\[
               uB+v(A+Ju)=0\bmod T_0.
\]
Both multipliers of the differences are units there.
Hence \((u,T_0)=(v,T_0)\). The fixed part of T includes
all prime powers through \(2^{25}\) except those at
three, because powers above the first only occur at
primes below 8192. This gives the square implication
also for two actual digit pairs with differences up
to \(2^{25}\), using the congruence at eight.
For the binary size step both pairs must have bounded
digits. The linear character check already handles
the larger rectangle, including tentative pairs.

## Price, controls and scope

Use the [same 26-bit law and 25-reply rule](gfn_theta_line_lift.md#supply-and-calibrated-comparison)
on 5,420,000 slots. Its .504189345533 / .500894710352
floors still require the same assumed prime rates,
fresh-column dependence and concentration bounds.
Changing the size of w has no validated benefit to
these assumptions. Fixed support, exclusion of all
primes through the wheel, disjoint candidate supply
and exact unitary labels hold by construction.
All sampling, construction, retries, checkpoints and
handoff remain in the 75-day scenario allowance, with
any overrun charged to the reader.

At the twice-unit generic tariff with a 234,000,000-bit
shift, one binary proof has a 430,385,670-operation
ceiling and costs 5,758,493.469 modeled seconds.
After the proof and separate replay, extra setup S,
fixed cost Q and marginal price V must satisfy
\[
                 S+25Q+5419999V\le13560613.062 .
\]
This allows 2.501959 seconds per purely marginal visit.
A full 5,054,419 / 5,105,474 direct quota plus one
replay gives 922,308.764 / 931,625.058 modeled T4-years.
The conservative operation ceiling falls 22.086018%
or 1.283467× against the earlier 112-million-bit shift
when scalar triples are fully charged. With free triples
there is no reduction in the shared square ceiling.
No generic arithmetic timings or measured saving.
This family is still far slower under direct testing
than the [matched GFN campaign](gfn_wave_quantile.md).

The [scaled controls](gfn_theta_line_signature.py) used
\(C=5\cdot2^{15}\) and \(J/C=2,5,7\) with respectively
one, two and three starts. Here x is at most three and
the second bound at most 11. The only residual primes
7 and 11 give \(-7,33\), both nonsquares at five.
The sharper bound on the cross terms uses
\(J(3(U+1)+4U)+2U<2^{27}\) since \(\nu_2(u)\le1\).
Direct trial division found 43 proper pairs, 39 coprime
and one central. Among 4,749 checked groups including
all actual pairs, there were ten short hits. The
across-start recovery matched exactly. One small
residue contributed more than once below the
[common product threshold](gfn_theta_line_shared.md).
These scaled checks use disjoint wk but relaxed start
intervals. No learning, physical labels, GPU or cloud.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/clang++ -std=c++20 -O2 gfn_theta_line_signature.cpp -o /tmp/prime-line-signature-22122421
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime-line-signature-22122421
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_signature.py
~~~

Single-thread M4 build .38 CPU / .48 elapsed seconds,
peak 118,882,304 bytes. The enumeration used .61 CPU /
.62 elapsed, peak 22,528,000 bytes. Scaled controls
used .30 CPU / .34 elapsed, peak 25,411,584 bytes.
Independent builds and checks used .91 CPU / .94 elapsed.
Next check the cost of precomputing the unbalanced
branch over the whole start interval.
