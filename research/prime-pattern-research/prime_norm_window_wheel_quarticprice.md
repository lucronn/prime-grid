# Actual quartic fields, screening and matched costs

## Protocol · December 20, 2026

Take the two [integer quartic widths](prime_norm_window_wheel_quarticrows.md)
that passed the first supply check. Keep exactly the
earlier \(t=\pm1\), signed odd \(v\) grid through 63,
exponent interval, bases, reducible exclusions and
congruence gate. For each allowed \(v\), exactly one
\(t\) is possible at each exponent. Use the 100- and
101-unit optimal integer rows. Price the same labels
on the original sign rows at 102 units when eligible.

1. Take the first two completely split fields per
   width and signed \(v\) among at most 256 certificates
   below \(2^{64}\), stepping down through
   \(p+1\) divisible by \(2^{33}\mathrm{oddpart}(n)\)
   for \(n=w2^{14}\). Bound each search by 6,000
   indices. Check distinct roots, exact norm-one
   order, twists at the first and last admitted
   exponents and interpolation before and after
   the output basis change. Include an explicit
   transformed small square with both signs and
   compare it to ordinary polynomial convolution.
   Check physical carry ranges, the signed division
   correction and endpoint equality. Retain missing
   fields as losses, including any affecting the
   matched control.
2. Rebuild all rows through 251 and TF14, TF17 by
   a separate periodic implementation. Check prior
   251 counts at ideal capacity. For the actual fields
   count eligible positions per 4,096-exponent bin
   by sign and multiplier with endpoint clipping.
   Verify flags independently by direct modular
   evaluation at an exponent sample including both
   ends and at least two new-band positives if needed.
   Keep both signs' power correction counts. Charge
   every raw slot and preprocessing pass.
3. Use independent \(17e^\gamma/(4a+1)\) only on
   TF17 survivors, clipping the upper endpoint to
   the full bin for pricing. Preserve the .002002
   execution loss. Compare exactly the same bins
   on TF14 and TF17 and on the wider 102 control.
   For insufficient supply use the entire list
   at attainable odds. Charge the [signed prices](prime_norm_window_wheel_signedfold.md)
   for setup, correction products and divisions,
   handoffs, proof, verification and reserve. Use
   the largest priced exponent and maximum possible
   corrections for the independent base-six replay.
   Test the extra time allowed per step and the
   effect of a full additional transpose. Report
   any change of ordering under the direct prime
   radix addition model. No observed T4 price is
   assigned to this geometry.
4. Use one low-priority M4 thread, target below
   eight CPU seconds initially. No GPU, cloud or
   production powers. Require sufficient distinct
   labels and matched control coverage before
   presenting a relative .50 cost.

## Outcome

The 100-unit list stops at a modeled .370620. The
101-unit list passes .50, but needs about 534,069
projected years. A one-unit saving over 102 is worth
only 64.64 microseconds per step in the width model.
A direct implementation of the 101-point transform
could easily reverse that saving.

### Removing the power-substitution uncertainty

For each of the 41 eligible signed \(v\)'s the
[quartic](prime_norm_window_wheel_quarticrows.md)
\(f(Y)=Y^4+tY^3+vY^2+1\) remains irreducible over
the rationals after every positive power substitution.
The earlier square argument excludes squares and
negative four times fourth powers in the quartic
field. The following odd-power argument extends the
earlier special case. It is due to the prime-researcher
agent, with the finite inequalities and Newton sums
checked in the [replay](prime_norm_window_wheel_quarticprice.py).

If \(\gamma^p=\alpha^{-1}\) for a root \(\alpha\)
and an odd prime \(p\) in that field, the unit
\(\gamma\) generates it. Its minimal polynomial
has form \(Y^4-qY^3+bY^2-cY+1\). The elementary
symmetric sums of the conjugates, reduced modulo
\(p\) and raised to \(p\), give
\((q,b,c)\equiv(0,v,-t)\bmod p\).
The reciprocal target modulo two is the squarefree
\((Y+1)(Y^3+Y^2+1)\). The power map takes the four
reduced conjugates bijectively to its four roots
and commutes with Frobenius. The source also has
type \(1+3\), forcing odd \(b\) by the two possible
irreducible cubics. This excludes \(p=7\) since
all nonzero cubic roots over the field of eight
elements then map to one. At three the zero trace
\(q^3-3qb+3c=0\) contradicts \(3\nmid c\).

Every reciprocal root has modulus below
\(\sqrt{65}\), using \(z^2=-v-t/z-1/z^2\) for
\(|z|>1\), and every direct root has modulus below
nine by the triangle inequality. At five,
\(|q|<4\cdot65^{1/10}<7\). The trace equation
\[
 q^5-5q^3b+5qb^2+5q^2c-5bc-5q=0
\]
modulo 25 forces \(5\mid b\), and \(q=0\) would
force \(b=0\). For \(q=\pm5\) the second trace gives
\(|25-2b|<4\cdot65^{1/5}<10\), hence \(b=15\).
Substitution gives \(c=13\operatorname{sgn}(q)\)
contrary to \(|c|<4\cdot9^{1/5}<7\).

At \(p\ge11\), the first three traces successively
give \(q=0,\ |b|<2\cdot65^{1/p}<3\) and
\(|c|<4\cdot65^{3/(2p)}/3<3\). Thus \(c=-t\)
and \(b=\pm1\). The negative choice has root
\(-t\). For the positive choice and \(t=1\),
the traces at \(8,11,13,17\) are \(-10,22,-13,85\).
Negating \(t\) negates only the odd traces.
The required trace at \(p\) is zero, and for
\(p\ge19\) a root of modulus at least
\((10/4)^{1/8}\) would have \(p\)-th power of
modulus greater than \(\sqrt{65}\). This finishes
the binomial irreducibility criterion over the
quartic field. Multiplication of extension degrees
proves the substitution claim. Individual values
can still be composite.

Even on one exponent parity a fixed odd prime
divisor would require \(\operatorname{ord}_p(4)\le4\),
so \(p=3,5,7,17\). Three is excluded. The orbits
at five and seventeen contain both \(x\) and \(-x\),
where the difference is \(2tx^3\). At seven,
\(x^3=1\) leaves a quadratic with linear coefficient
one on a three-point orbit. This addresses single
fixed divisors only.

### Fields and arithmetic

The discriminant
\(16v^4-4v^3-128v^2+144v+229\) is positive and
one modulo eight on this grid. It is never \(d\)
times a square for any \(d=1,3,5,17,51,101\).
The transitive Galois group contains a three-cycle
by reduction modulo two, and the nonsquare
discriminant forces \(S_4\). Its only nontrivial
abelian quotient has order two. The real discriminant
field has odd squarefree conductor, which cannot
divide the chosen order by the finite checks.
Thus Chebotarev gives limiting split density \(1/24\)
conditional on the progression, separately for each
\(v\). Finite coverage was verified explicitly.

For each candidate field modulus the norm-one root
has exact order \(2^{33}\operatorname{oddpart}(w)\).
Its half-power is minus one even modulo each prime
divisor. For such an odd divisor \(r\) the norm-one
group has order \(r\pm1\), forcing \(r\ge2^{33}-1\)
and proving primality below \(2^{64}\).
The first 220, 122 and 181 certified moduli respectively
supplied two split fields for every \(v\). Minimum
pair products relative to \(2^{128}\) were .999928,
.999759 and .999888 rounded down. Negate the roots
for \(t=-1\). As \(n=w2^{14}\) is coprime to
\((p-1)/2\), take the \(n\)-th root of the square
among \(\pm x2^{-a}\) inside the square subgroup.
For the negative choice multiply by a primitive
\(2n\)-th root. This supplies the twist at each
root \(x\) of the quartic. The replay verified 3,808
endpoint twists and 238 complete miniature squares,
including both interpolation and changed rows, with
exact signed lifting via diagonal parity.

The inverse integer bases have absolute row sums
at most four. Recovering native coefficients therefore
requires magnitude below \(4\cdot2^{128}\).
For the top trit \(h\) of \(Y+hX^4\) add
\(2hX^2Y+h^2X^6\) after lifting. Each digit has
magnitude at most \(2^{51}\). The linear correction
has row sum at most \(2(1+2|v|)\) and
\[
 X^6=(v-1)+tX+(v^2-v-1)X^2+t(2v-1)X^3 .
\]
This adds below \(2^{63}\) per coefficient. Use
wide intermediates or split into limbs before
multiplying by a proof base. The smallest radix
is \(2^{49}\). The inequalities checked in the
replay give carry bounds \(2^{85}\), then \(2^{44}\)
after injecting the outgoing \(H\) as \(-H,-vH,-tH\)
at positions \(0,2n,3n\). The balanced body has
magnitude below \(.501X^4\) by the geometric sum.
The injection contributes less than \(.009X^4\),
so the remaining top digit has magnitude at most one.

For a negative correction use the [signed division](prime_norm_window_wheel_signedfold.md)
rule on the represented value \(Y\), choosing a
least-magnitude \(j=Y\bmod b\) opposite in sign
to \(Y\) at a tie. Inject \(jN\) at the four sparse
positions and divide from the top. Since \(N\equiv-1\)
modulo both bases, this is exact. Nonties give
at most \((.51+1.001)X^4/3\) or
\((.51+2.002)X^4/6\), and ties at most \(N/2\).
This preserves the .51 bound and makes \(-X^2\)
the unique terminal representative of minus one.
The earlier toy scan used a positive tie by default.
The physical prescription uses the opposite-sign tie
and was checked on 1,476 signed divisions including
164 ties. The earlier two deterministic Euler proofs
apply, one per base.

### Exposure and common-price comparison

The [period sieve](prime_norm_window_wheel_quarticprice.c)
uses \(y=(-2)^a,\ s=t(-1)^a\). At each odd prime
from five strike \(v=-4^a-4^{-a}-sy\bmod p\)
with \(v+s=0\bmod3\). The two ideal 251 counts
reproduced exactly. Direct modular powers on 984
positions at seed 20261220357 including both ends
gave 319, 183 and 149 survivors, matching every flag.
The agent independently obtained the ideal 251
counts by ordinary polynomial evaluation. The
following counts use actual fields and eligible
prefixes only. The native 102 control covers both
other lists completely.

| Units | Eligible | Through 251 | TF14 | TF17 | Exhausted score | Half-rate score |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 32,978,462 | 10,714,133 | 6,246,718 | 5,159,007 | .370620 | .205926 |
| 101 | 60,905,579 | 19,201,717 | 11,245,041 | 9,285,695 | .565434 | .340302 |
| 102 | 71,795,296 | 22,524,464 | 13,213,448 | 10,909,730 | .624040 | .386477 |

The first passing upper endpoint at 101 units is
84,473,609, moving from .499595016 to .500160731.
At 102 on its own list the endpoint is 84,297,481,
moving from .499102521 to .500128967. The 100-unit
comparison uses all its positions at .370620.
Assign zero probability to confirmed later strikes
even in the TF14 cost. Assume independence and
\(17e^\gamma/(4a+1)\) on the TF17 survivors only,
with .002002 deducted from the cumulative probability.
These counts contain no observed target prime labels.

Charge all \(41\cdot2^{21}\) raw slots, including
unused ones, at .001 seconds each, plus 1,000 seconds
setup and \(4^k/(4\cdot10^6)\) seconds for sieve
depth \(k\), with no separate order sieve. Charge
eight bytes per raw slot and launch at 320 GB/s,
one second per handoff including replay, .002/.010
seconds per positive/negative correction, a worst
six corrections at .015 for the independent base-six
replay and 75 reserve days. Use \(4a-1\) squares per
proof at the upper bin endpoint, one replay at the
largest endpoint, and .0066899224 seconds scaled
by \(128w/(144\cdot92)\) on one T4 with an M4 thread.

| Units | TF14 launches | TF17 launches | TF14 years | TF17 years | Saved | Speedup | Same TF17 labels at 102, years |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 6,246,718 | 5,159,007 | 428,712.54 | 354,062.94 | 17.41% | 1.211× | 361,144.20 |
| 101 | 9,340,541 | 7,711,626 | 646,880.01 | 534,069.18 | 17.44% | 1.211× | 539,356.99 |
| 102 | 9,336,657 | 7,708,700 | 652,822.56 | 538,995.12 | 17.44% | 1.211× | 538,995.12 |

At 101 the TF17 price charges 16,446,959 products,
17,117,960 divisions and 2,581,659,767,597,057
squares including replay. Width alone saves .9804%
or 1.0099× on the same labels. One additional
read and write of 16 bytes per word at 320 GB/s
takes 661.91 microseconds, over ten times the margin.
For the direct prime radix addition model
\(C(n)=\sum_p \nu_p(n)(p-1)\), costs per frequency
are 24, 114, 33. Normalizing to 102 by scaling the
square cost by \(C(n)/33\) yields about 257,500,
1,844,965 and 538,995 years on the corresponding
TF17 lists. The 101 advantage reverses. Neither
pricing model is a measured kernel.

Common factors need not be independent. At a fixed
\(a\) and equal \(t\) they divide \(v-v'\).
For opposite signs they divide \(d^4+md^2+1\)
where \(d=(v-v')/2,\ m=(v+v')/2\). This integer
has magnitude below \(2^{24}\) and vanishes only
for the excluded pair \(-1,-3\). At a nonzero
exponent gap \(k>0\), a common prime must divide
the resultant of the two quartics after scaling one
argument by \(2^k\). This resultant is nonzero by
the norm-one condition on each root. The restrictions
do not justify the independent prime rate. The
[direct queue](prime_norm_window_queueprice.md)
still leads near 138,000 years at .50.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticprice.c -o /tmp/prime_norm_window_wheel_quarticprice
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticprice.py
~~~

Compilation, one fields-only check and one full
replay used 5.54 CPU and 5.73 wall seconds on one
low-priority M4 thread, peak RSS 62,193,664 bytes.
The independent ideal exposures took .27 CPU and
.29 wall seconds, peak RSS 29,360,128 bytes. No GPU,
cloud or production powers. Next test whether smooth
intermediate lengths and per-label width choice avoid
the 101-point price while covering the same .50 list.
