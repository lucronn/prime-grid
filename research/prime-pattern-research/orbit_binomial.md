# Computing an orbit symbol from two sparse integers

## Protocol · 2026-12-16

The [random-seed experiment](conic_orbit.md) leaves
candidate-dependent inputs open. Try the seed \(t=2^s\)
for \(1\le s\le n\) on \(N=k2^n-1\), especially
\(s=(n+1)/2\) for odd \(n\). For the latter seed
\(k t^2=2\bmod N\). An independent agent found that
a primitive form \(a t+b\) then has a gcd controlled
by \(kb^2-2a^2\). At the first 24 steps on the
reused small TF64 controls the agent observed four
composite hits, all covered by TF997. Treat these
as exploratory observations. Test the general case,
without requiring a rationally spaced shift.

* Compute the Jacobi symbol and gcd of two primitive
  signed binomials using an exponent Euclidean algorithm.
  For \(x=A2^u+B,\ y=C2^v+D,\ u\ge v>0\), put
  \(q=\lfloor u/v\rfloor\). Reduce \(C^q x\bmod y\)
  by replacing \(C2^v\) with \(-D\). Account for
  reciprocity, common coefficient content, powers of
  two, negative terms, exact coincidences, zero and
  nonunit outcomes. Check the candidate bound
  \(v h_x+u h_y\) with \(h\) the log coefficient
  height. Switch to ordinary arithmetic at a square-root
  threshold. Bound the largest literal integer even
  if the input shifts are chosen adversarially.
  Compare a direct midpoint resultant with the general
  descent. Investigate which cases can produce a large
  proper factor.
* Compare with direct integer gcd and binary Jacobi
  at exponents 1 through 15, signed primitive coefficients
  of magnitude through three, all odd positive input
  moduli and all shifts in range. Include nonprimitive,
  even and zero numerators and forced small cutoffs to
  exercise continued reduction. Include Euclidean
  near-worst cases with Fibonacci exponents and shared
  factors. Require exact agreement. Reserve the earlier
  untouched ranking and root blocks.
* On the reused TF64 survivors with \(n=7,9,11\)
  and \(k=1\bmod3,\ 1\le k\le64\), compare the 8
  and 24 midpoint orbit signs, hits, uniform, TF997
  and full V proof and U replay. Identify the exact
  scope of any prime exclusions from a zero. Treat
  nonzero signs as features only. Establish a reason
  for transfer before training on new labels.
* At \(n=332192807\) try just the endpoint and midpoint
  reductions plus a generic irrationally spaced shift
  \(\lfloor n(\sqrt5-1)/2\rfloor\) using a few small
  coefficients. Use a fixed demonstration multiplier
  \(k=64\) and a large \(k=2^{28}-3\). These raw
  examples have no target labels and are not claimed
  to survive the sieve. Use exact integer generation of
  the golden-ratio cut. Do not materialize \(N\).
  Price the compressed computation against the TF28
  per-position selection allowance with both replays.
  Acceleration of feature computation alone earns no
  discovery credit. Test whether any identity predicts
  a prime-only sign, and challenge it on composites.

### Extension after the initial controls

The midpoint test caught four of six toy composites,
all caught by TF997. The raw \(k=64\) demonstration
exposed 263. Test the union of **both signs** of every
coordinate of the first 24 rows, allowing the shifts
\(\lceil rn/d\rceil\) for all reduced \(1\le r\le d\le4\).
For \(M=a2^s+b\), a hit divides a small integer formed
by eliminating \(2^s\) with \(2^n k=1\bmod N\).
Include every possible hit, even if the same integer
covers both signs or vanishes. Verify exact containment
against direct gcds on the small grid. Also test whether
a symmetric lattice bound limits the maximum possible
gcd for *every* shift and all small coefficients, and
prove the converse coverage for small primes.

For an upper bound on all TF28 hits, draw from all
\(k=1\bmod3,\ 1\le k\le2^{28}\) by 48 independent
blocks of 256 pairwise-independent samples each. Use
the same prime field, exact system randomness and slot
scaling as the [orbit audit](conic_orbit.md), with
new coefficients fixed before observation. Discard
multipliers whose candidate is divisible by a prime
through 8192. A screened-out multiplier cannot be in
the mask. Keep a slot as a possible hit if any
resultant vanishes or shares a gcd exceeding \(2^{28}\)
with the candidate. If every block misses, try to
certify less than \(1/11\) of the TF28 survivors
hit, with false-certification risk below \(2^{-64}\).
Treat a hit as inconclusive. No further complete sieve.

Separately assess fixed-transcript Jacobi ranking on
the earlier wide minus progression with \(m=166096404\)
and TF26. Give the selector up to one million adaptive
arguments. Bound the radical of their product by
\(2^m\) or \(2^{1.9m}\) per transcript. Use a character
sum and the earlier Selberg square to try to bound
the prime fraction of every consistent transcript,
including the best one. Check principal and dependent
characters, CRT conditioning and all finite constants.
This comparison uses uniform inputs from the full
progression. Keep the short TF28 block separate.

### Extension to a full eight-sign window before calculation

A midpoint word in the wide comparison has up to 14
nontrivial linear factors of about \(m/2\) bits, far
beyond the generic radical budget. Test a factorized
character sum by successive differencing, with one
group of primes removed per step. Try the eight
projective signs at \(t=2^{m/2}\), and any fixed path
of up to eight signs with at most 14 factors of up
to 83,048,230 bits. Require an unconditional cap below
0.1% for 15 full tests after any such observations
on independent uniform wide candidates. Use
\(z=2^{3000000}\). Check period grouping, collisions
of shifts modulo small factors, signed truncation and
the losses from conditioning on a rare transcript.
On small squarefree moduli test the direct signed
counts against all Walsh coefficients and verify the
differencing bound with literal shift correlations.
No extrapolation to a short deterministic block.

A further independent grouping proposal packs 46
coordinate numerators at \(1\le s\le m/4\) into
16 groups by triples. Try covering the full 24-sign
word there, with \(z=2^{500000}\), 19 million shift
bits and separate final periods for large, intermediate
and small primes. Require under 0.4% for the same
15 attempts. The earlier midpoint target remains
under 0.1%.

## Exact reduction

Write each nonzero input as a sign, a power of two, positive
odd content and a positive odd primitive core. Move coefficient
powers of two into the exponents, subtract their minimum and
swap terms if needed. Combine tied exponents directly. A
one-term input leaves core 1. For opposite signs compare
bit lengths before expanding a shift. Equality of bit lengths
bounds the expansion by the size of the supplied coefficients.

Let \(x=A2^u+B,\ y=C2^v+D\) be the cores, \(u\ge v>0\),
\(u=qv+r,\ 0\le r<v\). Then
\[
 C^q x\equiv z=A(-D)^q2^r+BC^q\pmod y.
\]
Here \(C,D\) are units modulo \(y\) by primitivity and
oddness. Any prime common to the new coefficients divides
\(CD\), since otherwise it divides both \(A\) and \(B\).
Thus stripping their signed content preserves the gcd.
Multiply the Jacobi answer by \((C/y)^q\), the symbol of
the signed content, and the reciprocity sign on interchanging
the two positive cores. Evaluate a small integer against
a large denominator using that denominator modulo 4, 8 and
the small odd part. At \(r=0\) use the integer sum directly.
A zero sum returns the compact divisor \(y\), with symbol
zero except at modulus 1. Handle the original zero numerator
in the same way.

Let \(h_x\) be the maximum coefficient bit length. The new
height satisfies \(h_z\le h_x+q h_y\), giving
\[
 v h_z+r h_y\le v h_x+u h_y.
\]
Set \(W\) to the ceiling of the square root of the initial
right side. While \(v>W\) the new coefficients have at most
\(W\) bits. On reaching \(v\le W\), expand just the denominator
and use modular exponentiation for \(x\bmod y\). The terminal
denominator has at most \(W+\max(W,h_{\rm initial})+1\)
bits, where the second argument of the maximum covers both
initial heights. The last zero-shift sum has at most \(W+1\)
bits. There are logarithmically many Euclidean steps. These
bounds concern stored values. Products, content restoration
and the internal workspace of GMP can be larger.

For original odd contents \(c,e\), put \(G=(x,y)\) and
\(H=(c,e)\), using parentheses here for gcd. The full gcd is
\[
 GH\,(c/H,y/G)\,(e/H,x/G).
\]
This follows by cancelling the two common factors and using
coprimality within each remaining pair. Obtain \(x/G\bmod d\)
from \(x\bmod dG\) if \(G\) is small. For a zero remainder
returning a sparse \(G=U-V=C2^g+D\), every original core of
exponent \(jg\) is \(\pm(U^j-V^j)\). Indeed the ratio
\(-B/A\) in the first core is the product of the new ratio
and the \(q\)-th power of the second ratio. At a vanishing
last sum the two ratios are related by that power alone.
Reverse the recursion, using reduced fractions to fix
coefficients up to sign. Evaluate the quotient as a
homogeneous geometric sum by doubling modulo \(d\). This
also handles content sharing factors with \(G\). Restore
the numerator's sign, powers of two and content against the
denominator core, and its full symbol against \(e\).

## Midpoint and arbitrary shifts

For odd \(n\), let \(T=2^{(n+1)/2}\). Normalize each row of
the [orbit](conic_orbit.md) by dividing the matrix power
\(B^j\) by \(6^{\lfloor j/2\rfloor}\). Its two linear
forms have coefficient pairs \((a,b),(3b,a)\). Remove
their individual contents, 1 or 3 in this window. On
\(N=7\bmod24\), \((3/N)=-1\) and \((2/N)=1\).
For a resulting primitive \(M=aT+b\) with odd part \(m\),
\[
 2a^2N\equiv D=kb^2-2a^2\pmod M,\qquad
 (M/N)=(-1)^{(m-1)/2}(2D/m).
\]
The congruence uses \(kT^2=2(N+1)\). Since \(a\) is
coprime to \(m\), the gcd is \(\gcd(m,D)\). Both answers
need only \(m\bmod 8|D|\), by reciprocity. Treat a pure
power of two separately. If \(D=0\), primitivity would
give \(b=1\) and \(k=2a^2\), impossible modulo three.
In the first 24 rows the midpoint determinant needs at
most 71 bits, and the endpoint quantity \(a+kb\) at most
50 bits. A proper gcd certifies compositeness. A gcd equal
to \(N\) needs a separate check.

There is also a uniform limit for every \(1\le s\le n\)
on the [ordinary TF28 block](eta.md). Suppose
\(0<|a|,|b|<2^H\), put \(W=H+28\) in this paragraph
and take \(T<n\) with
\[
 (3W-H)T^2>4nW^2.
\]
In the determinant-\(n\) lattice \((v,L)=(v,un-vs)\) use
the centrally symmetric convex body whose right half has
\(0\le v\le T/W,\ Hv-T\le L\le T-Wv\).
Its area is \((3W-H)T^2/W^2\). Minkowski gives a nonzero
point. Divide by the gcd of \(u,v\) and reflect as needed.
We have \(v>0,\ 0\le u\le v\) since \(|L|<n\).
For \(g=\gcd(N,a2^s+b)\) it follows that
\[
 g\ \bigm|\ a^v 2^{\max(-L,0)}
          - k^u(-b)^v 2^{\max(L,0)} .
\]
The absolute value on the right is below \(2^{T+1}\)
by the two sloping boundaries and \(k\le2^{28}\).
If it vanishes then
\((N+1)^u=(-a2^s/b)^v\). For \(v>1\), valuations and
\((u,v)=1\) force \(N+1\) to be a perfect power, excluded
on this block. For \(v=1\) one gets a zero form or a
multiple of \(N\). Thus the proper gcd bit limits are
163,053 at \(H=23\) and 272,079 at \(H=96\). For a
single nonzero coefficient its own size already bounds
the gcd.

Conversely fix any \(96\le s\le n-97\). For an odd prime
\(p<2^{192}\), either \(p<2^{96}\) and \(a=1\) suffices,
or the \(2^{96}\) residues \(i2^s\bmod p\) for
\(0\le i<2^{96}\) are distinct. Two cyclic neighbors
have distance at most \(\lfloor p/2^{96}\rfloor<2^{96}\).
Taking the index difference and signed gap yields a
multiple of \(p\) with both coefficients below \(2^{96}\)
in magnitude. Strip their common content, a unit modulo
\(p\). The shift bounds ensure the result is nonzero
with magnitude below \(N\). This existence argument would
require a way to find the right pair without knowing \(p\).

### Can a nonzero word itself certify a prime?

At fixed \(n\), any fixed finite list of nonzero integer
forms evaluated at fixed shifts gives identical zero-free
words on infinitely many larger primes and composites,
provided some ordinary survivor realizes the word. Preserve
its \(N\) modulo the lcm of \(2^n,3,8\), the odd parts of
the forms and all sieve primes. This fixes the signs by
reciprocity and defines a unit class. At a fresh prime
\(r\) impose \(N\equiv r-1\bmod r^2\) to keep \(N+1\)
free of perfect powers. Dirichlet gives infinitely many
primes in the resulting class. Multiply one by primes
congruent to 1 modulo the enlarged modulus to get composites.
The multipliers still equal 1 modulo 3. This leaves ranking
inside a bounded multiplier range open. See the separate
[wide-progression theorem](orbit_transcript.md).

## A one-sided audit of six rational shifts

For each reduced \(1\le r\le d\le4\), \(s=\lceil rn/d\rceil\),
raise \(a2^s=-b\bmod g\) to power \(d\) and use
\(k2^n=1\bmod g\). Every gcd then divides
\[
 R=a^d 2^{ds-rn}-(-b)^d k^r.
\]
For both signs of the 46 nonconstant coordinates this gives
410 distinct expressions at target size. Retain as a possible
hit any \(R=0\) or \(\gcd(N,R)>2^{28}\) on a raw input
surviving TF8192. Every actual TF28 hit passes this test.
It can overcount, for example when different factors of
\(R\) have different origins. The small controls made
36,432 successful divisibility checks with 2,767 proper
hits and eight vanishing resultants.

For each recorded independent uniform pair \((A,B)\) in
the field of size \(q=2147483647\), take 256 indices
\(j=0,\ldots,255\). Map \(x=(Aj+B)\bmod q\) to
\(k=1+3\lfloor89478486x/q\rfloor\). Distinct slots are
pairwise independent by the invertible two-point map.
Each raw multiplier has at least 23 preimages. If at least
\(\lceil7766338/11\rceil=706031\) survivors hit, the mean
count per block is at least \(256\cdot706031\cdot23/q
>1.93580544\). The variance is at most the mean. Cantelli
bounds the chance of a miss by \(1/(1+\text{mean})\).
All 48 blocks missing then has probability below
\(2^{-74.58}\).

Of 12,288 draws, 2,327 passed TF8192. The audit performed
911,187 gcds and recorded 21 small hits and **zero possible
hits** above the cutoff. At the stated randomization risk
the entire union eliminates less than \(1/11\) of the mask,
so the lift from free factor removals is **below 1.1×**.
This is a frequentist false-certification bound conditional
on the sampling design. It covers neither other shifts nor
ranking by the remaining signs.

## Reproduction and cost

With Homebrew GMP on the M4, use the following commands.
The binary also accepts one query per line, six integers
\(a,b,s,c,d,n\) for numerator \(a2^s+b\) and positive odd
denominator \(c2^n+d\). It returns the symbol, three fields
encoding the gcd as a binomial, step count, cutoff, maximum
new coefficient width and terminal width.

~~~sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror -isystem /opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib orbit_binomial.cpp -lgmpxx -lgmp -o /tmp/prime-orbit-binomial-332192807
/usr/bin/time -l nice -n 15 /tmp/prime-orbit-binomial-332192807 --check
/usr/bin/time -l nice -n 15 python3 -B orbit_binomial.py /tmp/prime-orbit-binomial-332192807
/usr/bin/time -l nice -n 15 python3 -B orbit_binomial_audit.py
~~~

Direct GMP and sparse arithmetic matched on 154,350 signed
pairs at each of two cutoffs and 136 extra controls. The
independent Python midpoint, direct binary Jacobi and GMP
agreed on 2,592 evaluations over 54 distinct small inputs,
182 proper gcds and zero full-modulus gcds.

TF64 left 25 inputs and trial division proved 19 prime.
The first eight midpoint steps caught \(83\mid88063\)
at index 3 and \(73\mid112639\) at index 6. Through
24 steps add \(137\mid9727\) at 19 and \(79\mid26623\)
at 8. Uniform, TF997, eight and 24 steps respectively
required 25, 19, 23 and 21 V tests and 19 U replays each.
All retained every prime. Single-run times including
common generation were 0.199, 0.305, 0.810 and 1.678 ms.
The 1.087× and 1.1905× lifts on this reused grid are
fully explained by the small factors. No model was fitted.

At \(n=332192807\) the two raw examples \(k=64,268435453\)
gave one 263 hit each at the endpoint and midpoint for
\(k=64\) alone. That input is composite and already
covered by the sieve. The second input remains unlabeled.
The batches of 96 endpoint and midpoint queries took 7.63
and 7.33 ms with startup. Direct Python midpoint evaluation
took 0.432 ms for 96 forms. Four irregular probes at
\(s=205306445\) took 28.16 ms with startup. Maxima were
18 steps, 60,466 coefficient bits and 126,252 terminal
modulus bits. These are demonstration timings on raw inputs.

With the [existing proof prices](conic_divisor.md), 76 days
reserved, and 48 forms on each survivor, the entire selection
budget averages 55.1 ms per form with full reproduction or
59.6 ms with short verification. This includes candidate
generation and all other selection costs. A cheap sign
alone gives no savings in proof attempts.

For scale only, grant a free exhaustive sieve to \(D\) bits,
replace the conditional prime rate by
\(1.7810724D/(332192807+28)\), and project \(7766338\cdot28/D\)
survivors. At 71 bits this gives 2.536× and about 128,228
T4-years. At 163,053 bits it gives 5,823×, about 1,334
survivors, 793 median attempts and 55.86 T4-years including
one short verification. The latter depth is the largest
allowed proper gcd width for this 23-bit class. Neither
coverage nor the logarithmic density model is established
at that depth. Keep the TF28 estimate at 325,150 T4-years.




