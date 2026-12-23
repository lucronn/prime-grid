# Centered squares for nonreciprocal trinomials

## Protocol · December 20, 2026

After the [coset bound](prime_norm_window_wheel_cosetgate.md),
target the cost of every square. Take
\(N=T^d+cT^s+1,\ T=2^a,\ d/2<s<d\).
Try a centered residue \(T^s x\bmod N\). A direct reduction
of the high raw product can create large powers of \(c\).
Test whether dividing the square by \(T^s\) first keeps
the full output within \(d+s|c|\) complete inner cycles,
even at the triangular ends. The prime-researcher agent
supplied a candidate bound and sharpness argument.
A 6M-word square could improve on the 6.3125M
[signed reciprocal](prime_norm_window_wheel_signedfold.md)
by up to about 5% of the spectral work on matched labels
if all other prices agree. Test supply before scaling.

1. For \(3\le d\le12,\ d/2<s<d\), either sign of
   \(c=1,3\), and \(n=2,3,4,5\) digits per block, test
   all negative endpoint and alternating inputs with
   top trits \(-1,0,1\) at integral and fractional
   radix. Compare against raw integer squares, ordinary
   polynomial division and direct evaluation at the
   residue. Verify both signs of the trit corrections.
   Include a wrong-center control and witnesses for
   sharpness of the symmetric bound. Check the 3 and 6
   proof rule against trial labels on the eligible
   toy inputs through 30 bits.
2. At total lengths \(96,99,100,101\) times \(2^{16}\),
   use \(d\mid m,\ n=m/d,\ \gcd(s,d)=1\) and the same
   coefficients. Vary \(332192808\le da<332192808+2^{23}\).
   Use the monotone [cycle cap](prime_norm_window_wheel_exponentfold.md)
   and grant a field product of \(2^{128}\) as an optimistic
   capacity. Require \(N=17\bmod24\) to give the same
   two proof bases. Count actual survivors after sieving
   to 251 by the exact periodic residues in \(a\), with
   independent substitution at endpoints. Give every
   survivor the full later TF17 rate at the minimum
   eligible size as a supply ceiling within that model.
   Omit further algebraic losses, field shortages and
   duplicate removal only in this favorable bound.
   Require modeled .50 after the .002002 debit for
   a geometry to advance. Compare its arithmetic-only
   floor to the existing full direct calendar, charging
   the primary, positive replay, handoffs and 75 days.
3. For the cubic case at 99 units check actual availability
   of two split fields among at most 64 certified primes
   below \(2^{64}\) with \(33\cdot2^{33}\mid p+1\).
   Use FLINT roots and independent evaluation, with
   exact twists at both ends of any eligible interval.
   Require three distinct channels in each field.
   Test the coefficient recovery map by separate
   evaluations at these roots on small signed inputs.
   Do not infer a measured GPU speed from these tests.
4. Use one low-priority M4 thread. Aim under three CPU
   seconds. No target powers, GPU or cloud. No production
   extrapolation of any toy prime rate.

### Sensitivity and field inversion before rerun

At 99 units the first optimistic ceiling was .483047506.
The first script used \(332192809\) for the rate denominator
on both signs. Since negative coefficients can instead
give 332,192,808-bit integers, grant the smaller denominator
to every input. Clip a negative debited score at zero.
Keep the fixed signed-power implementation for pricing.
Attempt to rescue 96 units by granting every nonzero
integer coefficient that fits the raw cap, either nonzero
residue modulo three, and free alternative proof witnesses.
Allow a top trit correction **after** CRT. First bound
supply without any other sieving. If this is insufficient,
retire 96 units in the declared shape range. Do not
transfer this expanded supply to another width.

Check the prime-researcher agent's explicit trit correction
on all toy squares, including the \(c^2\) term. At the
cubic fields, invert the three observed residues by
Lagrange interpolation and compare every coefficient
modulo both primes. Recheck the cubic power-substitution
argument on the few candidate cubic units by exact
integer traces. No density fitting.

### Cubic witness extension

Check the agent's alternative bases for the cubic
branches missed by the 3 and 6 rule. For \(c=1\) and
odd \(a\), use 5. For \(c=-1\) and even \(a\), use
\(T-2\) at \(4\mid a\). Otherwise test for the fixed
factor seven at \(a=2\bmod3\), use seven at
\(a=1\bmod3\) and \(T+3\) at \(a=0\bmod3\).
Use twice the base for replay. Check both sparse
inverse formulas when applicable and both Jacobi
symbols for every \(3\le a\le128\). Use trial
labels through 30 bits and an independent FLINT
primality check through 64 bits. Keep the original
candidate counts for the fixed-base comparison.

## Result

Centering gives linear growth in the small coefficient.
The 99-unit geometry came closest on supply. Even granting
the final TF17 rate to every survivor through 251 it
reaches only .48305 after the specified debit. It would
need 367,263 more candidates at that same favorable rate.
This is a ceiling inside the chosen independent-flag model.
The actual rate in these sparse families is unknown.

### Fold and range

Represent \(x\) by \(T^s x\bmod N\). After squaring,
divide by \(T^s\) to restore the scale. Let \(C_j\) be
the \(j\)-th block at a fixed inner digit of the raw
weighted square, padded through \(2d-1\). The identities
\(T^{-s}=-T^{d-s}-c\) and \(T^d=-1-cT^s\) yield
\[
 A_i=C_{i+s}-C_{(i+s+d)\bmod 2d}
      -c C_{i+d[i\ge s]},\qquad 0\le i<d .
\]
At the low end \(j<s\), the two outputs are at \(j+d-s,j\).
At the high end \(j\ge d+s\) they are at \(j-d-s,j-d\).
Both ends therefore fit without recursive substitution.

Use \(e_j=\lceil ja/n\rceil\) and balanced digit radii
\(2^{e_{j+1}-e_j-1}\). Since \(e_{j+n}=e_j+a\),
each inner product pair has the same bound at every
block placement. For a fixed inner pair the two
unit-weight blocks together have exactly \(d\) ordered
placements, one per first block. The extra block has
at most \(s\) placements. In fact at inner output \(\ell\)
its unweighted count across pairs is \(in+\ell+1\)
for \(i<s\) and \((d-i)n-\ell-1\) for \(i\ge s\).
Thus the magnitude is at most \((d+s|c|)H\) for one
complete [inner cycle](prime_norm_window_wheel_narrowfold.md)
of bounds \(H\). The monotone version uses
\[
       2a=qn+v,\qquad H\le(n+v)2^{q-1}.
\]
This factor relative to an entire cyclic convolution
is \(1+|c|s/d\). At fixed coefficient it exceeds the
reciprocal line's \(1+|c|/2\).

The prime-researcher agent supplied a sharpness argument
for symmetric digit bounds. At \(i=s-1,\ell=n-1\) and
even \(n\), the inner pairs are disjoint and have no
fixed point. The block-pair graph is a perfect matching
and a partial matching on \(s\) consecutive source
blocks. Alternating edges translate a source by \(s\)
modulo \(d\) up to orientation. A cycle would need a
complete orbit within those \(s\) sources. The complement
has at least \(\gcd(s,d)\) consecutive entries, meeting
each orbit. The graph is a forest, so signs can align
on every edge. The replay constructed 120 such witnesses
using the relaxed symmetric endpoints. The actual balanced
digit alphabet omits its positive endpoint.

### Top trit and carry

Put \(U=T^d,\ E=cT^s+1\). With place weights
\(W_i=2^{e_i}\) the balanced digit sums form exactly
\([-S,U-1-S]\), where \(2S=U-1+\sum_{i<dn}W_i\).
This follows by translating each local digit alphabet
to start at zero. The interval \([-S,N-1-S]\) then
needs at most one extra top bit for \(|E|<U\).
A signed top trit \(h\) also handles noncanonical carries.
Before transforming one may subtract \(h\) at zero and
\(ch\) at block \(s\), inner zero. For \(b=\lfloor a/n\rfloor\)
the previous cycle bound increases by at most
\(4|c|2^b+2c^2\) because only the inner zero digit
changes and each weight is at most two. This is the
cap used on the main supply grid.

Alternatively transform the unadjusted digit integer
\(V\). Correct \((V+hU)^2/T^s\) after CRT. The cross
term at row \(i\), site \(\ell\), is
\[
 2h\left(
 [i\ge d-s]v_{i-d+s,\ell}
 -[i<d-s]v_{i+s,\ell}
 -c[i\ge s]v_{i,\ell}\right),
\]
where absent indices contribute zero. The remaining
correction is \(h^2(c-T^{d-s}+c^2T^s)\) at inner zero.
This removes the trit from the CRT threshold. With
known parity from diagonal products and the same linear
fold modulo two, the signed interval \((-Q,Q)\) is
uniquely decodable from a residue modulo odd \(Q\).
The extra corrections can then be applied in wider
arithmetic. At the proposed widths each digit has at
least 50 bits. Even a first carry of magnitude \(2^{84}\)
covers a sixfold coefficient below \(6\cdot2^{128}\)
and the small corrections. Substituting the outgoing
carry \(H_1\) by \(-H_1 E\) and normalizing again leaves
a trit, since \(|H_1 E|<U\) and any two balanced sums
differ by less than \(U\).

### Proof and cubic alternatives

Each main-grid input has at least 100 million digits
since \(N>2^{da-1}\) and \(332192807\log_{10}2>
99999999\). Write \(N=1+T^s(T^{d-s}+c)\).
The cofactor is positive, odd and below \(T^s\).
On \(N=17\bmod24\), Euler passes at 3 or 6 are
individually deterministic by Proth's theorem.
The signed exponent has terms \(2^{da-1}\) and
\(c2^{sa-1}\). Negative corrections can use the
[exact signed divisions](prime_norm_window_wheel_signedfold.md).
The first grid retains only these two proof bases.

For \(d=3,s=2\) the agent also supplied the following
sparse alternatives. With \(c=1\), even \(a\) gives a
multiple of three, and odd \(a\) gives 2 or 3 modulo
five, allowing base 5. With \(c=-1\), odd \(a\)
allows 3. For \(4\mid a\) use \(T-2\). Its odd part
is \(2^{a-1}-1=2\bmod5\), and substitution \(T=2\)
in the cubic gives 5. Reciprocity gives Jacobi minus
one since \((2/N)=1\). At \(a=2\bmod4\) there are
three cases according to \(a\bmod3\). Residue 2
gives the factor seven. Residue 1 gives \(N=5\bmod7\)
and base 7. At residue zero use \(T+3\). The cubic at
minus three gives \(-35\), so reciprocity reduces the
symbol to that of \(T+3\) modulo 35. Its residues 2
and 4 modulo five and seven give minus one together.
Double each base for replay. The two sparse inverses are
\[
 (T-2)^{-1}=-(T^2+T+2)/5,\qquad
 (T+3)^{-1}=(T^2-4T+12)/35\pmod N
\]
in the applicable cases. These helpers do not establish
a price for using the extra branches.

All four cubics remain irreducible under every positive
power substitution. The rational root test proves
irreducibility before substitution. A root \(\alpha\)
has norm minus one, excluding a square and also
\(-4\) times a fourth power since \(-64q^4=-1\)
has no rational solution. If \(\alpha=\beta^p\) in
the cubic field for an odd prime \(p\), the integral
unit \(\gamma=\beta^{-1}\) has norm minus one.
Its conjugate \(p\)-th powers solve \(Y^3+cY+1=0\),
whose roots have modulus below two by the triangle
inequality. Let \(q,h\) be the trace and second
elementary symmetric function of \(\gamma\).
The power trace zero forces \(q=0\bmod p\). For
\(p=3\) this contradicts \(q^3-3qh-3=0\bmod9\).
For \(p\ge5\), \(|q|<3\cdot2^{1/5}<5\) gives zero.
Then \(|h|<3\cdot2^{2/5}/2<2\).
The remaining polynomials \(Y^3+hY+1\) are impossible.
At zero the polynomial is reducible, at minus one
there is a real root below \(-6/5\), and at one
the real root has magnitude below \(3/4\) so its
complex conjugate pair exceeds \(\sqrt{4/3}>2^{1/5}\)
in modulus. Capelli's composition and binomial criteria
give the claim. Individual integer values can of
course have divisors.

### Counts and arithmetic prices

At each \(p\) from 5 through 251 the replay enumerated
\(a\bmod(p-1)\) by two geometric recurrences and
marked each zero progression. It checked the two
endpoints and midpoint by separate modular substitution.
Use the favorable TF17 probability
\(p_0=17e^\gamma/332192808\) on every survivor and
score \(\max(0,1-(1-p_0)^h-.002002)\). Reaching .50
needs 7,648,772 trials. This grants the rate before
the additional strikes through \(2^{17}\), uses the
smallest bit length, and gives all shapes the same
rate and independent flags. It does not bound the
actual prime count.

| Units of 65,536 | Eligible before 251 | After 251 | Favorable score | Hypothetical .50 years |
|---:|---:|---:|---:|---:|
| 96 | 0 | 0 | 0 | 499,609 |
| 99 | 24,739,161 | 7,281,509 | .483048 | 515,222 |
| 100 | 16,777,218 | 5,426,504 | .388188 | 520,426 |
| 101 | 8,388,608 | 2,623,551 | .210684 | 525,630 |

None of these prices has the required supply in its
fixed-base grid. For the hypothetical price, charge
7,648,772 primaries and one independent proof replay,
each with 332,192,807 squares at .0066899224 seconds
times \(128m/(92\cdot9\cdot2^{20})\), one second
per handoff and 75 reserve days. Grant free setup,
sieving, corrections, transfers and retries beyond
the debit. Even this price is above the [full direct
calendar](prime_norm_window_queueprice.md) near 138,000
years. At 96 units, free alternative witnesses and
post-CRT trit handling gave just 37,389 raw nonmultiples
of three through degree twelve. The only surviving
shapes were \((8,5),(12,7)\) and coefficients \(\pm1\).
Even without sieving further the same score was .0014001.
These figures are restricted to the stated monotone
cap, exponent range and shape grid.

### Cubic fields and verification

At \(m=99\cdot2^{16}\), use \(n=33\cdot2^{16}\)
and \(P=33\cdot2^{33}\). Among descending \(p=jP-1\)
the [norm-one certificate](prime_norm_window_wheel_nativefold.md)
gave 14 primes before all four cubics had two fully
split fields each. A root of norm one and order \(P\)
modulo any prime divisor forces it to be at least
\(2^{33}-1>\sqrt p\). With three distinct roots \(t\),
evaluate the three blocks at each \(t\), use the
length-\(n\) twist with \(h^n=t2^{-a}\), and divide
the inverse-transform result by \(t^2\) for centering.
Take an \(n\)-th root of the signed square in the
odd-order subgroup of \(\mathbf F_p^*\) and multiply
by a primitive \(2n\)-th root when the sign is negative.
This is valid because \(\gcd(n,(p-1)/2)=1\).
Invert the three evaluations by interpolation.
The first exponent was 110,730,936 in all cases.

| \(c\) | Exclusive end | Fixed-base eligible | After 251 |
|---:|---:|---:|---:|
| −3 | 113,242,566 | 1,255,815 | 569,491 |
| −1 | 113,527,139 | 1,398,101 | 241,225 |
| 1 | 113,527,139 | 0 | 0 |
| 3 | 113,242,561 | 1,255,813 | 183,444 |

The [replay](prime_norm_window_wheel_trifold.py) prints
all field pairs. It verified 48 twists, 144 independent
evaluations and 48 interpolations. It checked 178,080
folded sites on 5,760 toy squares, including 3,840
nonzero top trits. Every wrong-center control failed.
Both Euler proofs agreed with trial labels on 64 inputs
including 14 primes. The cubic extension had 63 fixed
divisors at three and ten at seven. All remaining 179
cases gave two negative symbols. FLINT checked 28
labels through 64 bits including four primes, with
12 also checked by trial division. No target transform,
throughput or density measurement was made.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_trifold.py
~~~

The two runs together took 2.02 CPU and 2.18 wall seconds,
peak 42,434,560 bytes on one M4 thread. No GPU,
production powers or cloud.

### Follow-up protocol for the 9M reference

The independent supply check used direct solution for
each interval of constant \(\lfloor 2a/n\rfloor\),
parity steps and packed masks with the order of four.
It reproduced 37,389 expanded slots at 96 units and
24,739,161 raw, 7,281,509 screened and .48304750752
at 99. The ideal 128-bit cubic count at 99 was
994,161 versus 994,160 with the actual field pairs.
The independent check took .10 CPU and .14 wall seconds,
peak 17,547,264 bytes.

Test the agent's separate proposal for using just the
historical \(Q=(2^{31}-1)(2^{61}-1)\) at a 9M cubic
square, with \(a=110730936,\ n=3\cdot2^{20},\ s=2\).
At site \(n-1\) try a joint collision on all three
coefficients for each of the four cubic multipliers.
Use compressed counts of disjoint pairs, holding back
72 weight-one pairs for exact remainders. Check every
direction by direct convolution and the independent
polynomial reduction. Verify the actual inner weights
on small complete cycles with repeated phases. Require
legal balanced digits, equal parities and equal CRT
data in all rows and a nonzero coefficient difference.
Restrict any obstruction to decoding one site without
neighbor data or extra channels.

### Joint collision at the historical word budget

The compressed collision exists for all four \(c\).
It rules out exact recovery from those three local
residues and parities alone, even if the transform
channels themselves are granted. It does not require
the Mersenne fields to split the cubic.

At \(n-1\) each unordered pair of inner positions is
disjoint from the others. Put \(a=35n+t\),
\(t=630456,\ g=\gcd(a,n)=24\). The weight
\(2^{e_j+e_{n-1-j}-e_{n-1}}\) is one when
\(aj\bmod n\) is zero or at least \(n-t\), and
two otherwise. This gives 315,240 weight-one and
1,257,624 weight-two unordered pairs. All digits
permit both signs through \(D=2^{34}-1\).

Write \(A=(1,1,1),\ B=(1,1,-1),\ C=(1,-1,1)\),
\(F=(1,-1,-1)\) for directions across the three
blocks. On one pair the bilinear folded direction
\(AB\) at \(c=1\) is \((0,-3,-3)\). At \(c=3\),
\(CC\) gives \((0,3,3)\). For negative \(c\) take
two equal-weight pairs with \(AA,CF\). The sum is
\((4-2c,0,0)\). Write each resulting vector as
\(kV\) with \(k>0,\ \|V\|_\infty=1\).
Using magnitude \(D\) on the left and \(v\) on the
right adds \(2wkDvV\) for weight \(w\). An overall
sign is free by negating all the right digits.

Fill targets \(2\lfloor Q/2\rfloor V\) and
\(-2\lceil Q/2\rceil V\) separately. In units of
two, greedily fill heavy groups and then light groups
with \(0\le v\le D\), holding back 72 light pairs.
The code checks capacity, division remainders and
the full and partial group counts. Each coordinate
needs at most \(24D\) more in those units. On the
reserved pairs, left block two and right block
\(i=0,1,2\) alone contribute exactly the unit
direction \(i\), so 24 pairs per coordinate suffice.
All other digits and the top trit are zero. The two
tuples differ by exactly \(2QV\). Both parities
and all residues agree.

The replay checked 1,056 small weight cycles and
all four nonzero differences. Running just
`collision()` from the same script cost .11 CPU and
.19 wall seconds, peak 30,392,320 bytes. Total
parent cost for this study was 2.13 CPU and 2.37
wall seconds, peak 42,434,560 bytes.
