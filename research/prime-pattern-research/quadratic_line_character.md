# A ternary character for the real quadratic generator

## Protocol · 2026-12-18

Test an additive character of ideals over \(F=\mathbb Q(\sqrt2)\)
for the [sparse line](quadratic_line_power.md). At 7 take the
cubic logarithm of the ratio of the two residue images. Cancel its
unit value with the corresponding logarithm at \(P=193707721\),
a candidate divisor of \(2^{67}-1\). Check primality by trial
division, both choices of square root, normalization on the
fundamental unit, all products of local units at 7, and all nine
combinations of cube classes at each prime. Verify that the
second local character vanishes on the line. Check every residue
of \(c\) at 7, including the excluded root. Compare with the
ordinary three-adic logarithm modulo nine and exhibit a failure
of an uncorrected character on associates.

Predict that one trit per oriented ideal and a signed expansion
on four progressions suffice for the exact raw prime-count trit
given the divisor rows. For the full small lines \(k=33,\ j=7\),
both signs and all admissible odd parameters, compare the
squarefree ideal sum and a grouped rational radical calculation
with direct FLINT labels. This exponent keeps both conductor
identities. Check every bounded split prime through 4096 for
opposite orientations and the character on conjugates. Plant
shared rational support and repeated factors with exponents
zero through three. Verify a predicted formula for merging the
orientations. A single failed character, incidence, prime or
grouping identity rejects the corresponding formula.

Test the progression projection on a short wrapped period for
every start, odd stride and prefix length. Bound support before
incidence even with the deep wheel and both input gcds, first
trying the [certified split prime](quadratic_line_visible.md)
as a nonzero orientation. If it vanishes, use a fixed residue
box of quartic generators instead. Compare the cost of an
explicit table with the previously priced response schedules.
Use one low-priority thread, small exact arithmetic, no target
powers, no new prediction holdout and no accelerator.

## A fixed trit on every surviving generator

Use \(t=\sqrt2,\ \epsilon=1+t,\ K=2^{83048208}\) and
\[
 A=2K^2-1,\qquad D=2(K+1)^2-1,\qquad
 d=K^2+(K+1)^2-c^2,\qquad \xi=A+td,\quad N=A^2-2d^2 .
\]
The input variable is \(c=\sigma-K-mX\) with \(X=K/2^{256}\).
At \(p=7,P\) choose \(t_p=3,133589736\), respectively.
For \(x=a+bt\) of norm coprime to \(p\), write
\[
 R_p(x)=\frac{a+bt_p}{a-bt_p}\pmod p,\qquad
 R_p(x)^{(p-1)/3}=
     \big(R_p(\epsilon)^{(p-1)/3}\big)^{L_p(x)} .
\]
The two bases on the right are 4 and 172297148, both of
order three. This specifies \(L_p\in\mathbb F_3\) by three
comparisons. Reversing the chosen root inverts both sides.
Both maps are additive on products, vanish on rational
units of these residue rings and send \(\epsilon\) to one.
The difference
\[
                 L((x))=L_7(x)-L_P(x)
\]
therefore kills the entire unit group
\(\{\pm\epsilon^j\}\). Since \(\mathbb Z[t]\) is norm
Euclidean, this defines a character of all ideals coprime to
\(7P\). The modulus \(7P=1355954047\) fits 31 bits.
Pullback to the real quartic field by relative ideal norm
has the same value on the [known generator](quadratic_line_ideal.md)
because \({\rm N}_{E/F}(1+K\theta^2+c\theta)=\epsilon\xi\).

Trial division through \(\lfloor\sqrt P\rfloor\) proves \(P\)
prime. Since \(2^{67}=1\bmod P\) and \(67\mid166096417\),
\(P\mid A\) and \(t_P=2^{34}\bmod P\) squares to two.
The replay checks that \(K^2+(K+1)^2\) is a nonsquare at
\(P\). Consequently \(P\nmid dN\) for every \(c\),
\(R_P(\xi)=-1\) and \(L_P(\xi)=0\).

At 7, \(K=1,\ A=1,\ d=5-c^2\bmod7\).
For \(c^2=1,2,4\) the ratios are \(2,4,5\), giving
\(L((\xi))=1,2,1\), respectively. At \(c=0\bmod7\),
\(49\mid N\) by the quartic expansion
\(N=-D^2+4(K^2+(K+1)^2)c^2-2c^4\).
Thus the needed inverse trit, extended by zero to this
known composite class, is
\[
 W(c)=1-[c=0]+[c=3]+[c=-3]\quad(\text{residues modulo }7).
\]
Its values are \(0,1,1,2,2,1,1\). The raw index and either
sign suffice to evaluate it.

The ordinary trit \((N^2-1)/3\bmod3\) vanishes at
\(c=\pm2\bmod9\), as \(K=1\bmod9\). The two exceptional
classes lift to every ternary precision by the simple roots
of \(N+1\). In particular, at \(c=2\bmod63\) the quartic
generator equals the unit square \((1+\theta)^2\bmod63\).
Any ideal character factoring through this ray group must
vanish there. The auxiliary prime \(P\) removes the unit
ambiguity of the local ratio at 7, including on these slots.

## From supplied rows to the raw answer

For a raw interval \(B\) the exact number of prime labels
modulo three is
\[
 -\sum_{(I,7P)=1}\mu_F(I)L(I)
                \sum_{i\in B,\ I\mid(\xi_i)} W(c_i).
\]
Here \(\mu_F\) is ideal Möbius. When \(7\mid c\) every
summand is zero without evaluating a singular local ratio
on \(\xi\). Otherwise expand over the subsets of the
distinct prime ideals of \((\xi)\). Each prime's trit
cancels over all choices of the other primes unless it
is the sole prime ideal present. An inert prime dividing
\(\xi\) would divide \(A,d\), impossible since \(p\mid A\)
makes 2 a square modulo that odd prime. Hence a sole
prime ideal gives a rational prime power. The
[target power exclusion](quadratic_line_middle.md)
forces exponent one. Conversely a prime gives exactly
\(W(c)L((\xi))=1\). These conclusions use neither input
gcd filter. An implementation on smaller instances must
check prime-power exceptions separately.

One can group even the rows sharing both conjugate prime
ideals. If \(p\mid A,N\), then \(p\mid d\), so both base
primes occur. The three nonempty subsets have signed
masses \(-1,-1,+1\), summing to \(-1\). Their trit
contributions sum to \(-u+u+0=0\) by conjugation.
At any other \(p\mid N\), reduction \(t=-A/d\bmod p\)
specifies a unique orientation. Thus use a squarefree
integer modulus \(q\), sign \(\mu(q)\), and add the
orientation trits only at \(p\nmid A\). For a supplied
root of \(N(c)=0\bmod q\), this scalar is fixed across
its progression. Computing it still requires the relevant
oriented generators or equivalent data.

For a progression in the raw index \(i=i_0+qz\), the
coefficient of \(z\) in \(c\) is \(-2Xq\), invertible
modulo seven. Evaluate the ordinary count, subtract the
subprogression for \(c=0\) and add those for \(c=3,-3\).
Each of the latter has step \(7q\). This uses at most
four [wrapped counts](quadratic_line_ideal.py) per
supplied row, each given by two floor sums. This also
applies to signed query combinations by linearity.
There is no list of previously sieved indices to look up.

## Remaining support

For squarefree \(q\) with \(r\) fully split prime factors
away from \(AD\), each of the \(2^r\) base orientations
has \(2^r\) ordinary roots in \(c\) by the
[quartic root table](quadratic_line_start.md).
If \(s\) primes have nonzero trit on either orientation,
the number of orientations with each of the two nonzero
total trits is
\[
        2^{r-s}\frac{2^s-(-1)^s}{3}.
\]
Indeed choosing a nonzero sign convolves the three counts
with \((0,1,1)\), preserving equality of the last two
and negating the difference between the first two.
Conjugates cancel in a sum over all orientations with equal
incidence. An individual label can select just one of them.

There are still **more than \(2^{124577208}\) distinct
integer norms** with a nonzero row below every target
square root, even discarding all primes through \(2^{36}\)
and those dividing \(AD\). Use the [certified prime](quadratic_line_visible.md)
\[
 q_0=184683593729=432239^2-2\cdot32764^2,\qquad
 L((432239+32764t))=2-1=1.
\]
Its conjugate has trit two. The prime avoids \(AD\).

Apply the [thin interval proof](quadratic_line_middle.md)
to \((T/q_0-H,T/q_0]\) with \(T=K^2,\ H=2^{124577416}\).
Both endpoints are positive and below \(2T\), which suffices
for the absolute error bounds. Exclude \(q_0\) as well.
The old reciprocal mass bound increases to at most
\(2.622+0.037727+0.28792+4/q_0<3\), using the
[two additional bands](quadratic_line_deep.md).
The old higher-degree tail already covers all odd nonsplit
prime ideals. Fewer than \(2^{39}\) prime ideals occur in
the sieve. Its order-63 expansion has fewer than \(2^{2464}\)
terms, and
\(2^{76+2464}T^{3/4}<2^{-100}H\).
The same squarefree tail therefore leaves over \(H/512\)
ideals. The earlier multiplicity bound uses only \(H\)
and the upper endpoint \(2T\). Removing the ideals with
100 or more prime factors costs below \(H/1024\) and each
remaining integer norm accounts for at most \(4^{99}\)
ideals. For each such norm append \(q_0\), choosing one of
its two orientations so the total trit is nonzero. The
result remains squarefree with norm at most \(T\).

This counts potential rows before testing incidence.
Even one bit per such integer streamed at 320 GB/s would
take over \(2^{124577141}\) years, exceeding the entire
[one-year budget](quadratic_line_deep.md). Computing the
weighted sum implicitly or starting from actual incidences
is outside this bound. The character removes high-precision
normalization on supplied rows. It gives no measured
reduction of the projected 252,934–253,125 T4-years for
direct testing including proof and independent replay.

## Checks and cost

Run the [one-core command](quadratic_line_supply.md) with
[quadratic_line_character.py](quadratic_line_character.py).
The local product checks covered 1,296 pairs at 7 and 81
pairs of cubic-class representatives at \(P\). The local
weight alone changed under multiplication by \(\epsilon\)
in every case. Both orientations were verified for 273
split primes through 4096 outside the conductor. Of 136
fully split primes, 87 gave nonzero trits. The formula
for the three counts passed for every \(0\le s\le r\le8\).

The 256 synthetic inputs included 144 instances with both
orientations and 464 repeated rational prime occurrences.
Grouping reduced 2,401 squarefree ideal rows to 1,519
rational rows with identical sums. All 16 small-line
labels agreed, including one prime, four gcd failures,
three excluded at 7 and one repeated factor among the
remaining inputs. The projection matched 13,056 direct
wrapped counts. These are exact controls on the stated
domains. No estimate of prime enrichment uses them.

The final low-priority M4 replay took 0.44 CPU seconds,
0.46 wall seconds and 68,861,952 bytes peak resident
memory. A preceding run took 0.45 CPU seconds. No training,
new prediction holdout, GPU, Colab or target-size powers.
