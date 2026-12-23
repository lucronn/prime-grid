# A real norm and three simultaneous singleton tests

## Protocol · 2026-12-18

Use the [one-direction observable](quadratic_one_direction.md).
For the third quadratic intermediate field of
\(\mathbb Q(\zeta_{16})/\mathbb Q(\sqrt2)\)
test the proposed real form
\[
 Q_+=a^2+2b^2-2(i^2+j^2),\qquad
 d=2ab-i^2-2ij+j^2 .
\]
Unlike the two definite fields it has infinitely
many representations before reduction. Prove the
unit subgroup index, give explicit inequalities for
both embeddings, fix signs and conjugation, and
test that eight neighboring unit translates remove
every duplicate. Compare exact integer inequalities
with the ideal allocation formula and a wider
translate search. A single missing or duplicated
orbit rejects the proposed normalization.

Take every \(A=7\bmod8\) through 255,
\(0<d<A/\sqrt2,\ 8\mid d,\ (A,d)=1\).
Keep all signed points before normalizing, including
those with nonprimitive coordinates. Check the two
existing definite counts directly on the same
population. Count the failures after one, two and
three singleton requirements. Find a small false
hit shared by the two definite fields with a squared
prime \(15\bmod16\), extending the integer search
if needed. Validate the local Dirichlet convolution
on all four classes through exponent 12. Test the
suggested thin slice \(i=b\) where the other two
coordinates solve a Pell equation. Estimate target
acquisition, duplicate removal, slope screening,
any loss of primes and the price of proof and replay.
Use tiny one-thread controls, with no new holdout
or full-size powers.

### Refinement before measurement

Also test prime-researcher's open rectangle with
the two overlapping strips removed by exact
quadratic inequalities. After fixing the sign
at the first embedding, predict at most two
representatives per ideal and exactly one in the
reduced region. Normalize by conjugation only at
the end. Independently identify equal ideals by
direct division and check both neighbors and the
wider translate range on each orbit. Include
the predicted two-field alias \((1439,816)\)
by a separate fixed-label enumeration.
Try the further half-count reduction by minimum
absolute first log with positive first \(u,v\).
Compare against all independently divided orbits,
checking the \(\sqrt2\) and \(1+\sqrt2\) cuts.

### Refinement after the small ideal check

The exact box tests passed. Cross-check the half
domain using only the proposed linear cones. For
\(K_0=2^{83048208}\) take \(a=2K_0+1,j=K_0+1\),
\(i=b\) in \([-K_0/4,-K_0/8)\). Include the opposite
sign branch. Count exact dyadic classes and test
the odd split wheel for a local obstruction without
building the target. Verify the cone and progression
identities on small powers from 8 through 15.

For a general rational rotation of \((b,v)\) to
\((i,j)\), test whether the first coordinate reduces
to a Pell norm and the label to a quadratic with
odd leading coefficient after clearing denominators.
Check every coprime Pythagorean pair with hypotenuse
through 65 and dyadic moduli through \(2^8\),
including roots of nonunit discriminant. Bound
the number of true hits at the actual uniform
spacing even if all eligible points are free and
all attempts use correlated slopes. Estimate the
threshold on rotation height and permitted adaptive
choice, and distinguish this from a new law which
deliberately generates its own spacings.

### Strengthening before the Pell tests

Try removing the height restriction entirely.
On a Pell slice \(a^2-2v^2=A\), bound the number
of \((i,j)\) by the divisor count at \(b^2+v^2\)
and average that count via the hyperbola method.
For general fixed \(a\), replace \(v^2\) by the
signed integer \((a^2-A)/2\). Verify the local
root sum majorant for prime powers, including
nonunits and the dyadic prime. For the Mersenne
coordinate use a sharper divisor bound with
exponent \(1/50\) and the fact that all full
order primes occupy only two classes of the order
progression modulo four. Check the odd-power
exponent charge and the sorted-prime penalty by
integer inequalities and small controls. Target
an unconditional probability below \(2^{-20000}\)
of even one Pell-slice record over the full block,
including arbitrary rotations. Check that signed
and repeated coordinates, height, gcd rejection
and the placement of the discrete slopes do not
invalidate the estimate.

## A finite real region

Write \(t=\sqrt2,\ K=\mathbb Q(t),\ \epsilon=1+t\),
\(\theta=\sqrt{2+t},\ \theta'=\sqrt{2-t}\).
The real extension \(E=K(\theta)\) has automorphism
\(\sigma\theta=\theta'=(t-1)\theta\), and
\(\tau=\sigma^2\) negates \(\theta\) over \(K\).
For \(u=a+tb,\ v=i+(t-1)j\) the identity is
\[
 (u+\theta v)(u-\theta v)=Q_++td.
\]
The label is the negative of the alternate definite
label with the same four entries. For \(A=7\bmod8\)
and even \(d\), \(a\) is odd and \(i,j\) have the
same parity. Reducing \(Q_+\) modulo eight now
forces all four odd.

The polynomial \(x^4-4x^2+2\) is Eisenstein at two,
with discriminant \(2^{11}\), giving the full ring
\(\mathcal O_E=\mathcal O_K[\theta]\).
The Minkowski bound is below 4.25. Two is totally
ramified and principal via \(\theta\), and three
is inert already in \(K\). Hence the class number
is one. The units \(1+\theta,1+\theta'\) have
relative norms \(-\epsilon,\epsilon^{-1}\), which
generate the full unit group of \(K\). Thus each
ideal allocation above \((\alpha)=(A+td)\) has a
generator of exact relative norm \(\alpha\).

### Reducing the relative units

Let \(\eta=(1+\theta)/(1-\theta)\) and
\(\nu=\sigma\eta\). Use the two embeddings with
positive \(\theta_1=\theta,\theta_2=\theta'\),
writing subscripts for their values. For a generator
\(\gamma=u+\theta v\) let
\(\ell_j=\log(|\gamma_j|/\sqrt{\alpha_j})\).
Multiplication by the two units translates the pair
by the orthogonal vectors
\[
 (x,y),\quad (y,-x),\qquad
 x=\log\frac{\theta+1}{\theta-1},\quad
 y=\log\frac{1+\theta'}{1-\theta'}.
\]
Here \(y>x>0\). Rounding the two coordinates in
that basis puts the logs in the square of radius
\(H=(x+y)/2\) in sup norm. Set \(c=(y-x)/2\).
Using \(\theta\theta'=t\) gives
\[
 \cosh^2 H=4+2t,\qquad \cosh^2 c=4-2t,\qquad
 u_j^2=\alpha_j\cosh^2\ell_j .
\]
At \(\alpha=1\) a reduced norm-one unit must have
\(1\le |u_j|\le\theta+\theta'<2t\) at both places.
The integer possibilities are \(\pm1,\pm2,\pm t\).
The last two pairs would give absolute norm of
\(v^2\) equal to \(9/2\) or \(1/2\), impossible.
Hence the full norm-one subgroup is exactly
\(\{\pm\eta^m\nu^n:m,n\in\mathbb Z\}\).

For odd \(\alpha\), equality at \(H\) or \(c\)
would give a square at odd valuation three at
the prime over two. Thus use open inequalities.
Fix the overall sign by \(u_1>0\). In the box
\(|\ell_j|<H\) two associates differ by a
translation with \(m^2+n^2<4\), since the squared
distance is below \(8H^2<4(x^2+y^2)\).
A diagonal neighbor has displacement \(2H\)
on one coordinate, impossible. At most two
representatives remain. Remove a point if either
positive generator can be subtracted inside
the box. The two removed regions are
\(\ell_1>-c,\ell_2>c\) and
\(\ell_1>c,\ell_2<c\). The remainder gives
one point per ideal by exact sign and square
comparisons.

### Four cones for the normalized count

For one point per conjugate pair instead, take
\(\ell_1>0\) and minimize \(|\ell_1|\) among
the associates and conjugates in the box.
Conjugation negates both logs. Subtracting
\((x,y)\) when \(\ell_2>c\) improves the first
magnitude precisely for \(\ell_1>x/2\).
Subtracting \((y,-x)\) when \(\ell_2<c\)
improves it precisely for \(\ell_1>y/2\),
which already guarantees \(\ell_1>c\).
Here \(\cosh^2(x/2)=t,\ \cosh^2(y/2)=1+t\).
Equality is excluded by odd valuation or the
negative conjugate, and \(v=0\) would make
\(\alpha\) a square. Since
\(\tanh\ell_j=\theta_j v_j/u_j\), these tests
become just two alternatives for \(r_j=v_j/u_j\),
with \(u_1>0\):
\[
 \begin{array}{ll}
 0<r_1<1/(2+t),       &-\epsilon/2<r_2<\epsilon/2,\\
 1/(2+t)<r_1<t-1,     &-\epsilon/2<r_2<1/2.
 \end{array}
\]
Split each by the sign of \(u_2\). This gives four
systems of real **linear** inequalities independent
of the requested label. On \(d\ge0\),
\(u_1^2<\epsilon\alpha_1,\ u_2^2<(4+2t)\alpha_2\)
give \(a^2+2b^2<(5+3t)A/2\),
\(i^2+j^2<(3+3t)A/4\). For enumerating the whole
initial box the weaker bounds \(7A,3A\) suffice.
No transcendental comparison or regulator is needed.

## Combining the three counts

Take \((A,d)=1,\ 8\mid d,\ 0<d<A/t\).
Each rational prime of \(N=A^2-2d^2\) splits
in \(K\) and occurs at just one prime of \(\alpha\).
Classes 1, 7, 9 and 15 modulo 16 exhaust them.
Class 1 splits in all three quadratic extensions
inside \(\mathbb Q(\zeta_{16})\), and the remaining
classes in just one each. In the order original,
alternate and real the additional split classes
are respectively 9, 7 and 15. The normalized
counts are
\[
 C_j=\tfrac12\prod_{p^e\parallel N}
 \begin{cases}
 e+1 & p\text{ split in extension }j,\\
 [2\mid e]& p\text{ inert there}.
 \end{cases}
\]
The [ideal argument](quadratic_one_direction.md)
gives the same parity in all three. Positivity
of the first two already forces positivity of
the third, since every odd exponent must then
lie in class 1. If the first two counts are one,
then \(N=pw^2\) with \(p=1\bmod16\) prime,
and every prime of \(w\) in class 15. In this case
\(C_3=\prod_{q\mid w}(2v_q(w)+1)\). Thus three
singletons are **equivalent to primality** under
these hypotheses, even at small sizes. A single
available witness from either definite field
already permits the ordinary primitive gcd test
on a singleton.

For an alternative derivation let \(r_j=2C_j\)
denote unnormalized ideal counts, extended
multiplicatively to odd ideals, and write
\(\chi_j\) for the quadratic characters, with
\(\chi_3=\chi_1\chi_2\). For a prime ideal let
\(X,Y\) be the first two character signs. Then
\[
 \sum_{e\ge0}r_1(\mathfrak p^e)r_2(\mathfrak p^e)z^e
 =\frac{1-XYz^2}{(1-z)(1-Xz)(1-Yz)(1-XYz)} .
\]
Multiply the two geometric sums locally or check
the four signs separately. Multiplying this series
by \((1-Xz)(1-Yz)/(1-XYz^2)\) gives the third.
Globally this requires coefficients at proper
ideal divisors, which generally leave the chosen
first-coordinate slice. The same two counts can
occur at a prime or a composite.

## Which real points can be generated cheaply?

### A long dyadic line killed by the wheel

For \(K_0=2^{83048208}\) we have \(A=2K_0^2-1\).
Take \(a=2K_0+1,\ j=K_0+1,\ i=b\) and
\(-K_0/4\le b<-K_0/8\). Then \(a^2-2j^2=A\),
and \(d=2K_0 b-b^2+(K_0+1)^2\) is positive and
strictly increasing. Direct substitution gives
\(0<r_1<1/(2+t)\), \(-\epsilon/2<r_2<0\),
the latter lower inequality reducing to \(b<-1\).
For \(h=55365475\) take \(b=1+2^{h-1}\bmod2^h\).
Then \(d=2^h\bmod2^{h+1}\), leaving
\(2^{27682730}\) distinct labels even at exact
valuation. But
\[
 d=K_0^2+(K_0+1)^2-(b-K_0)^2
\]
cannot vanish modulo seven, since \(K_0=1\bmod7\)
and five is a nonsquare. Changing both plus ones
to minus ones fails at 23. Both are wheel primes.
The full dyadic intermediate should be skipped.

### Every rational rotation of a Pell slice

For coprime \(r,s\) with \(r^2+s^2=q^2\), put
\(qi=rb+sv,\ qj=-sb+rv\). Reflections can use
the opposite sign of \(v\). Then \(a^2-2v^2=A\),
and integer coordinates force rational \(v\)
to be an integer since its square is integral.
Writing \(C=r^2-2rs-s^2,\ M=r^2+2rs-s^2\),
\(D=aq^2-Mv\), we obtain
\[
 Cq^2d=D^2+C^2 v^2-(Cb-D)^2 .
\]
Both \(C,M\) are odd. For the odd \(a,v\) here
the discriminant term is odd, so divisibility by
\(2^h\) leaves at most four classes of \(b\).
For arbitrary discriminant there are at most
\(2^{\lfloor h/2\rfloor+1}\) by removing its
square power of two, including the zero case.

In fact **all** heights of rotation can be combined.
First fix any allowed odd \(a\), put \(c_0=(a^2-A)/2\),
and \(U=2^{83048210}\). Then \(c_0=1\bmod4\),
\(|b|<U\), and \(0<i^2+j^2=b^2+c_0<U^2\).
Let \(\rho(q)\) count roots of \(b^2=-c_0\bmod q\).
Counting all signed sum-of-two-squares pairs and
using the divisor hyperbola gives
\[
 \#(b,i,j)
 \le 8\sum_{q\le U}\rho(q)(2U/q+1)
 \le24U\sum_{q\le U}\rho(q)/q .
\]
At an odd prime, for \(e\le v_p(c_0)\) the root
count is \(p^{\lfloor e/2\rfloor}\). Above that
range it is zero at odd valuation or at most
\(2p^l\) at valuation \(2l\). Thus the sum of
\(\rho(p^e)/p^e\) over \(e>0\) is at most
\(2/(p-1)\). At two only the first term survives.
Extending each local sum to infinity gives
\[
 \sum_{q\le U}\rho(q)/q\le
 \prod_{p\le U}(1+2/(p-1))
 \le\prod_{p\le U}(1-1/p)^{-2}.
\]
The [explicit product bound](probe.md) gives
\(\prod_{p\le U}(1-1/p)^{-1}<1.783\log U<2^{27}\).
With \(24\cdot2^{54}<2^{59}\) this yields fewer
than \(2^{83048269}\) records at any one \(a\).
For each record and each of the \(2^{24}\) slots,
at most one \(\beta\) realizes its label. There are
more than \(2^{86502886}\) accepted spacings.
Thus the probability of **any** hit at a prescribed
\(a\) is below \(2^{-3454593}\), including composites.

### Divisor budget at this Mersenne coordinate

Use \(n=166096417\). The part of \(A\) on proper
orders has fewer than 2,750,535 bits by the
[order calculation](quadratic_dyadic_choice.md).
This includes prime powers because the quotient
of exponents on passing to \(n\) has prime factors
only 67, 751 and 3301, all below the wheel.
Each occurrence of a proper-order prime costs
more than 25 bits and at most doubles the divisor
count.

A full-order prime is \(1+2nk\) with \(k=0,3\bmod4\),
since it splits for two and \(n=1\bmod4\).
The \(j\)-th such prime is at least \(4nj\).
For any such prime \(p^{1/50}>3/2\), so after
the first occurrence each successive divisor
multiplier \((e+1)/e\) is paid for by \(p^{1/50}\).
Charging the first occurrence the same way leaves
a log penalty at most
\[
 \frac{1}{50\log 2}\sum_{j\le J}\log(J/j)
 \le\frac{J}{50\log 2},\qquad J=2^{50}/(4n)
\]
by the decreasing integral. Combining these gives
\[
 \log_2\tau(A)<
 \frac{n+2750535+J/\log2}{50}<3426000 .
\]
This also covers repeated large factors without
assuming squarefreeness.

There are at most \(\tau(A)\) ideals of norm
\(A\) in \(K\). For \(a^2-2v^2=A\) in the
initial box, \(|a|\le\sqrt{7A}, |v|<\sqrt{3A}\),
so both conjugate magnitudes are below \(6\sqrt A\)
and above \(\sqrt A/6\). The generators of each
ideal with this norm differ by \(\pm\epsilon^{2k}\).
A ratio of 36 allows at most three exponents per
sign, since \(\epsilon^6>36\). Thus fewer than
\(2^{3426003}\) first coordinates arise. A union
bound gives
\[
 \Pr(\text{any Pell-slice record anywhere in the block})
                 <2^{-28590}.
\]
This includes arbitrary rotations, ties and
adaptive selection within the entire union. It
holds for the uniform accepted spacing. A strategy
constructing its own spacings would need new
supply, screening and probability estimates.

## Controls and price

The [replay](quadratic_real_companion.py) examined
43,024 positive-\(a\) trials through 255. After sign
there were 910 points in the box at 186 labels,
with 242 normalized records. Direct division and
22,750 translations agreed on each orbit. The
linear cones and the two square tests agreed.
The 295 eligible labels included 122 primes.
The successive false singleton counts were 13,
one and zero. At \(A=199,d=32\) the composite
37,553 has counts \((1,1,3)\). At \(A=1439,d=816\)
a separate 8,632 trials and 300 translations
gave \((1,1,3)\) at \(769\cdot31^2\), confirming
the prime-researcher example. There were 52 local
series checks, 8,160 dyadic line checks, 187,680
rotation checks and 4,018 prime-power root sums.
The final single-thread M4 run used 0.58 CPU seconds,
0.61 wall seconds and 59,015,168 bytes peak.

On the [target law](quadratic_dyadic_choice.md)
even the first parity pass has block loss below
\(4\cdot10^{-8}\). A third pass improves the
singleton decision only at the shared class-15
squares. A record with coordinates needs just
one gcd at a proposed singleton. Three complete
label-only passes sharing the one-year selection
allowance equally would get 77.74541 days each
or about 0.40038 seconds per slot per pass, before
the two already reserved proof paths. The real
form offers an alternate coefficient calculation
with four cones. The Pell subset has negligible
coverage, and the unrestricted generation cost
is still open.
