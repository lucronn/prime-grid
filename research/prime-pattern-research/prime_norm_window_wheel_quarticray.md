# Can fixed power witnesses and Jacobi signs reject a quartic early?

## Protocol · December 20, 2026

The [calendar floor](prime_norm_window_wheel_quarticfloor.md)
requires a different test or a different prime
rate for a large gain. A cheap prime-only sign
constraint that rejects almost all composites
could in principle change both. Check a restricted
claim before fitting predictors. Let \(y=c t^m\)
where \(c=(-2)^{a\bmod m}\), \(t=(-2)^{\lfloor a/m\rfloor}\)
and \(N=f_v(y)\). The putative prime data include
a distinguished root \(y\), its prescribed power
representation, small-modulus residues, fixed
polynomial Jacobi signs at \(t\), and a permissible
cycle type of the remaining cubic.

1. Test whether these finite data alone preclude
   prime moduli. Use a principal ideal of norm
   exactly \(N\), a narrow ray class and the
   splitting field of the quartic. Try to realize
   every cubic type allowed by the discriminant.
   Delimit the difference between a matching
   prime modulus and an actual prime on the
   sparse integer sequence. For signs with a
   fixed polynomial \(P\), check an explicit period
   using the norm of the reciprocal polynomial.
2. Freeze \(v=-5,1,5\), \(m=2,3,4\), \(a=12,\ldots,23\).
   Use the three signs at \(t+1,t-1,t^2+t+1\),
   the discriminant sign, and modulus 24. Skip
   ramified or nonunit cases with a recorded gcd.
   For each admissible composite seek a matching
   prime modulus through 65,536 for every possible
   cubic type. Iterate trial primes in order.
   Verify polynomial roots, signs by Euler powers
   and factor types by independent polynomial
   operations. Require every admissible composite
   class covered to pass this finite challenge.
   Count genuine toy primes separately and test
   a deliberately wrong discriminant sign.
3. Check the sign period at positive and negative
   inputs by direct integer Jacobi symbols. Include
   signed, even and odd powers and degree-one
   polynomials with the required square adjustment.
   Verify the norm identity as a polynomial resultant.
   No training, heuristic exclusion or untouched
   ranking labels. One low-priority M4 thread with a
   two CPU second target. No GPU or cloud.

### Stronger power control after the first comparison

All 113 demands had matching prime moduli when
the power root was an arbitrary field element.
Repeat the same bounded search with the extra
condition \(t'\in(-2)^e\langle4\rangle\bmod p\),
where \(e=\lfloor a/m\rfloor\). This guarantees
a signed power with the same exponent parity.
Verify membership independently by the order
of four and a direct recurrence for the accepted
residues. Keep the same upper limit and report
any misses. This is exploratory on the same labels.

The power control covered 112 of 113 demands.
The exception was \(v=-5,m=3,c=4\), signs
\((-1,+1,-1)\), full splitting and even
quotient exponent. Extend only that case up to
\(2^{20}\). Use the independent route through
the ordinary quartic and bijectivity of cubing
at \(p=17\bmod24\), stopping at the first match.
Retain the original cutoff failure.

## Result

Every admissible composite signature had a matching
prime modulus of every cubic type allowed by its
discriminant. Fixed polynomial signs even have an
explicit period on each tail. The finite-data
test supplies no guaranteed composite elimination
beyond its nonunit checks. Whether a signature
predicts the frequency of primes on the sparse
integer sequence is a different question.

### A principal ideal giving the exact symbols

Fix \(v\) in the [admitted quartic family](prime_norm_window_wheel_quarticprice.md)
and fix \(m\ge1\) and nonzero integer \(c\).
Write \(F(T)=f_v(cT^m)\). Let \(\alpha\) be
one root of \(f_v\), \(K=\mathbb Q(\alpha)\),
\(\beta^m=\alpha/c\), \(L=K(\beta)\) and
\(\xi=1/\beta\). The [rational scaling result](prime_norm_window_wheel_quarticorbit.md)
gives degree \(4m\). Although \(\beta\) may
have a denominator, \(\xi\) is integral, with
monic polynomial \(Q(X)=X^{4m}F(1/X)\).
For an integer \(t\) with \(N=F(t)>0\) odd,
\[
 J=(1-t\xi),\qquad
 N_{L/K}(1-t\xi)=1-ct^m/\alpha,\qquad
 N_{L/\mathbb Q}(1-t\xi)=F(t).
\]
Here the product of the four conjugates of
\(\alpha\) is one. In particular \(J\) has
absolute ideal norm exactly \(N\).

For any nonzero \(P\in\mathbb Z[T]\), set
\(b=2\lceil\deg(P)/2\rceil\) and
\(\delta=\xi^bP(1/\xi)\in\mathcal O_L\).
Since \(t\xi=1\bmod J\), the quadratic ideal
symbol of \(\delta\) at \(J\) equals the
ordinary Jacobi symbol \((P(t)/N)\).
Indeed the multiplier \(\xi^b\) is a unit
square there. For a rational integer at a prime
ideal over \(p\) with residue degree \(f\), the
residue symbol is the Legendre symbol raised
to \(f\). Multiplying with valuations reproduces
the rational Jacobi symbol including zeros.
No assertion about the index of a power basis
or the quotient ring being cyclic is needed.

### Periodicity of each test

If \(F\mid P\) in \(\mathbb Q[T]\), primitivity
of \(F\) gives the zero-symbol case for \(N>1\).
Otherwise \(\delta\ne0\) and
\[
 B_P=4|N_{L/\mathbb Q}\delta|
 =4|c|^{4(b-\deg P)}|\operatorname{Res}(F,P)|.
\]
The formula follows by multiplying over the
roots of \(F\). The quadratic extension obtained
by adjoining \(\sqrt\delta\) has finite conductor
dividing \((4\delta)\), by the discriminant of
\(X^2-\delta\) and the quadratic conductor formula.
If \(t'\equiv t\bmod B_P\), then \(1-t'\xi\)
and \(1-t\xi\) are congruent modulo \(4\delta\).
Their divisibility at primes above \(\delta\)
therefore agrees. If both are units at this
modulus and the real signs agree, the quotient
is locally one modulo \(4\delta\) with positive
real signs. The generators give the same narrow
ray class and the symbols agree. The prime-researcher
agent also checked this via quadratic reciprocity.

Every root of \(f_v\) has absolute value below
nine since at radius nine the leading term already
exceeds the sum of the absolute lower terms,
and their ratios decrease. Thus each real sign
is constant on either tail \(|t|\ge9\). For
\(m\ge2\) even \(|t|\ge3\) suffices. In particular,
writing \(B_P=2^u B_{\rm odd}\), for \(t=(-2)^e\)
and \(e\ge\max(u,4)\) a period in \(e\) is
\(\operatorname{lcm}(2,\operatorname{ord}_{B_{\rm odd}}(-2))\),
using order one at modulus one. This need not be
the shortest period or a small one. The argument
requires fixed polynomial data.

### How much does the remaining cubic determine?

Let \(A\) be the quartic splitting field. Then
\(\operatorname{Gal}(A/K)=S_3\). In fact
\(\operatorname{Gal}(AL/L)=S_3\) for every
fixed \(m,c\) above. To see this, the earlier
rational-scaling proof excludes rational multiples
of prime powers for \(\alpha\) in \(K\). Neither
sign of \(\alpha/c\) becomes square in \(A\),
since the unique quadratic subextension over
\(K\) is \(K(\sqrt{\Delta_v})\), with rational
quartic discriminant \(\Delta_v\). A cube root
in the normal extension \(A/K\) would force
\(\zeta_3\in A\), impossible since the only
quadratic subfield over the rationals is real.
A prime degree at least five cannot divide six.
The exceptional negative four times a fourth
power would make \(-\alpha/c\) square. Binomial
irreducibility gives \([AL:A]=m=[L:K]\).
This proves the assertion.

Take a finite set of tested polynomials and a
fixed rational modulus \(M\). For the following
prime-modulus assertion take \(J\) coprime to
the test conductors, \(M\), the relevant
discriminants and denominators. A common narrow
ray class field over \(L\) can include the
quadratic fields of the signs, the cyclotomic
extension for \(M\) and \(L(\sqrt{\Delta_v})\).
The Artin element of \(J\) records the symbols,
\(N\bmod M\) and the sign of the permutation
of the other three roots. Its intersection field
with \(AL\) is exactly \(L(\sqrt{\Delta_v})\):
an abelian quotient of \(S_3\) has order at most
two. Therefore every permutation with that sign
is compatible in the compositum. The positive
sign permits either identity or a three-cycle.
The negative sign requires a transposition.

Chebotarev over \(L\) gives infinitely many prime
ideals with each such conjugacy class. Degree
greater than one contributes zero density by
norm, so there are degree-one choices with norm
a rational prime \(p\). Outside finitely many
bad primes the residue of \(\beta\) gives a root
\(t'\) modulo \(p\) with \(p\mid F(t')\).
A CRT representative can also match \(t\bmod M\).
The Artin conditions give \(p=N\bmod M\),
all the tested signs and the requested remaining
cubic type. This uses the agent's degree-one
prime alternative and the joint field calculation.

The conclusion concerns finite prime-modulus
observations. It does **not** assert \(p=F(t')\)
as integers, prescribe the exact size of \(p\),
or force \(t'\) to lie in the full changing
subgroup generated by \(-2\) modulo \(p\).
No distribution of primes among the actual
candidate integers follows from Chebotarev here.

### Finite falsification and cost

The [replay](prime_norm_window_wheel_quarticray.py)
checked 108 norm identities on 36 distinct toy
labels. FLINT classified two as prime, at
\((v,a)=(-5,15),(1,18)\). The other 34
were composite. Of the 108 representations,
32 had a nonunit gcd with the stated bad
modulus. The gcd histogram was 5 ten times,
11 eight times, 13 five times, 91 three times,
77 twice, and 241, 361, 337 and 385 once each.
All are proper divisors in these cases. The
remaining six prime and 70 composite representations
gave 228 periodicity checks, 87 on the positive
tail and 141 on the negative one, all equal.

The 70 composite cases requested 27 transpositions,
43 identities and 43 three-cycles. All 113 had
matching prime moduli through 10,529, covering
94 distinct requests after grouping equal signatures.
The scan checked 1,849 trial-prime cases. At 739
cases with a root the independent factor-degree
and polynomial gcd checks agreed and rejected
the opposite discriminant sign. For example,
\(v=-5,m=2,a=12,t=64\) gives
\(N=281406173347841\). The matching modulus
113 and representative 2032 reproduce the
residues modulo 24, the three signs \(+,-,-\)
and a transposition.

The additional power condition split some requests.
For \(e=\lfloor a/m\rfloor\), testing membership
in \((-2)^e\langle4\rangle\) ensures another
signed power of the required exponent parity
exists. Its exponent may be increased by full
periods so the residue modulo 24 also agrees.
A second check followed the literal recurrence.
The first 9,712 prime cases covered 112 of 113
requests through 65,536. For the exception
\(v=-5,m=3,c=4,a=20\), full splitting and signs
\(-,+,-\), an ordinary quartic scan followed by
unique cube roots at \(p=2\bmod3\) found
\(p=110321,\ t'=10054\bmod p,\ y'=88913\bmod p\).
The cutoff miss did not survive this extension.

The candidate list, full-path prices, independent
proof and replay costs of the [staggered queue](prime_norm_window_wheel_quarticfifo.md)
receive no credit from these checks. The conditional
scale remains about 138,000 years at .50. No
qualifying prime or empirically validated ranking
gain. A next test is to bound what a finite
collection of **growing** power witnesses can
tell us about sign classes on a fixed physical
strip, including their actual support after TF17.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticray.py
~~~

Four runs including an initial request-grouping
error, the original search, the power control
and its extension used 1.36 CPU and 1.45 wall
seconds on one low-priority M4 thread. Peak RSS
41,975,808 bytes. No GPU or cloud.
