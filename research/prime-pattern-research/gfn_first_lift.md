# The first signs above the known generalized Fermat root

## Protocol before numerical checks · December 21, 2026

Fix \(A=2^a=2L\ge8,\ 16\mid B,\ 3\nmid B,\ N=1+B^L,\ M=N-1\).
At prime N take \(z^2=B^{-1}\). Inversion and negation leave
\(\chi(1-z^e)\) unchanged at odd e by the known
[binomial signs](gfn_cm_trace.md#a-physical-obstruction-and-its-limit).
Use the representatives \(1\le e<A,\ e=1\bmod4\).
A cheap formula for one of these signs could fix a checkpoint
one step earlier than the known orientation. A negative product
would force some negative sign on this entire sheet.

* Predict the individual trace formula below, and that the product
  over all representatives equals \(2^{M/(4A)}\). Check both
  separately on every certified prime. Recover z using the actual
  base-three power and its oriented square. Check the series and
  its pair cancellation, plus the equivalence of all four choices
  of representatives. Require independent binary Jacobi checks
  on the first prime per orientation class in each panel.
* Use \(B=16d,\ d=6i\pm1\), retaining d with exponent gcd one.
  For \(L=4,8,16,32\) use respectively i from 1–1,024,
  1,025–2,048, 2,049–3,072 and 3,073–4,096.
  Divide each pool by the same trial primes through 4,095.
  Require certified prime or composite labels on every survivor.
  Use Euler failure or full factored predecessor witnesses,
  keeping any inconclusive inputs separate. Report all outcomes.
* Test whether the literal first sign on three, or the total
  parity, is a function of \(B\bmod 8A\) and the oriented
  exponent at fixed L. One pair of primes with identical
  data and opposite answers refutes such a rule on that panel.
  In particular \(8A\) keeps the complete first-level aggregate
  unit symbol data from the dyadic series at this valuation.
  Use the last two L as transfer controls. Check whether a
  negative total is necessary for a negative first lift and
  whether all-positive sheets occur. No model fitting, holdout
  enrichment estimate, or inference about target frequencies.
* Compare to one final square and an exact endpoint check from
  that same checkpoint, plus proof, verification and costs of
  delivering the signs. Credit only proven exclusions that beat
  that baseline. Run on one priority-19 M4 thread with no GPU.

## One missing bit per sign

Let \(p=N\) be prime. Put \(K=\mathbb Q(\xi)\),
\(T=\mathbb Q(\zeta)\) for compatible primitive roots of orders
A and \(2A\), with \(\zeta^2=\xi\). At the ideal of \(1-B\xi\)
in K we have \(\xi=B^{-1}\) in the residue field. This prime
splits in T with the two choices of image \(z,-z\) for \(\zeta\).
Both are squares because \(4A\mid M\). For odd e the
[quadratic symbol](character.md#why-every-supported-character-cancels)
of \(1-B^{-e}\) is positive. Hence
\(\chi(1-z^e)=\chi(1+z^e)=\chi(1-z^{-e})\).

For any odd e let \(S_e\in\mu_{2A}\) be the product of the two
oriented \(2A\)-th power residue symbols of \(1-\zeta^e\)
above this ideal. Put \(t=M/(2A)\). Expressing both outputs
in the first embedding requires applying the automorphism of
exponent \(1+A\) to the second output. Therefore
\[
 S_e\bmod p=(1-z^e)^t(1+z^e)^{(1+A)t}
    =(1-B^{-e})^t\chi(1-z^e).
\]
The [upper-unit formula](gfn_upper_unit.md#absolute-formula-by-lifting-the-local-pairing)
evaluates \(S_e=\zeta^{c_e}\) with
\[
 c_e=-\frac{e}{4}\sum_{k\ge1}
     (-1)^{\lfloor (k e^{-1}\bmod A)/L\rfloor}\frac{B^k}{k}
       \pmod {2A}.
\]
To see the transport, apply the automorphism of exponent e
to the uniformizer formula with denominator
\(1-B\xi^{e^{-1}}\). Its log series in the trace uses
\(\xi^{k e^{-1}}\). The trace against
\(\xi/(1-\xi)=-\tfrac12\sum_{j=0}^{L-1}\xi^{-j}\)
picks the indicated sign. The automorphism multiplies the
output index by e. In particular \(4\mid c_e\), so
\[
 \boxed{\ \chi(1-z^e)= B^{-c_e/2}(1-B^{-e})^{-t}\pmod p.\ }
\]
The first factor is a cheap rotation. The second is a
\(2A\)-th power **symbol**, evaluated here by a power of
nearly full bit length. Its square already follows from
\(c_e\). The missing bit is exactly the sign being sought.
For each k the coefficient has valuation at least
\(4k-v_2(k)-2\). A change of B by \(8A\) preserves the
index by expansion, or by the 2-adic log difference in
each term, since \(4(k-1)\ge v_2(k)\). At \(a=24\)
k through seven suffice, since \(4k-v_2(k)-2\ge27\)
for all \(k\ge8\).

This covers the actual checkpoint on literal three. Take
\(\epsilon=B\bmod3\) in \(\{1,-1\}\) and
\(h=(3^{A/4}-1)/A\), which is odd. The
[orientation formula](gfn_rotated_signs.md#prime-orientation-and-operational-checks)
gives
\[
 w=3^t,\quad w^2=B^{-e_0},\qquad
 e_0=h+(A/2){\bf1}_{\epsilon=1}\pmod A .
\]
Either root gives the same sign for \(1-w\). All necessary
indices for the formula are determined before testing.

## Parity of the complete first lift

Let \(J=\{e:1\le e<A,\ e=1\bmod4\}\), one representative
per orbit under inversion and negation of primitive roots.
For every prime in scope,
\[
 \boxed{\quad\prod_{e\in J}\chi(1-z^e)=2^{M/(4A)}\pmod p.\quad}
\]
In particular \(2^{M/(2A)}=1\) and a negative right side gives
at least one negative first-lift sign. A positive value allows
any even number of negatives as far as parity alone is concerned.

Indeed \(\sum_{e\in J} c_e=0\bmod 2A\) term by term.
For \(r=v_2(k)\le a-3\), put \(\delta=L/2^r\).
This is a multiple of four. Pair e with \(e+\delta\)
within each block of length \(2\delta\). Their inverse
indices times k differ by L modulo A since
\[
 k\big((e+\delta)^{-1}-e^{-1}\big)
   =-k\delta/(e(e+\delta))\pmod A .
\]
The signs in the summand are opposite. The two weighted
indices therefore sum to \(\pm\delta\), giving valuation
at least \(a-1-r+4k-r-2\ge a+1\) after multiplication.
For \(r\ge a-2\) the coefficient by itself vanishes at
this precision since \(4\cdot2^{a-2}-(a-2)-2\ge a+1\).
The product of the S symbols is thus one.

The elements \(\xi^e,\ e\in J\) are precisely the roots of
\(X^{A/4}-i\) for \(i=\xi^{A/4}\).
The lower product equals \(1-i\). Its t-th power is
\((-2i)^{t/2}=2^{t/2}\) since \(8\mid t\).
The product of signs is its reciprocal, which agrees with
the value itself because the product lies in \(\{1,-1\}\).
This proof uses the actual principal ideal, independently
of any conjecture on the distribution of candidate primes.

## Comparison primes with literal three

Fix the Frobenius data of an actual marked prime as above in
any finite abelian extension of K, enlarged to include all
\(\sqrt{1-\xi^e}\) and \(\mu_{16A}\). Also fix any finite
list of cyclotomic data and rational radical actions for **odd**
rational primes, including that on \(3^{1/(2A)}\).
Use extensions unramified at the prime in question and
compatible choices of Frobenius. More generally any jointly
attainable choices with the same lower signs, congruence and
three projection suffice. At degree-one comparison primes
of T of rational norm q, take z to be the marked image of
\(\zeta\). The base-three power \(3^{(q-1)/(2A)}\) is then
the prescribed power of z, including its choice of lift.

**All \(2^{A/4}\) first-lift sign vectors occur** at infinitely
many comparison primes with these data. If one also fixes
arbitrary rational radicals of two, every pattern of the
same parity as the original still occurs. Exactly that
parity remains when the data include \(2^{1/(4A)}\) and
the abelian character for the product of the S symbols.
The abelian data alone may already include \(2^{1/(2A)}\),
since \(\sqrt 2\in K\) and \(\mu_A\subset K\).
The comparison result keeps the integer three literal.
The marked image of \(\xi\) need not be \(B^{-1}\) as an
integer residue at q. This leaves room for a formula using
the exact small B and \(q=1+B^L\).

### The lower square classes

Write \(C=\mathbb Q(\mu_\infty)\) and let D be C with all
positive rational prime radicals adjoined, first excluding
two. For a nonempty \(I\subseteq J\) put
\[
 \alpha_I=\prod_{e\in I}(1-\zeta^e),\qquad
 \beta_I=\prod_{e\in I}(1-\xi^e).
\]
Then \(\sqrt{\beta_I}\notin D\). Even after including
all radicals of two this holds for every proper nonempty I.

First the \(\beta_{\{e\}}\) are independent square classes in the
dyadic cyclotomic tower by the [odd-index argument](prime_norm_window_wheel_binomialsign.md#independent-prime-signs).
The representatives in J choose one exponent from each
inverse pair modulo A. Changing a representative by inversion
multiplies the element by a root of unity, a square in that tower.
In brief, the kernel over the binary field is invariant under
a transitive 2-group, so any nonzero kernel would contain
the all-ones vector by orbit counting. Its product is
\(1-i\), whose square is \(-2i\). A square root of this product
in the tower would give a fourth root of two in an abelian
extension of the rationals, impossible since the positive
root generates a nonnormal quartic field. The same independence
holds in C. If \(\sqrt{\beta_I}\in C\), then the abelian
field \(K(\sqrt{\beta_I})\) is unramified outside two by
the support of these units, hence lies in the dyadic tower
by the conductor theorem for abelian fields.

Next, every quadratic subextension of D over C has the form
\(C(\sqrt[4]{Q})\), Q a squarefree product of the permitted
primes. Indeed for any finite set of them the classes of
their positive square roots are independent modulo squares
in C. Otherwise C would contain the positive fourth root of
some squarefree \(Q>1\), again impossible by nonnormality.
For a finite common radical exponent \(2n\), the abelian
Kummer group injecting into a product of copies of \(\mu_n\)
therefore has every quadratic character generated by those
fourth roots when n is even. Explicitly, its 2-part has at
most as many generators as there are primes, and the fourth
roots already exhibit that many independent quadratic
characters. Odd n gives odd degree. Taking the union proves
the assertion.

Suppose now \(\sqrt{\beta_I}\in D\). There is a squarefree Q
as above with \(u^2=\beta_I/\sqrt Q\) for some \(u\in C\),
allowing \(Q=1\). If Q has an odd prime factor, take
\(\rho\in\operatorname{Gal}(C/T)\) negating \(\sqrt Q\).
Such an automorphism exists by ramification. Thus
\(\rho u/u=\pm i\), whereas \(\bar u/u\) lies in T because
its square is a product of factors \(-\xi^{-e}\). Commuting
complex conjugation with \(\rho\) on u now gives opposite
answers, impossible in C. If \(Q=1\), independence already
excludes I. If \(Q=2\), the class of \(\sqrt2\) in C is that
of \(1-i=\beta_J\), leaving only \(I=J\).

### Preserving all specified actions

For every I just shown independent, choose an automorphism
\(\sigma\) of the algebraic closure fixing D and negating
\(\sqrt{\beta_I}\). Choose \(\tau\) over K sending
\(\zeta\) to \(-\zeta\). Then
\[
 \tau\sqrt{\alpha_I}=\pm\sqrt{\beta_I}/\sqrt{\alpha_I}.
\]
The actions \(\tau\sigma\) and \(\sigma\tau\) give opposite
answers on this square root. Their quotient
\((\tau\sigma)^{-1}\sigma\tau\) negates it, fixes D by
normality, and fixes every abelian extension of K. These
quotients act by sign vectors on all the chosen first-lift
roots, because they fix T. Thus the annihilator of the
available vector space of changes contains no nonempty subset
when two is excluded, and at most the full subset otherwise.
In the latter case at least all even changes are available.
Compose the prescribed Frobenius with these changes in a
finite normal closure containing the selected data. Chebotarev
over T gives infinitely many degree-one primes for each action,
choosing the marked extension prime to realize the indicated
representative of the conjugacy class.

Finally, the product of the S symbols at comparison primes
splitting over K in T is determined by an abelian extension
of K. Take a finite Galois closure over K containing
\(T(\alpha_J^{1/(2A)})\), with group G and index-two
subgroup H over T. The Kummer character \(\lambda\) on H
of this radical has product
\(\lambda(h)\lambda(\tau^{-1}h\tau)\) over the two primes.
This character of H is invariant under G. It kills
\([H,H]\) and all commutators of \(\tau\) with H, hence
\([G,G]\). This proves the asserted abelian dependence.
When its value is one as for the marked GFN input,
the previous product calculation gives parity
\(2^{(q-1)/(4A)}\), fixed by the rational radical action.

## Finite checks and price

The [driver](gfn_first_lift.py) used only the trial primes
\(q=1\bmod A\) through 4,095 since every divisor prime of N
has this form. On an Euler pass, for every odd prime
\(r\mid B\) it required a witness a with \(a^M=1\) and
\(\gcd(a^{M/r}-1,N)=1\). Together with three at two these
force every prime divisor to be one modulo M. Euler or
Fermat failure or a proper divisor certifies a composite.
All 3,301 survivors were resolved. In the columns below
the first sign means \(\chi(1-3^t)\), and the last three
columns count prime rows by the number of negative signs
among the representatives.

| L | Raw | TF4095 | Primes | First negative | Odd | Positive even count of negatives | Zero negatives |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 2017 | 721 | 243 | 133 | 109 | 72 | 62 |
| 8 | 2035 | 568 | 101 | 55 | 47 | 44 | 10 |
| 16 | 2039 | 1006 | 67 | 38 | 33 | 32 | 2 |
| 32 | 2040 | 1006 | 37 | 20 | 18 | 19 | 0 |

Every one of the 2,018 individual identities and 448
product identities agreed. The direct Jacobi calculation
also matched independent Python Euler powers on 60 signs.
All 2,853 composites failed the oriented square, while every
prime passed. Both the literal sign and the parity varied
at fixed \(B\bmod8A\) and \(e_0\) on each panel. For example,
at \(L=32,\ e_0=29\), bases 319,952 and 323,024 give
respectively positive and negative literal signs. At
\(L=32,\ e_0=61\), bases 302,128 and 305,200 give
respectively negative and positive parity. The 74 all-positive
sheets rule out a general first-lift guarantee of a negative
sign at these smaller exponents. These checks give no estimate
of the proportion at the target.

The [physical proof](gfn_order_remainders.md#a-deterministic-order-bound)
carries the odd side factor W. Reaching w on the principal
chain requires raising \(3^{M/(2AW)}\) to W or building
a separate power. Grant this projection, the index, the
missing sign bit, evaluation and restoration for free on
every primary job. From w one square reaches the known
oriented endpoint. The [plain phase rate](gfn_wave_shared.py)
of 6.519932731608192 ms values a one-square reduction at
.000322803 and .000326067 T4-years for the 1,562,424 and
1,578,221 quotas, with 31,557,600 seconds per year.
For the nominal case that is .0000002869% or 1.00000000287×.
Even a favorable transfer of all 24 squares from this point
through the Euler sign on the original primary path would
give only .0077473 and .0078256 years in forward squares.
This calculation holds all side work and proof costs fixed.

In the direct formula the extra power of \(1-B^{-e}\),
or of two for parity, already requires at least 332,192,780
squarings by the ordinary leading-bit binary method on a
100-million-digit input. Using the faster 6.4800887 ms
step price even for this different operation would add
over 106,500 nominal T4-years before extra products.
That sensitivity only addresses the stated implementation.
There is no trained predictor or inference cost.
The [conditional campaign](gfn_skip_weave.md#campaign-sensitivity)
stays at 112,524.879600 and 113,642.206628 T4-years for
50.008836246% and 50.008867697%, including screening,
recovery, proof and replay. Zero additional time saving,
1×. A further sign shortcut would need to exploit the
exact principal generator at a substantially earlier
checkpoint and avoid the additional long power.

Run the following command on the M4. One pass took .44 CPU
seconds, .49 elapsed, peak RSS 25,526,272 bytes. There
was no GPU or cloud use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --python 3.12 python -B gfn_first_lift.py
~~~
