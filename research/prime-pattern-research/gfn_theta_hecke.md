# Odd-square extraction on the Lambert tower

## Protocol before testing · December 21, 2026

Take the [first-state scalar](gfn_theta_scalar.md#exact-last-nonzero-halving-for-the-first-state)
\(f_{r,s}=U_2^s(\Delta R_r)\), \(m=2^{r-1}\),
\(1\le s\le m\). Its top term in total weight \(p+j\)
is \(\Delta e_{m-s}\). The question is whether the
surviving 2-adic square classes contain ordinary integer
squares. Use the odd Hecke operators on the etale
two-power torsion of \(y^2+xy=x^3+\Delta\).
For odd prime l write \(\sigma_l\) for multiplication
by l on that marked torsion up to sign and
\(T_l=U_l+V_l\sigma_l^{-1}\), where \(V_l\) substitutes
\(q^l\). Put \(T_{l^2}=T_l^2+\sigma_l^{-1}\).

* Predict that \(T_l\) lowers total weight by at least
  one on all \(\Delta^p e_j,\ p\ge1\), and that
  \(T_{l^2}+1\) for \(l=3,5\bmod8\) has leading term
  \(\Delta^p e_{j-1}\) when \(j>0\). Check that the
  operator commutes with the generator and preserves the
  stronger bound \(p+j/2\) as well. Generate the action
  from the two signed denominator classes of the
  Lambert series and from the torsion coordinates. Fit
  the predicted spans using only an initial coefficient
  prefix, then require exact continuation at all checked
  indices. Use \(p+j\le12,\ l=3,5,7,11\). Include the
  constant untwisted choice for the diamond as an error
  control and the nongenerator 7 as a control on equality
  of leading weight.
* The resulting prediction is that for **any** \(m-s\)
  distinct primes equal to 3 or 5 modulo eight, the
  sum of the coefficients at squares of all subset
  products is one. Test \(2\le r\le4,\ 0\le m-s\le3\)
  at \(s\ge1\) with the prefix of \(3,5,11\), giving
  at most \(2^5(3\cdot5\cdot11)^2\) original terms.
  Use explicit odd divisors and square convolution.
  Require at least one failure on replacing the first
  prime by 7. Reject each claim at its first mismatch.
* To price powers of two in the actual odd square root,
  also test whether \(T_l+\sigma_l^{-1}+1\) lowers weight
  by at least two. A failure would separate first-order
  behavior from that of \(T_l\) on \(\Delta e_j\).
  These are formal tests with exact controls, no training
  or inferred prime rates. Report cost, finite reach
  and applicability to the fixed candidate list.

### Powered controls before the extension

The first successful replay found no first-order mismatch.
For \(1\le n\le4\) predict that \(T_{l^{2^n}}+1\) drops
total weight by at least \(2^n-1\), with leading term
\(\Delta^p e_{j+1-2^n}\) for generators if
\(j\ge2^n-1\). Check this against the raw Hecke recursion
on the entire fitted basis above. Directly check the
coefficient at the subset products using \((r,s)=(3,1)\)
with \(3^4\), \((4,1)\) with \(3^8\), and \((4,2)\)
with \(3^4,5^4\). Require failure for replacing \(3^4\)
by \(7^4\) in the first test and for reusing \(3^4\)
twice in the last. Check all seven counts \(1\le s\le7\)
for splitting \(m=8\) into s powers of two at least two
where feasible, keeping impossible counts as controls.
Use bit lengths only at the actual exponent.

### Residue controls before the final replay

Evaluate the same subset identity at any odd square
index \(D_0^{2^a}\), with the selected primes coprime
to \(D_0\). For \(r=3,s=1,a=1\), take the multiplier
\(13^2\), preserving residues modulo \(8\cdot3\) on
\(D_0=1,3,5\). Check the two outputs by a direct
Lambert sieve through the largest selected degree.
For two primes take \(r=4,s=2,a=1\), multipliers
\(3^2,5^2\) and \(D_0=1,7\), preserving residues
modulo eight. Require an odd XOR on all five panels.
On the fitted basis verify the recurrence at exponents
\(e 2^a\le32\) and the prediction that the leading
drop \(2^a-1\) is attained only at odd e for generators.
Check all smaller weights even if no leading term fits.

## Exact support at ordinary high powers

Use \(\Delta=\sum_{b>0,\ b\ {\rm odd}}q^{b^2}\) and
\(R_i=L_i+L_i^2\) from the [Lambert tower](gfn_theta_tower.md#a-recursion-at-every-level).
For \(r\ge2,\ m=2^{r-1}\), put
\[
 f_{r,s}=U_2^s(\Delta R_r),\quad 1\le s\le m,\qquad
 J=m-s.
\]
Here \(U_l\) keeps multiples of l and divides their
indices by l. Write \(V_l f(q)=f(q^l)\).

**Ordinary squares.** For every \(s\) in this range
there is an odd integer b with
\([q^{2^s b^2}]\Delta R_r=1\).
For \(s=m\) every b works. For \(s<m\) take any J
distinct primes equal to three or five modulo eight.
The XOR of the answers at the squares of all their
subset products is one. Thus both answers occur.

**Higher powers with prescribed residues.** Fix \(a\ge1\)
and suppose \(m\ge 2^a s\). Split m into s powers of
two \(2^{n_i}\), each \(n_i\ge a\). This is possible by
repeatedly halving a largest part. For any odd positive
\(D_0\), let \(l_i\) be s distinct primes three or five
modulo eight, prime to \(D_0\). For each subset I set
\[
 D_I=D_0\prod_{i\in I}l_i^{2^{n_i-a}} .
\]
Then
\[
             \bigoplus_I [q^{2^s D_I^{2^a}}]\Delta R_r=1 .
\]
The list has even size, so some terms are zero and some
are one. For any odd positive modulus M choose all
\(l_i\equiv1\bmod M,\ l_i\equiv3\bmod8\) by Dirichlet's
theorem. The answers then occur with the same residue of D
modulo M. Balanced splitting gives
\(n_i\ge r-1-\lceil\log_2 s\rceil\).
If this minimum exceeds a then every D also agrees with
\(D_0\) through at least
\(r-1-\lceil\log_2 s\rceil-a+2\) binary places, since
raising any odd number to \(2^u\) gives one modulo
\(2^{u+2}\) for \(u\ge1\).

These statements concern a single summand of a
[coefficient formula](gfn_theta_join.md#joining-at-one-prescribed-n-d-and-c).
They make no implication about prime labels or the other
summands.

## The cyclic tower as marked elliptic curves

The proof uses the standard Tate uniformization of an
elliptic curve and Vélu's formulas for a finite separable
quotient. We spell out the required coordinates and the
normalization at both special fibers. Work in
characteristic two with generic curve
\[
       E_\Delta:\quad y^2+xy=x^3+\Delta,\qquad j=1/\Delta.
\]
The inverse j at the Tate curve is the indicated odd-square
series. Indeed the integral q-series for \(E_4\) reduces
to one and the discriminant to \(\Delta\) by Jacobi's
identity. The Tate equation has coefficients \(a_1=1\),
\(a_2=a_3=0\), and its \(a_4\) can be removed by a y
translation, leaving x unchanged. Write \(P_i\) for a
compatible point of order \(2^i\) up to sign,
\(2P_{i+1}=P_i\), with Tate parameter \(q^{1/2^i}\).
Since \(x(2P)=x(P)^2+\Delta/x(P)^2\),
\[
         S_i=x(P_{i+1})^{2^{i+1}},\qquad
         S_1=\Delta,\quad S_{i+1}^2+S_i S_{i+1}
                               +\Delta^{2^{i+1}}=0 .
\]
The parameter choice gives order one in q for \(S_i\).
Indeed the Tate x-series at \(u=q^{c/2^{i+1}}\), c odd,
after the indicated power equals
\[
      \sum_{\substack{d>0\\d\equiv\pm c\bmod2^{i+1}}}
                             \frac{q^d}{1+q^{2d}} .
\]
This follows directly by summing
\(u q^n/(1-uq^n)^2\) over integral n, with the
even correction in the x-series equal to zero.

The [polynomial recursion](gfn_theta_scalar.md#exact-last-nonzero-halving-for-the-first-state)
identifies this \(S_i\) with \(\Delta^{2^i}/R_i\), having
the same order, initial term and quadratic. The other
root at level \(i+1\) is \(R_{i+1}\).
The coordinates generate the same fields since
\[
    R_{i+1}/S_i=L_i^2,\qquad L_i=L_i^2+R_i .
\]
Thus \(\mathcal K=\mathbb F_2(\Delta,L_1,\ldots,L_b)\) is the
function field obtained by the marked point \(P_{b+2}\)
using these powered x-coordinates. Multiplication by
an odd c on the mark is the cyclic action \(\sigma_c\)
of odd classes modulo \(2^{b+2}\) up to sign. Indeed
the powered x-coordinates of all marks are conjugate
by the [tower degree](gfn_theta_tower.md#the-degree-is-exact),
since there are just \(2^b\) choices and the field has
that degree. The action also follows by permuting the
odd square classes in the corresponding two-lift ratios.

For an odd prime l take the sum over the \(l+1\) cyclic
subgroups H of order l. Evaluate f on the quotient with
the image of the mark first multiplied by \(l^{-1}\)
on the two-power subgroup. The resulting trace \(T_l f\)
lies in \(\mathcal K\). To see the descent, the normalized quotient
x-coordinate is a rational function of the original x
since it is unchanged by sign. Taking the coordinate
power above removes the purely inseparable point choice.
Vélu's quotient has the same first three coefficients,
so a y translation gives the indicated normal form.
The sum over the subgroups is Galois invariant over \(\mathcal K\).
The trace commutes with each \(\sigma_c\).
On the Tate curve the roots-of-unity quotient has
parameter \(q^l\) and sends \(u\) to \(u^l\), preserving
the marked index before multiplication by \(l^{-1}\).
The other quotients have parameters \(q'=\zeta q^{1/l}\)
with \(\zeta^l=1\), and send \(u\) to itself, multiplying
the marked index by l since \((q')^l=q\).
The sum of their series keeps the indices divisible by l.
Consequently, with \(S=\sigma_l^{-1}\),
\[
                    T_l=U_l+ V_l S .
\]

### Control at the finite places and infinity

At a finite nonzero \(\Delta\) the curve has good
ordinary reduction, as does every odd quotient. Over
an extension at a good fiber its odd torsion is etale,
so nonzero kernel points reduce away from the origin
and have integral coordinates. The quotient also has
good reduction by the finite etale quotient construction.
At \(\Delta=0\), all the marks have the Tate expansions
above and each quotient has parameter \(q^l\) or
\(\zeta q^{1/l}\). The \(L_i\) are integral by their
monic recursion, and \(\Delta\) on each quotient vanishes
at these cusps. Thus the trace preserves regularity at
finite places and preserves vanishing over zero.

Measure poles above infinity in units giving \(\Delta\)
pole one. After extending locally, choose the good model
\[
                  y^2+txy+y=x^3,\qquad
                  j=t^{12}/(1+t^3).
\]
Its invariant determines the generic curve geometrically
and t has order \(1/12\) in these units. In Vélu's
normalized quotient \(a_1=t,\ a_2=0,\ a_3=1\)
stay fixed. The new \(a_4\) is divisible by t. Indeed
the correction is \(-5\) times a sum over pairs of
nonzero kernel points up to sign of
\(6x_Q^2+b_2x_Q+b_4=t^2x_Q+t\).
The new \(a_6\) is integral. Its discriminant is
\[
                1+t^3+t^6a_6+t^5a_4+t^4a_4^2 .
\]
Since \(c_4=t^4\), the inverse j of each quotient
\(\Delta_H\) has pole one and
\(\Delta_H+\Delta\) has pole at most \(1/2\).
Hence \(T_l\) does not increase a common pole bound.
Moreover, for any mark on the quotient, \(L_{1,H}+L_1\)
has pole at most \(1/4\) by its quadratic equation.
This latter gain controls the first-order action.

## Two filtrations and the first Hecke action

Use the squarefree basis \(e_j\) given by multiplying
\(L_i\) for the bits \(2^{i-1}\) in j. Use
\(0\le j<2^b\) and write \(\delta=\sigma_3+1\).
If \(j=h+k\) with highest bit \(h=2^{i-1}\), then
\(\delta^h e_j=e_k\) since the involution at level i
translates \(L_i\) by one and fixes earlier levels.
Consequently \(\delta^j e_j=1\), \(\delta^{j+1}e_j=0\).
In particular a function killed by \(\delta^{j+1}\)
uses only indices through j. Regularity at all finite
places implies its coefficients in this basis are
polynomials in \(\Delta\). Apply \(\delta^j\) to read
the highest coefficient, which has no finite poles,
subtract the corresponding basis term and descend.
The same argument shows that vanishing at all places
over zero forces all coefficients divisible by \(\Delta\).

Give \(\Delta^p e_j\) two weights,
\(w=p+j\) and \(\rho=p+j/2\). The pole bound for
this monomial is \(\rho\) by the quadratic recursion.
Multiplication respects the \(\rho\) bound since replacing
\(L_i^2=L_i+R_i\) uses terms of \(\rho\le2^{i-1}\).
We claim that \(\delta\) lowers \(\rho\) by at least
\(1/2\). Here and below the weight of a sum is bounded
by the maximum of the weights occurring in its polynomial
expansion.

Induct on the highest allowed level i. In the lower
field, by the induction hypothesis, a polynomial g has
\(\rho\le B\) if every \(\delta^k g\) has pole at
most \(B-k/2\), with zero required at negative bounds.
Indeed read the largest index k by \(\delta^k\), subtract
the permitted monomial terms and descend, using the known
weight lowering for the terms subtracted. For \(h=2^{i-1}\)
the terms of \(R_i\) have \(p+j\le h\) and \(j<h\).
For \(u\ge1\) only those with \(j\ge u\) contribute to
\(\delta^u R_i\). Their resulting pole bound is
\[
                 p+(j-u)/2\le h-u .
\]
Now \(\delta^u L_i\) satisfies an Artin–Schreier equation
with this right-hand side, so its pole is at most
\((h-u)/2\) for \(u\le h\), and it vanishes for \(u>h\).
Since \(\delta L_i\) lies in the lower field, the
extraction argument proves its \(\rho\) weight is at
most \((h-1)/2\). This proves the induction step by
expanding products, including the base \(L_1\mapsto L_1+1\).
Thus the same pole extraction criterion now holds in \(\mathcal K\).

Since \(T_l\) and \(\delta\) commute and the trace
preserves pole bounds, \(T_l(\Delta^p e_j)\) has
\(\rho\le p+j/2\), has indices at most j and, for
\(p\ge1\), uses only positive powers of \(\Delta\).
The index-j coefficient is \(T_l(\Delta^p)\), a
polynomial of degree at most p. In fact its degree is
at most \(p-2\). Each term of the isogeny sum has
\(\Delta_H^p=\Delta^p+\text{terms of pole at most }p-1/2\);
the leading term cancels since \(l+1\) is even.
The q-series \(U_l\Delta^p+V_l\Delta^p\) has parity p
in its indices, forcing the same parity in its powers of
\(\Delta\). This proves the assertion, including zero
for \(p=1\).

It follows that \(T_l\) lowers total weight w by at
least one. At weight \(p+j-1\) the only possible term
is \(\Delta^p e_{j-1}\). To compute its coefficient for
\(j>0\), apply \(\delta^{j-1}\). Before applying the
trace this replaces \(e_j\) by \(L_1+\epsilon\)
with \(\epsilon\) constant, by the index and \(\rho\)
bounds. It therefore suffices to find the degree-p
coefficient of
\[
      T_l(\Delta^p L_1)+(T_l\Delta^p)L_1
                =\sum_H \Delta_H^p (L_{1,H}+L_1).
\]
This is invariant under the diamond action. Replacing
\(\Delta_H^p\) by \(\Delta^p\) incurs pole at most
\(p-1/2+1/4<p\). The remaining multiplier is
\(T_l L_1\), constant since invariant, regular at
finite places and of pole at most \(1/4\). Its constant
term from the Tate expansion is \(\chi(l)\), equal to
one for \(l\equiv3,5\bmod8\) and zero otherwise, since
\(S L_1=L_1+\chi(l)\). This gives the leading term
\[
 T_l(\Delta^p e_j)=\chi(l)\Delta^p e_{j-1}
                       +\text{terms of }w\le p+j-2,
\]
omitting negative indices. Also \(\delta\) itself
has leading action \(e_j\mapsto e_{j-1}\) by its
index and \(\rho\) bounds. As S is an odd power of
\(\sigma_3\) exactly when \(\chi(l)=1\), this proves
that \(T_l+S+1\) lowers total weight by at least two.

## Prime powers and the subset identity

Define \(P_0=1,\ P_1=T_l,\ P_n=T_lP_{n-1}+SP_{n-2}\).
These are the operators \(T_{l^n}\) here. For any index
u coprime to l one has
\[
               [q^u]P_n f=[q^{l^n u}]f .
\]
Indeed for general \(u>0\) the coefficient is
\(\sum_{i=0}^{\min(n,\nu_l(u))}
 [q^{l^{n-2i}u}]S^i f\).
Induction uses \(T_l=U_l+V_l S\) and the commutation
of S with \(T_l\), with the duplicated terms canceled.
Thus distinct primes can be handled successively.

Let \(K=2^a,\ a\ge1\). Put \(x=1+S\), which lowers
weight at least one. The characteristic-two identities
\(P_{2j}=P_j^2+SP_{j-1}^2,\ P_{2j+1}=T_lP_j^2\)
follow from the recurrence. In particular
\[
   P_{K-1}=T_l^{K-1},\qquad
   P_K=T_l^K+\sum_{0\le i<a} S^{2^i} T_l^{K-2^{i+1}} .
\]

In \(P_K\), replacing \(T_l\) by x changes the answer
only by operators lowering w by at least K. Indeed the
difference of the two basic operators lowers it by two,
and each positive exponent \(K-2^{i+1}\) is divisible by
\(2^{i+1}\). The commuting operators satisfy Frobenius
at this power, so the extra decrease is at least
\(2^{i+1}\). With x in place of \(T_l\), the recurrence
has roots 1 and S and gives
\(\sum_{i=0}^K S^i=1+S x^{K-1}\).
It follows that \(P_K+1\) lowers w by at least \(K-1\)
and its leading term on \(\Delta^p e_j\) is
\(\chi(l)\Delta^p e_{j+1-K}\), interpreted as zero at
negative indices.

More generally for \(e\ge1\) the same bound holds on
\(P_{eK}+1\) with leading coefficient
\((e\bmod2)\chi(l)\). Indeed the matrix
\[
 \begin{pmatrix}T_l&S\\1&0\end{pmatrix}^K
 =\begin{pmatrix}P_K&SP_{K-1}\\P_{K-1}&SP_{K-2}\end{pmatrix}
\]
differs from the identity by entries lowering w by
at least \(K-1\), since \(SP_{K-2}=P_K+T_l^K\).
Raise this matrix to e and discard terms decreasing w
by at least \(2(K-1)\ge K\).

The [first-state filtration](gfn_theta_scalar.md#one-step-on-a-monomial)
gives \(f_{r,s}=\Delta e_J\) plus terms of strictly
lower total weight. Apply the product of \(P_{2^{n_i}}+1\)
at the distinct chosen primes. Each lowers w by at least
\(2^{n_i}-1\) and the leading terms decrease j by
exactly these amounts. As soon as their sum is J,
the result is precisely \(\Delta\), since every other
term would have weight zero or less but is divisible
by \(\Delta\). Evaluate at the odd square \(D_0^{2^a}\)
to obtain the claimed XOR. Ordinary squares follow in
the same way with J factors of exponent two and initial
index one. The empty product covers \(s=m\).

### A low-weight shortcut at one known index

For an arbitrary odd D and \(K=2^a,\ a\ge1\), apply
the product over the prime powers in D. If \(J<K-1\),
every term after subtracting the identity vanishes.
If \(J=K-1\) only one leading operation can contribute.
The result is the direct scalar identity
\[
 [q^{D^K}]f_{r,s}=[q]f_{r,s}
      +[J=K-1]\,[D\equiv3,5\bmod8],
                   \qquad J\le K-1 .
\]
The second bit follows by additivity of the character
\(\chi\) modulo two. It requires only the residue of D
once the shared initial coefficient is known. In larger
weights, interactions of more than
\(\lfloor J/(K-1)\rfloor\) distinct prime-power differences
drop out. These identities do not make the initial
coefficient or the surviving smaller interactions free.

## Physical scope and cost

For the [shift-48 form](gfn_circle_large_shift.md#candidate-supply-and-proof)
at \(32966563\le j\le55532139\), use \(r=2j-2\),
\(s=2(100663296-j)\), and \(a=22\).
Here \(m\ge2^{65933123}\) and \(s\le135393466\).
Thus \(m\ge2^a s\), while the low-weight shortcut
does not apply. The higher-power result forces both
outputs on the enlarged family at every such j, even
when D agrees with a given surviving \(D_0\) at all
44 screened primes and through at least **65,933,075
low binary places**. Set M to the product of the odd
primes in that screen. Since the candidates use the
same polynomial in D, their screened residues agree too.
For any fixed j the subset multipliers use primes that
can be taken arbitrarily large. One can force both
outputs above any requested bound by first multiplying
\(D_0\) by an odd number congruent to one modulo the
same chosen moduli and then choosing the primes.

The complete product has sum of exponents \(m/2^{22}\)
in the multiplier on D. This is at least \(2^{65933101}\).
Even one nonidentity term from balanced splitting goes
far beyond the physical **32-bit** D interval. The
support result rules out eliminating this state on the
basis of its prescribed power and these congruences
alone on the enlarged family. It leaves open behavior
in the exact interval, effects of the specified smooth
factors, and cancellation with the other states. The
[matched campaign](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
receives zero savings. Its projection remains
112,812.853202 T4-years at .500088250031 modeled odds
including proof and independent replay under the earlier
assumptions. A next test is to evaluate the surviving
prime-power actions directly at the known smooth D
without expanding the full \(2^{r-1}\)-dimensional
field basis.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_hecke.py
~~~

The [checker](gfn_theta_hecke.py) used the Lambert
denominators for every \(L_i\) and compared the signed
actions to the ratio \(S_{i+1}/S_i=(1+L_i)^2\).
It fitted the action on all 78 positive-\(\Delta\)
monomials of total weight at most 12 using coefficients
through degree 256 and checked through degree 1,024.
All 312 Hecke columns, 312 square columns and 9,672
powered comparisons passed, including commutation and
the predicted first-order terms. Omitting the diamond
caused 16,872 coefficient errors. The tests on matrices
use compositions of the initially fitted maps. They
check the recurrence and filtration in that basis.

Separately, literal divisor enumeration verified 33
subset terms in ten families and eight higher-power
terms. All seven nongenerator controls failed the
odd-XOR test, as did both higher-power controls. The
last independent Lambert sieve confirmed 14 terms on
five residue panels. At \(r=4,s=2,D_0=7\) the four
multipliers \(1,3^2,5^2,3^2 5^2\) gave bits \(0,0,0,1\)
with the same residue of D modulo eight. No physical
labels or fitted predictors were used. The proof needs
an independent mathematical review.

The first run stopped on a byte-conversion overflow
when extracting a short section from a longer buffer.
Truncating before conversion fixed it. That run and
the three successful replays used .07, .13, .15 and .41
M4 CPU seconds, .08, .15, .17 and .42 wall seconds,
combined peak RSS 30,654,464 bytes. Total .76 CPU /
.82 elapsed seconds. No GPU or cloud use.
