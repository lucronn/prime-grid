# Hecke action on the angular series

## Protocol · 2026-12-18

Use the [Gaussian class product](quadratic_class_product.md)
on the same one-layer block. Encode the even horizontal
slope by the exponent of \(1+2i\) and use the variable
\(U=X+X^{-1}\) in characteristic two. Test whether the
power-of-two coefficient in \(U\) selects the full
determinant level after the two row series have been
multiplied at \(q,q^2\). Keep the odd unit-direction
group and every lift of a nonunit row. Count the actual
degrees, directions and query work before applying the
same proof and replay budget.

1. Prove the angular generator and the precision needed
   in the two-coordinate ring \(X^2=1+UX\). Test every
   even slope at widths through \(2^{12}\) including
   zero and negative exponents. Recover all 526 existing
   slot labels by the new product. Use independent
   direct square pairs and include all empty outputs.
2. Check \(T_p=U_p+V_p\) on the horizontal row series
   through degree 2,047 on odd levels
   \(1,3,5,7,9,15,17,21,23,25\), with
   \(p=3,5,7,13,17\). Test split, inert and level
   primes. Include vanishing rows, both angular coordinates
   and the odd class translations. For the scalar
   modulus check the lowering operator at five, the
   unary-square formula at power-of-two indices, and the
   specialized product against the earlier dyadic trace.
   Test whether the class-free identity at five survives
   a nontrivial odd level.
3. Look for a scalar relation after the weighted
   specialization \(q,q^2\). At odd \(p\mid m\) inert
   for \(x^2+2y^2\), test whether the \(p\)-section
   of the class product vanishes or descends to the
   previous level. Compare primes splitting the same
   form, including all four residues modulo eight and
   repeated prime powers. Count the cost of using a
   relation on an accepted coefficient coprime to the
   level. Check when a scalar translation from a power
   of \(T_5\) can change an angular bit without moving
   the odd direction.
4. Use one low-priority CPU thread and tiny inputs.
   No new prediction holdout, full wheel, GPU or
   prize-size powers. Keep the earlier start law,
   selection allowance and deterministic proof costs.

### Follow-up before local tests

For odd modulus one the prime-researcher calculation
predicts \(F_{2^h}=\Delta^{1+4^{h+1}}\), where \(\Delta\)
is the odd-square series. Test \(h=0,\ldots,4\) at the
available precision. For the product at degrees seven
modulo eight, compare the conjectured upper band
\(G_h=\Delta^{2\cdot4^h}G_{h-1}+R_h\) with
\(\deg_\Delta R_h<(17/12)4^h\) from \(h=2\).
Test \(T_3^{2^h}G_h=G_{h-1}\), separating the
upper-band argument from the Hecke action. Check the
polynomials through \(h=5\) and try a proof at larger
depths. Include a counterexample search to any
intermediate claimed shift on all smaller powers.

Use angular truncation through \(U^{16}\) for row
Hecke comparisons, full degrees through \(q^{2047}\)
and all available output indices with required input
below that bound. Include the entire angular ring
through \(U^8\) for the tests on the already multiplied
series. Compare the bad-prime section at first and
repeated powers for levels including \(5,7,25,49\).
Add \(3,9,17,289\) for split controls. For the label
test use the requested angle precision for each of
the 21 query levels, including the sparse depth-eight
case. Charge all table construction and the final
divisibility inversion.

### Scaled class readout after the first angular pilot

The original upper-band remainder inequality fails at
\(h=2\), where the remainder is \(\Delta^{23}\).
Keep the separate base case and test it from \(h=3\).
In the weighted tests at three and 17 the inert-prime
rule also failed. Investigate the following replacement.
Scale the two prescribed values \(A,Z\) by the same
odd multiplier \(d>1\), coprime to \(A,Z\) and all
eligible slopes of the block. At each prime dividing
\(d\), does the nonisotropic line condition force both
row norms to be units? Derive the answer for repeated
powers, split and inert primes. In particular test
\(d=N_s=A^2-2Z^2s^2\) on the entire block. Check
whether this single angular coefficient isolates a
prime-power bit, whether the target size excludes
all higher powers, and whether multiplying two such
tags works. Include any price of scaling the level
and recovering the individual slot.

For small \(A\le511,\ Z=16,32,48,64,80,96\) keep
blocks with at least one slot, all gcd conditions and
every prime factor of each norm larger than the last
slope. Use every single tag and every two-tag product.
Compare reduced norm-factor counts to direct square
pairs for each original slot. Check the predicted
integer primitive counts independently from Gaussian
rows and line membership at \(A\le127\), with
\(d=7,17,41,49,289\) where admissible and scaled
\(dA\le4095\). Also test all admissible true slot
tags with \(dA\le32767\) directly via dyadic and odd
local line conditions on rows. Use no large tables
of level \(d\). Include prime powers, positive and
zero controls and search the smaller unrestricted
domain for any higher-power exception.

### Adversarial controls after the first scaled pass

The small sweep through \(A<2048\) produced no higher
prime powers. Cube \(23+16\sqrt2\) to plant one, and
check how the target size and trailing-power assumptions
exclude it. For a second independent control, construct
small powers using \(a+b\sqrt2\) of prime norm,
\(a=7\bmod8,\ b=0\bmod16,\ a\le127\). Check the
primitive count for all such cubes with the prime
below 257. Test the unscaled primitive filter on all
526 original labels and compare against FLINT and the
ordinary parity. Count composite hits removed as well
as retained primes. Price a single conditional stream
with primitive testing charged on **every** record.

### Additional controls before the Hecke and stream replays

Compare the angular series through degree 4,095 to
the independent projective trace, with both small base
cases handled directly. Check the usual mod-two
\(T_3\) recurrence against direct series sections for
the first 64 powers. For each \(h=1,\ldots,5\)
test the proposed lowering on the full polynomial and
on individual odd monomials below \(2\cdot4^h\) and
between \(2\cdot4^h\) and \(3\cdot4^h+3\). Check the
proposed signed rotation proof separately on all pairs
of residues modulo \(4\cdot2^h\) through \(h=4\).
Use the direct determinant test on the prime-researcher
counterexample \(h=2,m=7,A=31\). At seven check the
normalized shell orbit, the order of the generated
matrix group and the number of determinant-zero points.

Compare two orders of each complete small stream with
the primitive reference. Retain a witness index only
for labels seen exactly once. Charge both a random-access
model and a full second pass. Stop after the first
primitive singleton for discovery. Check which primes
can divide the content of a composite singleton and
try the corresponding smaller false-hit allowance.
Record the memory for the index and a capped number
of witness reads. All these controls use existing
arithmetic data.

### Additional split multipliers and mixed operators

Extend the fixed tags to \(3,5,9,11,25,33,81\).
Check the forced parity of the second coordinate even
when the scaled shell has the wrong residue for two
horizontal rows of norm five modulo eight. On each
small block use two-bit counts alone and select the
lowest singleton, recording whether it is composite
when a prime was available. Verify the one-progression
numerical bound with rational upper estimates.

The first rotation check reached all 42 shell points
at seven. This rules out treating the wheel as a
pointwise invariant of both moves. Test the weaker
possibility of cancellation in their **sum**. On
the same shell, compute the minimal polynomial over
the binary field of the four-move adjacency on the
indicator \(d=0\). For \(h=1,2,3\) combine this with
all dyadic pairs modulo \(4\cdot2^h\). Compare its
\(2^h\)-step action on the joint indicator to the
desired lowered indicator. Test whether **any**
polynomial in this adjacency can accomplish that
lowering on the whole local product. Use exact
binary elimination on the orbit of this one vector
and stop at the first dependence or 256 vectors.
A contradiction concerns a local operator identity,
with separate checks required on the global series.

### Nilpotence follow-up

At \(s=2,4,8\) the joint indicator died after exactly
\(4s+1\) applications. Test a proof by grading the
eight possible coordinate types of the odd shell
up to signs, or the 21 antipodal pairs if individual
signs matter. On the antipodal module compute the
initial vector and its images under the odd adjacency,
the two separate opposite sums and single moves.
Search for a filtration in which an adjacency step
costs one degree when combined with the binary Mahler
degree. Check its boundary term before extrapolating.
Use exact vector spaces on 21 positions, with a
full-state replay through \(s=16\) only if needed.

## One angular variable for the full dyadic query

For an odd level \(m\) let \(g\) range over the
nonisotropic Gaussian lines modulo \(m\). A row is
\(x=a+ib\) with \(a\) odd, \(b\) even, taken up to
sign. Insert it in **every** line containing it. Write
\(j(x)\) for its slope exponent in the dyadic group
generated by \(1+2i\). At \(k=h+1,\ s=2^h\), work
modulo \(8s\) on slopes and over
\[
 {\cal B}=\mathbb F_2[U,X]/(U^{s+1},X^2+UX+1).
\]
Here \(X^{-1}=X+U\). The law on even slopes is
\((t+t')/(1-tt')\). Doubling a nonzero slope increases
its valuation by one up to the precision limit, so 2
generates all \(4s\) slopes. Also
\((X+1)^{4s}=U^{2s}X^{2s}=0\). Thus each weight
\(X^{j(x)}\) is well defined. Define
\[
 F_g(q,X)=\sum_{x\in g}q^{|x|^2}X^{j(x)},\qquad
 C_m=\sum_g F_g(q,X)F_g(q^2,X^{-1}).
\]
The second factor uses the same angular precision as
the first. Squaring both variables would change the test.

Conjugation interchanges \(g\) and \(g^{-1}\).
For \(F_g=A_g+XB_g\) an inverse pair contributes exactly
\[
 U\big(A_g(q)B_g(q^2)+B_g(q)A_g(q^2)\big).
\]
For a fixed line the nonreal rows pair up, giving
\(B_g=0\) and contribution \(A_g(q)A_g(q^2)\).
For odd \(j\), \(X^j+X^{-j}\) has only odd powers of
\(U\), with linear coefficient one. This follows from
the recurrence \(D_j=UD_{j-1}+D_{j-2}\) with
\(D_0=0,D_1=U\). Frobenius now gives
\[
 [U^s]\big(X^j+X^{-j}\big)=[v_2(j)=h].
\]
The zero exponent contributes zero. At \(A=7\bmod8\)
the first row has norm five modulo eight, so conjugation
acts freely on signed-quotient pairs. The relative slope
has valuation \(1+v_2(j(x)-j(y))\), the valuation of the
determinant since its dot-product denominator is odd.
Consequently \([q^A U^s]C_m\) implements the unsigned
count modulo two for determinant an odd multiple of
\(2^k m\) when \((A,m)=1\). Odd-divisor queries and
descending XOR recover each label as in the
[projective derivation](quadratic_line_theta.md).
The scaled case where the gcd is larger needs the
[extra local argument](quadratic_scaled_class.md).

## The row Hecke action and the bad-prime sections

Let \(U_p\) select input indices \(pn\) and \(V_p\)
send \(q\) to \(q^p\). At \(p\nmid 2m\) inert in the
Gaussian ring, \(T_p=U_p+V_p\) kills each row series.
Every input at norm divisible by \(p\) is \(p\) times
a row. At split \(p=\pi\bar\pi\), with horizontal \(\pi\),
\[
 T_pF_g=X^{j(\pi)}F_{g/\pi}+X^{-j(\pi)}F_{g/\bar\pi}.
\]
The two images overlap exactly on multiples of \(p\),
which accounts for \(V_p\). These maps are invertible
on the odd directions even for rows vanishing at some
other level primes. At \(p\mid m\) a nonisotropic line
forces a row of norm divisible by \(p\) to vanish
modulo \(p\), giving
\[
 U_p F_{m,g}=V_p F_{m/p,\,g\bmod(m/p)} .
\]

For the product, if \(p\mid m\) and \((-2/p)=-1\),
divisibility of the weighted sum by \(p\) forces
**both** rows to vanish on the common line. Divide
both by \(p\). At first power there are
\(p-(-1/p)\) possible lifts of each reduced direction,
an even number. At higher powers there are \(p\) lifts.
Thus \(U_p C_m=0\) for \(v_p(m)=1\), and
\(U_p C_m=V_p C_{m/p}\) for \(v_p(m)>1\).
These rules address indices divisible by \(p\).
The accepted query index \(A\) is a unit at the level.
Split controls at \(m=3,9,17,289\) had respectively
391, 376, 70 and 4 mismatching bits under that rule.

At \(m=1\), \(T_5 F=UF\) and \(T_3 F=0\), with
\(1+2i\) the chosen prime above five. At general
level a horizontal multiplier with neutral odd direction
and angular change of valuation \(k\) needs imaginary
part a nonzero multiple of \(2^k m=\ell\). Its norm
is at least \(1+\ell^2>A\) on the target. Even a
nonreal neutral multiplier of unrestricted angle
costs norm at least \(m^2+1\). For the base query
\(\ell=Z/2>X_0/2^{27}\), \(X_0=2^{166096422}\),
\(k=55365474+v_2(\beta)\). Thus \(m>\sqrt{X_0}\)
whenever \(v_2(\beta)\le27682710\). The uniform
interval for \(\beta\) has length above \(2^{85730891}\)
and joint acceptance exceeds \(1/21\), so failure of
this last sufficient condition has probability below
\(2^{-27682706}\). These size bounds apply to a
single integral multiplier at degrees through \(A\).

## The scalar polynomial and its upper band

Write \(\Delta=\sum_{j>0,\ j\ {\rm odd}}q^{j^2}\).
At modulus one the real rows give \(F_0=\Delta\).
For \(F_j=[U^j]F\), pairing the others by conjugation
gives \(F_{2^h}=\Delta^{1+4^{h+1}}\), since their
imaginary part has valuation \(h+1\). Put
\[
 G_h=[U^{2^h}]C_1\big|_{q\text{ degrees }7\bmod8}.
\]
The first two cases are \(\Delta^7,\Delta^{15}\).
For the second, the term \(F_1(q)F_1(q^2)\) is the
only one in the required residue. For \(h\ge2\) the
[earlier line trace](quadratic_line_orbits.md) yields
\[
 G_h=\Phi_{h-2}(\Delta^5,\Delta^5,(\Delta+\Delta^4)^4).
\]
Here \(b=e^4\) in the [trace variables](quadratic_trace_sections.md).
In particular \(G_2=\Delta^{23}+\Delta^{47}\), which
falsifies the proposed strict remainder bound at \(h=2\).

For \(h\ge3\) the bound does hold. Write \(n=h-2\) and
\(T\) for the sum over the two children, with
\(u+v=x,\ uv=y^2b^2\) and new third input \((y+b)^4\).
Since \(\Phi_0=xy^2b^2\), \(T\Phi_0=(y+b)^8\Phi_0\)
and \(T(b^a f)=(y+b)^{4a}T(f)\). Iterating gives
\[
 \Phi_n=b^{2\cdot4^n}\Phi_{n-1}
       +\sum_{j=0}^{n-1}T^j(y^{2\cdot4^{n-j}}\Phi_{n-j-1}).
\]
Give \(x,y\) weight \(A_j=(16\cdot4^j-1)/3\)
and \(b\) weight \(B_j=16\cdot4^j\).
The weight of \(Tf\) at \(j\) is at most that of \(f\)
at \(j+1\), by the symmetric power-sum recurrence with
\(A_{j+1}=A_j+B_j,\ B_{j+1}=4B_j\). At \(j=0\)
these weights bound the specialized degrees. Each
summand in the sum has degree at most
\[
 2\cdot4^{n-j}A_j+3A_{n-1}+2B_{n-1}<17B_n/12 .
\]
The first factor on the right of the trace identity
specializes to \(\Delta^{2B_n}+\Delta^{B_n/2}\).
The lower part obeys the same strict bound after
multiplication by \(G_{h-1}\). This proves
\[
 G_h=\Delta^{2\cdot4^h}G_{h-1}+R_h,\qquad
 \deg_\Delta R_h<17\cdot4^h/12,\qquad
 \deg_\Delta G_h=(8\cdot4^h+13)/3 .
\]
The maximum follows by induction from the two-term
case. The [rotation proof](quadratic_hecke_rotations.md)
gives the separate identity \(T_3^{2^h}G_h=G_{h-1}\)
and tests its extension to the wheel.

## Measurements and reproduction

Use the [one-core command](quadratic_prefix.md) with
[quadratic_angular_hecke.py](quadratic_angular_hecke.py).
The angular table checked 4,092 classes. At 21 query
levels for 252 blocks it scanned 8,400 rows with 9,188
memberships, 42 fixed lines, 73 inverse pairs and
1,030 binary series products. All 526 labels agreed
with direct square pairs, including 209 odd. Setup and
product took 0.011318 CPU seconds, 319 recovery XORs
0.000166 and direct references 0.003808. The row tests
passed 78,110 inert, 75,702 split and 73,608 level
comparisons. Replacing the five-action by simple scalar
multiplication failed 2,868 comparisons off level one.
The product tests covered 27,054 bits including the
split controls above.

Through \(q^{4095}\) the angular outputs agreed with
the trace at \(h=2,\ldots,5\), with 2, 6, 20 and 72
terms, maximum exponents 47, 175, 687 and 2,735.
The independent polynomial control uses the mod-two
recurrence for \(B_j=T_3\Delta^j\),
\(B_0=B_1=B_2=0,\ B_3=\Delta,\quad
B_j=\Delta B_{j-3}+\Delta^4B_{j-4}\).
Direct sections checked the first 64 positive powers
through \(q^{1365}\). Lowering passed at all five depths.
For \(D=4^h\), the tested odd powers below \(2D\)
vanished after lowering. The shift from \(2D+j\) to
\(j\) failed at \(j=D+3\) for each \(h=2,\ldots,5\),
adding \(\Delta^3\). The rotation proof avoids assuming
any extension of this monomial pattern.

The final low-priority Apple M4 run took 0.66 CPU
seconds, 0.72 wall seconds and 53,444,608 bytes peak.
The earlier angular pilot included a corrected test
helper that confused the lowest set bit with its
degree. No new labels or target arithmetic were used.
At target \(h\ge55365473\) a dense angular table alone
would have \(4\cdot2^h\) entries. Computing high
coefficients and handling all odd directions remain
open. The [direct cost](quadratic_single.md) still
applies.




