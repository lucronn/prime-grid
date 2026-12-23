# Cubic norms and finite Jacobi progressions

## Protocol · 2026-12-18

Use the [binary wheel character](quadratic_line_radius_wheel_trace.md)
and [cubic trace](quadratic_line_radius_cubic_tree.md). For a
cofactor \(x+qj\), define \(a(v)\) by XOR of the local
nonresidue bits, with each bit zero on multiples of its
prime. Let \(B_{x,q}/D_q=\sum_{j\ge0}a(x+qj)Y^j\) be reduced
over the binary field.

* Predict that the full norm is \(D_{3q}(Y^3)\) and two
  norms give \(D_q(Y^9)\). Verify by formal polynomials and
  independent periodic gcds. Predict that every digit map
  on the \(M=\deg D_q\) numerator bits has rank \(M\) and
  that it becomes inverse-cubing and a shift after dividing
  by \(B_{0,q}\) modulo \(D_q\). Test all monomials and all
  nine two-trit sections. Use restricted products on the
  requested section and compare with full multiplication.
  For a single requested numerator coefficient test
  both its forward prefix and its complementary negative
  indices from the bilateral recurrence.
  Require a counterexample to simply keeping the numerator
  after two steps and to replacing the zero local symbol
  by a nonresidue. Compare all starts through one period.
* Use prime sets \(\{7\},\{17\},\{23\},\{7,17\},\{7,23\}\),
  including an unchanged or exchanged frequency set and
  a possible root at one. Test the unsplit step 8 and all
  three subdivisions of step 24. At orders \(3,9,27,81,243\)
  compare the actual primitive-field rational quotient,
  its cubic trace via adjugate, direct monomial trace and
  explicit sampled endpoints. Include the first step when
  the phase increment is divisible by three and a possible
  removable pole at order three. Compare the surviving
  step-24 sublist to the step-8 trace.
* Use selected divisors \(7,31,41,65\), matching cofactor
  starts 1 or 7, lengths 11 and 39 and actual radius labels
  at \(X=2^{17}\) with the indicated prime product as
  multiplier and every positive odd slope in range up to 3.
  Include a short final interval and an empty retained list.
  Test failures on ignoring the inverse digit, finite
  terminal shift, first-step nonunit or local pole. Reject
  the formula on any mismatch inside its stated hypotheses.
  Count formal work, phase costs and restricted numerator
  work separately. One local low-priority thread and tiny
  exact controls, no target-sized powers or new labels.

## Reduced denominators repeat after two steps

Let \(P\) be the product of the chosen wheel primes.
All are \(1,7\bmod8\) and none divide \(3q\).
Take
\[
 a(v)=\bigoplus_{\ell\mid P}[(v/\ell)=-1],\qquad
 H_{x,q}(Y)=\sum_{j\ge0}a(x+qj)Y^j
           =B_{x,q}(Y)/D_q(Y).
\]
The notation \(\ell\mid P\) in sums refers to primes.
Normalize \(D_q(0)=1\) and use \(\deg B_{x,q}<M=\deg D_q\).
The [wheel argument](quadratic_line_radius_wheel_trace.md)
gives simple poles. The nontrivial poles have orders
\(\ell\) with precisely one quadratic class present for
each \(\ell\), translated in frequency by the step.
Shifting \(x\) changes only their nonzero amplitudes.
The pole at one is present when the number of selected
primes congruent to seven modulo eight is odd. Thus
\[
 D_q\mid 1+Y^P,\qquad
 M=\sum_{\ell\mid P}(\ell-1)/2+
    \left(\#\{\ell\mid P:\ell=7\bmod8\}\bmod2\right).
\]

Decimation by three cubes each pole. There is no collision
because cubing permutes the \(P\)-th roots. A simple partial
fraction \(c/(1+\lambda Y)\) sampled at \(i+3j\) becomes
\(c\lambda^i/(1+\lambda^3Y)\). This proves the identities
for the entire reduced common denominator, with \(\omega\)
a primitive cube root,
\[
 E_q(Y)=D_q(\omega Y)D_q(\omega^2Y),\qquad
 D_q(Y)E_q(Y)=D_{3q}(Y^3),\qquad D_{9q}=D_q .
\]
The last equality follows because nine is a square at
every prime. The first step preserves a prime's frequency
class exactly when three is a square there. Otherwise it
exchanges the classes. The root at one is fixed. Also
\(B_{0,9q}=B_{0,q}\), since \(a(9v)=a(v)\) even on
the multiples of each local prime. The two-step partner
is \(E_q(Y)E_{3q}(Y^3)=D_q(Y^9)/D_q(Y)\).

## All numerator maps are invertible

For a polynomial \(C\) let
\(\Lambda_{m,i}C=\sum_j [Y^{mj+i}]C\,Y^j\).
For \(m\) a power of three put
\(E_{q,m}=D_{mq}(Y^m)/D_q(Y)\). Then
\[
 \mathcal T_{q,m,i}(B)=\Lambda_{m,i}(B E_{q,m}),
 \qquad
 \mathcal T_{q,m,i}(B_{x,q})=B_{x+qi,mq}.
\]
Multiply the generating function above and below by
\(E_{q,m}\) and take the indicated section. The result
has numerator degree below \(M\). When applying two
single-digit maps, consume the least significant digit
of the section index first.

The following identities recover any shift directly.
All polynomial residues use the representative of degree
below \(M\). The relations follow from deleting the first
term and iterating,
\[
 B_{x+q,q}=(B_{x,q}+a(x)D_q)/Y,\qquad
 B_{x,q}=Y^{-x/q}B_{0,q}\bmod D_q .
\]
In exponents of \(Y\) within these quotients use arithmetic
modulo \(P\), so \(x/q\) means \(xq^{-1}\bmod P\).
The order of \(Y\) is exactly \(P\), since \(D_q\) has
a primitive pole at every prime divisor of \(P\).
The start-zero numerator is a unit modulo \(D_q\) by
reduction. Consequently all \(P\) shifts are distinct
and the first \(M\) powers of \(Y\) times \(B_{0,q}\)
form a basis.

In normalized coordinates \(B=B_{0,q}F\bmod D_q\),
the output is
\[
 \boxed{\quad
  \mathcal T_{q,m,i}(B)=
  B_{0,mq}\,Y^{-i/m} F(Y^{1/m})\bmod D_{mq} .
 \quad}
\]
For \(F=Y^j\) apply the sample rule to start \(-qj\)
and recover the shift \((j-i)/m\) on the output.
Linearity proves the formula on the basis. Substitution
is well defined because raising the roots of \(D_{mq}\)
to \(1/m\bmod P\) returns the roots of \(D_q\).
The substitution and both multipliers are invertible.
Every fixed section has **full rank \(M\)**, including
each of the nine two-trit choices.

In particular two steps with fixed digit \(i\) permute
the normalized powers by \(j\mapsto(j-i)/9\bmod P\).
Translating the fixed point \(-i/8\) to zero shows that
this operator has order \(\operatorname{ord}_P(9)\).
For example at \(P=7,\ q=8,\ i=0\), the normalized
power \(Y\) goes to \(Y^4\). Equality of denominator
shapes alone cannot identify the state. The rank refers
to the full space of numerator inputs. A particular
set of slopes can visit a smaller set of shifts.

## Actual finite trace and endpoint recovery

At a primitive \(Q=3^b\) phase \(z\) represent a row by
\[
       \sum_{0\le j<T} a(x+qj)z^{f+gj}.
\]
Initially \(f=dx-N,\ g=dq\), for the selected divisor
\(d\) and target label \(N\), both units at three.
The **character step** \(q\) and **phase increment**
\(g\) evolve differently. Let \(m=3^r\mid Q/3\),
\(Z=z^m,\ c=(g,m),\ v=m/c\). The trace keeps precisely
terms with \(m\mid f+gj\). If \(c\nmid f\) discard the row.
Otherwise choose
\[
 \mu=-(f/c)(g/c)^{-1}\bmod v,\qquad
 \mu'=(\mu-T)\bmod v,\qquad
 L=(T+\mu'-\mu)/v .
\]
Use least nonnegative residues and zero digits at \(v=1\).
The surviving indices are \(j=\mu+vk,\ 0\le k<L\).
This includes \(L=0\). The exact state update is
\[
 (x,q,T,f,g)\longmapsto
 \left(x+q\mu,\ qv,\ L,\ (f+g\mu)/m,\ g/c\right).
\]
With \(Y=Z^{g/c}\) the relative trace equals
\[
 Z^{(f+g\mu)/m}
 \frac{B_{x+q\mu,qv}(Y)+
          Y^L B_{x+q(T+\mu'),qv}(Y)}
      {D_{qv}(Y)} .
\]
The first numerator is \(\mathcal T_{q,v,\mu}(B_{x,q})\),
and the second is
\(\mathcal T_{q,v,\mu'}(B_{x+qT,q})\). Their arguments
differ by \(qvL\), as required. Either can instead be
computed directly from its normalized shift. Reduce the
two endpoints separately. Reducing their combined finite
numerator modulo the denominator would always give zero.

At the field level the denominator norm before cancellation
is \(D_{qv}(Z^{g/c})^c\). Indeed the conjugate ratios of
\(z^g\) visit each \(v\)-th root of unity \(c\) times.
The finite sampled formula uses just one factor after
cancelling common powers. The replay compares these
denominators and the numerators by the independent
[cubic adjugate](quadratic_line_radius_cubic_tree.md).

### Step 8 versus step 24

At step 8 with \(3\nmid d\), the first trit
\(\mu=(N-dx)/(8d)\bmod3\) is unique. The weight
step becomes 24 and the phase increment stays \(8d\).
Equivalently split the cofactor progression *before*
the trace into starts \(x+8i\), step 24, with lengths
\(\#\{j<T:j=i\bmod3\}\). Each new phase increment is
\(24d\). For a cubic descent \(c=3,\ v=1\). Only
the start with \(i=\mu\) survives. Its character step
stays 24, and the phase increment becomes \(8d\).
The denominator norm here is a cube. Advancing the
character step to 72 on this first descent is erroneous.
Both methods now give exactly the same state. At the
next trit the increment is a unit and the character
step advances to 72. For all divisors in a common unit
class modulo three, a common start and label give the
same first trit.

Since the poles have orders one or a chosen wheel
prime, at a phase of 3-power order a pole can occur
only at \(z^g=1\). With \(q=24,\ 3\nmid d\) this
happens only when starting at order three. There
is then no cubic descent to discard a wrong start.
If \(D_q(1)=0\), the finite numerator
\(C=B_{x,q}+Y^T B_{x+qT,q}\) vanishes too. Use
\(C'(1)/D_q'(1)\), with \(D_q'(1)=1\) because the
root is simple. Include the original lead phase.
If \(D_q(1)\ne0\), evaluate the quotient directly.
After a surviving first descent at higher order, the
new phase increment is a unit so no such pole remains.

## Cost of restricted numerators

For a single section write \(B_j=\Lambda_{m,j}B\)
and \(E_j=\Lambda_{m,j}E_{q,m}\). Only the following
products are needed,
\[
 \mathcal T_{q,m,i}(B)=
   \sum_{j=0}^{m-1}Y^{[j>i]} B_j E_{(i-j)\bmod m}.
\]
For \(m=3,9\) this takes respectively three or nine
polynomial products per endpoint with operand lengths
at most \(\lceil M/m\rceil\) and
\(\lceil((m-1)M+1)/m\rceil\). This avoids forming
all sections, but a complete output can still have
\(M\) bits. Two successive cubic steps use six products
at the corresponding cubic lengths. For large jumps
avoid the partner of degree \((m-1)M\) entirely.
Compute the actual normalized shift modulo \(P\), then
use at most twice the bit length of \(P\) polynomial
multiplications with modular reduction by repeated
squaring, after obtaining the sampled start. Traversing
successive starts by the single-bit recurrence needs
one shift and at most one XOR with \(D_q\) per step.

There is a shorter option for just coefficient \(j\).
Put \(D_q=\sum_{i=0}^M d_iY^i\). Then
\[
 [Y^j]B_{x,q}=\sum_{i=0}^j d_i a(x+q(j-i))
             =\sum_{i=j+1}^M d_i a(x+q(j-i)).
\]
The first sum follows by multiplication. The bilateral
periodic sequence satisfies the recurrence at every
index, since it does at every index at least \(M\).
This proves the second sum, including negative indices.
Use the sparser side, at most \(\min(j+1,M-j)\) local
character evaluations. Each uses up to one lookup per
selected prime after reducing the arguments. Local bit
tables need \(\sum_{\ell\mid P}\ell\) entries. This
charges the local zero cases and avoids a length-\(P\)
table. The bound covers a single coefficient. It does
not assign this cost to a whole contracted answer.

For the 889-prime solution \(M=10106756\).
Both denominator shapes and both canonical numerators
occupy about 5.05 decimal MB packed. A full two-step
partner takes \(8M+1\) bits, about 10.11 MB. Even if
setup were free, the upper allowance of 20,120 seconds
at 320 decimal GB/s admits fewer than \(5.1\cdot10^9\)
single passes over an \(M\)-bit numerator. This is a
capacity estimate, without a count of the distinct
states needed by a scalar implementation.

At drop seven the full binary field still has degree
\(2Q_0/3^8>2X^2/6561\). One stream over a dense
element would take more than \(2^{332192756}\) years
at the same bandwidth. The small formal norm avoids
that particular representation for a single row.
It leaves the cost of combining all rows and tags
unresolved. The [complete radius](quadratic_line_radius.md)
needs 17,950–20,120 seconds per batch for acquisition,
including shared setup, after the reserve, slot costs,
deterministic proof and independent replay. No change
to the projected 455,418–683,154 T4-years for direct
radius testing or to the conditional discovery model
is supported by this calculation.

## Replay

The [single-thread replay](quadratic_line_radius_wheel_norm.py)
used .58 user and .08 system CPU seconds, .82 wall
seconds and 60,456,960 bytes peak RSS on the M4.
Two first-step norms preserved all frequency sets and
eight exchanged at least one. All 120 maps had full
rank across 1200 basis images. Treating the two-step
zero-digit map as the identity failed on 90 images.
All 654 start shifts and 8244 paired coefficient
formulas passed. Changing local zero to a nonresidue
altered 106 initial bits.

All 2880 live rational nodes, 2304 sampled endpoints,
1440 adjugates and 360 subdivision checks passed,
including 288 cube denominators and 178 empty lists.
The controls produced 2404 errors from reusing the
start numerator, 486 from dropping the inverse shift,
140 from flooring the length and 250 from changing
the step on a nonunit increment. Omitting the pole
correction lost 56 of 144 values. The direct monomial
and formal polynomial checks share one replay.
Independent implementation of the complete descent
remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_wheel_norm.py
~~~
