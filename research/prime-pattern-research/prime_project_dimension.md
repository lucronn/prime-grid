# A projected cubic tag on the 23-shift circle

## Conditional guarantee

Use the [full 23-bit grid](prime_cube_compact.md) and
its original binary indices. Let \(q=2^{23}\) and identify
an index with \(x=\sum_{i=0}^{22} e_i a_i\) in
\(\mathbb F_q\) using a binary basis. Thus addition of
indices means bitwise XOR. One explicit basis is
\(a_i=(\zeta+\zeta^{-1})^i\) with \(\zeta\) of order
\(q+1\) in the original 46-bit field. The base belongs
to the subfield by conjugation. It is neither zero nor
one, since those cases force order dividing two or three.
Its degree is therefore 23, a prime.

Fix the grid, anchor, marks and a deterministic extra
screen. Write \(\mathcal S\) for the set of retained
positions which survive that screen and \(Y=|\mathcal S|\).
Here \(Y\) counts candidates, independently of the shift
interval notation in the grid proof. Require that every
genuine prime survives. The following guarantees concern
one or two true marks with no additional false marks.
Any extra ordinary marks or prior discoveries need the
separate debits in the grid analysis.

Draw a uniform binary subspace \(V\subset\mathbb F_q\)
of dimension \(t=1\) or \(2\), independently of all
these data. Use the quotient map \(\pi\) with kernel \(V\).
The word acquired is the XOR over marks of
\[
                   c(x)=(x,\pi(x^3)).
\]
Its length is \(46-t\) bits. At \(t=1\), select a uniform
nonzero 23-bit direction. At \(t=2\), select another
outside the first span. Every plane has six ordered
bases. Four independent attempts per direction have
combined failure probability at most
\(2^{-92}+2^{-88}\). On exhaustion count a failure.
Reduce the basis to pivot form, clear those pivots in
the argument and drop their positions to implement
\(\pi\).

With one proof attempt and a fair tie between two
surviving pair proposals, the 45-bit conditional loss
for every two-mark support is at most
\[
                       \frac{Y+1}{4(q-1)} .                 \tag{1}
\]
A singleton always succeeds under the decoding policy
below. For the 44-bit variant the one- and two-attempt
losses are bounded in (3). These are conditional on
successful execution and quotient sampling. No uniformity
of prime locations or independence of screen flags is
needed for this step.

## Decoding, including the zero position

The code of index zero is zero. When the entire word is
zero, propose index zero if retained and surviving. This
can use a proof on an empty support. On a nonempty
support of size at most two the only zero word is the
singleton at index zero. A word with first component
zero and second component nonzero is invalid here.

For a nonzero first component \(s\) consider the
\(q/2\) unordered pairs \(\{x,x+s\}\), including the
formal pair \(\{0,s\}\). The latter denotes the singleton
\(s\). If both zero and \(s\) are true marks, proving
\(s\) also succeeds. Hence the zero convention costs
no success probability for finding one prime, though
it cannot determine both support sizes exactly.
If instead the zero index is omitted, debit its
single-slot prime probability, or \(1/q\) and \(2/q\)
at the respective support sizes under an independent
uniform translation of the assignment.

For \(u=x/s\) the cubic sum is
\[
       z=x^3+(x+s)^3=s^3(1+u^2+u).
\]
The binary linear map \(u\mapsto u^2+u\) has kernel
\(\{0,1\}\) and trace-zero image. The unordered pairs
therefore correspond bijectively to the \(q/2\) values
with \(\operatorname{Tr}(z/s^3)=1\). Given the second
component, enumerate its at most \(2^t\) lifts and
apply this trace test. For each passing lift solve
\(u^2+u=1+z/s^3\). For a trace-zero right side \(w\)
one solution is \(\sum_{i=0}^{11} w^{2^{2i}}\), by
telescoping after adding the square. The second root
just exchanges the two positions. Recheck the word
and the original mask.

At the full width each valid word of first component
\(s\ne0\) has either \(2^t\) or \(2^{t-1}\) formal
supports. The former occurs exactly when \(V\) lies
in the kernel of \(z\mapsto\operatorname{Tr}(z/s^3)\).
For fixed \(V\) there are \(q/2^t-1\) such nonzero
differences, since cubing permutes the nonzero field
and the trace pairing is nondegenerate.

Prefer a surviving singleton. For a pair with two
nonzero endpoints require that **both** survive the
extra screen. Order the remaining viable pairs uniformly
and test one endpoint of each in that order until
success or the budget is exhausted. A fair bit suffices
for at most two pairs. For up to four pairs a uniform
permutation can, for instance, be sampled by rejection
from five bits below 24, using the induced order on
the actual pairs. Capping at 64 attempts costs
\(2^{-128}\). At most four support proposals and eight
endpoint screens are needed per decoded word. This
uses the extra screen on the reported endpoints only.
The population \(Y\) is for analysis and need not be
materialized.

## Exact competing directions

Fix true nonzero marked indices \(x,y\) with \(s=x+y\).
Let \(F_s\) count the other unordered pairs of
**nonzero** elements of \(\mathcal S\) with sum \(s\).
Let \(C_s=[s\in\mathcal S]\). Equivalently
\[
 F_s=\frac{|\mathcal S\cap(\mathcal S+s)|}{2}
             -1-[0,s\in\mathcal S],\qquad
                     2F_s+C_s\le Y-2 .
\]
Each false support gives a distinct nonzero difference
between its full cubic sum and the true cubic sum.
This is the bijection just proved, including the
singleton represented by \(\{0,s\}\). The false support
collides precisely when that difference belongs to \(V\).

For a line each such event has probability \(1/(q-1)\),
and the events are disjoint. The conditional one-attempt
loss is **exactly**
\[
            \frac{F_s/2+C_s}{q-1}
               \le\frac{Y+1}{4(q-1)} .                     \tag{2}
\]
This proves (1). Two attempts cover all such supports.
With no extra screening take \(F_s=q/2-2,\ C_s=1\);
the one-attempt pair credit is \(3/4-1/(4(q-1))\).

For a plane let \(h\) count colliding ordinary false
pairs among the \(F_s\). Each nonzero vector lies in
the plane with probability \(3/(q-1)\). Any two
distinct nonzero binary vectors are independent, so
the probability both lie in it is
\(6/((q-1)(q-2))\). Thus put
\[
 L_1=\mathbb E h=\frac{3F_s}{q-1},\qquad
 L_2=\mathbb E\binom h2=\frac{6\binom{F_s}2}{(q-1)(q-2)} .
\]
Charge a singleton collision separately. For
\(0\le h\le3\) the one-attempt loss without a singleton
is \(h/(h+1)\le h/2-\binom h2/4\), and the two-attempt
loss is \(\max(0,1-2/(h+1))\le\binom h2/3\).
The respective upper bounds are
\[
       L_1/2-L_2/4+3C_s/(q-1),\qquad
       L_2/3+3C_s/(q-1).                                   \tag{3}
\]
Both are nondecreasing in \(F_s\) over its allowed
range. These bounds count the dependencies that follow
from a common quotient. They can be averaged over the
actual draw or used on a certified upper event for \(Y\).
There is no need to permute the physical tags.

## Acquiring the shorter word directly

Use the [ordinary circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
of length \(L\) after normalization, with its binary
unary product \(U\), monomial shifts \(v^{u_j/8}\)
and requested index \(J\). For the primitive variant
the initial coefficient sequence must already include
the joint gcd test. The following count is for the
full grid.

After \(j\) shifts keep at each cyclic address one
parity bit \(A\), the first \(j\) bits of the sum
\(B\) of the partial indices, and the \(23-t\) bits
\(C\) of their projected cubic sum, all weighted by
the same shifted input coefficients. Initialize
\((A,B,C)=(U,0,0)\). At a fixed address write a
subscript \(s\) for the source displaced by
\(-u_j/8\) modulo \(L\). Precompute
\[
 d_{jj}=\pi(a_j^3),\qquad
 d_{ij}=\pi(a_i^2a_j+a_i a_j^2)\quad(i<j).
\]
The exact update is
\[
 \begin{aligned}
 A'&=A+A_s,\\
 B'&=(B+B_s,\ A_s),\\
 C'&=C+C_s+d_{jj}A_s+\sum_{i<j}d_{ij}(B_s)_i .
 \end{aligned}
\]
Indeed \((x+a_j)^3=x^3+a_j^3+x^2a_j+xa_j^2\),
and squaring field elements is binary linear. This
operation is coefficientwise. Squaring the entire
cyclic polynomial would move the addresses.
At the last bit read just the two source entries
needed at \(J\), discard \(A'\), and return \(B',C'\).
Before that step \(1+j+(23-t)\le46-t\); the returned
word also has \(46-t\) bits. The omitted cubic bits
are never propagated.

There are 276 constants. With the displayed power
basis they require powers only through 66, 253 sums
and the 276 projections. For bit \(j\), precompute
the linear combination on the \(j+1\) source bits in
two tables with halves of nearly equal length.
Each nonempty table entry uses one XOR from an entry
with a set bit cleared. The total over the stages is
\[
 \sum_{n=1}^{23}
  \left(2^{\lceil n/2\rceil}+2^{\lfloor n/2\rfloor}-2\right)
                   =20427 .
\]
Peak table storage is 6144 four-byte entries, or
24 KiB. Each update uses at most two table reads,
the indicated packed XORs and bit extraction. Counting
every cyclic entry gives \(22L+1\) updates, in addition
to forming \(U\). A shift cycle can be traversed with
one saved source record, reading each old value before
overwriting it. Dense storage still costs \((46-t)L\)
bits if packed at the maximum width, or \(64L\) with
one machine word per entry. The grid size makes this
literal algorithm unaffordable.

Alternatively a reader that enumerates represented
points and recovers their binary indices can XOR the
first component and the projection of each cube directly.
That costs one square, one multiplication, pivot clearing
and packing per returned point after index recovery,
besides the original norm, mask and optional gcd checks.
This alternative charges the complete point search.
The smaller answer width alone gives no measured
reduction in elapsed time or proof cost.
