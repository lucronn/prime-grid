# A sparse addressed sum for the cyclic kernel

## Protocol · 2026-12-19

Start with [the closed palindrome join](quadratic_line_radius_strip_singular_grid_cmgram.md).
Use the even piece first, fixing the odd center to minus
for a square target. Predict a direct sum from two
endpoint tables without generating the Mahler entries
of the kernel. Group both transformed positions by
their low \(m\) bits. Within each pair of groups,
predict that separable keys recognize exactly the
first \(2m+2\) bits of the joined exponent. Only
equal keys should require a full check. Try one more
bit and omit the correction at the group origins
as controls. Test a second version taking fourth
roots in the matching unit classes, including a
point and line formula for the full address.

Check the exact answer at every square group address
against the independent cone walk. Check the number
of key matches before parity reduction against directly
counted integer labels from the ternary tree. Use
depths 3–6, then 7–9, a balanced split and a second
split differing by two letters where both lengths
allow it. Use every \(m\) that gives a proper low
key. Reject an equality at one mismatch. Compare
the shortcut's key and survivor counts with all
endpoint pairs. Include the cumulative input cost,
even if sorting or label collisions erase a saving
at small sizes.

Seek an upper bound on all surviving pairs via a
divisor sum over one progression, without a uniform
label assumption. Test the divisor majorant on small
integers and on the tree labels. Count the target
inputs, key records and possible full comparisons.
No large powers, GPU, cloud, training or new primality
labels.

### Follow-up after the first replay

Within each matched key with \(s\) bits left, test
an exact contraction using Newton polynomials over
the binary cyclic group ring of width \(M=2^s\).
Predict rank \(\sum_{r=0}^{M-1}(M-b_r)_+\), where
\(b_r=\sum_{j=1}^r2^{v_2(j)}\). Check by binary
row reduction at one through four bits, then five
and six. Compare the two endpoint moments with
direct incidence parity on deterministic subsets
and with the full cone trace on the earlier splits
at one to three remaining bits. Test replacing
the moment by the counts alone. Include the cost
of forming the moments and the scope of the rank
claim. A single wrong slot rejects the rule.

## One address as an incidence problem

Let \(n=p+q=2k+1\), with \(p\) even and \(q\)
odd, \(p,q\ge h\). Set \(D=2^{h+1}\). Use one
record per palindrome of length \(p\), and one per
palindrome of length \(q\) with minus center. These
are the contributing square classes at an even target
exponent \(r\bmod D\). Keep all multiplicities.
For an endpoint of transformed position \(X\) and
closed unit \(\Lambda\), take
\[
    \frac{\Lambda}{(1+20X^2)^2}=5^\rho A^4\bmod 4D,
        \qquad \rho\in\{0,2\},\qquad A=1\bmod4 .
\]
The unit exponent is even. Its residue modulo four
gives \(\rho\), then \(A\) is unique modulo \(D\).
Write \(Y,\sigma,B\) for the other endpoint. By
[the kernel identity](quadratic_line_radius_strip_singular_grid_cmgram.md)
the joined unit of this pair is exactly
\[
             5^{\rho+\sigma}\big(A B(1+20XY)\big)^4\bmod 4D.
\]
This also follows pairwise by starting each palindrome
at the other's endpoint in the symmetric form. Require
\(\rho+\sigma=r\bmod4\), then put
\(C=5^{(r-\rho-\sigma)/4}\bmod D\). The full address
condition is
\[
   AB(1+20XY)=C\bmod D,\qquad
   a+5UY=b\bmod 2^{h-1},                                    \tag{1}
\]
where \(a=(A-1)/4,\ U=AX,\ b=(C/B-1)/4\).
In the expression for \(b\) take the quotient of
units modulo \(D\) before subtracting one. For a
fixed target and second endpoint the required class
of the first endpoint is known.

All these inputs can be generated directly. For
example \(\rho\) is determined by the unit modulo
16, and increasing \(A=1\bmod4\) by \(2^j\) toggles
bit \(j+2\) of \(A^4\) for \(j\ge2\). Lifting the
fourth root needs only a polynomial number of bit
operations in \(h\). The two Möbius branches likewise
use arithmetic on \(O(h)\) bits per sign. No cyclic
index table, discrete-log table or Mahler expansion
of the kernel is required. The small replay uses
explicit group tables for the independent comparisons.

## Matching low keys

Take \(0\le2m\le h-1\), \(Q=2^m\), and split
\[
 U=u_0+Q u,\qquad Y=y_0+Q y,\qquad 0\le u_0,y_0<Q .
\]
Group each table by its low position. For each pair
of groups use the integer keys
\[
        L=a+5U y_0,\qquad R=b-5u_0(Y-y_0).
\]
Then
\[
                 a+5UY-b=L-R+5Q^2u y.                       \tag{2}
\]
Thus the class and \(L=R\bmod Q^2\) are necessary
and sufficient for agreement of the first \(2m+2\)
group exponent bits. In the original coordinates
one can instead group by \(X_0=X\bmod Q\) and
\(Y_0=Y\bmod Q\). The same separation follows from
\[
 (1+20XY)(1+20X_0Y_0)-(1+20XY_0)(1+20X_0Y)
                    =20(X-X_0)(Y-Y_0).
\]
The fourth power gains two bits, and passage to the
group exponent loses two.

The precision is sharp even on actual palindromes.
For any \(m\) with \(2m<h-1\) and both free halves
of length at least \(m+1\), choose the terminal signs
to give \(X=Y=2^m\bmod 2^{m+1}\). This is possible
since every suffix corresponds to one slope class
and the coordinate change is an isometry. Then
\(u_0=y_0=0\) and \(u,y\) are odd, so at the true
full target the two keys disagree in exactly their
next bit. This includes \(m=0\). For \(m\ge1\)
choosing both positions odd makes omission of
\(5u_0 y_0\) in \(R\) fail already modulo two.

If the table sizes are \(L_1=2^{p/2},L_2=2^{(q-1)/2}\),
there are at most \(Q(L_1+L_2)\) key records, counting
repeated records in different group pairs. Sorting
each pair's keys and merging equal intervals gives
a deterministic implementation. The replay uses a
dictionary. Test (1) in full only for the \(P_m\)
matching pairs. Memory can be confined to the input
tables and one group pair at a time.

## A uniform bound on the surviving pairs

The two palindromes have the form \(E E^*\) and
\(F\,{-}\,F^*\), where star is reversal. Rotating
their concatenation halfway through the first gives
\(E^*F\,{-}\,F^*E\), bijectively all minus-centered
palindromes of length \(2k+1\). The
[integer tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
and [trace identity](quadratic_line_radius_strip_singular_grid_cmcycle.md)
therefore give an exact multiplicity interpretation
before reduction modulo two. Each pair produces a
signed \(x=1\bmod4\) with
\[
    N_x=2^{2k+3}-x^2>0,\qquad c^2+5d^2=2N_x,\quad c,d>0 .
\]
Here \(x\) is an integer trace, separate from \(X\).
Since \(n\ge2h+1\), its square is the closed unit
modulo \(4D\). All matching pairs require
\(x^2=5^r\bmod 2^{2m+4}\), hence a single residue
of \(x\bmod 2^{2m+3}\). The normalized sign removes
the second square-root class. The interval of possible
integers has length \(2^{k+5/2}\), so when
\(Z=2^{k-2m}\ge4\) this progression contains at most
\(Z\) positions. At each position the number of
representations is at most \(\tau(N_x)/2\) by the
[ideal count](quadratic_line_radius_strip_singular_grid_cmappell.md).
We may use the weaker \(\tau(N_x)\) below.

For \(Z>1,\ N\le Z^\alpha,\ \alpha\ge1\), one has
\[
          \tau(N)\le 2^\alpha
             \max_{\substack{d\mid N\\ d\le Z}}\tau(d)^\alpha .
\]
To prove this, for \(p^e\parallel N\) split the
logarithm of the divisor count into increments
\(\log((j+1)/j)\), \(j=1,\ldots,e\), each of cost
\(\log p\). Sort the increments by decreasing reward
per cost. They occur in order for each prime.
Taking a fractional prefix up to cost \(\log Z\)
gives at least \((\log\tau(N))/\alpha\) by comparison
with taking a \(1/\alpha\) fraction of every item.
Dropping the last fractional item loses at most
\(\log2\). The remaining prefix gives a divisor
of cost at most \(\log Z\), proving the bound.

Every divisor here is odd. For fixed \(d\le Z\),
the equation \(x^2=2^{2k+3}\bmod d\) has at most
\(2^{\omega(d)}\) solutions, by lifting the simple
roots at each odd prime and combining them. The
progression step is invertible modulo \(d\), so
each solution occurs at most \(Z/d+1\le2Z/d\)
times. Set \(\alpha=(2k+3)/\log_2 Z\). If
\(2^{\alpha+1}\le17\), the required local inequality is
\[
        2^{[j>0]}(j+1)^\alpha
          \le (j+1)^{\alpha+1}\le\binom{j+16}{16}.
\]
Indeed at \(j=0\) equality holds. For \(j\ge1\),
convexity of \((1+t)^{\alpha+1}\) on \(0\le t\le1\)
gives \((1+1/j)^{\alpha+1}\le1+(2^{\alpha+1}-1)/j
\le(j+16)/j\), the ratio of consecutive binomials.
By multiplicativity this bounds
\(2^{\omega(d)}\tau(d)^\alpha\) by the number
\(\tau_{17}(d)\) of ordered factorizations into
17 positive integers. Replacing each maximum by a
sum and using the harmonic bound on each factor gives
\[
 \boxed{\displaystyle
    P_m\le 2^{\alpha+1} Z
       \sum_{d\le Z}\frac{\tau_{17}(d)}d
          \le 2^{\alpha+1}Z(1+\log Z)^{17}.}                  \tag{3}
\]
The last logarithm is natural. No assumptions on
the position distribution or correlations of the
closed labels enter this estimate.

For balanced halves and \(m=k/6+O(\log k)\) with
\(2m\le h-1\), the input generation, key sorting and
full comparisons consequently cost at most
\(2^{2k/3+O(\log k)}\) bit operations. This counts
one addressed trace. Summing all addresses by repeated
application incurs the corresponding repetition.

## Exact parity in the last few bits

In a matched key put \(\lambda=\lfloor L/Q^2\rfloor\),
\(\gamma=\lfloor R/Q^2\rfloor\), and
\(s=h-1-2m,\ M=2^s\). Equation (2) reduces to
\[
                 \lambda-\gamma+5u y=0\bmod M .              \tag{4}
\]
For \(s=1\) a block with point list \(I\) and line
list \(J\) contributes exactly
\[
 |I||J|+|J|\sum_I\lambda+|I|\sum_J\gamma
                        +\left(\sum_Iu\right)\left(\sum_Jy\right)
 \pmod2.
\]
This takes linear work even in a large collision
block. At \(s=0\) the two counts suffice.

For general \(s\) take the group ring
\(\mathcal R=\mathbb F_2[T]/(T^M+1)\) and \(z=T+1\).
Reduce \(u,y,\lambda,\gamma\) modulo \(M\). Put
\[
 \begin{aligned}
 N_r(X)&=\prod_{j=0}^{r-1}(X+T^j),\\
 P(X)&=\sum_I T^\lambda X^u
            =\sum_{r=0}^{M-1}P_r N_r(X),\\
 Q_r&=\sum_J T^{-\gamma} N_r(T^{5y}).
 \end{aligned}
\]
Then (4) contributes
\(\boxed{[T^0]\sum_r P_r Q_r}\) in the group basis.
The Newton expansion uses \(X N_r=N_{r+1}+T^r N_r\),
and the \(Q_r\) require only successive multiplications
by pairs of group monomials. Reversing \(T\) on the
second side turns the final coefficient into a binary
dot product. These are separate linear aggregates on
each input, including when some records repeat.

For arbitrary residue lists the exact binary rank
of the matrix (4) with rows \((u,\lambda)\)
and columns \((y,\gamma)\) is
\[
     \boxed{\displaystyle
       \sum_{r=0}^{M-1}(M-b_r)_+,\qquad
       b_r=\sum_{a=1}^r 2^{v_2(a)} .}                         \tag{5}
\]
Indeed the incidence map sends the coefficient list
of \(P\) in the monomial basis to the list
\(P(T^{5y})\) in the group basis. Permute evaluations
by \(5y\) and use the monic Newton basis, both
invertible changes. In row \(i\), column \(r\) the
entry is \(N_r(T^i)\), zero for \(i<r\). Its order
before truncation when \(i\ge r\) is
\(\sum_{j<r}2^{v_2(i-j)}\). This is at least
\(b_r\), with equality at \(i=r\), since a block
of \(r\) consecutive positive integers includes at
least \(\lfloor r/2^a\rfloor\) multiples of \(2^a\).
Factor \(z^{b_r}\) from each column in the power
series ring before reduction. The remaining matrix
is lower triangular with unit diagonal. Multiplication
by \(z^{b_r}\) alone has rank \((M-b_r)_+\), as
claimed.

This proof lets one omit \(b_r\ge M\) outright,
and keep only \(M-b_r\) digits of \(P_r\) otherwise.
Indeed \(Q_r\) is divisible by \(z^{b_r}\).
Since
\[
 b_r=r+\sum_{a\ge1}2^{a-1}\lfloor r/2^a\rfloor
            =\tfrac12 r\log_2 r+O(r),
\]
the last index kept is asymptotic to
\(2M/\log_2 M\) and the rank to \(M^2/\log_2 M\).
For fixed \(s\) the moment cost is a constant per
record plus a constant per occupied block. For
example one can precompute the Newton expansions
and evaluations with \(O(M^3)\) bit operations and
bits, then spend \(O(M^2)\) bit operations per
record and per block with full-width packed sums.
Use the smaller of this cost and enumerating the
matched pairs. Formula (5) measures the binary
bilinear form on unrestricted inputs. The actual
palindrome lists need not realize all those residues.

## Replay and target cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmgramsum.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmgramsum.py)
used \(n=2h+3\), first even length \(h+(h\bmod2)\)
and that length plus two, for \(3\le h\le9\).
All 15,008 point and line checks and both separations
passed. Using one more bit failed 3,664 times.
Omitting the origin correction failed 5,520 times.
All 892 low target counts and the full matched
multiplicities agreed with the independent integer
tree. All 7,504 square slots agreed with closed
palindromes on the independent cone, also checked
against unrestricted closed walks through depth five.
The divisor prefix construction at a cube-root budget
passed on integers 1 through 1,024 and on 1,084
tree labels. The analytic bound in (3) uses a
slightly different exponent at production.

Across the separate low target calls there were
438 shared input records, 299,436 key records and
15,008 full survivors against 556,480 unfiltered
pairs. These counts charge one call per prefix,
reusing each result to check all target lifts.
In the first range the corresponding key and
survivor counts were 8,124 and 1,184 against 12,736
pairs. On the later range they were 291,312 and
13,824 against 543,744. The records have different
costs. The old two-bit filter alone leaves 278,240
pairs across these calls, fewer than the new key
records at these small depths. The tests establish
correctness and operation counts, without a timing
comparison to a tuned scan.

The Newton contraction passed 96 subset checks and
all 2,704 target slots in 21,406 matched blocks with
one to three bits left. Keeping the two counts alone
changed 1,304 answers. The separate run of these full
target calls generated 943,632 keys. Binary row
elimination at \(s=1,\ldots,6\) gave ranks
\(3,8,24,80,256,848\), agreeing with (5).

The first replay took .23 M4 CPU seconds and .24
wall. The extended replay took .84 CPU and .86 wall.
Total **1.07 M4 CPU seconds**, 1.10 summed wall and
21,413,888 bytes peak RSS. No target powers, model
training, inference, GPU, cloud or new primality labels.

At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md)
take \(k=166490646,\ h=166490621\) and
\(p=k,\ q=k+1\). The two input tables each have
\(2^{83245323}\) records. For \(m=27748591\) the
key count is bounded by \(2^{110993915}\),
\(Z=2^{110993464}\), and \(\alpha<3.000009\).
The logarithm to base two of (3) is below
110,993,914. Thus there is a deterministic reduction
from the previous \(2^{166490645}\) pairs after the
two-bit filter. The key construction and the input
tables alone exceed the rough \(2^{61}\)-bit traffic
allowance at 8.76898 T4-days per answer. At this
split \(s=110993438\), so the explicit final moment
tables are much more expensive than the sparse
survivor checks. The result supplies no measured
change to end-to-end discovery or proof cost.

A next test is whether **the occupied point and line
keys themselves** can be computed as binary sums from
shorter words. It must retain the quotient information
in (4), since equal low keys can have different final
parities.
