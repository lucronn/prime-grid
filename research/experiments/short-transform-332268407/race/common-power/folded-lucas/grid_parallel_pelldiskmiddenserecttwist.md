# Counting primes by a single entry of a linear system

The [rectangle](grid_parallel_pelldiskmiddenserectangle.md) admits an
exact count over the integers modulo \(2^{27}\). A weighted 53-bit
version also locates a singleton. A sparse matrix with seven terms
per column gives an invertible system. A second construction needs
only multiplication by five and two marked residues. Its scalar
generating function has one monomial for each prime.

Both versions gave the correct answers in small examples. The sparse
output still has enormous linear recurrence cost. Cyclic shifts give
large displacement rank even at the single evaluation point, so the
usual low-rank method for Toeplitz systems also fails here. Efficient
evaluation of either count remains open.

[Replay](grid_parallel_pelldiskmiddenserecttwist.py) ·
[Field determinant and cutoff](grid_parallel_pelldiskmiddenserectbin.md) ·
[Related orbit proof](grid_parallel_sqsmallroot.md)

## Choosing the two marked residues

Write \(a=A+4i,\ b=B+4j,\ n=1+2^a3^b=1+3t^2\), with
\(A=166096406,\ B=104795165,\ 0\le i,j<8192\) and
\(t=2^{a/2}3^{(b-1)/2}\). Put
\[
 \epsilon=\begin{cases}1&t=3\bmod5,\\-1&t=2\bmod5,\end{cases}
 \qquad l=(\epsilon\,3t-1)/2\bmod n,\qquad w=1+l .
\]
These have orders three and six at every prime divisor of n. Then
\[
 w\in\langle5\rangle\bmod n\ \Longleftrightarrow\ n\text{ is prime}.
 \qquad
 n\text{ prime}\ \Longrightarrow\ 5^{(n-1)/6}=w\bmod n .
\]

For each \(p^e\parallel n\) write \(5^{(p-1)/q}=u_q^{c_{p,q}}\bmod p\)
for \(q=2,3\), with \(u_2=-1,\ u_3=l\). The oriented sums obey
\(\sum e c_{p,q}=1\bmod q\). For two this is the Jacobi symbol
\((5/n)=-1\). For three, in the Eisenstein integers use
\(\pi=1+t\sqrt{-3}\) and \(\rho=(-1+\sqrt{-3})/2\). The factors
of \(\pi\) and its conjugate are coprime because n is odd and
prime to \(3t\). Reduction at each prime of \(\pi\) sends
\(\sqrt{-3}\) to \(3t\), so \(\rho^\epsilon\) maps to l.
Cubic reciprocity at the primary associate \(-\pi\) and the inert
prime five gives \((5/(-\pi))_3=\pi^8\bmod5=\rho^\epsilon\),
by the two values of t modulo five. Multiplicativity gives the
claimed sum, also for composite labels.

Suppose \(5^j=w\bmod n\). For q use \(j_q=6j/q\), so
\(5^{j_q}=u_q\bmod n\). Write \(j_q=q^h J\), \(q\nmid J\).
The q-part of the order of five at every p is \(q^{h+1}=D\),
since its \(j_q\)-th power has order q. Write \(p=1+Dk_p\).
Then \(u_q^{k_p}=u_q^{Jc_{p,q}}\bmod p\). Expanding the product
of all \(p^e\) gives
\[
       (n-1)/D=\sum e k_p=J\bmod q.
\]
Thus D is the full q-part of \(n-1\). For both q together, \(n-1\)
divides every \(p-1\), forcing primality. Conversely the two symbol
sums at a prime show that five has full order and that
\(5^{(n-1)/6}\) has square l and cube minus one. This specifies w.

## An unpowered system with two cuts

Use basis vectors \(e_x\) for the residues modulo n. Let
\(P e_x=e_{5x}\), \(E_x=e_x e_x^T\). For a stride \(k\mid M=(n-1)/6\)
define
\[
 Q=(I-E_1-E_w)P^k,\qquad
 R_n(z)=z e_w^T P^k (I-zQ)^{-1}e_1 .
\]
As a formal series it is exactly
\[
             R_n(z)=[n\text{ prime}]z^{M/k}.
\]
Following the orbit of 1 stops at the first return to 1 or the first
arrival at w. The final row reads only the latter. At a prime this
takes \(M/k\) steps because the order of five is \(6M\). A composite
never reaches w. Taking \(k=1\) makes each edge just multiplication
by five modulo n.

At \(z=1\), solve \((I-Q)x=e_1\) and read \(e_w^TP^kx\). The
system on all residues can be singular. On every cycle that contains
1 or w, cutting incoming edges makes Q nilpotent. This gives a unique
solution there over any commutative ring. On the other cycles zero
is a solution, and every choice there gives the same scalar.

For a selected subset take the direct sum of the systems and sum the
readings. The count C fits modulo \(2^{27}\) even on the entire
rectangle. The desired prime product is \(3^C\bmod5\). With weights
\(1+2^{27}(i+8192j)\) modulo \(2^{53}\), the low 27 bits still
give C. When \(C=1\), the upper 26 bits give the position.

## A nonsingular seven-term matrix

Use \(v=69881265,\ H=3^{v-1},\ Y=P^H,\ L e_x=e_{lx}\).
The [full-grid exclusion](grid_parallel_pelldiskmiddenserectbin.md)
ensures all Y cycles at composites have length coprime to three.
At a prime \(Y^m=L\), where \(m=(n-1)/(3H)\) is divisible by three.
Write \(J=(I+L+L^2)/3\). Over any ring in which three is invertible,
\[
 C_0=I+(I-J)(Y+Y^2),\qquad
 \boxed{\ e_{l^2}^T C_0^{-1}\big[-3(I-L)e_1\big]=[n\text{ prime}]\ } .
\]

The commuting projector J gives two subspaces. On its image \(C_0=I\).
On its kernel \(C_0=I+Y+Y^2\). For any cycle of length d coprime to
three, this latter operator has determinant three. Indeed the product
of \(1+x+x^2\) over all complex d-th roots of unity is three, as
cubing permutes the roots other than one. This integer identity
persists in the chosen ring. At a composite the cycles through
\(1,l,l^2\) are disjoint, since a power of the step cannot have
order three. Solving with \(I+Y+Y^2\) on the right side stays in
the kernel of J and on the cycles of 1 and l. Its \(l^2\) entry is zero.

At a prime use
\[
 (I+Y+Y^2)(I-Y)\sum_{j=0}^{m/3-1}Y^{3j}=I-L .
\]
On the kernel of J, \(I-L\) has inverse \((2I+L)/3\).
This proves invertibility there and gives the solution
\(-3(I-J)(I-Y)\sum_jY^{3j}e_1\). Only the first term of the
sum projects onto \(e_{l^2}\), giving one. Over the field of five
elements the solution has \(2m\) nonzero entries since the first
\(2m/3\) supported powers lie in distinct L-orbits.

For comparison, permutation signs of \(Y^cL^d\) are always
\((-1)^c\) by the Jacobi symbol and the oddness of H. On nonzero
residues the L-orbits are triples, so the block permutation has the
same sign. The total rotation of these triples modulo three is zero
for Y because \(3\mid H\), and zero for L because \(3\mid(n-1)/3\).
No combination of these two invariants distinguishes a prime.

## Cost of the sparse polynomial

Use a common stride and nonzero weights over a field. For a nonempty
set of prime hits write \(D=\max_{\rm hits}M/k\). The exponents
are distinct by unique factorization. If \(r_j\) is the coefficient
of \(z^{j+1}\) in the weighted sum, its infinite Hankel matrix
\((r_{i+j})_{i,j\ge0}\) has rank exactly D. The leading D-square
has a nonzero constant antidiagonal and vanishes beyond it. Later
rows vanish identically. Any realization \(r_j=u^T T^j v\) thus
needs dimension at least D, even for one hit. If k is produced by
s additions starting from one, then \(k\le2^s\), so
\(s+\log_2 D\ge\log_2(\max_{\rm hits} M)\).

| Common stride k | Smallest possible \(\log_2(M/k)\) | Largest |
|---|---:|---:|
| 1 | 332,192,810.20 | 332,277,503.91 |
| H | 221,433,627.25 | 221,518,320.97 |
| \(2^{A-1}3^{B-1}\) | 0 | 84,693.71 |

The last row already needs a stride with a 332,192,811-bit exponent.
The rank bound concerns a representation of the whole impulse
sequence. A direct evaluation at one might bypass it.

## Low displacement at the evaluation point

Take the cyclic shift \(S e_x=e_{x+1}\) on all n residues. For
\(F=I-P+R\) with any rank-r correction, over every field and any
pair \(a,b\bmod n\) other than \((0,0)\),
\[
       \operatorname{rank}(S^a F-F S^b)
             \ge \lceil(n-4)/4\rceil-2r .
\]
For \(R=0\) the four possible output rows of column x are
\(x+a,x+b,5x+a,5x+5b\). At least one same-slope pair is distinct
since four is invertible modulo n. Cross-slope coincidences occur
at at most four x. Hence at least \(n-4\) columns are nonzero.
Each row covers at most four columns, so a row basis requires at
least the stated number of rows. The correction costs at most
twice its rank. Here \(I-Q\) for unit stride uses \(r=2\). Cutting
the zero loop too gives \(r=3\) and an invertible matrix at a prime.

For the seven-term matrix at a prime, the seven slopes
\(1,y l^j,y^2 l^j\) for \(0\le j<3,\ y=5^H\bmod n\) are distinct,
as y has order \(3m\) and \(y^m=l\). The same proof, using the
nonzero coefficients in the field, excludes at most
\(4\binom72=84\) columns and gives rank at least
\(\lceil(n-84)/14\rceil\). The identity slope and at least one
other slope survive in every characteristic except three.
Both lower bounds apply to the inverse when it exists, by multiplying
the displacement on both sides by the inverse and swapping shifts.
Replacing the unit cyclic shift by its zero-padded version changes
the rank by at most two. These bounds concern cyclic displacement
in the given residue order.

## Checks

FLINT over the field of five elements solved the seven-term systems
on the union of the three relevant orbits, using \(v=b-1\) after
checking the prime divisors of each small label. These controls only
require \(v<b\), regardless of parity. The code uses \(3C_0\) and
three times the right side.

| n | Dimension | Output |
|---:|---:|---:|
| 433 | 144 | 1 |
| 34,993 | 714 | 0 |
| 1,259,713 | 84 | 0 |
| 102,036,673 | 576 | 1 |

The unpowered matrix solves at \(z=1,2\) agreed on 433 and 6,913.
Direct walks at five strides on each of eleven labels gave 55
agreements. A 32 by 32 rectangle starting at \(A=6,B=5\) gave
25 positives in 1,024 one-step tests with \(k=M\), all decisions
matching FLINT primality and the previous order test. On the 2 by 2
rectangle starting at \(A=12,B=11\) the common stride gave arrival
times 1 and 16 and Hankel rank 16.

At 433 the displacement ranks over the field of five elements for
shift pairs \((1,1),(5,1),(1,5),(1,0),(1,-1)\) were
430, 432, 433, 432, 432 for the three-cut matrix and 432 in all
five cases for the seven-term matrix. The inverse ranks matched
after swapping shifts. This replay took 0.52 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserecttwist.py
~~~
