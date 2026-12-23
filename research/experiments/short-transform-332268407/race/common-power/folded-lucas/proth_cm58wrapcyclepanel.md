# Which permutation determinants detect the parity of prime hits?

Two products drawn from the [screened indices](proth_cm58wrappartition.md)
give **identical determinants for every polynomial over \(\mathbf F_3\)
whose irreducible factors have degree at most four**, at every step
of the squaring chain. At reduced exponent 67 one product has two
prime labels and the other has one. A degree-five polynomial separates
them. A second example at exponent 665 agrees through degree six.

After even one squaring, an obstruction holds at every exponent and
every polynomial degree. For a fixed composite part, all positive
prime counts give the same answers. [Replay](proth_cm58wrapcyclepanel.py)

## The observations

Use the [pooled power](proth_cm58wrappooled.md) on a pairwise coprime
set of \(n_i=1+k_i2^M\), \(k_i=29(3073+6i)^2<2^M\), with \(M\)
odd and at least three. Put \(H=\prod n_i\) and use the CRT seed
\(R=3^{k_i}\bmod n_i\) on each component. Write \(G\) for the product
of prime labels. Since each label is two modulo three, \(G\bmod3\)
gives the parity sought.

Let \(T\) be the permutation matrix on **all** residues modulo \(H\)
for multiplication by \(R\). Query
\[
                \det f(T^{2^j})\in\mathbf F_3,\qquad
                f\in\mathbf F_3[X],\quad j\ge0 .
\]
Ordinary Zolotarev signs correspond to \(f=X\). The initial sign
is \((R/H)=(-1)^{\#\text{labels}}\) because each \(k_i\) is odd
and \((3/n_i)=-1\). All its later signs are positive.

The comparisons use the same queries on the two inputs. They cover
products of answers and the zero status of each determinant. A
Jacobi symbol of the scalar \(1+R^{2^j}\) acts on residues by that
scalar, whereas \(I+T^{2^j}\) adds two matrices. The
[shifted scalar probes](proth_cm58wrapsigns.md) are separate
observations. The results here concern determinant data alone.

## Why later steps lose the count

Put \(L=2^M\). At a prime label the seed has order exactly \(L\)
by Euler's criterion. Its permutation has one fixed point and
\(k_i\) cycles of length \(L\). On any composite label all cycle
lengths have two-part below \(L\). Indeed a prime factor with
\(L\mid p-1\) forces \(n_i=p\) by the cofactor bound. Lifting
to a prime power adds only odd factors to the order.

A pair of cycles of lengths \(a,b\) in a CRT product produces
\(\gcd(a,b)\) cycles of length \(\operatorname{lcm}(a,b)\).
After adjoining one prime label, the set of lengths therefore
contains each original length \(a\) together with
\(\operatorname{lcm}(a,L)\). Further prime labels preserve this set.
A cycle of length \(a\) splits under the power \(2^j\) into
\(\gcd(a,2^j)\) cycles of length \(a/\gcd(a,2^j)\). Thus the set
of lengths at each step, and hence singularity for every \(f\),
is the same for all positive prime counts at fixed composite part.

For \(j\ge1\), each original even cycle contributes an even number
of copies of one determinant. If nonzero, their product is one
over \(\mathbf F_3\). Odd cycles keep their lengths and multiplicities
and come exclusively from the fixed points of the prime coordinates
paired with the composite part. This proves the claimed invariance.
It allows tests for whether there is any prime. The parity of two
positive counts can differ.

For example, \(f=X+1\) gives zero exactly when an even cycle
survives. This follows from \(\det(I+C_s)=1-(-1)^s\) for a
cycle matrix \(C_s\). At \(j=M-1\) this detects the presence of
a prime. For the specific prize parameters the
[proper-divisor bound](proth_cm58classlift.md) excludes every
proper prime factor \(p\equiv1\bmod2^{83073797}\). Thus even
\(j=83073796\) suffices for this determinant test. The operator
still has dimension \(H\), and a single prime label contributes
cycles of length \(2^{M-j}\). Evaluating its determinant by
explicit traversal takes at least \(H\) visits.

## Two exact collisions at the initial step as well

Compare \(H_A=n_a n_b\) and \(H_B=n_a n_c\), with \(n_a,n_b\)
prime and \(n_c=pq\) for distinct primes. The second row uses
the unrestricted quadratic list. In the first row all three indices
passed the archived prize-scale sieve, and all four reduced prime
factors exceed its cutoff 805,312,502. Primality and compositeness
here refer to the reduced exponents.

| \(M\) | \(a\) | \(b\) | \(c\) | \(p\) | \(\ell=\operatorname{ord}_p(3^{k_c})\) | Degree limit \(t\) |
|---:|---:|---:|---:|---:|---:|---:|
| 67 | 6,855,346 | 6,855,383 | 6,865,199 | 811,600,721 | 23,188,592 | 4 |
| 665 | 43 | 91 | 129,719 | 929 | 32 | 6 |

Let \(E=\operatorname{lcm}_{1\le d\le t}(3^d-1)\). Every nonzero
root of an allowed polynomial has order dividing \(E\). In the two
rows respectively \(E=1040,880880\), \(\gcd(q-1,E)=16\), and
\(\gcd(\ell,E)=16\). A root causing singularity on the second
product therefore has power-of-two order. Each powered cycle
length has two-part at most \(2^{\max(M-j,0)}\), attained by
the common prime coordinate paired with zeros. This gives the
same singularities as the first product for every \(j\).

On the \(q\) coordinate, three is a square, so all nonzero
cycles occur in even multiplicity. This property persists when
taking products with other cycles. At \(j=0\) the \(p\) coordinate
has an odd number \((p-1)/\ell\) of nonzero cycles. Products of
two even-length cycles have even multiplicity. After cancelling
even multiplicities in a nonsingular determinant, both sides have
one fixed point. The other lengths are \(L,L\) on the first side
and \(L,\ell\) on the second.

For a cycle matrix \(C_s\) and monic irreducible polynomial \(f\)
of degree \(d\) with root \(\alpha\),
\[
 \det f(C_s)=\operatorname{Res}(X^s-1,f)
    =(-1)^{sd}\operatorname{Norm}_{3^d/3}(\alpha^s-1).
\]
In the first row \(\ell\equiv L\bmod 3^d-1\) for \(d=1,2,3\)
and \(\ell\equiv 3^2 L\bmod80\) at \(d=4\). Frobenius preserves
the norm. In the second row \(\ell\equiv L\bmod E\).
The two critical cycle determinants agree in each case, including
\(f=X\). Nonzero scalar factors act equally since both dimensions
are odd. Multiplicativity proves agreement for all allowed products.

At the next degree the following initial determinants separate
the examples. The witnesses are irreducible. For either degree
the GCD of \(3^d-1\) with \(\operatorname{lcm}(L,\ell,q-1)\) is
two, excluding any new singularity.

| \(M\) | \(f\) | \(H_A\) | \(H_B\) |
|---:|---|---:|---:|
| 67 | \(X^5+2X^4+1\) | 1 | 2 |
| 665 | \(X^7+2X^6+X^5+1\) | 2 | 1 |

## Degree bounds for unrestricted permutations

Consider the broader problem of counting, modulo two, cycles of
length divisible by \(L=2^M\) using only these queries on arbitrary
permutations of size \(1+2L\). This model gives a bound for
general cycle data. The two permutations constructed below have
no requirement to arise from modular multiplication.

Take \(E\) to be a common multiple of the orders of all nonzero
roots of queried nonzero polynomials. If \(4E<L\), let \(d\) be
the least positive residue of \(L\bmod4E\), so \(4\mid d<L\).
Use one fixed point and two \(L\)-cycles on one side. On the other
use one fixed point, one \(L\)-cycle, one \(d\)-cycle and
\((L-d)/2\) transpositions. At step zero the resultant formula
equates the \(L\) and \(d\) factors. Transpositions occur evenly,
and any singularity they produce occurs on the common \(L\)-cycle.
Any root order dividing \(d\) also divides \(L\), so this remains
true for all powered lengths. From step one on, every original
even cycle splits evenly. The determinants coincide while the
required parities differ. For adaptive queries the construction
can use the panel observed on the first permutation.

If the distinct irreducible factors have total degree \(D\), take
\(E\le3^D\) by multiplying their field group sizes. At \(M=332192807\)
a guaranteed solution in this model needs **\(D\ge209590325\)**.
Independently, using every factor of degree at most \(t\) allows
\[
 E=\operatorname{lcm}_{d\le t}(3^d-1)
 \ \le\prod_{d\le t}\Phi_d(3)
 \ \le 2^t 3^{\sum_{d\le t}\varphi(d)} .
\]
For the last inequality use the cyclotomic product formula,
bounding the inverse correction by
\(\prod_{k\ge1}(1-3^{-k})^{-1}\le2\) since \(\sum 3^{-k}=1/2\).
At \(t=26257\) the totient sum is 209,571,102 and \(4E<L\)
still holds. At least one factor of degree **26,258** or more
is therefore required in this unrestricted permutation model.

## Checks and costs

FLINT verified the primes and exact divisions, the local orders
at \(p\) and the quadratic characters at \(q\). The replay verified
the archived mask hash, checked the resultants for all 32 and 196
monic irreducibles in the two panels and independently computed
the corresponding field norms at both critical lengths. To bound
singularities it replaced the nonzero \(q\) cycles by two cycles
of length \((q-1)/2\), a multiple of the actual order. This
enlargement preserves all nonsingular signs and produced only
singularities already present on the common prime coordinate.

Direct dense matrices gave 350 independent comparisons with cycle
traversal for moduli up to 65. A toy pair with \(L=65536,d=3136\)
matched at all 17 steps through \(j=16\) on all 32 polynomials
of the degree-four panel. Ball arithmetic verified the degree
bounds. The replay took 0.459 internal CPU seconds on one
low-priority thread, 0.79 seconds elapsed and 72,105,984 peak
resident bytes. Exploratory calculations were additional. GPU
and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcyclepanel.py
~~~
