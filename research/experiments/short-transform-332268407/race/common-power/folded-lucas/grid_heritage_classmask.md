# A 256-position grid for discriminant −76,831

The 256 integral ideals of norm
\(A=12\,923\,632\,698\,648\,127\,961\) in
\(\mathbf Q(\sqrt{-76\,831})\) occupy exactly the 256 nonprincipal ideal
classes, once each. The [replay](grid_heritage_classmask.py) checks the
whole grid by reducing each product separately. This gives an exact
coverage result. The cost of using it to screen candidates is a separate
question.

## The eight choices

Set \(D=76\,831\) and write
\(I(p,b)=(p,(-b+\sqrt{-D})/2)\). The prime \(D\) is 7 modulo 24 and
\(-D\) is a fundamental discriminant. Counting primitive reduced
positive forms gives \(h=257\). Independently, for \(D=7\bmod8\) the
quadratic excess formula gives
\(h=2R-(D-1)/2=257\), where \(R\) counts the nonzero squares in the
lower half of the residues modulo \(D\). The reduced form
\((2,1,9604)\) is nonprincipal, so the class of \(I(2,1)\) generates
the group of prime order 257. Use this class as 1.

| Class | Split prime \(p\) | \(b\) |
|---:|---:|---:|
| 19 | 383 | 567 |
| 38 | 197 | −211 |
| 76 | 349 | 421 |
| 152 | 937 | −75 |
| 47 | 47 | 69 |
| 94 | 2437 | 2529 |
| 188 | 269 | −329 |
| 119 | 17 | −3 |

The primes multiply to \(A\), with \(\log_2 A=63.48664545645811\).
For each row i starting at zero, take \(I(p,b)\) for a one bit and its
conjugate for a zero bit. Since the classes are \(19\cdot2^i\bmod257\),
the class at index \(0\le m\le255\) is \(19(2m-255)\bmod257\). The 256
values are distinct, and the signed integers \(2m-255\) are odd with
absolute value below 257. Thus zero is omitted. These choices exhaust
the ideals of this norm because \(A\) is squarefree and each prime splits.

## Direct checks

For consecutive pairs \((p,b),(q,c)\) in the table, the replay checks
that \(I(p,b)^2\overline{I(q,c)}\) is principal. It prepends the step
from \(I(2,1)\) with exponent \(k=19\) and appends the doubling step
to \(I(383,-567)\). For each step its integer witness \((x,y)\) satisfies

\[
 x^2+Dy^2=4p^k q,\qquad
 x+by=0\bmod 2p,\qquad x-cy=0\bmod 2q.
\]

Reversing either sign makes that congruence fail. Thus
\((x+y\sqrt{-D})/2\) lies in exactly the selected primes above p and q.
The norm forces the multiplicities to be k and 1. This checks the
class relations without relying on the product reduction.

For a second check the replay combines signed roots by CRT at all
eight primes, chooses the odd representative b, and reduces
\((A,b,(D+b^2)/(4A))\). It compares all 256 results to the powers of
the ideal above 2 computed by lifting \(b=1\bmod4\).

## Scope of the minimum

For this discriminant and the pattern \(\{\pm u2^i:0\le i<8\}\), the
product is minimal over all nonzero u and split prime choices. The
replay visits primes in ascending order, including 2. Every one of the
128 inverse pairs of nonzero classes has appeared by 6,343. Each
pattern uses eight distinct inverse pairs, so their smallest available
primes minimize the product for that pattern. Since \(2^8=-1\bmod257\),
doubling and sign changes permute each pattern. Comparing all 16
distinct patterns gives the minimum at \(u=19\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_classmask.py
~~~
