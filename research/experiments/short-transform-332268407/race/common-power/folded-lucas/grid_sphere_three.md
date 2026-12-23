# Three rotations for a quadratic prime search

A single recurrence computed **243 group parities** at the actual
exponent \(k=104795193\). Of these, 109 are odd. The group selected
by \(2t^2+1=0\bmod 3^d\) was odd at each tested depth \(d=1,\ldots,6\).
I chose k after observing the first five depths. Depth six was a new
test. These are coarse groups of the unrestricted sphere. The search
needs the much smaller class at **depth 104,795,177** and its children.
Its parity is unknown.

The [full-width construction and certificate](grid_sphere_threeproof.md)
give **54,450,274 candidates** over 100 million digits after excluding
multiples of five. I eliminated all contributions with
\(3^{52397599}\mid y\) in the target class. A complete search using
the proposed decoder requires at most 35 finer parity answers.

On a reduced, broad grid, computing the rotation screen and confirming
its survivors took 0.058528 CPU seconds against 0.150464 for all direct
tests. For the narrower depth-eight class, direct testing took 0.000093
seconds against 0.008128 with the screen. The explicit transfer grows
too quickly to supply the required answers. The reference remains
[165,480 T4 GPU-years](grid_inspector.md) before confirmation.

[Tree and timing replay](grid_sphere_three.py) ·
[Decoder and model](grid_sphere_threemodel.py) ·
[Full-size replay](grid_sphere_threeproof.py)

## What a mark means

For \(k\ge1\) choose positive odd t prime to three and let
\[
      M=5\cdot9^k,\qquad N_t=M-2t^2>0 .
\]
Mark t when the number of positive solutions of \(x^2+2y^2=N_t\)
is odd. Since \(N_t=3\bmod8\), every representation has both
coordinates odd. The ring \(\mathbf Z[\sqrt{-2}]\) is norm-Euclidean
by rounding both rational coefficients. The units are the two signs.
A prime in this residue class splits by the supplementary laws of
quadratic reciprocity. Its two conjugate prime ideals give one positive
pair. Thus every prime is marked.

More generally an inert prime of odd multiplicity prevents any
representation. Otherwise the positive count is half the product of
\(1+v_p(N_t)\) over split primes, by choosing exponents in the two
conjugate ideals and identifying conjugate choices. There are no axial
solutions. For odd parity exactly one such exponent is 1 modulo 4 and
the others are even. A marked composite must be a prime times a
nontrivial square. Every candidate needs an independent prime proof.

## Three children and one parent

For the points
\[
                 x^2+2t^2+2y^2=5\cdot9^k
\]
we require \(3\nmid t\). Modulo three this forces \(3\nmid x\) and
\(3\mid y\). Modulo nine exactly one relative choice of the signs of
x and t gives \(t=2x\bmod9\). Retain signed representatives satisfying
this convention. Simultaneous negation of x and t and either sign of
y describe the same positive triple.

Level one starts at \((5,1,3)\). With coordinates ordered as \((x,t,y)\),
all subsequent levels follow by
\[
\begin{array}{ll}
 A &: (x-4t,\ 2x+t,\ 3y),\\
 B_+ &: (x-4y,\ 2x+y,\ 3t),\\
 B_- &: (x+4y,\ 2x-y,\ 3t).
\end{array}
\]
The norm is multiplied by nine and the new second coordinate is
twice the first modulo nine. A change of input signs preserves the
multiset after output signs are identified.

For a child \((X,T,Y)\) in the chosen signs, its predecessor coordinates
before choosing the live unit are
\[
        a=(X+4T)/9,\qquad b=(T-2X)/9,\qquad c=Y/3 .
\]
They are integral, odd, and have the lower norm. Since \(X=a-4b\)
is a unit, this triple is primitive at three. At positive parent
level, reducing the norm modulo three shows that a is a unit and just
one of b,c is a unit. If b is the unit, \(X\ne0\bmod3\) forces
\(b=2a\bmod3\), and the norm then gives the same relation modulo nine.
This is the A branch. If c is the unit, choose its sign so it equals
\(2a\bmod9\). The sign of b relative to a distinguishes the two B
branches. At parent level zero only \((1,1,1)\) up to signs occurs,
giving the unique level-one point. All triples are therefore visited
exactly once, with \(3^{k-1}\) triples at level k.

## Computing the folded parities

For a depth d put \(q=3^d\) and
\(\operatorname{fold}(u,q)=\min(u\bmod q,(-u)\bmod q)\).
Track x and t simultaneously signed so \(x=1\bmod3\), and fold y.
The transitions above commute with sign equivalence as multisets.
Combine identical children modulo two, including multiplicities.
At the readout, XOR each state's bit into its folded t entry. This
gives the exact mark parity of each class \(t=\pm r\bmod q\).

Write T for the binary transition matrix and b for the initial state.
The replay generates columns \(b,Tb,T^2b,\ldots\). Binary recurrence
fitting on scalar projections proposes a polynomial P. The program
requires \(P(T)b=0\) on **every state** before it takes a long jump.
Then \(X^{k-1}\bmod P\) gives the weights of the columns. Each scalar
sequence below uses at least twice the verified degree in samples,
so binary recurrence fitting recovers its minimal degree. The target
column uses the unique folded root of \(2r^2+1=0\bmod q\).

| d | Reachable states | Verified vector degree | Target degree | Folded root | Odd classes | Target parity |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 2 | 6 | 4 | 3 | 2 | 3 | 1 |
| 3 | 46 | 23 | 20 | 11 | 7 | 1 |
| 4 | 379 | 258 | 255 | 11 | 15 | 1 |
| 5 | 3,325 | 2,419 | 2,416 | 11 | 47 | 1 |
| 6 | 29,650 | 22,022 | 22,016 | 254 | 109 | 1 |

The complete depth-six histogram, bit r at folded residue r, is

~~~text
0x100800824868860a60a00b2596424180432196980d06036d225244209004301125b25b4d02502490996006094824
~~~

Every histogram projected to its predecessor. Independent checks of
the scalar degrees through depth five agreed. The depth-six run used
44,500 vector samples, 4.100064 CPU seconds to build the graph and
samples, 0.176441 for the recurrence and 0.135822 for the jump and
scalar check.

**Where the transfer stops scaling.** Put \(S=104795177\). At level
\(S-2\), all coordinates have magnitude at most
\(\sqrt5\,3^{S-2}<3^S/2\). At modulus \(3^S\) or higher the state
therefore uniquely identifies the positive triple. By the unique
parent proof all \(3^{S-3}>2^{166096421}\) states there are distinct
and present. A forward implementation tracking all occupied states
cannot reach the first required query. The argument does not bound
a calculation acting only on the requested residue.

## Locating a candidate

The [target family](grid_sphere_threeproof.md#one-root-defines-the-family)
restricts \(t=\pm r\bmod D,\ D=3^S\), where \(2r^2+1=0\bmod D\).
To refine any nonzero unit class at modulus q, use the three folded
residues \(r,r+q,r+2q\) at modulus \(3q\). Read the three children
of the initial class until an odd answer. Return empty if all are even.
Once a class is known odd, the next level requires at most two answers
since two even children imply an odd third. At modulus \(3^{k+1}\)
we have \(0<t<3^{k+1}\). The odd member of the two sign representatives
is the unique possible t. This last sign choice is needed when the
folded index is even.

There are \(1+k-S=17\) refinements, at most \(3+2\cdot16=35\)
questions, one attempt and one independent confirmation. The decoder
on 132,836 reduced searches made 416,847 queries and returned 52,375
marked proposals, including 50,785 primes. Those checks cover all unit
starting classes at the tested levels. They are not draws from the
prize-size distribution.

### Conditional supply model

Use the [quadratic prime-density calculation](proth_diffusion_fareypool.md#supply-model)
with \(\chi(n)=(40/n)\), the primitive quadratic character of conductor
40. This is a heuristic for this fixed finite grid. An asymptotic for
a fixed polynomial would not address the huge coefficients here.

With \(t=|r+2Dj|\) the prime local factors are 2 at two and \(3/2\)
at three, since both are avoided. The factor at five is one because
there is one root. For primes \(p\ge7\) there are \(1+\chi(p)\)
roots by completing the square. Separating off the Dirichlet L-value
gives the constant
\[
 \mathfrak S=\frac{9}{2L(1,\chi)}
 \prod_{p\ge7}\left(1-\frac{\chi(p)}{(p-1)(p-\chi(p))}\right),\qquad
 L(1,\chi)=-\frac1{\sqrt{40}}\sum_{a=1}^{39}\chi(a)
                    \log(2\sin(\pi a/40)).
\]
The finite sum follows by expanding the log-sine Fourier series and
using the real quadratic Gauss sum. The \(3/2\) beyond the factors at
two and three removes the Euler factor at three from the reciprocal
L-value. Use the full 68,062,842 positions since the model already
accounts for multiples of five. The model mean \(\lambda\), using
the extreme logarithms, lies between 1.19018 and 1.19034.

Price a possible composite mark \(p l^2\) using the same prime intensity
for \(N/l^2\) as for N. This is a frozen logarithm approximation. For a
prime \(q\mid l\), the two roots lift to every \(q^{2a}\) and require
\(\chi(q)=1\). The conditional local survival of the remaining cofactor
contributes \((q-1)/(q-2)\) relative to the original polynomial.
Thus the model charge for all \(l>1\), with multiplicity, is
\[
 \lambda\left(\prod_{q\ge7,\ \chi(q)=1}
       \left(1+\frac2{(q-2)(q+1)}\right)-1\right)<0.027415 .
\]
For both products the absolute tail of the logarithm beyond \(Z=65536\)
is at most \(4/(Z-2)\) by summing over all integers. Arb bounds the
arithmetic and truncation errors in this recipe.

Assume independent Poisson counts of primes in the three initial
children with mean \(\lambda/3\) each. The probability of an odd
count in at least one child, less the entire model charge for false
marks, is at least
\[
 1-\left(\frac{1+\exp(-2\lambda/3)}2\right)^3-0.027415
 \ >\ 0.58970 .
\]
This is a modeled selection chance given exact replies. The model
uncertainty is unquantified. No conclusions about the actual presence
of primes follow from the six coarse parities. The one-year
[time allowance](proth_diffusion_pascalrow.md#one-attempt-over-independent-rows)
at 3× or 4× the reference proof cost gives 514,256 or 385,342 seconds
per answer including all shared overhead. The actual cost of these
proofs is unmeasured. A prize also requires priority, independent
verification and publication. [EFF rules](https://www.eff.org/awards/coop/rules)

## Checks and timings

Independent direct square enumeration matched 3,280 positive triples
and 2,912 folded parity bits through level eight. The wider comparison
times a vectorized NumPy sweep and FLINT confirmations against FLINT
tests from Python. The candidate list is supplied for both strategies.
The timing concerns a complete classification of each listed set.

| Level k | Labels after removing 3 and 5 from t | Marks | Primes | Sweep seconds | Sweep plus checks | Direct seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 8,299 | 2,147 | 2,066 | 0.000142 | 0.000655 | 0.001285 |
| 11 | 74,692 | 15,467 | 14,990 | 0.000868 | 0.007203 | 0.016206 |
| 13 | 672,225 | 117,771 | 114,318 | 0.008097 | 0.058528 | 0.150464 |

At level 13 the broad screen plus checks was **2.57×** faster. At
depth two the 224,075-label class took 0.029567 seconds with the
screen versus 0.048107 directly. At depth five, 8,298 labels took
0.009159 versus 0.002189. At depth eight, 307 labels took 0.008128
versus 0.000093. The parity was odd there and 45 labels were prime.
The shrinking target eliminates the measured advantage.

The final tree run used 6.510226 Python CPU seconds, 7.14 seconds
elapsed and 327,680,000 peak resident bytes. The decoder and model used
0.387649 Python CPU seconds and 76,562,432 peak bytes. Exploration was
additional. These ran on one low-priority M4 thread with zero Colab
and GPU use. A useful next calculation must act on the isolated
high-precision class without traversing the full rotation tree.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_three.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_threemodel.py
~~~
