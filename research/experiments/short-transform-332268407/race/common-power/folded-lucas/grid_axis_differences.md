# Three mixed differences and one boundary probe

The [quarter-grid tally](grid_axis_project.md) reduces to **three mixed
finite differences modulo four**. The parity term still spans at least
\(2^{114371852}\) entries in its direct expansion at prize size.
Using the multiplicative symmetry instead gives a single exact probe.
Computing its position takes the existing Euler test's work.
[Replay](grid_axis_differences.py)

## A non-enumerative probe

For the [packed labels](grid_axis_packed.md), let \(n=1+Y^2\),
\(h=Y/2\), \(x=1+a+bY\), and \(0\le a,b<h\). Put
\[
 F(a,b)=\left\lfloor\frac{81(x^4\bmod n)+1}{n}\right\rfloor,\qquad
 B(x)=[(3x)^4=-1\bmod n].
\]
The quarter sum S of F agrees modulo four with the quarter sum of B.
Multiplication by Y leaves both functions invariant. With
\(e=(n-1)/8\) we can read the answer at a single residue, without
finding its representative in the quarter grid:
\[
          S\equiv B(3^{e-1})=[(3^e)^4=-1\bmod n]\pmod4.
\]

At prime n the four hits form one orbit, and three is a quadratic
nonresidue since \(n=5\bmod12\). Euler's criterion places this probe
on the orbit. At composite n the quarter count is a multiple of four.
The probe must miss, since a hit would force each prime divisor to be
one modulo \(2^k\) by the [order and proper-divisor checks](grid_axis_packed.md#common-power-and-readout).
Any odd multiple of e works too. Thus across labels one can use
\(E_*/4\) with the [least shared Euler exponent](grid_axis_mark.md#a-shorter-shared-jump)
\(E_*\).

Binary powering to \(E_*/4\) followed by two squarings uses exactly
the same squarings and multiplications as powering to \(E_*\), including
340,589,452 squarings. Stopping one squaring earlier and comparing
against the [signed target](grid_axis_shortproof.md#the-signed-target)
recovers the existing shorter test.

## Summing with three differences

Write \(h=Dt\), where \(D=2^d\) and t is odd. Fold the grid by adding
all cells congruent in both coordinates modulo D. Call the resulting
\(D\times D\) array G. For forward differences set
\(C_{ij}=(\Delta_a^i\Delta_b^j G)(0,0)\).
Then, with \(r=D-1,\ s=D/2-1\),
\[
             S\equiv C_{rr}+2(C_{sr}+C_{rs})\pmod4.
\]
Indeed the one-axis Newton expansion summed over D points gives
coefficient \(\binom D{i+1}\) on difference i. Since row \(D-1\)
of Pascal's triangle has only odd entries,
\(v_2\binom Dj=d-v_2(j)\) for \(1\le j\le D\).
Modulo four exactly two terms remain, with weights one and two.
Multiplying the two axis rules gives the stated formula.

For parity, every cell of G has odd weight in \(C_{rr}\).
The obstruction also holds without folding. In a direct two-axis
Newton sum of side h, a term of odd weight requires both
\(\binom h{i+1}\) and \(\binom h{j+1}\) odd. In characteristic two,
\((1+z)^h=(1+z^D)^t\), so \(i+1,j+1\) are multiples of D.
The two orders are each at least \(D-1\). Their low d bits are all
ones. Since row i of Pascal's triangle has
\(2^{\operatorname{popcount}(i)}\) odd entries by the binary expansion
of \((1+z)^i\), each such direct difference spans at least \(D^2\)
cells with odd weight.

At the full \(k=114371854\) we have \(d=k/2-1=57185926\).
Truncating either axis below order \(2^{57185926}-1\) always yields
even parity, including on every prime. This rules out a low-order
Newton truncation. A separate arithmetic formula for the high-order
terms could bypass direct expansion.

## Linear relations between translated boundaries

At a prime label, even allowing arbitrary directions, the only nonzero
binary linear relation among the n cyclic translates of the full B
mask uses **all n** translates. This concerns a fixed linear combination
that vanishes at every origin. A step \((u,v)\) on the two axes acts
as translation by \(u+vY\bmod n\), covering diagonal steps as well.

For any boundary hit w the four hits are \(\pm w,\pm Yw\).
Their mask polynomial over \(\mathbf F_2[X]/(X^n-1)\) is
\[
   X^{-w}(1+X^{(1+Y)w})(1+X^{(1-Y)w}).
\]
Both steps are units modulo n, so each factor vanishes only at 1
among nth roots of unity. The roots are distinct since n is odd.
The polynomial therefore has gcd \(X+1\) with \(X^n-1\).
Any annihilating polynomial must be divisible by
\((X^n-1)/(X+1)=1+X+\cdots+X^{n-1}\), proving the claim.

## Checks

* On all 41 small labels the full quarter tally, direct two-axis
  Newton sum, folded three-term sum and one-point probe matched FLINT.
  The two correction terms together changed the result modulo four
  on 21 labels. Polynomial gcds gave rank \(n-1\) on all 14 primes.
* On 784 additional packed examples from 436 to 558 bits, both the
  individual and shared probe gave the same 27 primes as FLINT.
  The complete replay used 0.36 single-thread CPU seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u grid_axis_differences.py
~~~
