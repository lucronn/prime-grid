# Jumping over Lucas–Lehmer updates

Across eight known Mersenne primes, **473 fitted rational formulas
missed all 188,118 held-out targets** when the proposed degree was below
the degree of the usual iterated formula. The controls at the exact
degree got all 18,595 additional targets right. The experiment includes
jumps where the next input is the previous jump's output.

A bound below also covers lookup tables of rational functions with
arbitrary selection of the best entry at every input. It concerns
consecutive possible starting positions. A rule that only works at
widely spaced positions has more freedom.

[Fit and transition checks](principal_trace_jump.py) ·
[Compression of actual checkpoints](principal_rotated_trace.md) ·
[Tests of early sign information](principal_trace_signs.md)

## Interpolation experiment

Take \(M=2^p-1\) prime and \(F(x)=x^2-2,\ t_j=F^{\circ j}(4)\).
The code cross-checks every trace against independent quadratic arithmetic
in the basis \(1,\sqrt3\). It uses p = 61, 89, 107, 127, 521, 607,
1,279 and 2,203. A proposed jump skips L updates by mapping \(t_j\)
directly to \(t_{j+L}\). Use lags 1, 2, 3, 4, 7, 9, 17, 31, 61,
\(\lfloor p/4\rfloor\) and \(\lfloor p/2\rfloor\), stopping at the
final zero. Try degrees \(d=1,2,4,8\), discarding combinations with
fewer than \(2d+2\) pairs.

Fit \(A(x)/B(x)\) with degrees at most d on the first \(2d+1\)
pairs. Each pair \((x,y)\) supplies the linear equation
\(A(x)-yB(x)=0\). Check that both the numerator and denominator
evaluation give the requested ratio, with nonzero denominator.
Compute the rank again with one more pair. Full rank proves that
**no** rational function at that degree fits all those pairs.

| Starting positions, \(d<2^L\) | Fits | Full rank on adding one pair | Further pairs | Hits |
|---|---:|---:|---:|---:|
| Every position | 296 | 296 | 167,572 | 0 |
| Only multiples of L, \(L>1\) | 177 | 177 | 20,546 | 0 |

At \(d=2^L\), all 40 fits recovered the trajectory. In the other
32 controls \(d>2^L\), multiplying the known formula's numerator
and denominator by a common polynomial explains the observed extra
nullity. The counts describe deterministic experiments on related
trajectories. They do not give independent statistical trials.

## An exact limitation for a dictionary of jump formulas

Write \(C_n(z+z^{-1})=z^n+z^{-n}\), so \(C_2=F\) and
\(C_{ab}=C_a\circ C_b\). The element \(\alpha=2+\sqrt3\) has
order \(2^p\) at a prime M. Thus the \(t_j\) through index \(p-2\)
are distinct, as are the prescribed targets at a fixed lag L.

Allow r rational functions over the field, each of degree at most
\(1\le d<2^L\), including arbitrary coefficients tailored to M and L.
At each start choose any function that works. A consecutive successful
run for \(j+L\le p-2\) has length at most
\[
         (\lfloor\log_2(2d)\rfloor+1)(4dr^2+1).
\]

For two consecutive successes using f and g, respectively,
\(g(F(t_j))=F(f(t_j))\). Either this is an identity of rational functions
or after clearing denominators the difference has at most \(4d\) roots.
Every ordered pair of nonconstant entries can thus spend at most
\(4d\) such exceptional transitions along the distinct inputs.

Suppose s successive identity transitions link two nonconstant entries
f and g. Put \(m=2^s>2d\). Then \(g\circ C_m=C_m\circ f\).
Work over the algebraic closure, take \(\zeta\) of order m and write
\(H(z)=f(z+z^{-1})\). The quantity \(C_m(H(z))\) is invariant under
\(z\mapsto\zeta z\).

* If \(H(\zeta z)=\pm H(z)\), a finite nonzero pole would give m
  poles, exceeding \(\deg H=2\deg f\). Thus H is Laurent. Inversion
  symmetry restricts its exponents to \([-\deg f,\deg f]\), and no
  nonzero one there has \(\zeta^i=\pm1\). This contradicts nonconstancy.
* Otherwise write \(H=A+1/A\) in a quadratic extension of the function
  field. Equality of the two \(C_m\) values implies
  \(H(\zeta z)=\lambda A+\lambda^{-1}/A\) for some m-th root
  \(\lambda\ne\pm1\). Solving the two linear equations shows A is rational.
  Hence \(A(\zeta z)\) is either \(\lambda A(z)\) or its reciprocal.
  A finite nonzero zero or pole of A would give m distinct zeros or
  poles in total, but \(\deg A=\deg f\). Thus \(A=c z^{\pm\deg f}\).
  Inversion symmetry gives \(c=\pm1\), so \(f=\pm C_{\deg f}\).

Neither sign of \(C_k\) for \(1\le k\le d\) can produce a successful
jump. Such a hit requires \(2^L\equiv\pm k\bmod 2^{p-j}\) for the
positive sign, or the same congruence shifted by \(2^{p-j-1}\) for
the negative sign. The bounds \(k<2^L\) and \(p-j\ge L+2\) exclude both.

Consequently a segment of nonconstant entries linked by identities
has at most \(b=\lfloor\log_2(2d)\rfloor+1\) vertices. If c entries
are constant, they can supply at most c successful positions since the
targets are distinct. Cutting there and at exceptional edges gives
at most \(c+b(1+c+4d(r-c)^2)\) positions, bounded by the displayed
formula. This proof allows unlimited computation to select entries.

At \(p=337223773,\ L=110664\), there are 337,113,108 possible starts.
A single degree-eight formula has an upper bound of 165 consecutive
successes. For 64 entries of degree at most 256 the bound is 41,943,050.
For 64 entries of degree at most 1,024 it is 201,326,604. These bounds
concern representability. The cost of evaluating the functions and
selecting entries would be additional.

The independent finite-field check enumerated all 16,800 nonconstant
rational maps through degree two over the field of seven elements and
all 78,120 through degree three over the field of five elements. It
tested each identity transition by expanding \(F\circ f\), checking
evenness and substituting \(x^2\mapsto x+2\). In both fields the only
maps sustaining the full required chain were the signed \(C_k\).

## What remains open

A jump used only every L steps can avoid all adjacent pairs in the
proof. Any t distinct prescribed inputs admit a polynomial of degree
at most \(t-1\) storing all t known outputs. To accelerate discovery
that method would need to construct its coefficients cheaply before
knowing the outputs. The multiples-of-L measurements above cover the
eight small prime trajectories. No improvement to the full-scale
discovery estimate is inferred.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_trace_jump.py
~~~
