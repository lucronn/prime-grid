# A quotient check for every archived parent

None of the 67,108,864 grid numbers divides any of the 41 archived
generalized Fermat numbers. The quotient check applies even to
composite grid entries. It gives an independent check of the
[prime-only exclusion by characters and orders](grid_parallel_pelldiskmiddenserectcross.md).
This rules out a direct transfer of a residue by modular reduction.
It leaves the [5,997,837 unresolved entries](grid_parallel_pelldiskmiddenserectwheel.md) open.

[Calculation](grid_parallel_pelldiskmiddenserecttails.py) · [Source list and exponents](../../gfn-archive/audit.py)

## Turning a small quotient into a shared test

Write \(D=2^A3^B\), \(A=166096406,\ B=104795165\). Every grid entry
\(n=1+D16^i81^j\) is one modulo every divisor W of D. Suppose a
positive number N is a multiple of n and \(N/n<2^c\le W\). Then
\[
                  N\bmod W=N/n < 2^c .
\]
This condition is common to every address. In particular one residue
at or above the cutoff excludes the entire grid. A residue of one
would require \(N=n\).

Take \(L=2^m\). For each archived pair use \(N=x^L+y^L\), keeping
the factor two when the archive divides it out. A divisor of the
normalized number must still divide this N. For \((8,1)\) use the
archived \(4^L-2^L+1\) and set the size base \(z=4\). Otherwise
\(z=x\). As \(N\le2z^L\) and \(n>2^{332000000}\), take
\[
 c=1+(L/1024)\operatorname{bitlength}(z^{1024})-332000000.
\]
The replay verifies the coarse label bounds using
\(3^{1000}>2^{1584}\) and \(3^{1000000}<2^{1584963}\).

## Results

The margin is \(\lfloor\log_2(N\bmod W)\rfloor-c\), excluding
the one unit residue. The replay computed each odd base power once
per exponent, then combined them by shifts, addition and subtraction.

| m | W | Parents | Smallest margin in bits | Pair attaining it |
|---:|---|---:|---:|---|
| 27 | \(2^A\) | 33 | 16,800,019 | (12, 5) |
| 28 | \(D\) | 8 | 40,814,373 | (5, 4) |

For \((12,1)\), \(N\bmod 2^A=1\) because \(2L>A\).
Here \(12^L+1>2^{332278000}>n\), eliminating the required equality.
The test took 5.652 CPU seconds for the first group and 15.529 CPU
seconds overall on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserecttails.py
~~~
