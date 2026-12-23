# Streaming 33,554,431 screened addresses from 612 bytes

One low-priority M4 thread generated all \(2^{25}-1\) addresses of
the [five-wise sampler](grid_order_new_theta36_axisfive.md) in
**0.0997 CPU seconds**. Range checks, a digest and 2,050 independent
sample checks brought the time to **0.2370 seconds**. The complete
direct native stream produced the same digest. This measures address
selection. Computing the [parity coefficients](grid_order_new_theta36_axisparity.md)
at those positions and proving a selected prime are separate costs.
[Native generator](grid_order_new_theta36_axisstream.cpp) ·
[Replay and Python interface](grid_order_new_theta36_axisstream.py)

## Input convention

Let \(T=37\#=7420738134810\). For a progression \(A+iB\) with
\(\gcd(A,B,T)=1\), the stream returns **indices i** in \([0,T)\)
such that \(\gcd(A+iB,T)=1\). Only \(A,B\bmod T\) are required.
Inputs include 51 words of 96 bits each. Word zero is the intercept.
For \(1\le j<2^{25}\), form
\[
 f(j)=\bigoplus_{k=0}^{24}j_k w_{1+k}
       \ \oplus\ \bigoplus_{k=0}^{24}(j^3)_k w_{26+k},\qquad
 z_j=w_0\oplus f(j).
\]
Use the polynomial basis over \(\mathbf F_2\) with modulus
\(x^{25}+x^3+1\) and bit zero corresponding to 1. FLINT verified
irreducibility. The rank is \(z_j\bmod S\), where
\[
 S=\prod_{p\le37,\ p\mid B} p
   \prod_{p\le37,\ p\nmid B} (p-1)
\]
over primes. Repeated addresses keep their original occurrence numbers.
The finite rank reduction has the same small nonuniformity as the
sampler definition.

The native interface takes each word as three unsigned 32-bit limbs
in least-significant-first order. The Python context manager
\(\texttt{generator(lib,A,B,words)}\) yields a function
\(\texttt{fill(first,output)}\) for any contiguous interval of the
occurrence numbers. Pass a writable contiguous one-dimensional
NumPy uint64 array. This permits regenerating a selected index without
retaining the full sequence.

## Two exact shortcuts

Write \(j=h+\ell\) with \(\ell\) the low byte and h divisible by
256. The disjoint bit supports make this also field addition. The
cross term
\[
 C(h,\ell)=f(h+\ell)+f(h)+f(\ell)
\]
is the linear word map of \(h^2\ell+h\ell^2\), hence bilinear over
\(\mathbf F_2\). For a block, evaluate \(f(h)\) once and take
\(f(\ell)\) from a 256-entry table. When advancing from byte
\(\ell-1\) to \(\ell>0\), the difference in the field is
\(\delta=2^{1+v_2(\ell)}-1\). Update the cross term by xoring
\(C(h,\delta)\). For each of the eight possible carries, two tables
on the middle eight and high nine bits of h give that word. Arbitrary
partial blocks reconstruct their entering state in at most 255 updates.

For an input z set \(R=\lfloor2^{100}/S\rfloor\). Since
\(2^{40}<S\le T<2^{43}\), the multiplier fits in 60 bits. Compute
\[
 q=\left\lfloor\lfloor z/2^{32}\rfloor R/2^{68}\right\rfloor .
\]
Before the final floor the underestimate of \(z/S\) is below
\(2^{-8}+2^{-4}\). Thus \(0\le z-qS<2S\), and one conditional
subtraction of S suffices. Low-word subtraction is exact here since
the unreduced difference fits in 64 bits.

For each prime p, rank the permitted residues in increasing order,
skipping \(-A/B\bmod p\) when \(p\nmid B\). Use mixed radix with
2 changing fastest. Precompute the partial CRT sums for prime groups
\((2,3,5,7,11),(13,17,19),(23,29),(31,37)\). The largest combined
table has 8,323 entries. Each contribution of digit i modulo p is
\(i(T/p)((T/p)^{-1}\bmod p)\bmod T\).

Let D be a product of the first one, two or three group sizes.
For rank \(r<S\), obtain \(\lfloor r/D\rfloor\) by multiplying by
\(\lceil2^s/D\rceil\) and shifting right s places, using \(s=64\)
for the first prefix and 80 for the others. The code checks
\(TD<2^s\), so the upward error is less than \(1/D\) and the
floor is exact. Adjacent quotients give the four digits. Sum the
table entries and reduce modulo T.

## Reproduction and checks

For the timing fixture use the residues of
\(A=2^{332192810}+1\), \(B=2^{332192737}-1\), namely
4,981,111,786,565 and 6,495,360,373,321. This gives
\(S=1103619686400\). The fixed test words are 51 consecutive
96-bit draws from Python Random with seed 72,525,037. The
measurement uses a reusable block of 65,536 outputs (512 KiB).
The generator takes supplied words and coefficients. Timing excludes
their construction, compilation and table setup.

| Comparison | First run | Verification run |
|---|---:|---:|
| Fast path, median ns/address | 2.9335 | 2.9640 |
| Direct path, median ns/address | 53.7834 | 53.3066 |
| Speed ratio | 18.33 | 17.99 |
| Full fast stream, CPU seconds | 0.098176 | 0.099703 |
| Full fast stream with checks, CPU seconds | 0.233734 | 0.237001 |

Each comparison alternated order on three ranges of 262,144
addresses and checked all 786,432 results. The direct method cubes
each field input separately, uses native remainders and divides
through the same four CRT tables. Both complete streams gave
SHA-256 **5c141893cac6fc64fcaec72f6df856470cd875e86bfe64f76a086948c9425f40**
over unsigned little-endian 64-bit addresses. Their common sequence
has sum **124,504,313,273,369,562,174**.

* FLINT polynomial cubing and a separate Python CRT lift checked
  1,078 boundary and random positions and 2,050 entries in the full
  run. Test words included isolated linear and cubic coordinates.
* Fixed 96-bit inputs tested 63 ranks near zero, S, the largest
  representable multiple of S and \(2^{96}-1\). The generator
  rejected a common divisor at each of the 12 primes.
* The extended replay checked all 4,096 subsets of primes dividing
  B, compared the complete direct digest and matched 1,536 entries
  to the separate field and CRT code in the five-wise sampler.
  It took 2.66 CPU seconds excluding compilation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with gmpy2==2.3.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisstream.py --verify-all
~~~
