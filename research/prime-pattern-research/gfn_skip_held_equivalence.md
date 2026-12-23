# Direct check of a scaled wide export

## Worker interface

The [patch](gfn_skip_held_equivalence.py) appends the [host check](gfn_skip_held_equivalence.h)
to the staged quartet validator. It uses the existing GMP linkage.

~~~python
from gfn_skip_held_equivalence import patch

data["quartet_lazy_validate.cpp"] = patch(data["quartet_lazy_validate.cpp"])
~~~

Declare the function in global scope in the CUDA caller.

~~~cpp
bool verify_scaled_equivalent(const uint32_t* scaled_wide, const uint32_t* ordinary_lazy,
                              const uint8_t* ordinary_parity);
~~~

First run the signed export and its validation on the device, including
all eleven signed fields, their parity and the wrap witness. After the
timer, copy the wide result to a separate host vector of 25,165,824
words. Pass it first, then the ordinary six-field reference residues
and their parity bytes. Keep the ordinary output for the GMP prefix
check. The two six-plane images use different primes and canonical
unsigned residues for signed digits. The device validator checks the
link from the new eleven-field image to the scaled wide image.

## Identity

Write \(B=(d2^s)^2\), \(L=2^{22}\), and let S be the product of the
first six new signed transform primes. The transform digit radix is
\(B^2\). The export and independent reference use B. Write X for the
ordinary reference and Y for the scaled export.

The staged decoder validates all six residues per digit. It requires
\(|x_i|\le B/2+2^{24}+1\) and the comparison checks each ordinary
parity. The signed export gives \(-B/2\le y_i<B/2\) at odd indices.
The preceding carry expands this interval by one on both ends at
even indices. Set \(d_i=y_i-Sx_i\). At both radices
\(2^{79}<B<2^{80}\), so \(|d_i|<2S(B-1)\).

If \(Y-SX=w(B^L+1)\), geometric summation gives \(|w|<2S\).
With \(c_0=-w\), the first three digits determine

\[
c_0\equiv -(d_0+Bd_1+B^2d_2)\pmod {B^3}.
\]

The centered representative is unique because \(4S<B^3\). Require
exact division \(Bc_{i+1}=d_i+c_i\) at every index, then require
\(c_L=-c_0\). For valid images the divisions follow from the integer
identity reduced modulo successive powers of B. Conversely the
recurrence telescopes to \(Y-SX=c_L B^L-c_0\), proving equivalence.
The check uses constant auxiliary storage beyond the three images.

## Offline replay · December 21, 2026

The short oracle uses Python integer arithmetic modulo \(B^{32}+1\).
Across the two staged validators it accepted 280 cases and rejected
44 faults. The cases cover positive, negative and zero wraps, both
extra even-digit endpoints, coherent out-of-range images, wrong
scale, cyclic wrap, last-digit corruption in all twelve planes and
bad parity. At X zero and Y one all divisions succeed and only the
final carry check rejects.

The physical oracle repeats a 256-digit panel with \(Y=SX\) over
the integers, then shifts both images by four places with negation
at the seam. The full checks each read 50,331,648 words and
4,194,304 parity bytes. Both rejected a changed final parity.

| Shift | Match in seconds | Last parity rejection in seconds |
| ---: | ---: | ---: |
| 1 | .550512 | .514651 |
| 4 | .624491 | .515335 |

One observation per cell on a low-priority M4 CPU with Clang
undefined-behavior traps. Generation, compilation and replay used
4.14 CPU seconds and 4.56 elapsed seconds, peak RSS 284,295,168 bytes.
These are offline oracle costs. The [scaled checkpoint protocol](gfn_skip_scale_checkpoint.md)
accounts for production work separately. No GPU timing credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 \
  python -B -u gfn_skip_held_equivalence.py --full
~~~
