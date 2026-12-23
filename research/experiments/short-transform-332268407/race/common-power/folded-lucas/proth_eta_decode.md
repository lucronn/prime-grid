# Decoding the first harmonic stage in one reconstruction

The [decoder](proth_eta_decode.py) recovered the full **15,768,580-bit
denominator** from the [31-to-34-bit stage](proth_eta_band34.md)
using only the 3,942,145-byte canonical residue and the prescribed
width. A fresh process decoded the residue in **2.9503 seconds**
elapsed on one low-priority Apple M4 CPU thread. The result equals
the exact product of all 485,556 recorded primes on eligible labels.

The residue itself came from the shared prime loop. This measures
the inverse operation once those bytes are available. Generating
them at deeper cutoffs and splitting the recovered product across
individual labels require further work.

## One lift of the supplied bits

In the [batch fraction](proth_eta_reconstruct.md) let
\[
       \frac{C-1}{P^2}=\frac uv,\quad
       0\le u<v<D=2^\ell,\quad \gcd(u,v)=1,\quad v\ \text{odd}.
\]
Here \(C\) is the canonical binomial residue modulo \(P^2\),
\(P\) is the product of the eligible inputs and \(\ell=15768580\).
Put \(M=D^2\). Since \(P=1\bmod M\), the low block gives
\(x=C-1\bmod M\) with \(xv=u\bmod M\).

Centering the numerator while doubling the modulus gives
\[
       y=2x-1\bmod 2M,\qquad yv=2u-v\bmod 2M.
\]
Changing \(x\) by any multiple of \(M\) leaves \(y\) unchanged.
The numerator \(w=2u-v\) is odd and coprime to \(v\). Both
\(|w|\) and \(v\) are strictly below \(\sqrt{(2M)/2}=D\).
This is the symmetric bound for FLINT's
[public rational reconstruction routine](https://flintlib.org/doc/fmpq.html).
One call returns \(w/v\). Indeed two reduced answers in the stated
range would have cross determinant divisible by \(2M\) but strictly
smaller in absolute value. Recover \(u=(w+v)/2\). This also covers
\(0/1\), represented in the centered calculation by \(-1/1\).

The decoder checks length, padding, denominator and numerator bounds,
parity and the original congruence. These checks require the promised
height bound for uniqueness. For a tentative bound on a new input,
the [separate verification test](proth_eta_reconstruct.md#checking-a-tentative-height)
can check for a larger denominator.

## Replay and measurement

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_decode.py
~~~

The replay first tested all 4,431 reduced fractions over odd denominators
below \(2^\ell\) for \(\ell=1,\ldots,7\). It then generated the
canonical block from the saved records and mask and verified the
block digest. The parent launched a fresh Python interpreter with
only this block on standard input. The decoder path imports neither
the sieve nor the archive code. After the child returned, the parent
multiplied the eligible primes separately, compared the entire
denominator by integer equality, and recomputed the original congruence
with that independent product.

| Measurement | Result |
|---|---:|
| Input width | 31,537,160 bits |
| Recovered numerator | 15,768,579 bits |
| Recovered denominator | 15,768,580 bits |
| Decoder CPU time | 2.9484 s |
| Decoder elapsed time | 2.9503 s |
| Decoder process peak resident memory | 292,667,392 bytes |
| Entire replay elapsed time | 5.36 s |

The internal timers include converting the supplied block, calling
FLINT, converting its answer and checking the resulting fraction.
Interpreter startup and pipe I/O are included in the entire replay.
This was one run on macOS arm64, Python 3.12 and python-flint 0.9.0.
The Python binding loads the public C functions through its existing
extension library. It uses the machine-word layout of FLINT integers
and two such words for a rational.

With the **--stream** option the program reads exactly 3,942,145
little-endian bytes from standard input. It writes unsigned \(u\)
then \(v\), each padded to 1,971,073 little-endian bytes, to standard
output. Timing goes to standard error. The Python function
**decode(raw, height)** accepts other widths under the same hypotheses.

| SHA-256 input | Digest |
|---|---|
| Canonical block | 753fbfbeece8af3e6f5204a86232c76a3e82959219e41da43b605634de3081da |
| Padded denominator | 7d48094ef8802611505197cbca20605dbebdb47572ba3c6cba4d162afbc388fd |
