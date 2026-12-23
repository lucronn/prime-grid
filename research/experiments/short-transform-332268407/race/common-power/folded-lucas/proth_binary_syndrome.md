# Recovering one or two prime labels from two 46-bit parity sums

Two evaluations of one function would isolate up to two prime labels out
of 8,388,607, subject to a false-hit bound. Computing those two values
efficiently remains open. The direct method still needs a modular power
with a 332,192,877-bit exponent. A [period bound](#period-obstruction)
excludes small fixed linear generators of the whole output sequence.

[Verification script](proth_binary_syndrome.py) · [Candidate enumeration](proth_binary_radix.md)
· [Order proof](proth_binary_phase.md) · [Fourier estimate](proth_binary_compact.md)

## Fixed input

Set \(m=125000000,\ k=41096440,\ N=10^7\). Let \(L_N\) be the lcm
of the odd integers through \(N\). Take the least odd \(x\ge 2^k\)
for which \(32045 L_N^2\) divides \(W=1+2^{m-2}x\). Define
\[
 M=2W-1,\quad E=W(W-1),\quad F=2^E+1.
\]
Use the first \(K=2^{23}-1\) smooth labels in increasing order from the
radix enumeration. Each \(s_i\) is odd, positive, less than 200,000,000
and has all prime factors at most \(N\). Write
\[
 A_i=1+4s_i^2\mid L_N,\qquad d_i=M^2+4s_i^2,\qquad
 n_i=d_i/A_i=1+4E/A_i.
\]
Each candidate exceeds 100 million decimal digits and is 1 modulo every
prime through \(N\). At a prime \(n_i\mid F\). At a composite
\(\gcd(n_i,F)=1\) and every prime factor \(p\) has
\(v_2(p-1)\le m-2\). The last property follows from the factorization
argument in the order proof with \(u=1\). The contradiction there
uses only \(p\equiv1\bmod 2^{m-1}\) and \(p\mid n_i\).

Let \(R\) contain the highest power through \(N\) of each prime
\(p\equiv1\bmod4\). Every \(A_i\mid R\) since \((2s_i)^2=-1\) modulo
each of its prime factors. Also \(\gcd(R,n_i)=1\). The replay counts
332,180 split primes and gives \(R\) bit length 7,210,244.

Put \(H=2(m+k-1)=332192878,\ T=2^H,\ L=2^{32},\ D=T/L\).
The spacing \(64090 L_N^2\) between eligible odd representatives has
28,849,657 bits. Thus \(0\le x/2^k-1<2^{-12246783}\). Substituting
\(M=1+2^{m-1}x\) and \(4s_i^2<2^{58}\) gives
\[
 0<d_i/T-1<2^{-12246780}.
\]

## Shared offsets and parity

Draw a prime \(q\) uniformly in \([2^{95},2^{96})\) and a uniform
\(U\) in \(1,\ldots,q-1\). For \(S=H+68\) set
\[
 t=\lfloor 2^S U/q\rfloor,\qquad \theta=2^{68}RU/q,\qquad
 C=\lfloor L\{\theta\}\rfloor,\qquad f=\{L\theta\}.
\]
Redraw the **pair** unless \(1/8<f<7/8\). Multiplication by
\(L2^{68}R\) permutes the nonzero residues modulo \(q\), so acceptance
is at least \(3/4-2/(2^{95}-1)\). For \(a=C,C+1\) the common bounds are
\[
 |tR/d_i-\theta|<2^{-5000000},\qquad
 |aD/d_i-a/L|<2^{-12246780}.
\]
The first error is at most \(R/T+\theta\,2^{-12246780}\).

Use a 46-bit tag \(b_i\) defined below. For any nonnegative integer \(v\)
define \(P(v)\) as the bitwise XOR of all \(b_i\) with odd
\(\lfloor v/d_i\rfloor\). Evaluate
\[
 G(j)=P(tR\,2^j+CD)\ \mathbin{\mathrm{XOR}}\
      P(tR\,2^j+(C+1)D).
\]
The interval length is \(D<d_i\). A label contributes exactly when the
floors differ. At \(j=E\) the two real floor arguments are
\[
 \frac{t(R/A_i)F}{n_i}-\frac{tR}{d_i}+\frac{aD}{d_i}.
\]
Relative to the first term minus \(\lfloor\theta\rfloor\), the endpoints
are \(-f/L\) and \((1-f)/L\) up to the errors above. Even allowing a
further absolute error \(1/(16L)\) independently at either endpoint,
they straddle zero strictly and differ by less than one. Thus every
prime contributes. A composite can contribute only on the larger event
\[
 \left\|t(R/A_i)F/n_i\right\|<1/L,
\]
where the norm denotes distance to the nearest integer. The accuracy
allowance requires retaining integer parity and the fraction to absolute
precision \(2^{-36}\) before flooring.

For a composite the fixed numerator \((R/A_i)F\) is a unit modulo \(n_i\).
For \(1\le\ell<2^{46}\) its multiple by \(\ell\) divided by \(n_i\)
has distance at least \(1/n_i\) from an integer, and \(2^S/n_i>2^{64}\).
These are the inputs of the compact Fourier estimate. The unguarded
probability of the larger event is below \(4.742\cdot10^{-10}\) per
composite. Multiplying the unrounded bound by \(K\) and dividing by
the acceptance lower bound gives **0.005302782431** as an upper bound
on any composite near-hit. This bound is over a fresh random seed for
the fixed integers, with arbitrary dependence among the labels.

The replay uses \(q=175\cdot2^{88}+1\) and
\(U=31415926535897932384626433832\) as a deterministic example.
It obtains \(C=3312084521\) and the corresponding ordinary 32-bit
target \(L-1-C=982882774\).

## Decode and verify

Identify the nonzero one-based indices with elements of
\(\mathbb F_2[X]/(X^{23}+X^5+1)\), using the bits as coefficients.
Pack \(b_i=(i,i^3)\) with \(i\) in the low 23 bits. For zero, one or
two distinct hits their XOR \((a,b)\) is invertible as a set.

* Zero gives the empty set. A singleton gives \(a\ne0,\ b=a^3\).
* For two hits \(x,y\), \(a=x+y\ne0\) and \(b+a^3=axy\ne0\).
  Solve \(z^2+z=1+b/a^3=c\) by taking the half-trace
  \(z=\sum_{r=0}^{11}c^{4^r}\). Indeed \(z^2+z=c+\mathrm{Tr}(c)\)
  and a soluble equation has trace zero. Verify the equation and
  recover \(az,az+a\).

More hits can alias. Independently check each decoded candidate with
the exact proof \(2^{(n_i-1)/4}\equiv-1\bmod n_i\). The order proof
shows this suffices for this family. A decoded index alone carries no
primality verdict.

The full ordered list of 11,665,336 labels has the digest recorded in
the radix enumeration. Its first \(K\) little-endian four-byte words
have SHA256

    d71d320abe3a78e60ed4336887ef35aae91c14a8a84cc617db027b7d1c54dcdb

A **synthetic** pair of indices 6,000,000 and 8,388,607 gives word
21,949,885,739,647 and maps to \(s=79305961,126226683\). The example
tests encoding and lookup only.

## Modeled coverage

Use the [shared-residue and thinning assumptions](proth_binary_density.md)
with \(p=1.20\cdot10^{-7}\). The pair interaction bound applies here
because any common forbidden residue at a prime above \(N\) requires it
to divide \(s_i-s_j\) or \(s_i+s_j\). Each nonzero absolute value is
below \(N^2\). For \(h\) modeled primes let \(B_j=\binom hj\) and
\(b_j=\binom j2\). Then
\[
 T_7=\sum_{j=1}^7(-1)^{j-1}(j-b_j)B_j
 \le {\bf1}_{1\le h\le2}.
\]
There is equality through seven. Above seven, use
\(jB_j=h\binom{h-1}{j-1}\) and \(b_j B_j=\binom h2\binom{h-2}{j-2}\).
The alternating binomial partial sums give
\[
 h\binom{h-2}{6}-\binom h2\binom{h-3}{5}
 =h\binom{h-2}{6}\left(1-\frac{3(h-1)}{h-2}\right)<0.
\]
For \(\mathbb E B_j\) multiply \(\binom Kj p^j\) by \(1-5b_j/N\)
in positive terms and \((1-2/N)^{-2b_j}\) in negative terms. This gives
a modeled lower bound of 0.5525731377 for one or two primes. Charging
the seed error leaves **0.5472703552** under the model. The prime
density at this fixed representative remains unverified.

## Period obstruction

Let \(\tau\) be \(2^{m-2}\) times the lcm of the odd parts of the
orders of 2 modulo all \(n_i\). At a prime the exact two-part of the
order is \(2^{m-1}\), since \(2^E=-1\) and \(v_2(E)=m-2\). At a
composite each prime factor has \(v_2(p-1)\le m-2\), and lifting to
odd prime powers cannot increase the two-part. Consequently
\[
 2^\tau\equiv
 \begin{cases}
 -1&\text{at a prime},\\
 1&\text{at a composite}
 \end{cases}
 \pmod{n_i}.
\]
The multiplier contains \(A_i\). Thus a shift of \(2\tau\) preserves
every crossing, and a shift of \(\tau\) preserves every composite
crossing in exact arithmetic. At a prime the shift from \(E\) to
\(E+\tau\) changes the phase from \(-tR/d_i\) to \(+tR/d_i\) modulo
one. The new endpoints, up to the stated errors and an integer, are
\((2C+f)/L\) and \((2C+1+f)/L\). Since \(L\) is even, this interval
misses all integers with clearance exceeding the error allowance.
Therefore \(G(E+\tau)\) XOR \(G(E)\) is exactly the XOR of the true
prime tags for exact floors.

If that XOR is nonzero, in particular for one or two primes, every
eventual period \(P_0\) has \(v_2(P_0)\ge m-1\). Otherwise some odd
multiple of \(\tau\) is divisible by \(P_0\), contradicting the
alternation at \(E+r\tau\) for arbitrarily large \(r\). With bounded
endpoint errors the same argument works outside the enlarged composite
near-hit event. At even \(r\) the output is the prime XOR and at odd
\(r\) it is zero.

A fixed \(d\)-dimensional linear update over a finite field of
characteristic two has eventual period with two-part at most
\(2^{\lceil\log_2 d\rceil}\). The nonzero eigenvalues have odd order
and this power kills each unipotent Jordan block. Any fixed readout
inherits the bound, even a nonlinear one. Thus \(d>2^{m-2}\) is
necessary in the nonzero case. For an odd field of size \(q<2^w\),
a nonzero eigenvalue has order dividing \(q^e-1\) for some \(e\le d\).
For even \(e\), lifting gives
\(v_2(q^e-1)=v_2(q-1)+v_2(q+1)+v_2(e)-1\le w+\lfloor\log_2 d\rfloor\).
For odd \(e\) use \(v_2(q-1)\). The unipotent part has odd order,
so \(d\ge 2^{m-1-w}\). An affine update costs one extra dimension.

This rules out small fixed linear state machines that generate the
sequence uniformly in \(j\). Computing only \(G(E)\) is still an open
route. Direct evaluation by reduction modulo twice the lcm of the
\(d_i\) already needs over 249 TB for a dense modulus by the
six-million-label radix bound.

## Replay

The script verified the field polynomial and 2,336 pair decodings
with independent FLINT cube checks. Seven scaled batches produced
2,118 accepted draws, 2,104 exact hit sets and 14 extra composite hits,
all in the deliberately coarse four-bit control. It checked twelve
literal shifted divisions, the period identity on the three smallest
batches and shared modular powering against individual remainders.
The full-scale calculations cover setup, tag arithmetic and bounds.
The two prize-size parity sums remain unevaluated.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_binary_syndrome.py
~~~
