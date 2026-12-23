# A 920 MiB output for 230 prime-search windows

The grid now puts **26,949,672 distinct integers** with over 100 million
digits into 230 intervals of width \(2^{22}\) in a single series. A
one-byte value at each of the surviving offsets suffices for selection.
Even storing every intervening byte would take **920 MiB**. The two
full-size screens agreed on **19,106,548 exclusions** and **7,843,124
survivors**. The [mask](grid_radial_smooth_screen.mask) records the
screen. The coefficient bytes at that height remain unknown.

The [probability calculation](grid_radial_smooth.py) gives a lower bound
of **50.658676%** for selecting and certifying a prime on a fresh draw
given exact coefficient access. The recorded grid has unknown prime
content. On 810 distinct small inputs the [byte calculation](grid_radial_smooth_read.py)
marked 212 primes and one composite. In the latest run it took 8.570 ms
against 0.111 ms for direct FLINT decisions. Each full window takes at
least \(2^{166096416}\) outer iterations. Computing a separate byte
at each surviving label would shrink the output to **7.48 MiB** but
increase the loop count by over **58×** on every saved row.

## Changing the candidate family

The [previous width bound](grid_radial_shift.md#lower-bound-for-redesigning-a-single-interval)
limited each scale to 35 bits. Keep the offsets small instead. Permit a
large scale \(W/b\) and shorten the random multiplier accordingly.
The new integers reuse the [step certificates](grid_radial_seed.md)
and the [walk](grid_radial_walk.md). Their tests are separate from
the earlier radial and Mersenne lists.

Set \(N=332192810,\ X=2^N,\ H=2^{N+44},\ B=2^{22},\ x=2^{20}\).
Use eight fixed integers \(W_i\), each exactly 3,524 bits. Every one
uses all ten primes through 29. Assign the remaining primes in order
round-robin to the eight families, starting with 31 in family 0.
For each included prime let \(d_p\) be its largest power at most
6,000, or p itself if larger. Start W at 4 and incorporate the primes
in order, multiplying by \(d_p\) and also by p when \(p\le503\).
Stop before the first overflow of 3,524 bits. Shift the result left
by the number of unused bits. Use the offsets
\[
 b\mid\prod_p d_p,\qquad 1\le b\le B,\qquad
 \ell_b=v_2(\sigma(b_{\rm odd}))\le6 .
\]
Here \(\sigma\) sums positive divisors and \(b_{\rm odd}\) is the
odd part of b. The code constructs offsets from prime powers. For
odd p the contribution from \(p^j\) is zero for even j and
\(v_2(p+1)+v_2(j+1)-1\) for odd j, by lifting the exponent.

Take the [sampled step](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct certified 512-bit primes. Put
\[
 L=N+24-\operatorname{bits}(q)-3524,\qquad K=2^L,\qquad
 T=qW_i k,\qquad n_b=1+T/b,\qquad K\le k<2K .
\]
Then \(L\ge221240446,\ 2^{N+22}\le T<2^{N+25}\).
Each label exceeds X and is below \(H<q^3\). Every \(W_i/b\)
is divisible by four. All labels in a row are 1 modulo \(4q\)
and their predecessors divide one T. The scaled indices are exactly
\(b n_b=T+b\).

| Family | Last prime | Offsets per row | Rows | Raw positions | Recorded survivors |
|---:|---:|---:|---:|---:|---:|
| 0 | 18,311 | 115,992 | 28 | 3,247,776 | 959,809 |
| 1 | 18,313 | 120,514 | 28 | 3,374,392 | 995,238 |
| 2 | 18,257 | 123,081 | 27 | 3,323,187 | 973,340 |
| 3 | 18,341 | 117,048 | 29 | 3,394,392 | 989,587 |
| 4 | 18,353 | 109,196 | 31 | 3,385,076 | 978,555 |
| 5 | 18,289 | 118,280 | 29 | 3,430,120 | 991,480 |
| 6 | 18,371 | 116,024 | 29 | 3,364,696 | 968,648 |
| 7 | 18,379 | 118,277 | 29 | 3,430,033 | 986,467 |

## A byte test shared by all offsets

Let \(U=\sum_{j\ge1}z^{j^2}\). For positive m set
\[
 A(m)=[z^m]\frac{(1+2U)^4-1}{8}
     =[z^m](U+3U^2+4U^3+2U^4)\pmod{256}.
\]
By [Jacobi's identity](grid_radial_theta_norm.md#extracting-the-bit)
the integer coefficient is the sum of divisors of m not divisible by
four. All surviving labels are coprime to their offset since the
screen includes every prime in every W. At \(m=T+b=bn\) the sum is
\(\epsilon(b)\sigma(b_{\rm odd})\sigma(n)\), with \(\epsilon=1\)
for odd b and 3 otherwise. Mark exactly when
\[
 A(T+b)=2^{\ell_b+1}\pmod{2^{\ell_b+2}} .
\]
This tests \(\sigma(n)=2\bmod4\) using at most eight bits. Every prime
here passes. A square has odd divisor sum. For any other n, complementary
divisors are congruent modulo four because \(n=1\bmod4\). Each pair
sums to two modulo four. Thus a mark requires exactly one prime with
exponent \(1\bmod4\) and all other exponents even. Every composite mark
has the form \(p s^2\) for prime p and \(s>1\).

The [reduced replay](grid_radial_smooth_read.py) checked the polynomial
expansion against a paired-divisor traversal at all 65,536 positive
indices, including three repeated subwindows. The example
\(8381=29\cdot17^2=1+419\cdot20\) passed the byte test and failed the
proof. Eight further rows used \(q=10007,\ W=4\cdot360360\) and all
seven losses from zero through six. At all 810 retained positions the
bytes agreed with independently computed divisor sums. The
[order and discriminant test](grid_radial_order_tree.md) certified all
212 primes and rejected the one composite mark. A second five-run
median was 8.825 ms against 0.113 ms. The byte times include selection
and exclude witness work.

For a check that applies to the fixed list, the [64-bit field
score](grid_radial_jacobi64.md) can run at just the marked positions.
The scale \(8b\epsilon(b)\sigma(b_{\rm odd})\) is at most
\(24 B^2(1+\log B)<2^{63}\). Using two independent uniform 64-bit
prime fields after fixing the list, the chance that any composite
passes both scores is below **\(5.147\cdot10^{-15}\)** even when
charging all 7,843,124 survivors. This measures false matches under
field sampling, conditional on exact values. It leaves the presence
of a prime on the recorded list open. Both prescribed test fields
rejected the composite in the reduced example. The replay used the
integer Jacobi formula for this check, outside the timings.

The loop visits \(1\le d\le\lfloor\sqrt{T+B}\rfloor\) and all partners
\(e\ge d\) in the window. The lower bound on T alone gives at least
\(2^{166096416}\) outer iterations. A useful next algorithm must
obtain sparse or aggregate results without this traversal. With
7,843,124 recorded positions even assigning a whole year to this step
allows only 4.02 seconds per survivor on average. A final proof and
independent verification also need time.

## Reading only the surviving positions

The [replay](grid_radial_smooth_read.py) also applied the same kernel
to each odd label \(n_b=1+T/b\) directly. The coefficient there is
\(\sigma(n_b)\bmod256\), so the test reads it modulo four. This gives
the identical 213 marks on the 810 small inputs, including the
composite rejected by the proof. The five-run medians include Python
calls and allocation. The direct decisions use FLINT.

| Method on the same 810 labels | Output coefficients | Outer iterations | CPU ms |
|---|---:|---:|---:|
| Eight shared windows | 376,380 | 5,525,485 | 8.570 |
| One coefficient per label | 810 | 67,488,743 | 36.772 |
| Direct primality decisions | — | — | 0.111 |

On the full grid the output shrinks from 964,689,920 bytes to
7,843,124 bytes. To compare the work without timing a prize-size
loop, write \(S=\lfloor\sqrt{T+B}\rfloor\) and let A be the set of
surviving offsets on one row. The replay checks the saved mask and
computes the following integer lower bound on all 230 rows.

\[
 \sum_{b\in A}\frac1{\sqrt b} \ge
 2^{-24}\sum_{b\in A}
 \left\lfloor\frac{2^{24}}{\lceil\sqrt b\rceil}\right\rfloor
 \ge \frac{980726186}{16777216}>58.455.
\]

Since \(B<\sqrt T\), we have \(\sqrt T>S-1\). Separate reads take
\[
 \sum_{b\in A}\left\lfloor\sqrt{1+T/b}\right\rfloor
 >58.455(S-1)-37487>58.45S
\]
outer iterations, using \(|A|\le37487\) and \(S\ge2^{166096416}\).
Every row has a surviving \(b\le15\), and 62 have \(b=1\).
Even the largest single read on each row therefore needs more than
\(S/4\) iterations. These bounds apply to the measured traversal.
They leave open algorithms that compute the coefficient by other means.

## Why a larger common multiple is allowed

For a modulus m and a reduced class c, write \(\theta(y;m,c)\) for
the sum of prime logs up to y in that class. The [small-modulus
estimate](grid_radial_smooth_pnt.md) gives relative error below
\(2^{-143}\) at \(y\ge X/2\) for every \(m\le2^{3524}\) except
possibly multiples of one primitive quadratic conductor
\(f>25878772920\). Two wheels share only primes through 29. Their
common quadratic conductors are at most
\(8\cdot3\cdot5\cdots29=25878772920\), taking the product over
odd primes. Thus **at least seven entire families** retain the
estimate. The calculation allows the worst choice of which to omit.
The search screens all eight.

### Adding q without paying for every character of W separately

For each fixed W we bound simultaneously over \(m\mid W\), reduced
c and \(y\le3H\) the normalized discrepancy
\[
 H^{-1}\left|\varphi(mq)\theta(y;mq,c)
                 -\varphi(m)\theta(y;m,c)\right|.
\]
Take zero discrepancy on a duplicate-factor abort, charged separately.
In the character expansion the terms principal on q give the second
count up to the primes dividing q. Each other character is induced by
a unique primitive character of conductor \(de\), \(1<d\mid q\),
\(e\mid m\). The cost of replacing imprimitive prime sums, including
the principal correction, is at most
\(\varphi(qW)\log(qW)/H\). Take absolute values and allow all
\(e\mid W\) once. Each primitive character lifts at most once for
a given m. The same positive sum bounds every m without summing the
bounds over m.

For \(D\le d<2D,\ E\le e<2E\), the probability of including d in q
is at most \(D^{-0.85}\) on successful draws. The factorization of a
permitted conductor is unique since \(e=\gcd(de,W)\). Enlarge to all
primitive characters in the two dyadic ranges \([DE,2DE)\) and
\([2DE,4DE)\). Use the [maximal Vaughan estimate](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale)
with the trivial twist of modulus one and cutoff \(H^{0.11}\), as
in the [earlier step proof](grid_radial_seed.md#discrepancy-on-the-920562-scales).
The complete period in the short terms is now the conductor itself.
The weighted four terms for each starting point \(J=DE,2DE\) are
\[
 D^{-0.85}(J^3H^{-0.78}+1+J H^{-0.055}+J^2H^{-1/2}).
\]
The second term has no multiplier E. This permits the larger W.
With \(2^{511}\le D\le2^{110948864}, E\le2^{3524}\), the respective
base-two upper bounds are \(-20559793,-434.35,-1624752,-38498183\).
The coefficient is at most \(4096(2+\log(4H))^6<2^{180}\).
There are fewer than \(2^{27+12+1}\) ranges. Including the prime
correction gives an expected discrepancy below \(2^{-214}\) per W.
Markov and the union bound over eight wheels charge less than
\(2^{-111}\) for exceeding \(2^{-100}\) anywhere.

### Row moments and the walk

For a good step and one of the guaranteed families, let \(m=W/b\)
and \(C(m)=m/\varphi(m)\). The endpoints \(mq(K-1)+1\) and
\(mq(2K-1)+1\) lie between \(X/2\) and H. The interval length is
\(mqK\ge X\), and the endpoint sum is at most four times that length.
Both discrepancy terms combined cost less than \(2^{-54}\) relatively.
Only primes above 503 can drop from W's support in m, at most two
since \(503^3>B\). For a uniform k, with s offsets and Y prime hits,
\[
 \mu=\frac{s C(W)(502/503)^2(1-2^{-54})}{\log H}
 \le E Y .
\]
For the [Selberg pair bound](grid_radial_common_density.md#correlation-between-two-scales),
each prime dividing W can be excluded from both harmonic variables
at cost covered by \(C(W)^2\). At a prime outside W and q the two
forbidden classes can coincide only when the prime divides \(b-b'\).
Let J be the product of \(p/(p-1)\) for the smallest primes outside
W whose cumulative product stays below B. This bounds the additional
collision factor since \(0<|b-b'|<B\). With \(Z=K^{0.49999}\),
\[
 E[Y(Y-1)]\le
 \frac{2s(s-1)C(W)^2J(1+2^{-492})^2}{(\log Z)^2}
 +2^{-4300}=V.
\]
The rounding allowance bounds \(B^2 Z^2(1+\log Z)^2/K\).
A valid row probability lower bound is \(h_i=\mu-V/2\).

Start uniformly in \([0,K)\) and add \(t/v\bmod K\) between successive
rows. Take each v independently uniform over 64-bit primes and t
uniform in \([0,v)\). Add K to the current coordinate for k.
The [walk norm bound](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit)
applies because \(K<2^{222000000}\) and every v is odd. It gives
\(\lambda<8.109\cdot10^{-10}\). The miss-set projection argument
allows different row sets and a zero lower bound for each omitted
row. For row counts \(s_i\), take
\[
 \min_j\left(1-\prod_{i\ne j}
          (1-(1-\lambda)h_i)^{s_i}\right).
\]
The minimum occurs at \(j=5\). Subtract duplicate and discrepancy
risk to obtain presence above 0.50658917419. The independent
[GMP replay](grid_radial_smooth_check.cpp) counts admissible offsets
by summing odd divisors over all multiples. It agrees on all eight
counts and weighted checksums. With directed rational rounding and
\(\lambda\) replaced by \(2^{-30}\) it gives over 0.50658917 before
the global losses.

### Composite marks and proof

After screening, a composite mark \(p s^2\) must have \(s>x\).
For each possible s, coprimality with mq follows from \(n=1\bmod mq\).
At \(s\le2^{80}\), divisibility by \(s^2\) picks out one progression
of k, with at least \(2^{L-161}\) terms. The quotients are in a
reduced progression of step mq. By [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708),
summing the prime-quotient probabilities over these s costs per position
at most
\[
 \frac{2C(W)(1+2^{-492})}{(L-161)\log2}
      (1/x+2^{80-L}).
\]
For larger s sum \(1/s^2+1/K\) through \(\sqrt H\), at cost
\(2^{-80}+\sqrt H/K\). Summing over all positions costs less than
0.000002410. This uses each marginal of the walk without assuming
independence. One selected prime and an independent uniform witness
have proof-base loss at most \(216697/2^{511}\). The resulting
lower bound is 0.50658676454 for the fresh experiment with exact
bytes. Every proposed prime still requires the order test and cubic
discriminant check. The prime-count argument gives no speed estimate
for computing the coefficients.

## Full-size reproduction

For a fixed reproducible list the [screen](grid_radial_smooth_screen.py)
uses the archived step q with 110,852,886 bits and \(L=221336424\).
Let D be the old odd primorial through 65,536, Z the archived start,
and \(u_i\) the earlier even row words. The new starting coordinate
is \((ZD+u_0/2)\bmod K\). Each subsequent \(u_i/2\) supplies its low
93,600 bits in big-endian order. Use consecutive 64-bit words, setting
the top and low bit for prime proposals, and rejecting words at least
v when selecting t. The probability theorem above specifies fresh
random inputs independently of this reuse.

For distinct centers divide out q and take their ratio r modulo
\(2^{127}-1\). Equality of labels at offsets b and c would give
\(cr=b\bmod(2^{127}-1)\) in a suitable ordering. Across all 26,335
row pairs the [Euclidean bound](grid_radial_theta_spacing.py) on the
least absolute remainder for multipliers through B exceeded
\(3.49\cdot10^{27}\). Within a row the labels are strictly decreasing.
This proves distinctness on the recorded list.

For primes outside W mark \(b=-T\bmod p\). At primes of W through 503
the residual multiplier \(W/b\) is always divisible by p. At any
larger prime of W only offsets \(b=pu\) can fail and then
\(u=-qk(W/p)\bmod p\), with \(p\nmid u\). Thus one progression with
step p or \(p^2\) handles each prime. The [native code](grid_radial_smooth_screen.cpp)
uses a product of the 229 move denominators to take one inverse per
prime. It updates \(qk\bmod p\) directly, with every wrap checked
by enclosing the fractional coordinate at 128 bits. It took 0.290
CPU seconds for the projection stage after the initial row and stride,
0.884 seconds for the marking loops, and 22.47 CPU seconds including
setup and full-size checks in one run.

The independent mode computes wraps with a common integer denominator,
reconstructs the modular row words with a remainder tree, and uses
array slices for the exclusions. The two modes agreed on all 18,865,520
remainders and all 26,949,672 flags. Full-size arithmetic at rows
0, 120 and 229 reproduced the complete prime tables and row masks.
The three passing samples had gcd one. The rejected samples had
gcd 37, 1,439,257 and 4,637 with the screen product.

The mask packs bits low first over consecutive rows and increasing
offsets, with one for a surviving label. Row and family indices start
at zero. Use load() and multiplier() in the screen program to recover
the row. The offset order and bit losses come from offsets() on that
family's prime powers. The column projections use 32-bit little-endian
remainders over increasing odd primes, in row order.

| Record | SHA-256 |
|---|---|
| Projected row words | 3cc81c85f030685011eb70717bc8759b72b0498220725717d53b3961f287cb8a |
| Survivor mask | 97ccb07b9183d3ee7df3b2ec1c5cf752c40328b72f8fc8e99e02cc3857a96d15 |

Run the probability replay below, then use the same prefix with
grid_radial_smooth_read.py for the byte test and
grid_radial_smooth_screen.py for the recorded grid. Append
--independent for the second full sieve. The independent C++ check
requires C++17 and GMP with the C++ bindings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_smooth.py
~~~
