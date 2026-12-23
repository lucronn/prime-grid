# A quantum measurement after a single modular squaring

For an odd product of two distinct primes, retaining the square gives
a large statistical difference between two experiments on the **same
integer**. For 2047 the difference in event probabilities can reach
**0.405285**. Reading it efficiently is the hard part. The optimal
decision table in the small simulation was built by enumerating the
square roots. A cheap replacement for that table would also yield a
factoring algorithm.

For a 337,223,773-bit Mersenne semiprime, a classical decision looking
at any 2,048 bits of the combined result, even adaptively, has probability
gap below \(2^{-22924}\). This bound applies to a single draw and the
combined value defined below. Full-width arithmetic, coherent access to
the state, and more general quantum algorithms need separate analysis.
[Simulation](keep_square.py) · [Results](keep_square.json)

## Two measurements of the same input

Let \(N=qr\) for distinct odd primes, \(e(t)=\exp(2\pi i t/N)\) and
\(H=\{1,-1,h,-h\}\) the four roots of 1, with \(1<h<N/2\).
Start uniformly over units \(x\bmod N\). Compute \(y=x^2\bmod N\),
apply the additive quantum Fourier transform to the input, and
measure the frequency \(k\) and square \(y\). For the control, also
copy \(\min(x,N-x)\) into an environment register before the transform.
The control preserves interference within each opposite pair. For
a prime these two experiments are identical because the square already
specifies the pair. [What happens if we discard the square](square_state.md)

Given a square \(y\), choose any one root \(x\). The four inputs that
lead to that square are \(xH\). Set \(t=kx\bmod N\),
\(c=\cos(2\pi t/N)\) and \(d=\cos(2\pi ht/N)\). In the experiment and
control respectively,

\[
 P(k\mid y)=\frac{(c+d)^2}{N},\qquad
 P_0(k\mid y)=\frac{c^2+d^2}{N}.
\]

The difference is \(2cd/N\). Replacing \(t\) by any other root of
\(t^2\) swaps or preserves the two cosines, even at nonunits. Both
experiments have the same marginal on \(y\), so recording only
\(z=k^2y\bmod N\) preserves their entire total variation distance.
For any decision \(D(z)\) with values in \([0,1]\), the signed
acceptance gap is

\[
 \delta=\mathbb E_{t\bmod N}
 D(t^2\bmod N)\big[e((1-h)t)+e((1+h)t)\big].                 \tag{1}
\]

Here multiplication of uniform \(k\) by a fixed unit permutes the
indices in the sum. The imaginary parts cancel by pairing opposite
inputs. The control on \(z\) can also be sampled classically by
drawing uniform \(t\), accepting with probability \(c^2\), and
returning \(t^2\bmod N\). The mean acceptance is \(1/2\), and
multiplication by \(h\) exchanges \(c^2\) and \(d^2\).

Choose \(D=1\) when \(cd>0\) to maximize the gap. The resulting
distance is \(\mathbb E|cd|\). The quantity \(2cd\) is the sum
of two cosines of independent uniform angles on grids of sizes
\(q,r\), by the Chinese remainder theorem. Its second moment is
one and its magnitude at most two, giving distance at least \(1/4\).
As both primes grow, the average over those grids converges to the
continuous average. Writing the half-sum and half-difference of the
angles as new angles modulo \(\pi\) gives independent uniform angles
modulo \(\pi\), so the distance tends to \((2/\pi)^2\).

## Turning a working decision into factors

**Exact optimal rule.** Ask for the sign of \(cd\) with \(t=2^j\).
The sign of \(c\) is known. The sign of \(d\) is positive exactly
when bits \(j+1,j+2\) in the binary expansion of \(h/N\) are equal.
No quarter-turn ties occur for an odd denominator. The first bit is
zero. For \(b=\lceil\log_2 N\rceil\), just \(b-1\) replies recover
\(a=\lfloor2^b h/N\rfloor\), giving \(h=\lceil aN/2^b\rceil\).
A gcd with \(h-1\) splits \(N\).

**Any decision with a gap.** Write \(f(t)=D(t^2\bmod N)\) with
Fourier coefficients normalized by \(1/N\). Its real, even spectrum
obeys \(\delta=\widehat f(1-h)+\widehat f(1+h)\) by (1). Apply
a phase of \((-1)^{D(t^2)}\) for a Boolean decision to uniform
\(t\), then apply a Fourier transform. At the four distinct nonzero
frequencies \(\pm(1-h),\pm(1+h)\), the squared amplitudes sum to

\[
 8(\widehat f(1-h)^2+\widehat f(1+h)^2)\ge4\delta^2.
\]

Every such frequency gives a proper factor by gcd. This uses one
phase operation for the rule, which may itself be expensive. For a
quantum decision with acceptance probability \(D\), run its circuit,
flip the accepting phase, then undo the circuit. The clean-workspace
amplitude is \(1-2D\), giving the same lower bound on joint success.
An efficient decision would support factor extraction even without
preparing the original four-root state.

## How much of the measurement must we examine?

Assume \(N=2^p-1=qr\) as above. Allow a classical decision tree
to choose at most \(w\) bits of the canonical \(z\) in (1),
\(1\le w\le p\), with arbitrary postprocessing. Its gap satisfies

\[
 |\delta|\le 8w(1+B)^w 2^{-L/2},\quad
 B=3+2\ln N,\quad L=\lceil p/w\rceil.                       \tag{2}
\]

This uniform bound allows different choices of positions on each
branch and knowledge of the factors when designing the tree.
Randomization preserves the bound by averaging. It counts queried
bits of \(z\) itself. A bit of a computed function of the entire
integer could depend on all \(p\) bits.

To prove (2), start with a product of \(s\le w\) individual bit
signs \((-1)^{z_j}\). The empty product has zero gap. Each bit sign
is the top-bit sign evaluated at a rotation \(2^jz\bmod N\), with
the shift chosen for that bit. The top-bit sign has mean \(1/N\).
For centered nonzero frequency \(u\) its normalized Fourier magnitude
is at most \(1/|u|\), by the geometric sum over the first \(2^{p-1}\)
positions and \(\sin(\pi |u|/N)\ge2|u|/N\). Thus its Fourier
absolute sum is at most \(B\). Multiplying the signs gives a
convolution with absolute sum at most \(B^s\).

For \(\lambda=1\pm h\), the magnitude of
\(\mathbb E_t e(at^2+\lambda t)\) is zero unless
\(g'=\gcd(a,N)\) divides \(\lambda\). Otherwise it is
\(\sqrt{g'/N}\). Grouping translates by \(N/g'\) gives the
vanishing and reduces the other case to a primitive quadratic sum.
For the latter, squaring the magnitude and summing over one variable
at fixed difference leaves only difference zero, since 2 and the
quadratic coefficient are invertible. The unit frequencies therefore
contribute at most \(B^s/\sqrt N\) per \(\lambda\). The zero
frequency vanishes. All other surviving frequencies have
\(g' = g=\gcd(\lambda,N)\), a proper prime factor.

Put \(R=N/g\). Around the cyclic list of \(s\) shifts there is a
gap of at least \(L\) steps. A common rotation therefore puts the
shifts \(j_i\) in \([0,p-L]\). This multiplies frequencies by a
unit, preserving both the zero test and divisibility by \(g\).
For a contributing nonzero multiple of \(g\) the ordinary integer
\(A=\sum_i 2^{j_i}u_i\) is a nonzero multiple of \(g\). Some
\(|u_i|\ge g/(s2^{p-L})\). Fixing the remaining indices constrains
that \(u_i\) to a single residue class modulo \(g\). On each side
of zero its first allowed term costs at most \(s2^{p-L}/g\) in
Fourier magnitude. Later terms cost at most \((1+\ln N)/g\)
together by the harmonic sum. Summing over the \(s\) possible
large indices bounds the exceptional absolute mass by

\[
 \min\!\left(B^s,\,
 2s B^{s-1}(s2^{p-L}+1+\ln N)/g\right)
 \le B^s\min(1,6w^2 R\,2^{-L}).
\]

Multiply by \(1/\sqrt R\) from the Gauss sum and use
\(\min(1,x)\le\sqrt x\). Including the unit frequencies and both
values of \(\lambda\) gives gap at most \(8wB^s2^{-L/2}\)
for the product of signs.

A leaf testing \(j\) distinct bits has indicator equal to a product
of \(j\) factors of the form \((1\pm\mathrm{sign})/2\).
Its weighted sum of absolute coefficients, assigning weight \(B^s\)
to degree \(s\), is \(((1+B)/2)^j\). Summing over at most \(2^w\)
leaves proves (2). At \(p=337223773\), \(1+B<2^{29}\). With
\(w=2048\), \(L=164661\), giving log-base-two gap below
\(14+29\cdot2048-164661/2=-22924.5\). No trial-factor assumption
is needed for this conditional semiprime calculation.

## Experimental scope

The CPU simulation compared 74,238 conditional outcomes on 14
semiprimes. It transformed actual equal-square groups and independently
transformed the two opposite pairs, using 192-bit interval arithmetic.
It tested every unit square through 511. At 2047 it used the square
one, which gives the full distribution of \(z\) by permutation.
All 14 optimal sign tables recovered a nontrivial root, including
622 modulo 2047 in ten lookups. The phase experiment with that table
gave a proper factor with probability 0.669355. The supplied table
contains the information needed for the split.

Another calculation grouped the two linear phases in (1) directly
by \(t^2\), reproduced all three Mersenne distances, and checked
5,146 quadratic sums and 27,176 bit rotations. At 2047, keeping
only the best single bit or best fixed pair reduced the optimal
gap to 0.026655 or 0.035409. A low-priority replay took 1.20 seconds
wall time on the Mac. The large-input results are bounds. A direct
two-register implementation at the benchmark requires 674,447,546
logical qubits just for \(x,y\), before arithmetic and error correction.
A detected factor can be verified directly. A surviving candidate
still requires a deterministic proof of primality.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B keep_square.py
