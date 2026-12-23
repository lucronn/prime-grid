# Recovering a modular square root from a successful shift predictor

Suppose \(p\) is a prime in the Riesel block and a fixed sign function
\(f\) of a modular square changes sign on at least 95% of the prescribed
shifted pairs. **One coherent phase query to this function recovers a square
root of any nonzero square with probability above 89.998%.** A classical
reduction also exists, but the bound below uses over \(3\cdot10^{19}\)
predictor calls at the benchmark. These are conditional algorithms. The
small control predictor itself computes a modular square root.
[Shift distribution](shift_test.md) · [Simulation](readout_root.py) · [Results](readout_root.json)

## Why the energy concentrates

Write \(e(x)=\exp(2\pi i x)\), \(g(t)=f(t^2\bmod p)\), and
\(\widehat g(k)=p^{-1}\sum_t g(t)e(-kt/p)\). The shift \(s\) ranges
uniformly over the \(L=(p+1)/2^{20}\) consecutive integers centered at
\(p/2\), independently of uniform \(t\). For centered \(k\ne0\),
\[
 K(k)=\mathbb E_s e(ks/p)
      =(-1)^k\frac{\sin(\pi Lk/p)}{L\sin(\pi k/p)},\qquad K(0)=1 .
\]
Parseval gives total energy one and
\[
 \sum_k |\widehat g(k)|^2 K(k)=\mathbb E_{t,s}g(t+s)g(t)\le-0.9.
\]
If \(K(k)\ge-\eta\) outside a set and \(\eta<1\), at most
\(0.1/(1-\eta)\) of the energy is outside, since \(K\ge-1\) everywhere.

* On the complement of \(1\le |k|\le 2^{32}\), take \(\eta=2^{-13}\)
  by \(|K(k)|\le p/(2L|k|)\) for \(k\ne0\). The energy inside is at least
  \(36859/40955\).
* Put \(H=2^{19}\). Even frequencies with \(|k|<H\) have nonnegative
  \(K\). For \(|k|\ge H\), \(\sin(\pi |k|/p)\ge\sin(\pi H/p)\ge3H/p\)
  by concavity on \([0,\pi/6]\). Thus \(\eta=2/3\) works outside the
  **odd** frequencies with \(|k|<H\). Their energy is at least 0.7,
  so one of these \(H\) coefficients has squared magnitude at least
  \(0.7/H>2^{-20}\).

## One phase query

Given \(z=x^2\ne0\bmod p\), evaluate \(F(u)=f(zu^2\bmod p)\). The
identity \(F(u)=g(xu)\) gives \(\widehat F(kx)=\widehat g(k)\).
Start uniformly over \(u\bmod p\), reversibly compute \(zu^2\), apply
the clean phase \(f(zu^2)\) once, erase the arithmetic workspace and
Fourier transform over \(\mathbb Z/p\). The measured frequency
\(\lambda\) has probability \(|\widehat F(\lambda)|^2\).
Compute the canonical integer
\[
                c=\lambda^2 z^{-1}\bmod p.
\]
For \(\lambda=kx\) in the wider band, \(c=k^2\) as an ordinary integer
because \(2^{64}<p\). Whenever \(c=d^2>0\) for an integer \(d\), return
\(\lambda d^{-1}\bmod p\) after squaring to verify. This works for either
root and uses no search through the band. The input \(z=0\) needs no query.

The model supplies an exact phase oracle and an ideal Fourier transform.
A gate implementation must pay for coherent evaluation, clean workspace
and the transform. Even the index needs 332,192,839 logical qubits.
This reduction assumes primality and makes no primality decision.

## A restriction on reducing the input modulo a smaller integer

The narrow-band peak excludes every predictor of the form
\(f(z)=D(((az+b)\bmod p)\bmod q)\) for \(1\le q\le p/2^{78}\),
\(a\ne0\bmod p\) and an arbitrary sign table \(D\).
Expand \(D\) into tones \(e(jz/q)\), whose coefficients have absolute
sum at most \(\sqrt q\) by Parseval. Each such tone, restricted to
\(0\le z<p\), has normalized Fourier absolute sum below \(3+\ln p\)
on the \(p\)-grid. Its nearest frequency costs at most one. On either
side the \(i\)-th nearest remaining frequency costs at most
\(1/(2i-1)\) by the geometric sum. The affine permutation preserves the
absolute sum. For \(k\ne0\) the constant term contributes zero to
\(\widehat g(k)\), and every other term has normalized magnitude
\(p^{-1/2}\) by the quadratic Gauss sum. Hence
\[
 |\widehat g(k)|\le(3+\ln p)\sqrt{q/p}<2^{29-39}=2^{-10}.
\]
This contradicts the required peak.

## A classical algorithm with an explicit call budget

Let \(J=332192839\), \(M=2^{29}\), and fix an unknown \(\lambda\) with
\(|\widehat F(\lambda)|^2\ge0.7/H\) from the narrow band after scaling.
Draw \(a,b\) independently uniformly modulo \(p\). Each offset \(v\)
costs \(M\) predictor calls and one length-\(M\) transform, giving all bins
\[
 Y_c(v)=M^{-1}\sum_{j=0}^{M-1}F(v+aj)e(bj/p-cj/M).
\]
Consider the bin nearest \(M(a\lambda+b)/p\) modulo \(M\). The algorithm
tries all bins. Writing \(D_M(y)=M^{-1}\sum_{j<M}e(jy)\), Fourier
inversion gives in this bin
\[
 Y_c(v)=A e(\lambda v/p)+E(v),\qquad
 A=\widehat F(\lambda)D_M((a\lambda+b)/p-c/M).
\]
Here \(|A|^2\ge(4/\pi^2)(0.7/H)>1/(4H)\) by the geometric sum within
half a bin. Conditional on \(a\lambda+b\), each \(ak+b\) for
\(k\ne\lambda\) is uniform. Its expected squared window weight is
\(1/M\) by orthogonality since \(M<p\). Orthogonality in uniform \(v\)
then gives \(\mathbb E_{a,b}\mathbb E_v|E(v)|^2\le1/M\).
By Markov, except with probability at most \(256H/M=1/4\), the chosen
bin has \(\mathbb E_v|E(v)|^2\le |A|^2/64\).

For each \(d=2^j\), \(0\le j<J\), estimate \(\lambda d/p\) modulo one
by the phase in turns of \(Y_c(v+d)\overline{Y_c(v)}\). On a good bin,
both errors are at most \(3|A|/8\) except with probability at most
\(2/9\) by Markov and a union bound. Such a phase has error at most
\(\arcsin(3/8)/\pi\) by the tangent to each error disk. Even allowing
another \(1/1024\) turn from rounding gives error below \(1/8\). Outputs
at zero amplitude can be arbitrary.

Use the same \(R=\lceil8\ln(4J)\rceil=169\) independent uniform offsets
for every shift. For a fixed shift, Hoeffding's bound gives probability
at most \(\exp(-R/8)\) that a strict majority misses the required
accuracy. A union bound gives simultaneous majorities except with
probability at most \(1/4\). All possible centers within \(1/8\) turn of
a strict majority are pairwise within \(1/4\) turn because any two
majorities overlap. Unwrap around one center. The other centers lie
within a half-turn interval there and thus span at most \(1/4\) turn.
Its midpoint estimates the true phase within \(1/8\).

Starting at \(j=J-1\), at each preceding level take the closer of the
two half-lifts to that level's estimate. The correct choice lies within
\(1/8+1/16<1/4\) of the estimate, and halves the propagated error.
The final error in \(\lambda/p\) is at most \(2^{-J-2}\), sufficient
to round to \(\lambda\) modulo \(p\). Try the verified integer-square
decoder on each recovered frequency.

Success is at least \((3/4)^2=9/16\). This construction uses
\((J+1)RM=30{,}140{,}249{,}732{,}043{,}243{,}520\) calls, about
103 billion serial years **if** each took 108 ms, before transform
and arithmetic costs. This is an upper bound for one algorithm.
The 108 ms is half the proposed screening budget per pair.

## Independent checks

The six small prime inputs use \(L=(p+1)/32\), \(H=16\), and the
actual positive control with \(r=z^{(p+1)/4}\bmod p\) and output
\(\operatorname{sgn}\cos(2\pi r/p)\operatorname{sgn}\cos(4\pi r/p)\).
For \(z=2\), a 160-bit interval FFT of its oracle state matched the
independently scaled two-cosine transform at all 97,530 frequencies.
The probability of a verified root ranged from 96.6287% to 99.3665%.
At \(p=1279\), transforming the probabilities back recovered the
direct pair count. All 10,224 narrow-band decodes over every nonzero
square there passed exact integer checks.

A separate small classical simulation used 64 bins and nine offsets.
With 6,912 calls it obtained both roots 229 and 1,050 of 2 modulo 1,279.
The reduced parameters illustrate the algorithm on this control.
The probability guarantee uses the larger parameters in the proof.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B readout_root.py
