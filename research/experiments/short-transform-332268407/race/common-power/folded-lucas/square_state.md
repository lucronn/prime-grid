# What a Fourier measurement sees after discarding the square

For odd \(N\), start with uniform amplitudes on the \(\phi=\varphi(N)\)
units \(x\), compute \(x^2\bmod N\) and discard the square. Only
pairs with equal squares retain coherence. The density operator is

\[
 \rho=\frac1\phi\sum_{x\text{ unit}}\sum_{h\in H}|x\rangle\langle hx|,
 \quad H=\{h:h^2=1\bmod N\}.
\]

A prime has only the two roots \(1,-1\). Each additional distinct
prime factor doubles the root count by the Chinese remainder theorem.
With \(m\) independent copies we allow an arbitrary joint phase
function on the input labels, including cross terms, then one of the
two transforms below followed by measurement. We compare the output
with a uniform draw on the transform labels. Total variation bounds
the change in probability of any event on those labels. It does not
bound the signal when [the square is retained](keep_square.md).

At \(N=2^{337223773}-1\), conditional on the [archived 84-bit
screen](../../broad-screen/ranking.json), the following bounds hold.

| Transform | Total variation for one copy | Total variation for a billion copies |
| --- | ---: | ---: |
| Additive Fourier modulo \(N\) | \(<2.28\cdot10^{-10}\) | \(<7.21\cdot10^{-6}\) |
| Binary Hadamard after merging opposite signs | \(<2^{-14638}\) | \(<2^{-14622}\) |

## Additive Fourier sampling

For a distribution \(P\) on \(D\) labels write
\(\chi^2=D^{-1}\sum_k(DP(k)-1)^2\). Total variation from uniform
is at most \(\sqrt{\chi^2}/2\) by Cauchy–Schwarz. The Fourier
coefficients of \(DP\) are weighted counts of input differences
\(x-hx\) divided by \(\phi\) in one register, with the applied
phase differences as weights. All weights have magnitude one.

For each exact prime power \(Q=q^a\parallel N\), a root \(h\) is
either 1 or \(-1\) locally. Thus \(d=N/\gcd(N,1-h)\) is the product
of precisely the prime powers with negative sign. For unit inputs,
\(x-hx\) ranges uniformly over the \(\varphi(d)\) residues of
additive order \(d\). Distinct roots have disjoint supports.
The absolute coefficients are at most \(1/\varphi(d)\) on each
support. For \(m\) registers the supports and bounds multiply, even
for joint phases. Parseval, subtracting the constant coefficient,
gives

\[
 \chi^2\le\left(\prod_{Q\parallel N}
     (1+1/\varphi(Q))\right)^m-1
 \le\exp\!\left(\frac{4014568\,m}{2^{84}-1}\right)-1.
\]

Here and below the product uses one maximal power per prime. The
last inequality uses at most \(\lfloor337223773/84\rfloor\)
distinct prime factors. Equal phases attain the first bound.

## Binary Hadamard sampling

Write \(N=2^p-1\). First orient the labels by taking the smaller
of \(x,N-x\), which amounts to removing a uniform independent
sign qubit before adding phases. The set \(X\) of oriented units
has size \(\phi/2\), and the transform acts on \(p-1\) bits.
The opposite roots are identified. On primes the state on \(X\)
is diagonal, so Hadamard sampling is exactly uniform.

For each nonidentity pair of roots choose the representative \(h\)
with \(1<d=N/\gcd(h-1,N)<e=N/d\). For uniform \(x\) in \(X\) put
\(y=hx\bmod N\). Let \(P_h\) be the distribution of
\(x\mathbin{\mathrm{xor}}\min(y,N-y)\). For the raw mask
\(z=x\mathbin{\mathrm{xor}} y\), let \(w\) be its number of
set bits and \(L=\lceil\log_2 d\rceil\). We have
\(\lfloor\log_2 e\rfloor=p-L\) since \(de=2^p-1\) and \(d>1\)
is odd. The nonzero difference \(x-y\) is a signed sum of powers
on the mask, divisible by \(e\). Every cyclic window of \(L\) bits
must meet the mask. Otherwise rotate the empty window to the top.
The resulting signed sum remains nonzero modulo \(N\), divisible
by \(e\), and has magnitude below \(2^{p-L}\le e\). Thus \(wL\ge p\).

Write \(x=A+B\) with \(B\) the bits on the mask and \(A\) the
remaining bits. The conditions

\[
 e\mid 2B-z,\qquad d\mid 2A+z
\]

determine many input bits. Some cyclic window of length \(p-L\)
contains at least \(w(p-L)/p\) set bits of the mask. Given the
remaining bits of \(B\), rotating the window to the bottom reduces
the first congruence to a unique possible value in a range of
length at most \(e\). The same reasoning for \(A\) in a window
of length \(L-1\) determines at least \((p-w)(L-1)/p\) bits.
The total number determined is at least

\[
 F=L-1+w(p-2L+1)/p\ge L-3+(p+1)/L.
\]

Here \(p-2L+1\ge0\) since \(d<e\). A raw mask comes from at most
\(2^{p-F}\) inputs. Orienting \(y\) either keeps or complements
all \(p\) mask bits, so at most two raw masks contribute. Hence

\[
 \max P_h\le 4(2^p/\phi)2^{-F}.
\]

The nonzero Walsh coefficients of the output density relative to
uniform are signed or phased counts of these masks. Their absolute
values are bounded by the sum of the \(P_h\). Put
\(\Delta=\sum_h\sqrt{\max P_h}\), over nonidentity pairs. The
Euclidean norm of each \(P_h\) is at most \(\sqrt{\max P_h}\).
For multiple registers, the coordinates with nonzero masks are
exactly those with nonidentity root pairs. For a fixed set of \(j\)
such coordinates, the coefficient vector has norm at most
\(\Delta^j\) by the triangle inequality and multiplication of the
unphased mask distributions. Different sets have disjoint supports.
Parseval gives \(\chi^2\le(1+\Delta^2)^m-1\).

At the benchmark, \(2^p/\phi<2\) by the union bound on nonunits.
The arithmetic–geometric mean inequality gives
\(F/2\ge(\log_2 d)/6-3/2+\sqrt{2(p+1)/3}\). Consequently

\[
 \Delta\le8\cdot2^{-\sqrt{2(p+1)/3}}
 \prod_{Q\parallel N}(1+Q^{-1/6})<2^{-14637}.
\]

The product is at most \(\exp(4014568/2^{14})\). These estimates
concern the specified measurements, including arbitrary joint phases
after orientation. A different circuit could use other information.

## Checks

A [low-priority CPU simulation](square_state.py) grouped inputs by
their actual squares. It compared 6,808 exact Hadamard probabilities
with an independent transform of weighted masks and checked 1,100
additive outcomes through the squared-deviation formula, including
two-register phases and repeated prime powers. At 2047 the unsigned
Hadamard distance was \(53/2816\). Enumeration checked 64,722
oriented pairs across 23 splits for the rotation and counting
inequalities. Replay took 0.73 seconds wall time. [Results](square_state.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B square_state.py
