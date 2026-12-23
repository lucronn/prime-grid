# Why the cap-64 constraints fix all later projected windows

Use the [147-band selection system](proth_diffusion_wide.md),
including both window constraints and its stated arithmetic
witness lists. With the target coefficient one there are
\(2^{839}\) solutions for the joint raw and band variables.
All give the same projected codes at **every** word length.
All give the same full 342-state response at every nonnegative
argument for lengths \(k\ge5\). The additive constant is forced
to zero. [Replay](proth_diffusion_width.py)

At each split \(j\ge6\), the resulting formal expansion has at
least \(2^{j-5}\) distinct positive odd \(c\) for **each** of the
eight offsets, hence at least \(2^{j-2}\) labels \((a,c)\) after
all upper XORs. These are new integers relative to earlier
splits. This bound precedes arithmetic certificates, which may
remove many labels. It leaves open ways to evaluate whole sums
without listing the labels.

## Elimination with symbolic terminal rows

Use 1,429 band and 226 raw variables. The profile, prefix and
third-window equations have rank 784. The \(513\cdot8=4104\)
fourth-window code bits have rank 32 modulo those equations.
After imposing zero on the 97 unresolved fourth-window label
coefficients, the rank of the equations is 815. Reduce each
pivot to free variables, working in increasing pivot order.
The target form \(\tau\) is nonzero and the additive constant
reduces to zero. Every fourth-window code bit reduces to zero
or \(\tau\). This computation leaves the constant unconstrained.
Requiring \(\tau=1\) leaves \(1655-815-1=839\) free bits.

For every integer head \(h\) from 0 through 64 build a 342-entry
terminal column \(T_h\) of linear forms, using the reduced band
variables. Larger heads give zero by the cap. Explicitly, at
state \((q,\ell,\epsilon,D)\), put \(p=2q+\ell\), and sum the
band variables at
\[
 (D+h+3r+14s,\quad D+h-p-\epsilon+r+10s)
\]
for \(s\subseteq q+2s,\ r\subseteq p+2r+4s\).
Use the [word matrices](proth_diffusion_windows.md) \(B_0,B_1\).
Start with the row space \(V_0\) of the eight selectors for
projected codes, or with all 342 unit rows for the full response.
Iterate
\[
 V_{k+1}=V_kB_0+V_kB_1,\qquad
 E_k=\operatorname{span}\{vT_h:v\in V_k,\ 0\le h\le64\}.
\]
This uses all words of exactly \(k\) bits. The binary word
supplies the low bits of the argument, with \(h\) supplying
its integer head. The following sequences run from \(k=0\)
through the first equality \(V_{k+1}=V_k\). The replay checks
equality of the reduced bases.

| Input rows | Dimensions of \(V_k\) | Dimensions of \(E_k\) |
|---|---|---|
| Eight selectors | 8, 15, 20, 22 | 1, 1, 1, 1 |
| All states | 342, 123, 65, 40, 29, 23 | 178, 63, 26, 13, 6, 1 |

At every rank-one entry the only forms are zero and \(\tau\).
Basis equality proves the last entry persists for all larger
\(k\). At \(k=4\) the rank six for the full box proves that
at least one response can vary even when \(\tau=1\).
These conclusions concern nonnegative arguments on the stated
box. They allow arbitrary initial rows there, including ones
that legal paths may never reach. Changing the witness lists
or dropping window equations changes the linear system.

## A unique minimum for all eight offsets

Take \(m=j-4\ge2,\ k=2m+3\). Let \(W(v)\) be the ordinary
radix-four digits of \(v\) evaluated with binary weights.
For a legal upper path of radix-four weight \(v\) and binary
weight \(u\), \(W(v)\le u\) with equality only for those
ordinary digits. Carrying four units from place \(i\) to
place \(i+1\) decreases binary weight by \(2^{i+1}\).

Among odd \(v\) with nonempty code, every case satisfying
\(W(v)+3\le17\cdot2^m\) has equality, code 255, and
\[
 v=H4^m+(2^{2m-3}-1),\qquad H\in\{128,256\}.
\]
For the certificate read the low \(m\) ordinary digits from
least significant to most significant, applying two word
matrices per digit to the eight selectors. Start a carry at
three. Add each digit to the carry, flag any nonzero low bit
and halve the sum rounding down. The final carry plus \(W(H)\)
is \(\lfloor(W(v)+3)/2^m\rfloor\), and the flag detects a
nonzero remainder. Three further bits of the high part \(H\)
go through the matrices, with \(\lfloor H/8\rfloor\) the terminal
head. The endpoint \(64\cdot2^k\) is even, so only heads below
64 enter this odd test.

Track also whether the low word is a run of threes followed
by one and zero, and cap the length counter at two. The product
closes on 160 states. Every accepted word has the stated shape,
head, equality and code. Under repeated threes the selector
tuple visits four states before repetition. From every one of
them, appending one and zero and using \(H=256\) gives code 255,
so this case occurs at every length.

At \(H=128\) the ordinary expansion has a digit two. It makes
the corresponding binary suffix weight \(u_i\) even and fails
the test \(2\subseteq2u_i+1\). At \(H=256\) every digit is zero,
one or three and passes its subset test. Thus the least odd
power of \(Y=z+z^{-1}\) with nonzero coefficient is exactly
\[
                  u_*=17\cdot2^m-3,
\]
and its coefficient is one in each of the eight coordinates.
The direct digit recursion checks \(u_*=65,133\) at \(j=6,7\).

In each coordinate keep just the odd terms, which give precisely
the odd Laurent exponents. The exact vanishing order at \(z=1\)
is \(2u_*\) because \(Y=(1+z)^2/z\). The
[repeated-root bound](proth_diffusion_coretheta.md) gives at
least \(2^{\operatorname{popcount}(u_*)}=2^m\) terms.
By symmetry half have positive exponents. Hence the eight
coordinates give at least \(8\cdot2^{m-1}=2^{j-2}\) labels.

For the selected 147 bands the [machine bound](proth_diffusion_widecheck.md)
gives \(A<41M/64\). Thus \(u\le v<41\cdot2^k\), within the
[window estimates](proth_diffusion_windows.md) through
\(j=55{,}365{,}462\). The actual integers are
\(a^2+ac\,2^{L+6-j}\) for \(a=1,3,\ldots,15\).
Their residues modulo \(2^{L+6-j}\) distinguish all eight
offsets. Every earlier split has even \(c\) when expressed
at the current scale. Therefore the surviving odd labels
remain distinct even when XORing earlier windows into this one.
At the last split in this range the formal bound is
\(2^{55{,}365{,}460}\).

The low-priority single-thread M4 replay used 1.0854 internal CPU
seconds, 1.93 seconds elapsed and 59,392,000 bytes peak resident
memory. Exploratory computations are additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_width.py
~~~
