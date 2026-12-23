# A fixed point and a terminal change for the four-span device check

## Protocol before the arithmetic tests · December 23, 2026

Use only the public d = 484 and 538 bases, plus small synthetic
controls. For M = C^N + 1 with N = 2^21, test X = (M+1)/3 as
a nonzero starting value for the [joint comparison](gfn_family_shared.md).
Prove the unsigned radix-C digits for both residues of C modulo 3
and check the physical-length carry exactly using the repeating
two-digit period. Verify reduced integer expansions by independent
division. Determine if X is a fixed point for a one bit and whether
its order in either public ring can be short enough to hide small
errors. Use algebra and input sizes. No assumption of primality.

Check all four consecutive spans of 1,048,576 bits with the actual
100-bit first chunk and 338 chunks of 3,102 bits. First use all
ones. For the device control preserve the first three spans and
clear the last bit on d = 484 and the last 27 bits on d = 538.
Also swap the two tail lengths on the host as a cross-check.
Compare the local and weighted records, both correction sums,
and the final joint comparison with powers derived independently
of the [scheduler](gfn_family_shared_rows.h). Keep the local,
nonzero, linkage and frozen-input checks in the acceptance contract.

Replay direct bit steps on toy rings and use endpoint formulas
and repeated squaring on short rings with both physical radices.
Check the terminal change against a separately saved intermediate
in the weighted record calculation. Test stale endpoints, off-by-one
corrections, a damaged record, a single sign change, reciprocal
errors on two records, and a permutation of identical inputs.
Document any mathematically invisible corruption. Compare the
number of operations in the fixed-schedule controls. Use one
low-priority CPU thread, no GPU or Colab and no new outcome data.
These are arithmetic controls for a device experiment. No campaign
timing credit.

## Control to stage

Set \(X=(C^N+2)/3\). The first three spans contain only ones.
The fourth ends with **one zero for d = 484** and **27 zeros for
d = 538**. Take every earlier bit to be one. Before the zeros,
each one maps \(X\) to \(3X^2=X\pmod M\). With \(t\) trailing
zeros the final endpoint is \(X^{2^t}\). In particular, each of
the first three endpoints equals X. All these values are units,
which also proves the required nonzero property for this fixture.

| d | C mod 3 | Low digit before adding one | High digit | Save after square | Final endpoint |
| ---: | ---: | --- | --- | ---: | --- |
| 484 | 2 | (2C−1)/3 | (C−2)/3 | 1 | X² |
| 538 | 1 | (C−1)/3 | (C−1)/3 | 27 | X^(2²⁷) |

Repeat the low, high pair in increasing digit order, then increment
the digit at position zero only. The pair has value \((C^2-1)/3\)
in either case. The geometric sum therefore gives \((C^N-1)/3\)
before the increment. Each digit remains in \([0,C)\). The
[host check](gfn_family_shared_steady.py) multiplied the entire
digit sequence by three from low to high. It produced digit two at
zero, zeros at every other position and a final carry of one. This
covers 2,097,152 positions for each public plan. Independent
division using the modular inverse on lengths 2, 4, 8 and 32
confirmed the digits on all four bases.

## Records and corrections

Write \(a=100,\ w=3102,\ n=338,\ h=a+n=438\), so
\(a+nw=1,048,576\). There are n interior checkpoints. Every
one of them equals X because the longest zero tail fits within
the last chunk. Per span, the unweighted product is \(L=X^n\).
For the weighted record, starting at \(A_0=1\) and appending
each checkpoint gives \(A_{i+1}=A_i^2 X\), hence
\(A=A_n=X^{2^n-1}=3X^{2^n}\pmod M\).

The reference can produce all four equal weighted records by
squaring X exactly 338 times and tripling only the last square.
Save the terminal value for the final span at square t, before
the last multiplier. For the local record, retain squares 1, 4,
6 and 8 and multiply their outputs, since \(338=2+16+64+256\).
All of these computations have a direct prediction independent of
the observed shared scan.

Let \(\delta=2^t-1\) in the last span and zero elsewhere.
The last w-bit word is \(2^w-1-\delta\), entering both correction
sums with coefficient one. The corrections are

\[
\begin{aligned}
c_0 &= 2^a-1+n(2^w-1)-\delta,\\
c_1 &= 2^n(2^a-1)+(2^n-1)(2^w-1)-\delta.
\end{aligned}
\]

For any span, replace powers of three by inverse powers of X.
The local comparison \(L^{2^w-1}X^{2^a}3^{c_0}\) gives exponent
\(n(2^w-1)+2^a-c_0=1+\delta\) on X. The weighted comparison
\(A^{2^w-2}X^{2^h}3^{c_1}\) gives exponent
\((2^n-1)(2^w-2)+2^h-c_1=1+\delta\). Both are the required
exponent \(2^t\) for the affected span and one for the others.

In the [four-span scan](gfn_family_shared_rows.h), the joint
record \(J=A^4\) and bridge \(B=X^3\) give

\[
J^{2^w-2} B^{2^h-1} X^{2^h} 3^{\sum c_1}.
\]

The exponent of X is the sum of the four single-span weighted
exponents minus three, exactly \(2^t\). This identity holds before
any reduction of exponents. The formal checks use only the
unit property of this explicit control. Production scans still
use positive powers on arbitrary admitted states.

The local and weighted corrections use 3,111 and 3,440 bits.
The four-term sum uses 3,442 bits for each tail and needs
108 limbs of 32 bits. The leading one initializes the scan with
three. Excluding this initialization the number of tripled
squares is 437 for an entirely saturated group, 438 for t = 1
and 751 for t = 27. Each schedule uses 3,534 squares including
cache construction and 78 unequal products.

## Why the final change matters

**Every terminal state through 27 zeros is distinct at the
physical length.** Both public radices exceed \(3^{100}\).
Thus \(3^k<M\) for \(1\le k\le100N=209,715,200\), ruling
out \(X^k=1\pmod M\) throughout that interval. In particular
\(2^{27}<100N\). Confusing the endpoint with an earlier
checkpoint or changing any of the last 27 bits in isolation
therefore forces a different endpoint. A saturated group
alone would accept an erroneously returned initial X.

One further divisibility condition helps check record damage.
Here \(M\equiv5\pmod{12}\), so the Jacobi symbol \((3/M)=-1\).
Some odd prime divisor q of M has \((3/q)=-1\). Since
\(C^N=-1\bmod q\) and N is a power of two, C has order \(2N\)
modulo q. Hence \(2N\mid q-1\). Euler's criterion gives
\(3^{(q-1)/2}=-1\bmod q\), so the order of 3 modulo q
contains the full power of two in \(q-1\). The order of X
modulo M is therefore divisible by \(2N=2^{22}\), giving
the lower bound **102N = 213,909,504** together with the
size bound. In particular multiplying just one weighted
record by X changes the output by \(X^{2^w-2}\), which
cannot be one because \(2^w-2\) is only twice an odd number.

Toy rings exhibit the risk of trusting tiny examples alone.
For C = 4 and length two the modulus is 17 and \(X=6\),
with \(X^{16}=X^{2^{27}}=1\). For C = 8 at length two,
the modulus is 65 and \(X=22\), with \(X^4=X^{16}=61\).
Neither collision is possible in these physical tests.

## What the control can detect

On each of the four reduced rings, the host replay compared
the unmodified group and both terminal changes with the
[existing scheduler](gfn_family_shared_check.py), the product
of individual powers and the independently saved endpoint.
Direct bit stepping and the existing chunk implementation
checked each toy span. Each eight-digit public-radix ring
used a separate direct local power and weighted comparison.
All twelve schedules agreed. For the eight modified groups,
each of seven controls gave the predicted result.

| Change | Weighted group check | Reason |
| --- | --- | --- |
| Return X as end four | Fails | Tail gives a different power |
| Lower first correction by one | Fails | Extra factor X |
| Multiply one weighted record by X | Fails | Exponent twice an odd number |
| Negate one weighted record | Passes | Record exponent even |
| Multiply one record by X and another by three | Passes | Product preserved |
| Exchange first and second records | Passes | Identical inputs and commutative product |
| Negate the initial seed | Passes | Positive even seed exponent |

Thus the device trial should also compare the original frozen
inputs to their independent copies, exercise ordinary products
with distinct dense operands and preserve local, linkage and
nonzero checks. The equal-record example cannot distinguish a
miswired source index when both read values are equal. The
[formal storage replay](gfn_family_shared_rows.cpp) can track
those identities separately. A full scan on synthetic states
checks arithmetic. It supplies no estimate of candidate yield,
production recovery rates or proof cost.

## Reproduction

Run the [Python replay](gfn_family_shared_steady.py) in the
[offline environment](gfn_discovery_prefix42.md#reproduction)
with one low-priority M4 thread. The check took 2.55 CPU /
2.87 wall seconds and 81,166,336 peak resident bytes. No
allocation on Colab or any GPU.
