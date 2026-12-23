# Independent check of the two-depth range

## Primitive roots and packed registers · December 21, 2026

The [centered column](gfn_carry_center.md) needs only
an adjacent-root constraint. Let \(R=2^{32},K=R/4\),
\(E(w)=\min(Rw\bmod q,(-Rw)\bmod q)\) and
\[
 D(M,b)=\left\lfloor\frac{qR/2+Mb}{R}\right\rfloor,
 \qquad P=K/2+2|q-K|.
\]
The integer quotient rounds \(Rw/q\) to nearest, so the
absolute numerator of its approximation error equals
\(E(w)\). The signed rounded product has magnitude at
most \(D(M,E(w))\). A plain signed input v is folded by
subtracting \(jq\), with \(j=\lfloor v/K+1/2\rfloor\).
Then \(|v-jK|\le K/2,\ |j|\le2\), proving the cap P.

At each \(d=1,3,5,7\), let y range over **all** primitive
roots of order \(2^{d+3}\) in the field. With x the preceding
twiddle, \(x=\pm y^2\) or \(x=\pm y^{-2}\). This follows
by squaring the child in the unmodified tree, then allowing
independent signs and reciprocals at each end. Start with
\(M=q+D(q,\lfloor q/2\rfloor)\). Replace M after each pair by
\[
 \max_{x,y}\{A+D(A,E(y))\},\qquad A=P+D(M,E(x)).
\]
No ancestry constraint reaches across consecutive two-depth
runs. Neither signs nor a particular primitive generator
matter to this bound. The bound reaches 2,144,194,247
over the eleven fields, below signed width. Separately
maximizing the two errors gives 2,156,612,828 and
2,149,608,053 on the two largest fields, failing the
certificate in each.

The [checker](gfn_carry_center_audit.py) parses the 32 forward
stripe calls from each generated packed header. Starting with
zero labels on all 16 registers, both operands of slot k
must carry label \(\lfloor k/2\rfloor\), and both outputs
receive k. It reads the physical root pairs with the
[Clang bank probe](gfn_skip_compact_sets.py), checking orders,
errors and the parent identities directly. Each four-layer
run takes the prior maximum. This tighter proof gives a final
column bound of 2,096,911,860 on both shifts.

Even the larger orientation-independent cap passes the
[biased middle](gfn_skip_layers.md#signed-range-certificate)
with final magnitude at most 1,408,640,084. The three occupied
half-fold bins then give at most 566,755,329. Bounding all
eight ordered products per row and the Montgomery correction
gives 1,203,574,873 before the terminal joins. For the six
fields with prefix division use P after each wide fold and
allow \(3P\) at the final join. For the five others fold
one raw input. Maximum join magnitude is 1,789,919,238.
The [inverse pairing](gfn_skip_wings_range.md) therefore
starts with the usual \(q+2\lceil q/4\rceil\) at depth 16.
Peak magnitude is 2,141,433,607, giving the existing
three-quarter bound after the scaled roots.

For each shift, 14,960 primitive options and 22,528 physical
calls passed, and adding one to the squared child broke all
16,896 tested parent relations. Run gfn_carry_center_audit.py
with the [offline one-thread prefix](gfn_skip_divide8.md#reproduction).
The M4 run including both Clang probes took 1.69 CPU and
1.86 elapsed seconds, peak 113,508,352 bytes. The preliminary
check took .03 CPU and .05 elapsed, peak 15,302,656 bytes.
The argument concerns signed ranges on the packed layout.
Elapsed savings require an independent hardware comparison.
