# Every early stop in the modular square-root chain

The [shifted-pair test](shift_test.md) needs a binary function of a square
that changes often under shifts near a half-turn on prime inputs.
Computing \(z^{(p+1)/4}\) and testing two cosine signs passes this criterion
on primes \(p=k2^m-1\) in the [Riesel block](proof.md). The initial
odd exponent is \(k\), followed by \(m-2\) squarings.

Stopping **anywhere from one to 332,192,806 squarings early** and making
up to 1,300,000 adaptive interval tests on the intermediate value
gives shifted success at most \(1/2+2^{-5048157}\). Each test can
multiply the value by any constant modulo \(p\) before checking an
interval. This restriction applies to functions of that intermediate
value alone, with constants allowed to depend on the modulus.

On six small primes, the complete calculation using the wider test
interval passed 95.309% to 95.312% of the pairs. All 44 earlier stops
with the same two-sign output fell between **49.71% and 50.81%**.
[Code](power_readout.py) · [Results](power_readout.json)

## Interchanging exponents

Let \(\ell\) be the number of skipped squarings and put
\(d=2^\ell,\ D=(p+1)/(2d)\). Both are even, with
\(dD=(p+1)/2\). On \(z=t^2\bmod p\), the intermediate value is \(t^D\).
For a binary sign function \(G\) on this value, let \(g(t)=G(t^D)\).
Write \(e_p(x)=\exp(2\pi i x/p)\). We use the positive sign for the
normalized Fourier transform in this proof.

For nonzero \(t\), put \(x=t^D\), so \(x\) is a square and
\(x^d=\chi(t)t\), where \(\chi\) is the quadratic character.
Every nonzero square \(x\) has the two preimages \(\pm x^d\),
as \(D\) is even and \(x^{(p+1)/2}=x\). Hence
\[
 \widehat g(a)
 =\frac1p\sum_t G(t^D)e_p(at)
 =\frac1{2p}\sum_{\pm}\sum_x (1+\chi(x))G(x)e_p(\pm a x^d).
\]
The term at zero also has the correct weight. This identity lets us
use the smaller of \(D,d\) at **every** depth.

## Fourth moment across frequencies

Expand \(G\) by Fourier inversion in whichever expression has the
smaller exponent \(e=\min(D,d)\). Each required phase for \(a\ne0\)
has the form
\[
 S(u,v)=\sum_x w(x)e_p(ux+v x^e),\qquad (u,v)\ne(0,0),
\]
where \(w=1\) or \(1+\chi\). The latter is at most two.
By orthogonality the sum of \(|S(u,v)|^4\) over all \(u,v\)
equals \(p^2\) times the weighted count of quadruples with
\[
 x+y=z+w',\qquad x^e+y^e=z^e+(w')^e .
\]
For each of the \(p^2\) first pairs, the equation for \(z\) has
degree \(e\) with leading coefficient 2, since \(e\) is even.
The weighted count is at most \(16 e p^2\).

Rescaling the variable by a nonzero square \(c\) preserves the weights
and gives equal magnitudes at \((uc,vc^e)\). There are \((p-1)/2\)
distinct such pairs: \(e\) divides \((p+1)/2\), so it is coprime to
the order \((p-1)/2\) of the squares. Thus
\[
     |S(u,v)/p|^4\le 32e/(p-1).
\]
This argument is elementary and includes the middle of the chain
where either separate exponent can be close to \(\sqrt p\).

## From the phase estimate to a probability

We have \(p-1\ge2^{332192838}\) and \(e\le\sqrt{(p+1)/2}<2^{166096420}\).
The phase bound after the fourth root is at most \(2^{-41524103}\).
An interval indicator has Fourier absolute sum at most \(2+\ln p<2^{29}\)
by the geometric sum bound. The same holds for the complement and
a nonzero multiplier. A zero multiplier gives a constant. A leaf of
an adaptive tree of depth \(u\) multiplies at most \(u\) such indicators.
Convolution multiplies their norm bounds and at most \(2^u\) leaves
are added. Consequently
\[
 \sum_j|\widehat G(j)|\le2^{30u},\qquad
 |\widehat g(a)|\le 2^{-2524103}\quad(a\ne0,\ u\le1300000).
\]
This includes reading any chosen bits below position \(m\).
Indeed to read bit \(j<m\), multiply a value \(x\) by
\(c=(p+1)/2^{j+1}\). Writing \(x=2^{j+1}v+r\) with \(0\le r<2^{j+1}\)
gives \(cx\bmod p=v+cr\), without a wrap. The top-half test returns
bit \(j\).

For the shift kernel \(K\) of the [paired test](shift_test.md),
\(\sum_{a\ne0}|K(a)|\le (p/L)(1+\ln p)<2^{49}\), with \(L=(p+1)/2^{20}\).
The zero frequency in the sign correlation is nonnegative.
All the remaining terms together have absolute value at most
\(2^{49-2\cdot2524103}\). This proves the stated bound on the excess
over a one-half pass rate, even dropping the last factor of one half.

## Independent arithmetic checks

The [replay](power_readout.py) compared both graph descriptions on
3,612 field inputs, checked 28 weighted collision counts and directly
expanded seven fourth moments by collecting exponents of a primitive
root in the integer group ring. It also regenerated the complete and
one-step-short counts in the shifted test by a forward chain starting
at \(k\). The low-priority CPU run took 1.40 seconds.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B power_readout.py
