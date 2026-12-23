"""Add exact, untimed cross-checks to the second wave-screen T4 allocation."""

from gfn_five_sources import _replace
from gfn_wave_t4 import configuration


CHECKS = r"""
// Independent host arithmetic for planted audits. Inputs are canonical.
Big check_product(Big a, Big b, Big q) {
    Big z = 0;
    for (; b; b>>=1) {
        if (b&1) z = (z+a)%q;
        a = (a+a)%q;
    }
    return z;
}

void check_keys(const std::vector<Digits>& keys, W k) {
    const Big q = (Big(k)<<24)+1;
    const Big scale = (Big(1)<<87)%q;
    for (U i=0; i<axes; ++i) {
        const Big left = ordinary(host_axes[0].value[i],q);
        const Big right = ordinary(Big(host_axes[1].value[i])<<4,q);
        require(keys[i].value() == check_product(left,scale,q),"left key mismatch");
        const Big inverse = keys[axes+i].value();
        require(inverse < q && check_product(inverse,right,q) == q-scale,"right key mismatch");
    }
}

void check_mask(const uint4* rows, U row_count, W start, U* counts, U* used, W* positions,
                const std::vector<W>& passed, U masked) {
    // Rerun the common gate up to Euler and materialize every surviving offset.
    check(cudaMemset(used,0,sizeof(U)));
    gate<false,true><<<1,256>>>(rows,row_count,start,counts,used,positions,width);
    check(cudaGetLastError());
    U count;
    check(cudaMemcpy(&count,used,sizeof(U),cudaMemcpyDeviceToHost));
    require(count == masked && count <= width,"mask length mismatch");
    std::vector<W> found(count);
    check(cudaMemcpy(found.data(),positions,count*sizeof(W),cudaMemcpyDeviceToHost));
    std::sort(found.begin(),found.end());
    std::vector<W> expected, accepted;
    std::vector<U> primes;
    for (U i=3; i<width; i+=2) {
        bool prime = true;
        for (U p : primes) {
            if (p*p > i) break;
            if (i%p == 0) { prime = false; break; }
        }
        if (prime) primes.push_back(i);
    }
    for (W k=start; k<start+width; ++k) {
        bool small = false;
        for (U p : primes) {
            if ((((k%p)<<24)+1)%p == 0) { small = true; break; }
        }
        if (small) continue;
        expected.push_back(k);
        const Big q = (Big(k)<<24)+1;
        Big z = 1, a = 2;
        for (Big e=q>>1; e; e>>=1) {
            if (e&1) z = check_product(z,a,q);
            a = check_product(a,a,q);
        }
        if (z == 1) accepted.push_back(k);
    }
    require(found == expected && passed == accepted,"audit sieve mismatch");
}
"""

COMPARE = r"""
        if (control.k && arm) {
            check_mask(rows,row_count,start,counts,used,positions,passed,masked);
        }
        // Audit, transfer and warmup calls are pairs. Scored windows are two pairs.
        if (!have_prior) {
            prior_start = start;
            prior_arm = arm;
            prior_confirmations = result.confirmations;
            prior_passes = std::move(passed);
            prior_hits = std::move(seen);
        } else {
            require(prior_start == start && prior_arm != arm && prior_passes == passed &&
                    prior_hits == seen && prior_confirmations == result.confirmations,
                    "paired screen mismatch");
            ++exact_pairs;
        }
        have_prior = !have_prior;
"""


class Confirmation(configuration(1)):
    @classmethod
    def payload(cls):
        data = super().payload()
        gate = data["gfn_progression_gate.cuh"]
        gate = _replace(gate, "template<bool Inverse>", "template<bool Inverse, bool MaskOnly=false>")
        gate = _replace(gate, "if (Inverse ? inverse_gate::passes(k) : gate_detail::euler(k))",
                        "if (MaskOnly || (Inverse ? inverse_gate::passes(k) : gate_detail::euler(k)))")
        data["gfn_progression_gate.cuh"] = gate

        unit = data["gfn_progression.cu"]
        unit = _replace(unit, "struct Screen {", CHECKS+"""
struct Screen {
    bool have_prior = false;
    U prior_arm = 0, exact_pairs = 0;
    W prior_start = 0, prior_confirmations = 0;
    std::vector<W> prior_passes;
    std::set<std::tuple<W,U,U>> prior_hits;""")
        unit = _replace(unit, "            W gate_hash = 0, key_hash = 0;",
                        "            check_keys(keys,control.k);\n            W gate_hash = 0, key_hash = 0;")
        unit = _replace(unit, "arm,masked,n,Print(digest));", "arm,masked,n,Print(digest));"+COMPARE)
        unit = _replace(unit, '    std::printf("WALL ',
                        '    require(!screen.have_prior && screen.exact_pairs==47,"incomplete comparison");\n'
                        '    std::printf("WALL ')
        data["gfn_progression.cu"] = unit
        return data


if __name__ == "__main__":
    from argparse import ArgumentParser
    from gfn_inverse_t4 import run_free

    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--run", action="store_true", required=True)
    parser.parse_args()
    run_free(Confirmation)
