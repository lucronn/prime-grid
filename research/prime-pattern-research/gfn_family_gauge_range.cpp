// Independent scalar range proof and overflow replay for the t^-5 schedule.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

#ifdef NDEBUG
#error Build with assertions enabled.
#endif

namespace {
using I = std::int64_t;
constexpr I R = I{1} << 32;
constexpr I L = R / 2;
constexpr I K = R / 4;
constexpr int groups = 1 << 14;
constexpr int leaves = 8 * groups;

I power(I x, I n, I q) {
    I y = 1;
    for (; n; n >>= 1) {
        if (n & 1) y = y * x % q;
        x = x * x % q;
    }
    return y;
}

I center(I x, I modulus) {
    I r = x % modulus;
    if (r < -modulus / 2) r += modulus;
    if (r > (modulus - 1) / 2) r -= modulus;
    return r;
}

// Enumerate consecutive odd powers of a primitive root at each depth.
struct Tree {
    I q;
    std::vector<I> roots;
    std::vector<int> reverse;

    explicit Tree(I prime) : q(prime), roots(2 * leaves), reverse(leaves) {
        for (int i = 1; i < leaves; ++i)
            reverse[i] = (reverse[i / 2] >> 1) | ((i & 1) << 16);
        I seed = 2;
        while (power(seed, q / 2, q) != q - 1) ++seed;
        for (int d = 0; d <= 17; ++d) {
            int n = 1 << d;
            I w = power(seed, (q - 1) / (4 * n), q);
            I step = w * w % q;
            for (int i = 0; i < n; ++i) {
                roots[n + (reverse[i] >> (17 - d))] = w;
                w = w * step % q;
            }
        }
    }

    I inverse(int slot) const {
        I r = q - roots[3 * std::bit_floor(unsigned(slot)) - 1 - slot];
        assert(roots[slot] * r % q == 1);
        return r;
    }

    I residual(I w) const {
        I quotient = (R * w + q / 2) / q;
        return std::abs(R * w - q * quotient);
    }

    // A table entry represents one of ±t^-5. Rebuild the missing sign
    // from the full exponent and check against the original split root.
    I shifted(int index, int& negative) const {
        constexpr int n = 1 << 16;
        int odd = 1 + 2 * (reverse[index] >> 1);
        int e = 4 * n - (5 * odd) % (4 * n);
        int slot = n + (reverse[(e % (2 * n)) / 2] >> 1);
        I factor = roots[slot];
        if (e >= 2 * n) {
            factor = q - factor;
            ++negative;
        }
        assert(power(roots[n + index], 5, q) * factor % q == 1);
        return factor;
    }
};

I biased(I bound, I error) {
    return (bound * error + R - 1) / R;
}

I rounded(I q, I bound, I error) {
    return (q * L + bound * error) / R;
}

// For U check interval containment in [-pad,q+pad]. For the final
// centered fold return the actual maximum absolute value at the endpoints.
I fold(I q, I bound, bool final) {
    I offset = final ? K / 2 : 0;
    I peak = 0;
    for (I j = -2; j <= 2; ++j) {
        I lo = std::max(-bound, j * K - offset);
        I hi = std::min(bound, (j + 1) * K - offset - 1);
        if (lo <= hi)
            peak = std::max({peak, j * q - lo, hi - j * q - (final ? 0 : q)});
    }
    return peak;
}

I terminal(I q) {
    I h = q / 2;
    I wrapped = rounded(q, h, h);
    std::array<I, 8> rows{};
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 8; ++j)
            rows[(i + j) % 8] += h * (i + j < 8 ? h : wrapped);
    I peak = *std::max_element(rows.begin(), rows.end());
    assert(peak <= (std::numeric_limits<I>::max() - q * L) / 2);
    I raw = (2 * peak + q * L) / R;
    assert(raw < L && raw <= q + K && fold(q, raw, false) <= std::abs(q - K));
    return raw;
}

// Reconstruct the original failure from the published row-7 targets. Here
// row 7 has no wrapped terms. Arithmetic right shifts implement floor.
I failing_row(I q, I w, I target) {
    I correction = target < 0 ? L - 2 : -L;
    I difference = R * target + q * correction;
    I h = q / 2;
    I rest = std::abs(difference) / 2 - 6 * h * h;
    assert(difference % 2 == 0 && rest >= 0 && rest <= h * h);
    std::array<I, 8> positive{}, negative{};
    for (int j = 0; j < 8; ++j) {
        auto& side = j < 4 ? positive : negative;
        int k = j % 4;
        side[k] = j < 7 ? h : 1;
        I right = j < 6 ? h : (j == 6 ? rest / h : rest % h);
        side[7 - k] = ((j < 4) == (difference > 0)) ? right : -right;
    }

    // Invert the last split to obtain admissible inputs. Encode the full
    // two-limb torus multiplier in one operation, then decode both arms.
    auto encode = [q](I x, I weight) {
        __int128 full = (__int128(R) * R * weight + q / 2) / q;
        return I(((x * full + L) >> 32) % R);
    };
    I inverse = power(2 * w % q, q - 2, q);
    for (int j = 0; j < 8; ++j) {
        I a = center((positive[j] + negative[j]) * ((q + 1) / 2), q);
        I b = center((positive[j] - negative[j]) * inverse, q);
        I left = encode(a, 1), right = encode(b, w);
        assert(((center(left + right, R) * q + L) >> 32) == positive[j]);
        assert(((center(left - right, R) * q + L) >> 32) == negative[j]);
    }
    I actual = 0;
    for (int j = 0; j < 8; ++j)
        actual += positive[j] * positive[7 - j] - negative[j] * negative[7 - j];
    assert(actual == difference && center((actual % R) * (2 - q), R) == correction);
    I finish = (actual - correction * q) / R;
    assert(finish == target);
    return finish;
}

void overflow(const Tree& tree) {
    constexpr int g = 11648;
    constexpr std::array<I, 8> targets = {
        -1544359105, -1544358697, 1544360613, 1544360264,
         1544360905,  1544359028, -1544361549, 1544360407
    };
    I q = tree.q;
    auto apply = [q](I x, I w, I offset) {
        assert(-L <= x && x < L);
        w = center(w, q);
        I t = (R * w - center(R * w, q)) / q;
        I y = x * w - q * ((x * t + offset) >> 32);
        assert(-L <= y && y < L);
        return y;
    };
    std::array<I, 8> high{};
    for (int i = 0; i < 8; ++i) {
        I w = tree.roots[leaves + 8 * g + i];
        high[i] = apply(failing_row(q, w, targets[i]), w, 0);
    }
    std::array<I, 4> vv{};
    for (int j = 0; j < 4; ++j)
        vv[j] = apply(high[2 * j] - high[2 * j + 1], tree.inverse(4 * (groups + g) + j), 0);
    I plain = vv[2] + vv[3] - q;
    I weighted = apply(vv[0] - vv[1], tree.inverse(2 * (groups + g)), L);
    I bad = std::max(plain + weighted, plain - weighted);
    assert(std::abs(plain) < L && bad >= L && center(bad, q) != center(bad - R, q));
    std::cout << "Original order group, sum, difference " << g << ' '
              << plain + weighted << ' ' << plain - weighted << '\n';
}

I carry_limit(I q) {
    // Original per-field contract, without any selector-specific savings.
    I pad = std::max(q - K, 2 * (K - q));
    I bound = q + 2 * std::max(pad, (q + 3) / 4);
    for (int i = 0; i < 8; ++i) {
        bound = q + pad + biased(bound, q / 2);
        bound += rounded(q, bound, q / 2);
        assert(bound < L);
    }
    return std::max(fold(q, bound, true), rounded(q, bound, q / 2));
}

struct Result {
    int switches = 0, failures = 0;
    I entry = 0, peak = 0, output = 0;
};

void finish(const Tree& tree, std::vector<I> cap, const std::vector<bool>& swap, Result& total) {
    I q = tree.q;
    I pad = std::max(q - K, 2 * (K - q));
    for (int n = groups, d = 14; n >= 1; n /= 2, --d) {
        std::array<I, 2> plain{}, weighted{};
        for (int g = 0; g < n; ++g) {
            I m = cap[g];
            total.peak = std::max(total.peak, m);
            assert(m < L);
            I w = (g & 1) ? tree.roots[n + g] : tree.inverse(n + g);
            if (d == 14 && swap[g]) {
                // Exchanging the children reverses their difference.
                // The new coefficient must cancel that reversal.
                I original = w;
                w = q - w;
                assert((w + original) % q == 0);
                I parent = q - tree.roots[n + g];
                assert((g & 1) ? w == parent : (w * parent % q == 1));
            }
            I error = tree.residual(w);
            if (d == 0) {
                I output = std::max(fold(q, m, true), rounded(q, m, error));
                assert(output <= carry_limit(q) && output < q);
                total.output = std::max(total.output, output);
                return;
            }
            if (d & 1) {
                plain[g & 1] = m;
                weighted[g & 1] = rounded(q, m, error);
            } else {
                assert(fold(q, m, false) <= pad);
                plain[g & 1] = q + pad;
                weighted[g & 1] = biased(m, error);
            }
            if (g & 1)
                cap[g / 2] = std::max(plain[0] + weighted[1], plain[1] + weighted[0]);
        }
    }
}

void field(const Tree& tree, int& negative, std::array<Result, 2>& totals) {
    I q = tree.q;
    I raw = terminal(q);
    I low = q + 2 * std::abs(q - K);
    std::vector<I> cap(2 * groups);
    for (int j = 0; j < 2 * groups; ++j) {
        I vv = q;
        for (int i : {2 * j, 2 * j + 1}) {
            I high = q;
            I t = tree.roots[leaves / 2 + i];
            I parent = tree.roots[2 * groups + j];
            assert(t * t % q == ((i & 1) ? q - parent : parent));
            for (int k : {2 * i, 2 * i + 1}) {
                I w = tree.roots[leaves + k];
                assert(w * w % q == ((k & 1) ? q - t : t));
                high += biased(raw, tree.residual(w));
            }
            I incoming = std::max(low, high);
            assert(incoming < L && incoming <= q + K);
            assert(fold(q, incoming, false) <= std::abs(q - K));
            vv += biased(incoming, tree.residual(tree.shifted(i, negative)));
        }
        cap[j] = std::max(low, vv);
        assert(cap[j] < L);
    }

    auto group_bound = [&](int g, bool switched) {
        I parent = tree.roots[groups + g];
        if (switched) parent = q - parent;
        std::array<I, 2> plain{}, weighted{};
        for (int side : {0, 1}) {
            int j = 2 * g + (side ^ int(switched));
            int slot = 2 * groups + j;
            I child = tree.roots[slot];
            assert(child * child % q == (side ? q - parent : parent));
            I direction = side ? child : tree.inverse(slot);
            plain[side] = cap[j];
            weighted[side] = rounded(q, cap[j], tree.residual(direction));
        }
        return std::max(plain[0] + weighted[1], plain[1] + weighted[0]);
    };

    std::vector<I> natural(groups), incoming(groups);
    std::vector<bool> swap(groups);
    for (int i = 0; i < groups; ++i) natural[i] = group_bound(i, false);
    for (int mirror : {0, 1}) {
        auto& result = totals[mirror];
        bool valid = true;
        for (int i = 0; i < groups; ++i) {
            swap[i] = natural[i] >= L || (mirror && natural[groups - 1 - i] >= L);
            result.switches += swap[i];
            incoming[i] = swap[i] ? group_bound(i, true) : natural[i];
            result.entry = std::max(result.entry, incoming[i]);
            if (incoming[i] >= L) {
                ++result.failures;
                valid = false;
            }
        }
        if (valid) finish(tree, incoming, swap, result);
    }
}

} // namespace

int main() {
    int fields = 0, negative = 0;
    std::array<Result, 2> results{};
    for (I q = 1'103'626'241; q >= 810'024'961; q -= 1 << 19) {
        I divisor = 3;
        while (divisor * divisor <= q && q % divisor) divisor += 2;
        if (divisor * divisor <= q) continue;
        Tree tree(q);
        if (fields == 0) overflow(tree);
        field(tree, negative, results);
        ++fields;
    }
    std::cout << "Fields and negative d16 table signs " << fields << ' ' << negative << '\n';
    for (const auto& r : results)
        std::cout << "Swaps, failures, d14 cap, through d0, output " << r.switches << ' '
                  << r.failures << ' ' << r.entry << ' ' << r.peak << ' ' << r.output << '\n';
    assert(fields == 64);
    const auto& best = results[0];
    assert(best.switches == 49 && best.failures == 0);
    assert(best.peak == 2'147'347'088 && best.output == 800'587'775);
    const auto& mirrored = results[1];
    assert(mirrored.switches == 98 && mirrored.failures == 0);
    assert(mirrored.peak == best.peak && mirrored.output == best.output);
}
