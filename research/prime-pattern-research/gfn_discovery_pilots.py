"""Predict larger generalized Fermat primes from small labeled axis grids."""

from math import lcm
from time import process_time_ns as clock

from flint import fmpz
import numpy as np

from gfn_core_rank import certify, replay
from gfn_discovery_channels_labels import BLOCKS, SIDE, choose, evaluate
from gfn_symmetric_grid import digest
from structure import primes_through


def sieve(cores, power, positions):
    keep = np.ones(len(cores), dtype=bool)
    for q in positions:
        if (q-1) % (2*power):
            continue
        # The unshifted cores fit in int64, while the shifted bases may not.
        residue = 16*(cores % q) % q
        for _ in range(power.bit_length()-1):
            residue = residue*residue % q
        keep &= residue != q-1
    return keep


def decisions(parts, cores, power, pool, primes):
    flags = np.zeros(len(cores), dtype=bool)
    costs = np.zeros((len(cores), 2), dtype=np.int64)
    for index in pool.tolist():
        start = clock()
        factors = (2, 2, 2, 2, *parts[index].tolist())
        base = 16*int(cores[index])
        witnesses = certify(base, power, factors)
        costs[index, 0] = clock()-start
        if witnesses is not None:
            start = clock()
            replay(base, power, witnesses, primes=primes)
            costs[index, 1] = clock()-start
            flags[index] = True
    return flags, costs


def key_parts(seeds):
    first, second = np.broadcast_arrays(seeds[:, :4, None], seeds[:, None, 4:12])
    return np.stack((first, second), axis=-1).reshape(BLOCKS, SIDE, 2)


def pilot_scores(data, x, y, primes, positions):
    start = clock()
    both = np.stack((x, y), axis=1)
    z = data[:, 24:].reshape(BLOCKS, 2, 1, 16)
    entries = np.broadcast_arrays(both[..., 0, None], both[..., 1, None], z)
    parts = np.stack(entries, axis=-1).reshape(-1, 3)
    cores = parts.prod(axis=1)
    alive = sieve(cores, 2, positions)
    flags, fees = decisions(parts, cores, 2, np.flatnonzero(alive), primes)
    shape = (BLOCKS, 2, SIDE, 16)
    count = alive.reshape(shape).sum(axis=-1)
    hits = flags.reshape(shape).sum(axis=-1)
    scale = lcm(*range(8, 25))
    key_score = (hits+1)*(scale//(count+8))
    # The shared selector sorts increasing, so negate the combined score.
    ranking = -(key_score[:, 0, :, None]+key_score[:, 1, None, :]).ravel()
    elapsed = clock()-start
    assert np.all(key_score*(count+8) == (hits+1)*scale)
    assert len(np.unique(cores)) == len(cores)
    print("Pilots, survivors, primes, hash", len(cores), alive.sum(), flags.sum(), digest(cores[flags]))
    print("Pilot proof, replay, full score ms", *(round(t/1e6, 3) for t in (*fees.sum(axis=0), elapsed)))
    return ranking, elapsed


def prepare(power, seeds, generation):
    start = clock()
    primes = frozenset([2, *seeds])
    assert all(fmpz(p).is_prime() for p in primes)
    data = np.asarray(seeds, dtype=np.int64).reshape(BLOCKS, 56)
    x, y = key_parts(data[:, :12]), key_parts(data[:, 12:24])
    entries = np.broadcast_arrays(x[:, :, None, 0], x[:, :, None, 1], y[:, None, :, 0], y[:, None, :, 1])
    parts = np.stack(entries, axis=-1).reshape(-1, 4)
    cores = parts.prod(axis=1)
    heights = np.array([((16*d)**power+1).bit_length() for d in cores.tolist()])
    strata = np.arange(len(cores))//(SIDE*SIDE)*1024 + heights
    priority = np.random.default_rng(20261221950+power).random(len(cores))
    positions = primes_through(257)
    common = sieve(cores, power, positions)
    setup = generation+clock()-start
    start = clock()
    deep = common & sieve(cores, power, [p for p in primes_through(2048) if p > 257])
    deep_fee = clock()-start
    assert len(np.unique(cores)) == len(cores)
    print("Power, bits, raw, common, extended", power, heights.min(), heights.max(),
          len(cores), common.sum(), deep.sum())
    score, fee = pilot_scores(data, x, y, primes, positions)
    policy = choose(common, deep, strata, priority, score, setup, fee, deep_fee)
    print("Frozen picks", *(digest(cores[picks]) for picks in policy.picks.values()))
    return power, parts, cores, policy, deep, primes


def compare(power, parts, cores, policy, deep, primes):
    flags, costs = decisions(parts, cores, power, policy.pool, primes)
    assert np.all(~flags | deep)
    print("Power and positive hash", power, digest(cores[flags]))
    quality = evaluate(policy, flags, costs, np.random.default_rng(20261221960+power))
    rates = {}
    for name, picks in policy.picks.items():
        seconds = (policy.fees[name]+costs[picks].sum())/1e9
        rates[name] = flags[picks].sum()/seconds
    economic = rates["rank"] > max(rates["uniform"], rates["direct"])
    print("Hits/s uniform, rank, direct and cost gate", *(round(v, 2) for v in rates.values()), economic)
    return quality and economic


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable certificate and population checks")
    start = clock()
    seeds = [p for p in primes_through(65_536) if p > 4_096][:4480]
    assert len(set(seeds)) == 4480 and max(seeds)**4 < 2**63
    generation = clock()-start
    panels = [prepare(4, seeds[:2240], generation), prepare(8, seeds[2240:], generation)]
    passed = [compare(*panel) for panel in panels]
    print("Keep pilot score", all(passed))
