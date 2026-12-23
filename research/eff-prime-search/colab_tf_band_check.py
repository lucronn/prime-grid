"""Local-only fixtures. Production evidence and Colab accounts are read-only/unused."""

import base64
from contextlib import redirect_stdout
import fcntl
import io
import json
import math
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zlib

import colab_tf_band as controller
from colab_tf_band_evidence import (KERNEL, SEED_DIR, Progress, commit, decode_batch, replay,
                                    seed, tf, validate)
import colab_tf_band_watchdog as watchdog


def stock_row(full, factors):
    values = list(map(str, factors))
    ts = "2026-12-09 05:10:00"
    details = "CUDA 12.0 arch 8.0"
    text = (f'{tf.P};TF;{",".join(values)};;{tf.LO};{tf.HI};{int(full)};;;mfaktc;'
            f'0.24.1;{KERNEL};{details};Linux;x86_64;{ts}')
    row = {"exponent": tf.P, "worktype": "TF", "bitlo": tf.LO, "bithi": tf.HI,
           "rangecomplete": full, "status": "F" if values else "NF", "timestamp": ts,
           "program": {"name": "mfaktc", "version": "0.24.1", "kernel": KERNEL, "details": details},
           "os": {"os": "Linux", "architecture": "x86_64"},
           "checksum": {"version": 1, "checksum": f"{zlib.crc32(text.encode()):08X}"}}
    if values:
        row["factors"] = values
    return json.dumps(row).encode()


def batch(prior, end, factors=()):
    stamp = "20261209T050318333773Z"
    report = json.loads((SEED_DIR / f"receipt-{stamp}.json").read_bytes())
    original = (SEED_DIR / f"native-{stamp}.log").read_text()
    header = original[:original.index('\nDate    Time | class')].replace("344700023", str(tf.P)) + "\n"
    ms = 0
    if prior.checkpoint:
        _, ms, _ = tf.parse_checkpoint(prior.checkpoint)
        header += ("found a valid checkpoint file!\n"
                   f"  last finished class was: {tf.CLASSES[prior.count-1]}\n"
                   f"  previous work took {ms} ms\n")
    ids = tf.CLASSES[prior.count:end]
    rows = "".join(f"CLASS {c} {i} 11.000 5000.0\n" for i, c in enumerate(ids, prior.count+1))
    for q in factors:
        rows += f"M{tf.P} has a factor: {q}\n"
    report.update(exponent=tf.P, new_classes=ids, total_completed_classes=end, k_inclusive=[tf.LOW_K, tf.HIGH_K],
                  new_in_band_class_entries=sum((tf.HIGH_K-c)//tf.MOD-(tf.LOW_K-1-c)//tf.MOD for c in ids),
                  wall_seconds=11*len(ids)+2, verified_factors=list(factors))
    terminal = bool(factors) or end == 960
    files = {"native.log": (header + rows).encode()}
    if terminal:
        files["results.json.txt"] = stock_row(end == 960, factors)
        report.update(checkpoint=None, native_seconds=None)
    else:
        body = f"M{tf.P} {tf.LO} {tf.HI} {tf.MOD} 0.24: {ids[-1]} 0 0 {ms+11000*len(ids)}"
        cp = f"{body} {zlib.crc32(body.encode()):08X}"
        files[tf.CHECKPOINT] = cp.encode()
        report.update(checkpoint=cp, native_seconds=11*len(ids))
    files["receipt.json"] = json.dumps(report).encode()
    return files


class FakeClient:
    def __init__(self):
        self.clock = 1000
        self.online = False
        self.rate = 9.5902
        self.stops = 0
        self.created = 0
        self.slices = 0
        self.armed = False
        self.stop_fails = 0
        self.spend = 0
        self.batch_hook = None

    def now(self):
        return self.clock

    def sleep(self, sec):
        self.clock += sec

    def meter(self):
        return {"balance": 325 - self.spend, "count": int(self.online), "rate": self.rate if self.online else 0,
                "endpoints": ["my-endpoint"] if self.online else []}

    def create(self, active):
        self.online = True
        self.created += 1
        return "my-endpoint"

    def lookup(self, active):
        return "my-endpoint" if self.online else None

    def forget(self, endpoint):
        assert endpoint == "my-endpoint"

    def stop(self, endpoint):
        assert endpoint == "my-endpoint"
        self.stops += 1
        if self.stop_fails > 0:
            self.stop_fails -= 1
            raise OSError("transient")
        self.online = False

    def arm(self, active):
        self.armed = True

    def batch(self, active, prior, seconds):
        assert self.armed and self.online
        self.slices += 1
        self.clock += seconds
        if self.batch_hook:
            self.batch_hook()
        return batch(prior, prior.count+1)


class Offline(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.seed = seed()
        self.client = FakeClient()

    def drive(self, factor=lambda: False):
        with redirect_stdout(io.StringIO()):
            return controller.run(self.client, self.root, self.seed, factor, self.client.now, self.client.sleep)

    def test_genuine_seed_and_restart_to_all_960(self):
        self.assertEqual((self.seed.count, tf.CLASSES[self.seed.count]), (3, 21))
        files = batch(self.seed, 30)
        wire = {k: base64.b64encode(v).decode() for k, v in files.items()}
        restored = decode_batch("TF_BATCH " + json.dumps(wire))
        self.assertEqual(files, restored)
        p = commit(self.root, self.seed, restored)
        self.assertEqual(replay(self.root, seed()), p)
        with self.assertRaises(ValueError):
            commit(self.root, self.seed, restored)
        p = commit(self.root, p, batch(p, 330))
        p = replay(self.root, seed())
        p = commit(self.root, p, batch(p, 960))
        self.assertTrue(p.terminal)
        self.assertEqual(replay(self.root, seed()).count, 960)

    def test_no_credit_for_gaps_bad_timing_or_checksum(self):
        variants = []
        fs = batch(self.seed, 7)
        variants.append({**fs, "native.log": fs["native.log"].replace(b"CLASS 21 4", b"CLASS 16 4")})
        variants.append({**fs, "native.log": fs["native.log"].replace(b"11.000", b"15.000")})
        variants.append({**fs, tf.CHECKPOINT: fs[tf.CHECKPOINT][:-1] + b"!"})
        variants.append({**fs, "native.log": fs["native.log"].replace(b"104", b"103")})
        end = batch(self.seed, 960)
        row = json.loads(end["results.json.txt"])
        row["checksum"]["checksum"] = "12345678"
        variants.append({**end, "results.json.txt": json.dumps(row).encode()})
        variants.append({k:v for k,v in end.items() if k != "results.json.txt"})
        for corrupt in variants:
            with self.subTest(keys=corrupt.keys()), self.assertRaises(ValueError):
                commit(self.root, self.seed, corrupt)
        self.assertEqual(replay(self.root, self.seed), self.seed)

    def test_early_factor_using_known_stock_control(self):
        # A source-distributed 81-bit known factor exercises the complete early-F route.
        exponent, q = 51124373, 1356852531226281058326457
        classes = [c for c in range(tf.MOD) if (2*exponent*c+1) % 8 in (1,7)
                   and math.gcd(2*exponent*c+1,1155) == 1]
        with patch.multiple(tf, P=exponent, CLASSES=classes, LOW_K=((1<<80)-2)//(2*exponent)+1,
                            HIGH_K=((1<<81)-2)//(2*exponent)):
            end = classes.index((q-1)//(2*exponent) % tf.MOD) + 1
            fs = batch(Progress(), end, (q,))
            r = validate(Progress(), fs)
            self.assertTrue(r.terminal)
            self.assertLess(r.count, 960)
            self.assertEqual(r.factors, (q,))
            with self.assertRaises(ValueError):
                validate(Progress(), batch(Progress(), end, (q+2,)))

    def test_rate_change_and_release_retry(self):
        self.client.stop_fails = 1
        self.client.batch_hook = lambda: setattr(self.client, "rate", 12)
        with self.assertRaisesRegex(ValueError, "rate"):
            self.drive()
        self.assertEqual((self.client.stops, self.client.slices), (2, 1))
        self.assertEqual(replay(self.root, seed()).count, 4)
        ledger = json.loads((self.root / "budget.json").read_bytes())
        self.assertIsNone(ledger["active"])
        self.assertGreater(ledger["elapsed_estimate"], 1)

    def test_preflight_rate_out_of_range(self):
        self.client.rate = 12
        with self.assertRaisesRegex(ValueError, "rate"):
            self.drive()
        self.assertFalse(self.client.armed)
        self.assertEqual((self.client.stops, self.client.slices), (1, 0))

    def test_release_while_meter_is_unavailable(self):
        real_meter = self.client.meter
        failures_after_stop = 2
        def meter():
            nonlocal failures_after_stop
            if self.client.online:
                raise OSError("meter outage")
            if self.client.stops and failures_after_stop:
                failures_after_stop -= 1
                raise OSError("delayed meter recovery")
            return real_meter()
        with patch.object(self.client, "meter", meter), self.assertRaisesRegex(OSError, "meter outage"):
            self.drive()
        ledger = json.loads((self.root / "budget.json").read_bytes())
        self.assertIsNone(ledger["active"])
        self.assertFalse(self.client.online or self.client.armed)
        self.assertEqual(self.client.stops, 1)

    def test_duplicate_and_competing_factor_after_slice(self):
        with (self.root / "writer.lock").open("a") as guard:
            fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaises(BlockingIOError):
                self.drive()
        self.assertEqual(self.client.created, 0)
        self.assertEqual(self.drive(lambda: self.client.slices > 0).count, 4)
        self.assertEqual((self.client.stops, self.client.slices), (1, 1))

    def test_spend_restart_and_competing_factor(self):
        self.client.batch_hook = lambda: setattr(self.client, "spend", 32.9)
        self.assertEqual(self.drive().count, 4)
        with self.assertRaisesRegex(ValueError, "remaining budget"):
            self.drive()
        self.assertEqual(self.client.created, 1)
        self.assertEqual(self.drive(lambda: (23, "fixture")).count, 4)

    def test_allocation_uncertainty_and_release_after_corruption(self):
        create = self.client.create
        def uncertain(active):
            create(active)
            raise TimeoutError("unknown")
        with patch.object(self.client, "create", uncertain), self.assertRaises(TimeoutError):
            self.drive()
        self.assertEqual(self.client.stops, 1)
        with patch.object(self.client, "batch", return_value={}), self.assertRaises(ValueError):
            self.drive()
        self.assertEqual((self.client.stops, replay(self.root, seed()).count), (2, 3))

    def test_detached_deadline_and_retry(self):
        (self.root / "lease").write_text("999999")
        attempts = []
        def request():
            attempts.append(self.client.now())
            if len(attempts) == 1:
                raise TimeoutError()
            raise KeyboardInterrupt()
        with patch.dict(os.environ, {"TBE_RUNTIME_ADDR": "127.0.0.1:1234"}), redirect_stdout(io.StringIO()):
            with self.assertRaises(KeyboardInterrupt):
                watchdog.supervise(self.root, 1012, self.client.now, self.client.now, self.client.sleep, request)
        self.assertEqual(attempts, [1012, 1017])
        self.assertTrue((self.root / "armed").is_file())


if __name__ == "__main__":
    unittest.main()
