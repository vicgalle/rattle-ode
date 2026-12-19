"""Exercise the byte format and require the kernel to reject damaged tables."""

from dataclasses import replace
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

import compact
import fixed_ulp
from resolution import Budgets
from certificate import HERE, manifest, render, verify
from model import (
    Model,
    Proposal,
    SIGN,
    Unresolved,
    polynomial,
    propose,
    rank,
    value,
    window,
)
from ode_oracle import (
    audit,
    build,
    installed,
    portable,
    install,
    attest,
    catalog,
    ulp_budget,
    in_ulps,
)
from ticks import (
    MALFORMED,
    NONFINITE,
    OVERFLOW,
    SCALE,
    encode,
    optimum,
    portable_score,
    ulps,
    ULP_TICKS,
    split,
)

LOGISTIC = HERE / "examples/logistic.json"


def doubles(*items):
    return struct.pack("<" + "d" * len(items), *items)


class Tests(unittest.TestCase):
    def setUp(self):
        self.p = replace(Model.load(LOGISTIC), steps=2)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.spec = self.root / "source.json"
        self.out = self.root / "table"

    def test_thresholds(self):
        for m in (0, 1, 4096, 8192, 2099646, OVERFLOW - 1):
            self.assertEqual(ulp_budget(in_ulps(m)), m)
        self.assertEqual(ulp_budget("1/2"), 4096)
        for text in ("0.1", "1/8193", "-1", str(OVERFLOW)):
            with self.assertRaises(ValueError):
                ulp_budget(text)

    def test_parser(self):
        for text in (
            "y**-1",
            "1/y",
            "sin(y)",
            "x",
            "y**0.2",
            "None",
            "__import__('os')",
            "y.real",
            "y[0]",
            "y and y",
        ):
            with self.subTest(text=text), self.assertRaises((ValueError, SyntaxError)):
                polynomial(["y"], text)
        for k, v in (
            ("atol", 0.5),
            ("rtol", -1),
            ("steps", True),
            ("step", 0),
            ("initial", ["nan"]),
            ("observe", ["x"]),
            ("variables", ["1x"]),
            ("t0", 1),
        ):
            data = json.loads(LOGISTIC.read_text())
            self.spec.write_text(json.dumps({**data, k: v}))
            with self.subTest(field=k), self.assertRaises(ValueError):
                Model.load(self.spec)
        self.assertEqual(self.p.rhs(0, [Q(1, 2)]), [0.25])

    def test_two_zeros(self):
        p = replace(self.p, atol=Q(0), rtol=Q(0))
        w = window(p, Q(0), Q(0))
        self.assertEqual(w, (SIGN - 1, SIGN))
        data = Proposal([w, w], []).pack()
        self.assertEqual(portable(data, doubles(-0.0, 0.0)), (0, 2))
        self.assertEqual(portable(data, doubles(-0.0, -5e-324)), (1, 1))
        self.assertEqual(portable(data, doubles(5e-324, math.nan)), (1, 0))
        for bad in (math.inf, -math.inf, math.nan, -math.nan):
            self.assertEqual(portable(data, doubles(0, bad)), (2, 1))
        for n in (0, 7, 8, 15, 17, 24):
            self.assertEqual(portable(data, b"x" * n), (3, 0))
        self.assertEqual(portable(b"", b""), (3, 0))
        self.assertEqual(portable(data[:-1], doubles(0, 0)), (3, 0))

    def test_endpoints(self):
        for target in (
            Q(0),
            Q(1),
            Q(-1),
            Q(1, 3),
            Q(2) ** -1074,
            Q(1, 2**1075),
            Q(-1, 2**1075),
        ):
            for a, r in ((0, 0), (Q(1, 2**1074), 0), (0, Q(1, 20)), (1, 0)):
                p = replace(self.p, atol=Q(a), rtol=Q(r))
                low, high = window(p, target, Q(0))
                for i in {low - 1, low, high, high + 1, SIGN, SIGN - 1}:
                    self.assertEqual(rank(value(i)), i)
                    self.assertEqual(
                        low <= i <= high,
                        abs(Q(value(i)) - target) <= a + r * abs(target),
                    )

    def test_unresolved(self):
        with self.assertRaisesRegex(Unresolved, "boundary undecided"):
            build(LOGISTIC, self.out, 2, 144)
        self.assertFalse(self.out.exists())
        with self.assertRaisesRegex(Unresolved, "contraction"):
            propose(replace(self.p, h=Q(2)), 12, 144)

    def test_installation(self):
        data = json.loads(LOGISTIC.read_text())
        self.spec.write_text(json.dumps({**data, "steps": 2}))
        build(self.spec, self.out, 12, 144)
        audit(self.out)
        with self.assertRaisesRegex(ValueError, "exists"):
            build(self.spec, self.out, 12, 144)
        p, blob, _ = installed(self.out)
        self.assertEqual(p, self.p)
        (self.out / "windows.bin").write_bytes(blob[:-1])
        with self.assertRaisesRegex(ValueError, "receipt"):
            installed(self.out)

    def test_tick_boundaries(self):
        for y in [
            Q(0),
            Q(1, SCALE),
            Q(-1, SCALE),
            Q(1, 3),
            Q(-2, 3),
            Q(1, 2**15) + Q(1, 3 * SCALE),
            Q(2**34),
        ]:
            data = Proposal([encode(self.p, y, Q(0))], []).pack()
            for x in (
                0.0,
                -0.0,
                5e-324,
                -5e-324,
                1 / SCALE,
                -1 / SCALE,
                2.0**-28,
                math.nextafter(float(y), math.inf),
                float(y),
                math.nextafter(float(y), -math.inf),
                2.0**46,
                -(2.0**46),
                1.79e308,
            ):
                expected = min(OVERFLOW, math.ceil(abs(Q(x) - y) * SCALE))
                self.assertEqual(portable_score(data, doubles(x)), (expected, 0))
            self.assertEqual(portable_score(data, doubles(math.nan)), (NONFINITE, 0))
            self.assertEqual(portable_score(data, b"0"), (MALFORMED, 0))
        with self.assertRaisesRegex(Unresolved, "near zero"):
            encode(self.p, Q(1, 3 * SCALE), Q(0))
        with self.assertRaisesRegex(Unresolved, "range"):
            encode(self.p, Q(2**46), Q(0))
        with self.assertRaisesRegex(Unresolved, "tick boundary"):
            encode(self.p, Q(1), Q(1, 2 * SCALE))

    def test_absolute_classes(self):
        # The probes in Storage.antt lie on a coarser grid than most
        # binary64 spacings. Probe both sides of each half-tick target.
        stride = 2**62  # half ticks
        edge = 2**66
        limit = 2**115
        samples = {0, 2, edge - 2, edge, edge + 1, limit - 1, limit}
        for e in range(66, 115):
            samples.update((2**e, 2**e + 1, 2**e + 2))
        probes = {}
        for a in sorted(samples | {-s for s in samples}):
            y = Q(a, 2 * SCALE)
            cell = encode(self.p, y, Q(0))
            data = Proposal([cell], []).pack()
            lo = (a // stride) * stride
            hi = -((-a) // stride) * stride
            bounds = []
            for bound in (lo, hi):
                x = Q(bound, 2 * SCALE)
                self.assertEqual(Q(float(x)), x)
                k, _ = portable_score(data, doubles(float(x)))
                self.assertEqual(k, (abs(a - bound) + 1) // 2)
                self.assertLessEqual(k, 2**61)
                bounds.append(2 * k)
            probes[a] = (hi - bounds[1], lo + bounds[0])
            self.assertEqual(probes[a], (a - a % 2, a + a % 2))
            if a % 2:
                for offset in (-1, 1):
                    self.assertEqual(
                        encode(self.p, y + Q(offset, 3 * SCALE), Q(0)), cell
                    )
        for a, b in zip(sorted(probes), sorted(probes)[1:]):
            self.assertTrue(b > probes[a][1] or a < probes[b][0])

    def test_local_classes(self):
        # Recover an arbitrary half-tick displacement from the first passing
        # key at one ULP and the least budgets at this key and the next.
        for p in (1, 1007, 2045):
            step = Q(2) ** (p - 1087)
            for sign in (-1, 1):
                for q in (1, 2**51, 2**52 - 2):
                    index = q if sign == 1 else 2**52 - 1 - q
                    left = sign * (2**52 + index) * 8192 * step
                    for d in (1, 2, 8191, 8192, 8193, 16383, 16384):
                        y = left + d * step / 2
                        cell = ulps(self.p, y, Q(0))
                        table = Proposal([cell], []).pack()
                        scores = []
                        for n in (-1, 0, 1):
                            x = left + n * 8192 * step
                            self.assertEqual(Q(float(x)), x)
                            score, _ = portable_score(table, doubles(float(x)))
                            scores.append(score)
                        prev, lo, hi = scores
                        self.assertGreater(prev, 8192)
                        self.assertLessEqual(max(lo, hi), 8192)
                        self.assertEqual(8192 + lo - hi, d)

    def test_outer_classes(self):
        # The last open tick and the whole tick beyond it give identical
        # answers even though their lossless encodings differ.
        largest = float.fromhex("0x1.fffffffffffffp1023")
        step = 2**958
        for sign in (-1, 1):
            for k in (1, 4096, 8191):
                y = sign * (Q(largest) + k * step)
                cells = [
                    ulps(self.p, y - sign * delta, Q(0)) for delta in (0, step // 2)
                ]
                self.assertNotEqual(*cells)
                for cell in cells:
                    data = Proposal([cell], []).pack()
                    trace, cost, _, _ = optimum(data)
                    self.assertEqual(trace, doubles(sign * largest))
                    self.assertEqual(cost, k)
                    for x in (0.0, math.nextafter(largest, 0), largest, -largest):
                        value = sign * x
                        score = min(OVERFLOW, math.ceil(abs(Q(value) - y) / step))
                        self.assertEqual(
                            portable_score(data, doubles(value)), (score, 0)
                        )
            with self.assertRaisesRegex(Unresolved, "binary64 binades"):
                ulps(self.p, Q(sign * 2**1024), Q(0))

    def test_last_binade(self):
        # Exercise both one-sided optimum proofs, the nearest endpoint
        # proofs, and the first and last half ticks available to the meter.
        largest = float.fromhex("0x1.fffffffffffffp1023")
        for sign in (-1, 1):
            problem = {
                "variables": ["large", "tiny"],
                "initial": [str(sign * (2**1024 - 2**957)), str(sign * Q(2) ** -1088)],
                "field": ["0", "0"],
                "steps": 1,
                "step": "1/2",
                "atol": 0,
            }
            self.spec.write_text(json.dumps(problem))
            out = self.root / str(sign)
            build(self.spec, out, 2, 1088, "ulp")
            audit(out, nearest=True)
            _, table, receipt = installed(out, full=True)
            self.assertEqual(receipt["minimum"], 8192)
            trace = (out / "best.f64").read_bytes()
            self.assertEqual(trace, doubles(sign * largest, sign * 0.0) * 2)
            self.assertEqual(portable_score(table, trace), (8192, 0))

    def test_compact(self):
        # Include every exponent, the boundary of the bottom bin and
        # the last half tick before the top of each signed binade.
        local = [Q(0), Q(2) ** -1088, Q(2) ** -1022]
        for p in range(2046):
            step = Q(2) ** (p - 1087)
            local.extend((step * 2**65, step * (2**67 - 1) / 2))
        absolute = [
            Q(0),
            Q(1, SCALE),
            Q(1, 2**15) - Q(1, SCALE),
            Q(1, 2**15),
            Q(1, 2**15) + Q(1, 2 * SCALE),
            2**34 - Q(1, 2 * SCALE),
            Q(2**34),
        ]
        for mode, build_cell, points, width in (
            ("absolute", encode, absolute, 116),
            ("ulp", ulps, local, 78),
        ):
            cells = [build_cell(self.p, s * y, Q(0)) for y in points for s in (-1, 1)]
            for n in (1, 2, 3, 4, len(cells)):
                data = Proposal(cells[:n], []).pack()
                packed = compact.pack(data, mode)
                self.assertEqual(len(packed), (width * n + 7) // 8)
                self.assertEqual(compact.unpack(packed, mode), data)
                if width * n % 8:
                    broken = packed[:-1] + bytes([packed[-1] | 128])
                    with self.assertRaisesRegex(ValueError, "padding"):
                        compact.unpack(broken, mode)
            with self.assertRaisesRegex(ValueError, "unused"):
                compact.unpack(
                    ((1 << width) - 1).to_bytes((width + 7) // 8, "little"), mode
                )
            with self.assertRaisesRegex(ValueError, "length"):
                compact.unpack(b"a", mode)
            with self.assertRaisesRegex(ValueError, "16-byte"):
                compact.pack(b"a", mode)
            with self.assertRaisesRegex(ValueError, "domain"):
                compact.pack(bytes(16), mode)
        with self.assertRaisesRegex(ValueError, "unused"):
            compact.unpack((2**77).to_bytes(10, "little"), "ulp")

    def test_minimum(self):
        data = json.loads(LOGISTIC.read_text())
        self.spec.write_text(json.dumps({**data, "steps": 2}))
        build(self.spec, self.out, 16, 144, True)
        audit(self.out)
        _, table, receipt = installed(self.out)
        example, best, index, cut = optimum(table)
        self.assertEqual(receipt["minimum"], best)
        self.assertGreater(best, 0)
        self.assertEqual((self.out / "best.f64").read_bytes(), example)
        self.assertEqual(portable_score(table, example), (best, index))
        text = (self.out / "src/Lib.antt").read_text()
        proof = manifest(self.root)
        # A smaller claimed floor loses the witness. A larger one loses the gap.
        for change in (-1, 1):
            proof.write_text(
                text.replace(
                    f"table 2 {best} example", f"table 2 {best+change} example"
                )
            )
            with self.assertRaisesRegex(ValueError, "in .best."):
                verify(proof)
        broken = bytearray(table)
        broken[16] ^= 1
        proof.write_text(
            render(self.p, propose(self.p, 16, 144, encode), broken, 144, True)
        )
        with self.assertRaisesRegex(ValueError, "in .past1."):
            verify(proof)

    def test_ulp_boundaries(self):
        for y in (
            Q(0),
            Q(2) ** -1075,
            -(Q(2) ** -1074),
            Q(2) ** -1022,
            Q(7, 3),
            Q(1),
            Q(-1),
            Q(1) - Q(2) ** -54,
            Q(1) + Q(2) ** -53,
            Q(2) ** 1023,
        ):
            word = ulps(self.p, y, Q(0))
            data = Proposal([word], []).pack()
            expected = Q(math.ulp(float(y))) / ULP_TICKS
            if y == Q(1) - Q(2) ** -54:
                expected /= 2
            self.assertEqual(split(*word)[1], expected)
            for x in (
                0.0,
                -0.0,
                5e-324,
                -5e-324,
                1.0,
                -1.0,
                1.79e308,
                math.nextafter(float(y), math.inf),
                math.nextafter(float(y), -math.inf),
            ):
                score = min(OVERFLOW, math.ceil(abs(Q(x) - y) / expected))
                self.assertEqual(portable_score(data, doubles(x)), (score, 0))
            example, m, i, cut = optimum(data)
            self.assertLessEqual(m, ULP_TICKS // 2)
            self.assertEqual(portable_score(data, example), (m, i))

    def test_units(self):
        data = json.loads(LOGISTIC.read_text())
        self.spec.write_text(json.dumps({**data, "steps": 2}))
        build(self.spec, self.out, 16, 192, "ulp")
        audit(self.out)
        _, table, receipt = installed(self.out)
        self.assertEqual(receipt["minimum"], optimum(table)[1])
        module = manifest(self.root)
        text = (self.out / "src/Lib.antt").read_text()
        # A local-spacing certificate cannot double as an absolute one.
        module.write_text(text.replace(" true", " false"))
        with self.assertRaisesRegex(ValueError, "in .spacing."):
            verify(module)
        for k, v in (("minimum", receipt["minimum"] + 1), ("format", "ode-meter-v1")):
            (self.out / "receipt.json").write_text(json.dumps({**receipt, k: v}))
            with self.assertRaisesRegex(ValueError, "receipt"):
                installed(self.out)

    def test_pack(self):
        for name, record in catalog().items():
            for mode in record["tables"]:
                target = self.root / (name + "-" + mode)
                meter = None if mode == "fixed" else mode
                install(name, target, meter)
                p, data, info = installed(target, full=True)
                self.assertEqual(len(data), 16 * (p.steps + 1) * len(p.observe))
                self.assertEqual(info["source_sha256"], record["tables"][mode]["proof"])
                if meter:
                    self.assertEqual(
                        compact.unpack(compact.pack(data, meter), meter), data
                    )
                    ref = (target / "best.f64").read_bytes()
                    self.assertEqual(portable_score(data, ref)[0], info["minimum"])
        with self.assertRaisesRegex(ValueError, "no absolute"):
            install("vdp", self.out, "absolute")

    def test_one_ulp_intervals(self):
        # The nearest word can have either sign at zero and either value at
        # exact ties. Probe the complete neighborhood and both overflow edges.
        tiny = Q(2) ** -1074
        largest = Q(2) ** 1024 - Q(2) ** 971
        points = [
            Q(0),
            tiny / 4,
            tiny / 2,
            tiny,
            largest,
            largest + Q(2) ** 970,
            Q(2) ** 1024 - Q(2) ** 957,
        ]
        for exponent in (-1022, -1021, -997, -5, 0, 85, 1023):
            scale = Q(2) ** (exponent - 52)
            points += [Q(2) ** exponent + scale * j / 4 for j in range(-5, 9)]
        for y in points + [-x for x in points]:
            pair = ulps(None, y, Q(0))
            table = fixed_ulp.pack(struct.pack("<QQ", *pair))
            delta = split(*pair)[1] * ULP_TICKS
            c = float(max(-largest, min(largest, y)))
            probes = {doubles(c), doubles(0.0), doubles(-0.0)}
            for target in (-math.inf, math.inf):
                x = c
                for _ in range(5):
                    x = math.nextafter(x, target)
                    probes.add(doubles(x))
            for data in probes:
                (x,) = struct.unpack("<d", data)
                if math.isfinite(x) and abs(y - Q(x)) == abs(y - Q(c)):
                    bits = fixed_ulp.supplement(data, table)
                    self.assertEqual(fixed_ulp.restore(data, bits), table)
                expected = (
                    (2, 0)
                    if not math.isfinite(x)
                    else ((0, 1) if abs(y - Q(x)) <= delta else (1, 0))
                )
                self.assertEqual(fixed_ulp.portable(table, data), expected, (y, x))

    def test_keep_nearest(self):
        ref = doubles(1.5)
        tests = set()
        corrections = set()
        for i in (-1, 0, 1):
            y = Q(3, 2) + i * Q(2) ** -54
            table = fixed_ulp.pack(struct.pack("<QQ", *ulps(None, y, Q(0))))
            tests.add(table)
            corrections.add(fixed_ulp.supplement(ref, table))
        self.assertEqual(len(tests), 3)
        self.assertEqual(len(corrections), 3)
        with self.assertRaises(ValueError):
            fixed_ulp.restore(ref, bytes([3]))
        with self.assertRaises(ValueError):
            fixed_ulp.restore(doubles(1.0), bytes([1]))
        # Either nearest word may be supplied at a tie. The first
        # target admits 1+u as well as 1, the ties-to-even choice.
        upper = doubles(math.nextafter(1.0, math.inf))
        symbols = set()
        for j in (2, 3, 4, 5):
            y = 1 + j * Q(2) ** -54
            packed = fixed_ulp.pack(struct.pack("<QQ", *ulps(None, y, Q(0))))
            symbols.add(fixed_ulp.supplement(upper, packed))
        self.assertEqual(symbols, {bytes([i]) for i in range(4)})
        with self.assertRaises(ValueError):
            fixed_ulp.restore(ref, bytes([128]))
        with self.assertRaises(ValueError):
            fixed_ulp.restore(doubles(math.inf), bytes(1))
        with self.assertRaises(ValueError):
            fixed_ulp.supplement(doubles(0.0), table)
        with self.assertRaises(ValueError):
            fixed_ulp.pack(bytes(15))

    def test_one_ulp_tables(self):
        for name in catalog():
            out = self.root / name
            install(name, out, "one-ulp")
            p, packed, _ = installed(out, full=True)
            data = self.root / (name + "-ulp")
            install(name, data, "ulp")
            best = (data / "best.f64").read_bytes()
            n = (p.steps + 1) * len(p.observe)
            self.assertEqual(len(packed), (n * 65 + 7) // 8)
            self.assertEqual(fixed_ulp.portable(packed, best), (0, n))
            self.assertEqual(fixed_ulp.portable(packed, best[:-1]), (3, 0))
            self.assertEqual(fixed_ulp.portable(packed[:-1], best), (3, 0))
            self.assertEqual(
                fixed_ulp.portable(packed, best[:-8] + doubles(math.nan)), (2, n - 1)
            )
            self.assertEqual(
                fixed_ulp.portable(packed, best[:-8] + doubles(1e300)), (1, n - 1)
            )
            bits = fixed_ulp.supplement(best, packed)
            self.assertEqual(len(bits), (n + 3) // 4)
            self.assertEqual(fixed_ulp.restore(best, bits), packed)

    def test_budget_codes(self):
        for kind, k in (
            ("whole", 0),
            ("whole", 2**51),
            ("dyadic", 0),
            ("dyadic", 14),
            ("whole", True),
            ("other", 1),
        ):
            with self.assertRaises(ValueError):
                Budgets(kind, k)
        threshold = (2**54 + 1) // 4090
        self.assertEqual(threshold, 4404498413076)
        D = 2**64 - 2**53 - 1
        modes = []
        for k in (1, 2, 512, threshold, threshold + 1, 2**51 - 1):
            m = Budgets("whole", k)
            self.assertEqual(2 * m.middle + 1, 2 * D + 1 + 4090 * k)
            self.assertEqual(m.width, 65 + (k > threshold))
            modes.append(m)
        for bits in range(1, 14):
            m = Budgets("dyadic", bits)
            self.assertEqual(2 * m.middle + 1, (2 << bits) * D + 1)
            self.assertEqual(m.width, 65 + bits)
            modes.append(m)
        tiny = Q(2) ** -1074
        largest = Q(2) ** 1024 - Q(2) ** 971
        points = [
            Q(0),
            tiny / 2,
            tiny,
            3 * tiny / 2,
            largest,
            largest + Q(2) ** 970,
            Q(2) ** 1024 - Q(2) ** 957,
        ]
        for exponent in (-1022, -1021, 0, 11, 1023):
            points.extend(
                Q(2) ** exponent + (Q(2) ** (exponent - 52)) * j / 4
                for j in range(-4, 9)
            )
        for mode in modes:
            mid = mode.middle
            for code in (
                0,
                1,
                mid - 1,
                mid,
                mid + 1,
                2 * mid - 1,
                2 * mid,
                mid - fixed_ulp.TOP * 2 - 2,
                mid + fixed_ulp.TOP * 2 + 2,
            ):
                self.assertEqual(mode.code(mode.representative(code)), code)
            with self.assertRaisesRegex(ValueError, "unused"):
                mode.representative(2 * mid + 1)
            with self.assertRaisesRegex(
                ValueError, "padding" if mode.width % 8 else "unused"
            ):
                mode.expand(b"\xff" * mode.size(1))
            for y in points + [-x for x in points]:
                pair = ulps(None, y, Q(0))
                step = split(*pair)[1] * mode.stride
                source = struct.pack("<QQ", *pair)
                expanded = mode.expand(mode.pack(source))
                self.assertEqual(mode.pack(expanded), mode.pack(source))
                c = float(max(-largest, min(largest, y)))
                for x in (
                    0.0,
                    -0.0,
                    c,
                    math.nextafter(c, 0.0),
                    math.nextafter(c, math.copysign(math.inf, c)),
                ):
                    if not math.isfinite(x):
                        continue
                    cost = math.ceil(abs(Q(x) - y) / step) * mode.stride
                    expected = cost if cost <= mode.maximum else OVERFLOW
                    actual, _ = portable_score(expanded, doubles(x))
                    self.assertEqual(mode.score(actual), expected, (mode, y, x))

    def test_whole_budget_separation(self):
        u = Q(2) ** -52
        x = doubles(math.nextafter(1.0, 0.0))
        for k in (1, 2, 512, 4404498413076, 2**51 - 2):
            a = Budgets("whole", k)
            b = Budgets("whole", k + 1)
            y = [1 + (k + Q(j, 4)) * u for j in (1, 3)]
            source = [struct.pack("<QQ", *ulps(None, t, Q(0))) for t in y]
            self.assertEqual(*map(a.pack, source))
            self.assertNotEqual(*map(b.pack, source))
            scores = [
                b.score(portable_score(b.expand(b.pack(row)), x)[0]) for row in source
            ]
            self.assertEqual(scores, [(k + 1) * ULP_TICKS, OVERFLOW])

    def test_restricted_cli(self):
        trace = self.root / "trace"

        def run(*args, expected=0):
            proc = subprocess.run(
                [sys.executable, "-B", HERE / "ode_oracle.py", *args],
                text=True,
                capture_output=True,
            )
            self.assertEqual(proc.returncode, expected, proc.stdout + proc.stderr)
            return proc.stdout + proc.stderr

        subprocess.run(
            [
                sys.executable,
                "-B",
                HERE / "study/extract.py",
                "vdp",
                "heyoka-f64-14-std",
                trace,
            ],
            check=True,
        )
        for flag, param, low, high, off in (
            ("--whole-ulps", "512", "256", "257", "256.5"),
            ("--ulp-bits", "4", "256.25", "256.3125", "256.3"),
        ):
            folder = self.root / flag
            run("install", "vdp", folder, flag, param)
            args = ["check", folder, trace, "--portable"]
            self.assertIn("FAIL", run(*args, "--max-ulps", low, expected=1))
            self.assertIn("PASS", run(*args, "--max-ulps", high))
            run(*args, "--max-ulps", off, expected=4)
            self.assertIn("multiples", run(*args, "--max-ticks", "1", expected=4))
        run(
            "check",
            self.root / "--whole-ulps",
            trace,
            "--max-ulps",
            "513",
            "--portable",
            expected=4,
        )
        src = trace.read_bytes()
        trace.write_bytes(src[:-8] + doubles(math.nan))
        self.assertIn("NONFINITE", run(*args, expected=2))
        trace.write_bytes(src[:-1])
        self.assertIn("INVALID", run(*args, expected=3))
        data = folder / "budgets.bin"
        data.write_bytes(data.read_bytes()[:-1])
        self.assertIn("receipt", run(*args, expected=4))

    def test_restricted_proof(self):
        data = json.loads(LOGISTIC.read_text())
        self.spec.write_text(json.dumps({**data, "steps": 2}))
        proof = manifest(self.root)
        for mode in (Budgets("whole", 512), Budgets("dyadic", 4)):
            folder = self.root / mode.kind
            build(self.spec, folder, 16, 192, mode)
            audit(folder)
            p, blob, _ = installed(folder)
            proposal = propose(p, 16, 192, ulps)
            base = render(p, proposal, proposal.pack(), 192, "ulp")
            altered = bytearray(blob)
            altered[0] ^= 1
            proof.write_text(mode.proof(base, altered, p.steps))
            with self.assertRaisesRegex(ValueError, "in .reduced_entries."):
                verify(proof)

    def test_literal_one_ulp_proof(self):
        data = json.loads(LOGISTIC.read_text())
        self.spec.write_text(json.dumps({**data, "steps": 2}))
        build(self.spec, self.out, 16, 192, "one-ulp")
        audit(self.out)
        with self.assertRaisesRegex(ValueError, "requires a meter"):
            audit(self.out, True)
        p, blob, _ = installed(self.out)
        proof = manifest(self.root)
        proposal = propose(p, 16, 192, ulps)
        base = render(p, proposal, proposal.pack(), 192, "ulp")
        for i in (0, len(blob) - 1):
            altered = bytearray(blob)
            altered[i] ^= 1
            proof.write_text(fixed_ulp.with_table(base, altered, p.steps))
            with self.assertRaisesRegex(ValueError, "in .exact_bytes."):
                verify(proof)

    def test_attestation(self):
        install("logistic", self.out, "ulp")
        trace = self.root / "solver.f64"
        claim = self.root / "result"
        trace.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "finite"):
            attest(self.out, trace, claim)
        self.assertFalse(claim.exists())
        ref = (self.out / "best.f64").read_bytes()
        trace.write_bytes(ref)
        attest(self.out, trace, claim)
        _, _, info = installed(claim, full=True)
        self.assertEqual(info["claim"]["reference"], 0)
        self.assertEqual(info["minimum"], info["claim"]["score"])
        audit(claim)
        proof = manifest(self.root)
        text = (claim / "src/Lib.antt").read_text()
        # The reported scores occur both in the claim and its proof.
        m = info["claim"]["score"]
        j = info["claim"]["witness"]
        for correction in (f"{m-1} {j} 0", f"{m} {j} 1"):
            proof.write_text(
                text.replace(f"candidate {m} {j} 0", f"candidate {correction}")
            )
            with self.assertRaisesRegex(ValueError, "in .claim."):
                verify(proof)
        (claim / "candidate.f64").write_bytes(ref[:-1])
        with self.assertRaisesRegex(ValueError, "receipt"):
            audit(claim)

    def test_constant(self):
        self.spec.write_text(
            json.dumps(
                {
                    "variables": ["y"],
                    "field": ["0"],
                    "initial": [0],
                    "step": 1,
                    "steps": 2,
                    "atol": 0,
                }
            )
        )
        build(self.spec, self.out, 2, 144, True)
        _, blob, receipt = installed(self.out)
        self.assertEqual(receipt["minimum"], 0)
        self.assertEqual(portable_score(blob, doubles(0.0, -0.0, 0.0)), (0, 0))
        self.assertEqual(portable_score(blob, doubles(0.0, -5e-324, 0.0)), (1, 1))

    def test_proof(self):
        p = self.p
        proposed = propose(p, 12, 144)
        table = bytearray(proposed.pack())
        module = manifest(self.root)

        def run(proposal, blob):
            module.write_text(render(p, proposal, blob, 144))
            verify(module)

        run(proposed, table)
        # Exclude an accepted number and then include a forbidden one.
        for change in (-1, 1):
            broken = table.copy()
            struct.pack_into("<Q", broken, 16, proposed.windows[1][0] + change)
            with self.assertRaisesRegex(ValueError, "in .past1."):
                run(proposed, broken)
        # Claim zero enclosure error after a nonlinear step.
        x, _, cs = proposed.rows[0]
        proposal = Proposal(proposed.windows, [(x, Q(0), cs), *proposed.rows[1:]])
        with self.assertRaisesRegex(ValueError, "in .past1."):
            run(proposal, table)


if __name__ == "__main__":
    unittest.main()
