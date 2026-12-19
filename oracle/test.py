"""Exercise the byte format and require the kernel to reject damaged tables."""

from dataclasses import replace
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest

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
from ode_oracle import audit, build, installed, portable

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
