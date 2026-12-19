"""Tables for a specified family of ULP budgets.

A code expands to one representative of an equivalence class. Only
comparisons to allowed budgets are meaningful on the expanded table.
See Resolution, WholeUlps and Projection for the AnTT proofs.
"""

from dataclasses import dataclass
import struct

from compact import SIDE, compact_entry, expand_entry, pack_entries, expand_entries
from fixed_ulp import END, TOP
from ticks import ULP_TICKS, OVERFLOW

FORMAT = "ode-budgets-v1"
TABLE = "budgets.bin"
DIGIT = 1 << 52
GAP = 2 * ULP_TICKS
ORDINARY = 2 * TOP + 2


@dataclass(frozen=True)
class Budgets:
    kind: str
    parameter: int

    def __post_init__(self):
        if type(self.parameter) is not int:
            raise ValueError("budget parameter must be an integer")
        if self.kind == "whole":
            if not 1 <= self.parameter < OVERFLOW // ULP_TICKS:
                raise ValueError("--whole-ulps needs a maximum from 1 through 2^51-1")
        elif self.kind == "dyadic":
            if not 1 <= self.parameter <= 13:
                raise ValueError("--ulp-bits needs a precision from 1 through 13")
        else:
            raise ValueError("unknown budget family")

    @property
    def stride(self):
        return ULP_TICKS if self.kind == "whole" else ULP_TICKS >> self.parameter

    @property
    def maximum(self):
        """Largest supported budget, in original meter ticks."""
        if self.kind == "whole":
            return self.parameter * ULP_TICKS
        return OVERFLOW - self.stride

    @property
    def middle(self):
        """Class number for a zero target, halfway through the range."""
        if self.kind == "whole":
            return ORDINARY - 1 + 2045 * self.parameter
        return (END + ULP_TICKS) // self.stride

    @property
    def width(self):
        return (2 * self.middle).bit_length()

    def size(self, n):
        return (n * self.width + 7) // 8

    def supports(self, ticks):
        return 0 <= ticks <= self.maximum and ticks % self.stride == 0

    def score(self, raw):
        """First passing supported budget or OVERFLOW, in original meter ticks."""
        if raw > OVERFLOW:
            return raw
        if raw > self.maximum:
            return OVERFLOW
        return -(-raw // self.stride) * self.stride

    def code(self, cell):
        sign, z = divmod(compact_entry(cell, "ulp"), SIDE)
        if self.kind == "whole":
            m, d = divmod(z, GAP)
            band, offset = divmod(m, DIGIT)
            if band >= 2 and offset < self.parameter and d > ULP_TICKS:
                rank = ORDINARY + (band - 2) * self.parameter + offset
            else:
                rank = 2 * m + (d != 0)
        else:
            step = 2 * self.stride
            rank = min(z, END) // step + (z + step - 1) // step
        return self.middle - rank if sign else self.middle + rank

    def representative(self, code):
        rank = abs(code - self.middle)
        if rank > self.middle:
            raise ValueError("unused budget code")
        if self.kind == "whole":
            if rank < ORDINARY:
                z = (rank // 2) * GAP + (rank % 2) * (GAP // 4)
            else:
                band, offset = divmod(rank - ORDINARY, self.parameter)
                z = ((band + 2) * DIGIT + offset) * GAP + 3 * (GAP // 4)
        else:
            d = rank * self.stride
            z = d + max(0, d - END - 1)
        return expand_entry((SIDE if code < self.middle else 0) + z, "ulp")

    def pack(self, data):
        return pack_entries(data, self.width, self.code)

    def expand(self, data):
        return expand_entries(data, self.width, self.representative)

    def proof(self, source, packed, steps, label="reduced"):
        """Make AnTT compare the expanded little-endian words to the projection."""
        words = list(struct.iter_unpack("<QQ", self.expand(packed)))
        definitions = []
        tail = "[]"
        for j in reversed(range(0, len(words), 32)):
            name = f"{label}_{j}"
            rows = [f"({a}, {b})" for a, b in words[j : j + 32]]
            definitions.append(
                f"abbrev {name} : Table\n{name} = " + " ∷ ".join(rows + [tail])
            )
            tail = name
        body = "\n\n".join(definitions)
        term = (
            f"integers {self.parameter} (omega, omega)"
            if self.kind == "whole"
            else f"dyadic {self.parameter} omega omega"
        )
        return f"""from Prim.Native.Nat use ℕ
use conformance.Projection as Restrict
from conformance.Encoding use BytesOnly, pack
from conformance.Segment use Solution
from conformance.Compile use target
from oracle use Measurement
from std.Path use refl, subst, sym, ◌≡◌
{source}
{body}

abbrev pub {label}_profile : Restrict.Profile
{label}_profile = Restrict.{term}

abbrev pub {label}_table : Table
{label}_table = {tail}

pub {label}_entries : Restrict.project {label}_profile table ≡ {label}_table
{label}_entries = refl

pub {label}_query : (sol : Solution problem.model {steps})
    → (x : Bytes) → BytesOnly x → (out : ℕ × ℕ)
    → Measurement (pack {label}_table) x out
    → Restrict.Result {label}_profile table (target problem table sol) x out
{label}_query sol x b out report = Restrict.specialize problem table {steps}
    certified spacing {label}_profile sol x b out (subst (λ t. Measurement (pack t) x out) (sym {label}_entries) report)
"""
