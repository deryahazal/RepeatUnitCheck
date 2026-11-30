"""RepeatUnitCheck: inspect what a two-ended polymer repeat unit (PSMILES) actually connects."""

from .core import (
    Unit,
    audit_record,
    build_oligomer,
    describe_linkage,
    exact_key,
    polymer_key,
    primitive,
    read_unit,
)

__all__ = [
    "Unit",
    "audit_record",
    "build_oligomer",
    "describe_linkage",
    "exact_key",
    "polymer_key",
    "primitive",
    "read_unit",
]
__version__ = "0.1.0"
