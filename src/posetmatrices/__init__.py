"""posetmatrices -- enumeration of operadically generated poset matrices.

Reference implementation accompanying

    A. M. Mwafise, *Computational and combinatorial enumeration of poset matrices*,
    OSF Preprints, 2026, https://doi.org/10.31219/osf.io/vg7pr_v2

The package is pure Python, except ``procedures.py``, which uses NumPy.  The high-performance generators of
the paper (Procedure 1, and a supplementary reverse search) are the C programs in ``csrc/``; this package is
an independent implementation used to cross-check them and to verify the structure
theorems.
"""
from .matrices import (C2, I2, PM2, POINT, Matrix, antichain, chain, components, cover_relations,
                       direct_sum, flip, from_dense, from_string, is_connected, is_poset_matrix,
                       is_selfdual, maximal_elements, minimal_elements, ordinal_sum, restrict,
                       to_dense, to_string)
from .rules import BLOCK_CONSTANT, DUAL, EXTREMAL, OPERADIC, RULES, compose
from .generate import closure, left_growth, reverse_search, right_growth
from . import formulas, statistics, structure

__version__ = "2.0.0"
__all__ = [
    "Matrix", "POINT", "I2", "C2", "PM2", "RULES", "DUAL", "OPERADIC", "EXTREMAL", "BLOCK_CONSTANT",
    "compose", "left_growth", "right_growth", "closure", "reverse_search", "antichain", "chain",
    "direct_sum", "ordinal_sum", "flip", "is_selfdual", "is_connected", "components",
    "minimal_elements", "maximal_elements", "is_poset_matrix", "restrict", "cover_relations",
    "from_dense", "to_dense", "from_string", "to_string", "formulas", "statistics", "structure",
]
