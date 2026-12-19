# Legacy code (version 1)

This directory preserves, unchanged, the first version of the software (NumPy/CuPy/PyTorch, Colab
notebooks, SLURM and Docker scripts) used for the exploratory computations of the OSF preprint
(July 2026). It is kept for provenance only. It is **not** used by the tests or by the paper.

Differences from `src/posetmatrices/procedures.py`:

* compositions (f) and (g) of Theorem 1 were not implemented in version 1;
* `PosetProcessor.get_maximal_elements` / `get_minimal_elements` use the column / row sums of the
  lower-triangular convention (Procedure 3);
* `validate_poset_matrix` does not test the diagonal; Procedure 11 adds this test;
* `transform_semi_left_to_double_dual` is written for depth d = 2, the case that occurs in the generated
  families; Procedure 21 states the general form C_c ⊕ S ⊕ C_c;
* `get_principal_submatrix` uses the iteration order of a `set` of indices, which is not increasing for
  labels >= 8; `is_direct_sum_decomposable` is therefore unreliable for orders >= 9 (Procedure 23 sorts);
* the composition `total` keeps the block `A21`; on the generated families this coincides with
  Theorem 1(a), where the block is `J`.

The GPU (CuPy/cuGraph) path remains usable for experiments. The new C reverse-search generator
`csrc/pmrs.c` reaches larger orders on a CPU with constant memory.
