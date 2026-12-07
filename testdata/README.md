# Test data

- `gnom_example.out` -- output of ATSAS 4.1.2 `datgnom` (GNOM 5 format) for
  `bioSAXSproc/example/Sgi4X_00017_Bsub.dat`, used by `tests/test_batch.py`
  to check the `.out` parser without running ATSAS.

Everything else the tests need is generated on the fly (`tests/oned_data.py`,
`tests/batch_data.py`).
