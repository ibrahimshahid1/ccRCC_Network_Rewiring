# d22_tests

Date: 2026-11-05
Git HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus uncommitted working tree
Command: `.venv/bin/python ccrcc_analysis/remediation/d22_mutation_checks.py`
Seed: tests use fixed seeds
Python: 3.12.14

Purpose: Each guarding test passes on the corrected code and fails when CCRCC_TEST_INJECT reintroduces its bug.

## Input SHA-256

- `ccrcc_analysis/tests/test_remediation.py`: 306cad7c8f5fbccf16940b302af615ba5be87261129ebaa7562a99c1bd58b7fd
- `ccrcc_analysis/tests/conftest.py`: 4dcf614f5432ad091f424a4b81357b4923b347f60302904d3a1859d38fc7a79c
