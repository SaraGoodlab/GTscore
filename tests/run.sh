#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
r_tests=(tests/test-*.R)
for test in "${r_tests[@]}"; do
    echo "Running $test"
    Rscript --vanilla "$test"
done
prove -Ilib t/
python3 tests/check_cli_docs.py
python3 tests/test_reads.py
echo "Passed ${#r_tests[@]} R test scripts and the Perl and Python suites."
