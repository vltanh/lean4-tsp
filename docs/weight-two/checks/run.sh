#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONHASHSEED=0
python3 -c "import platform,networkx; assert __debug__; print('Python',platform.python_version(),'NetworkX',networkx.__version__)"
for test in test_parity test_structural gadgets test_paths test_transfer test_girth; do
    python3 "$test.py"
done
