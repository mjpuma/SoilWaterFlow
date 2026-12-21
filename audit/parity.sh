#!/bin/sh
set -eu
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/py"
for file in legacy/fortran/*.IN; do cp "$file" "$work/$(basename "$file"|tr A-Z a-z)"; done
${FC:-gfortran} -ffixed-line-length-none -std=legacy -w legacy/fortran/*.FOR -o "$work/plant1d"
(cd "$work" && ./plant1d >log)
python - "$work" <<'PY'
import sys
from soilwaterflow.legacy import read_case, run_case, write_outputs
case = read_case(sys.argv[1])
result = run_case(case)
assert result['status'] == 0 and result['itime'] == 202687
write_outputs(case, result, sys.argv[1]+'/py')
PY
for f in plant1d.pl1 plant1d.pl2 plant1d.pl3 plant1d.pl4 plant1d.anm plant1d.ic plant1d.out fort.2; do
    cmp "$work/$f" "$work/py/$f"
    echo "$f matched"
done
