#!/bin/sh
set -eu
# Run from the repository root with FC=gfortran. No changes to legacy files.

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp legacy/fortran/*.FOR "$work/"
for file in legacy/fortran/*.IN; do cp "$file" "$work/$(basename "$file"|tr A-Z a-z)"; done
cd "$work"
sed -i '/!  Calculate duration of stress excursions between 0 and 0.2/i\      write(88,*) dt,transum,tpot,static' STRESSONE.FOR
${FC:-gfortran} -ffixed-line-length-none -std=legacy -w *.FOR -o plant1d
./plant1d >log
python - <<'PY'
import numpy as np
dt,amount,rate,reported=np.loadtxt('fort.88').T
corrected=np.maximum(0,1-amount/(dt*rate))
print('steps',len(dt),'days',sum(dt),'T cm',sum(amount))
for name,values in [('legacy',reported),('rate consistent',corrected)]:
    print(name,'mean',np.average(values,weights=dt),'days above 0.8',dt[values>.8].sum())
PY
