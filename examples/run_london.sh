#!/bin/sh
# usage: sh examples/run_london.sh DIRECTIONS SECONDS
PY="${PY:-python}"
"$PY" -c "
import sys; sys.path.insert(0,'examples'); sys.path.insert(0,'.')
from london import load, TFL
from schematify import schematize
D=int(sys.argv[1]); T=float(sys.argv[2])
S=schematize(load(),directed=False,directions=D,time_limit=T,colors=TFL,coords='normalized',verbose=False)
print({k:v for k,v in S.info.items() if k!='crossing_points'})
S.save(f'out/london_d{D}.png',title=f'London Underground - {D} directions ({T:.0f} s)',figsize=(16,12),fontsize=5)
S.save(f'out/london_d{D}.svg'); S.save(f'out/london_d{D}.geojson')
" "$1" "$2"
