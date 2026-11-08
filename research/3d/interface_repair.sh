#!/usr/bin/env bash
# Re-optimize the 16-cell capped E34 layout with the exported radial-interface cuts, re-probe, certify.
set -uo pipefail
cuts=runs/20261108-ob2-e34-interface/caps-family-cuts.json
geom=(--rzones 16 --band-smooth .04 --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180)
out=$RUN_DIR/caps16
python -B research/3d/zone_opt_with_interface_cuts.py --interface-cuts $cuts --interface-selftest > $RUN_DIR/selftest.log 2>&1
echo "selftest exit $?" >> $RUN_DIR/summary.txt
python -B research/3d/zone_opt_with_interface_cuts.py --interface-cuts $cuts --interface-margin 1e-6 "${geom[@]}" \
  --device cpu --lmax 24 --nrad 16 --source-lmax 64 --bands 10 --weights diag --pole-iso --symbol-margin 1e-6 \
  --warm-from runs/20261108T011845Z-x3d-e34-caps/caps/lam.npy --run-dir $out --backoff > $RUN_DIR/opt.log 2>&1
echo "opt exit $? D $(python -c "import json;print(json.load(open('$out/result.json'))['D'])" 2>/dev/null)" >> $RUN_DIR/summary.txt
python -B research/3d/continuum_certify.py --interface-probe "${geom[@]}" --lmax 8 --nrad 16 --lam $out/lam.npy \
  --interface-cuts-out $out/new-interface-cuts.json > $RUN_DIR/probe.log 2>&1
echo "probe: $(grep -o '"case": "radial_interface", "wall_s": [0-9.]*, "status": "[a-z_]*"' $RUN_DIR/probe.log | sed 's/.*status": //')" >> $RUN_DIR/summary.txt
python -I research/3d/zone_certify.py --stream --screen "${geom[@]}" --lmax 24 --nrad 16 --source-lmax 64 --bands 10 \
  --weights diag --lam $out/lam.npy > $RUN_DIR/cert.log 2>&1
echo "cert: $(grep -h '"zone-certificate"' $RUN_DIR/cert.log | python -c 'import json,sys;r=json.loads(sys.stdin.read());print(r["status"],r.get("D_certified"))')" >> $RUN_DIR/summary.txt
