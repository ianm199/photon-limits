#!/usr/bin/env bash
# Pulls a coarse instance and its CSDP solution from the rmath pod, then certifies the CSDP dual
# two ways: identity-direction repair and null-space polish (margin MARGIN, default 1e-10).
# Usage: rmath/pull_and_certify.sh NAME
set -eu
N=$1
cd "$(dirname "$0")/.."
D=rmath/results/coarse/$N
mkdir -p $D
source pod/.secrets/pod-rmath.env
IP=$(aws ec2 describe-instances --instance-ids $INSTANCE_ID --query 'Reservations[0].Instances[0].PublicIpAddress' --output text)
SSH="ssh -i pod/.secrets/pod_key-rmath -o UserKnownHostsFile=pod/.secrets/known_hosts-rmath"
rsync -az -e "$SSH" "ubuntu@$IP:/workspace/out/inst/$N.*" "ubuntu@$IP:/workspace/out/runs/$N/" $D/
head -1 $D/csdp.sol > $D/y.txt
grep -A2 "Success\|Partial\|Failure" $D/csdp.log | head -3
certifier/bin/certify --sdpa $D/$N.dat-s --meta $D/$N.json --y $D/y.txt --out $D/identity.cert.json > /dev/null || true
MARGIN=${MARGIN:-1e-10} bash rmath/sf_table.sh $D/$N $D/y.txt $D/csdp.sol $N
builder/env.sh python3 -c "
import json; d=json.load(open('$D/identity.cert.json')); print('identity repair:', d['status'], d['certified_physical_bound'], 'raw', d['raw_objective'], 'R', json.load(open('$D/$N.json'))['formulation']['certification_cost_R'])
p=json.load(open('rmath/results/sf/$N.json')); print('polish k', [b['k'] for b in p['blocks']], 'trX*', p.get('trace_X_star_by_block'), 'cost', p['cost_cTy'], 'gap', p['blocks'][0]['eig_low'][-2:])"
