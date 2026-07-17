#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Haplogroup classification from pathPhynder Der + Anc calls.
# Pierre Justeau / revised
#
# Stages on the same call:
#   1) LINEAGE  : score = sum of per-level Der support; argmax -> deepest terminal (noise-robust).
#   2) DEPTH    : walk that lineage from terminal to root; stop at deepest HG with Der > Anc.
#   3) OVER-DERIVED GUARD : if the retained HG sits beyond a support gap AND is itself
#                thinly supported, recoil to the last well-supported rung.
#                "gap" is approximated by label-length distance between consecutive
#                *supported* rungs (no tree needed); tune with --max-gap / --min-terminal.
#
# Columns:
#   most_derived_HG    deepest terminal by Der score
#   assignment         retained HG ('~' if uncertain-only support)
#   assign_Der/Anc     SNP counts at that HG (decision basis)
#   assign_Der_reads / assign_Anc_reads   read depth at that HG (fragility signal)
#   gap_from_assignement_to_below   label-length distance from the assignment DOWN to the
#                      nearest supported HG (rootward); >1 means empty HGs below
#   climbed_observed_rungs   OBSERVED HGs recoiled from most_derived_HG by the Der>Anc rule
#                      (NOT ISOGG levels: unobserved intermediate levels are not counted)
#   flag               ok / recoiled / over_derived
#   sibling_conflict_below_assignment   TRUE if derived support forks into >1 branch
#                      below the ASSIGNMENT (not below most_derived_HG)

import argparse, csv, os
from collections import defaultdict

ap = argparse.ArgumentParser()
ap.add_argument('-d', dest='der', required=True)
ap.add_argument('-a', dest='anc', required=True)
ap.add_argument('-o', dest='out', required=True)
ap.add_argument('-t', dest='tree', default='guide_tree2.tsv')
ap.add_argument('--max-gap', type=int, default=2,
                help='label-length gap (>) beyond the last supported rung that triggers recoil')
args = ap.parse_args()

def to_int(x):
    return int(x) if x.lstrip('-').isdigit() else 0

def per_level(path):
    snp = defaultdict(int); reads = defaultdict(int); conf = defaultdict(bool)
    with open(path) as f:
        for r in csv.reader(f, delimiter='\t'):
            if len(r) < 3 or not r[2].strip():
                continue
            base = r[2].split('~')[0]
            snp[base] += 1
            reads[base] += (to_int(r[6]) if len(r) > 6 else 0) + (to_int(r[7]) if len(r) > 7 else 0)
            if '~' not in r[2]:
                conf[base] = True
    return snp, reads, conf

der, der_reads, der_conf = per_level(args.der)
anc, anc_reads, _        = per_level(args.anc)

guide_tree = {}
with open(args.tree) as f:
    for line in csv.reader(f, delimiter='\t'):
        if line:
            guide_tree[line[0]] = [x for x in line[1:] if x]

observed = sorted(der, key=len)

def lineage(label):
    out0 = []
    gp = [kg for kg in guide_tree if label.startswith(kg)]
    if gp:
        kg = max(gp, key=len)
        out0 = list(guide_tree[kg]) + [kg]
    for o in observed:
        if label.startswith(o) and o != label and o not in out0:
            out0.append(o)
    out0.append(label)
    seen, out = set(), []
    for h in out0:
        if h not in seen:
            seen.add(h); out.append(h)
    return out

sid = os.path.basename(args.der).split('.')[0]

def emit(row):
    header = ('Sample\tmost_derived_HG\tassignment\tassign_Der\tassign_Anc\t'
              'assign_Der_reads\tassign_Anc_reads\tgap_from_assignement_to_below\t'
              'climbed_observed_HG\tflag\tsibling_conflict_below_assignment\n')
    new = not os.path.exists(args.out)
    with open(args.out, 'a') as o:
        if new: o.write(header)
        o.write('\t'.join(map(str, row)) + '\n')
    print(f"{row[0]}: most_derived={row[1]} | assignment={row[2]} ({row[3]}/{row[4]} SNP, "
          f"{row[5]}/{row[6]} reads) gap_below={row[7]} climbed={row[8]} {row[9]} "
          f"sibling_below_assign={row[10]}")

if not observed:
    emit([sid, 'unresolved', 'unresolved', 0, 0, 0, 0, 0, 'NA', 'no_data', 'NA']); raise SystemExit

score = {lab: sum(der.get(h, 0) for h in lineage(lab)) for lab in observed}
predict = sorted(score.items(), key=lambda kv: (kv[1], len(kv[0])), reverse=True)[0][0]

path = lineage(predict)                       # root -> predict

# stage 2: deepest rung with Der > Anc
base = None
for rung in reversed(path):
    if der.get(rung, 0) > 0 and der.get(rung, 0) > anc.get(rung, 0):
        base = rung; break

if base is None:
    emit([sid, predict, 'unresolved', 0, 0, 0, 0, 0, 'NA', 'all_conflict', 'NA']); raise SystemExit

flag = 'ok' if path.index(predict) - path.index(base) == 0 else 'recoiled'

# stage 3: over-derived guard. supported rungs = those with Der>0, rootward order.
supported = [h for h in path if der.get(h, 0) > 0]
gap = 0
if supported:
    idx = supported.index(base) if base in supported else len(supported) - 1
    prev_supported = supported[idx - 1] if idx > 0 else None
    gap = len(base) - len(prev_supported) if prev_supported else 0
    # singleton = exactly 1 marker covered by exactly 1 read at the retained rung
    singleton = (der.get(base, 0) == 1 and der_reads.get(base, 0) == 1)
    if gap > args.max_gap and singleton and prev_supported:
        base = prev_supported                 # recoil to the nearest supported rung
        flag = 'over_derived'
        gap = 0                               # gap now resolved at the new (supported) rung

ad, aa = der.get(base, 0), anc.get(base, 0)
adr, aar = der_reads.get(base, 0), anc_reads.get(base, 0)
climbed = path.index(predict) - path.index(base)
desc = [L for L in der if L.startswith(base) and L != base]
sib = any(not (x.startswith(y) or y.startswith(x)) for x in desc for y in desc)
label = base + ('~' if not der_conf.get(base, False) else '')

emit([sid, predict, label, ad, aa, adr, aar, gap, climbed, flag, str(sib).upper()])
