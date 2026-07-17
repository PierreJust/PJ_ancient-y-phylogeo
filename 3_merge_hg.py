#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Merge our classification (classify_hg.py) with pathPhynder's (compare_hg.py),
# per sample, and flag conflicts to minimise visual checking.
# Pierre Justeau / revised
#
# pathPhynder final hg (one value per sample), conservative:
#     hg_pp = most_derived_new_no_conflict   if there are new branches
#     hg_pp = HG_modern_tree                 if new_branches == NA
# Compared to our assignment (classify_hg.py). '~' is stripped for the agree/conflict
# verdict (so X vs X~ is not a false conflict) but kept as an `uncertain` column.
#
# NOTE (for the methods section): both sides apply a conservative recoil on conflict,
# so `agree` measures agreement *after* that recoil, not raw agreement.

import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('-c', dest='classif', required=True, help='classify_hg.py output')
ap.add_argument('-p', dest='pathph',  required=True, help='compare_hg.py output')
ap.add_argument('-o', dest='out',     required=True, help='merged table (tsv)')
args = ap.parse_args()

mine = pd.read_csv(args.classif, sep='\t', dtype=str).fillna('NA')
pp   = pd.read_csv(args.pathph,  sep='\t', dtype=str).fillna('NA')

# --- outer merge by Sample: how='outer' surfaces samples present in only one file ---
m = pd.merge(mine, pp, on='Sample', how='outer', suffixes=('_mine', '_pp'), indicator=True)

def strip_tilde(s):
    return str(s).replace('~', '')

# --- pathPhynder final hg: most_derived_new_no_conflict, fallback to HG_modern_tree ---
def hg_pp(row):
    nb = row.get('new_branches', 'NA')
    if nb == 'NA' or nb == '':
        return row.get('HG_modern_tree', 'NA')
    return row.get('most_derived_new_no_conflict', 'NA')

m['hg_mine'] = m['assignment']
m['hg_pp']   = m.apply(hg_pp, axis=1)

# whether either side carried a '~' (uncertain), kept separately from the verdict
m['uncertain'] = ((m['hg_mine'].str.contains('~', na=False)) |
                  (m['hg_pp'].str.contains('~', na=False)))

# in_nwk: pathPhynder assignment sits on a named tree node (no new branch involved)
m['in_nwk'] = m['new_branches'].eq('NA')

def verdict(row):
    if row['_merge'] != 'both':
        return 'missing_' + ('pp' if row['_merge'] == 'left_only' else 'mine')
    a, b = strip_tilde(row['hg_mine']), strip_tilde(row['hg_pp'])
    if a == 'unresolved' or b == 'NA' or b == 'unresolved':
        return 'incomparable'
    if a == b:
        return 'agree'
    # disagreement: give a reason from the flags we already have
    if str(row.get('flag_pp', '')) == 'conflict':
        return 'conflict_pp_overclaims'           # native kept a conflicted deep branch
    if str(row.get('flag_mine', '')) in ('recoiled', 'over_derived'):
        return 'conflict_mine_recoiled'           # we pulled back, native stayed deep
    if str(row.get('sibling_conflict', '')) == 'TRUE':
        return 'conflict_sibling'
    return 'conflict_other'

m['verdict'] = m.apply(verdict, axis=1)

cols = ['Sample', 'hg_mine', 'hg_pp', 'verdict', 'uncertain', 'in_nwk',
        'HG_modern_tree', 'most_derived_new', 'most_derived_new_no_conflict',
        'assign_Der', 'assign_Anc', 'assign_Der_reads', 'assign_Anc_reads',
        'terminal_gap', 'climbed', 'flag_mine', 'sibling_conflict',
        'terminal_Der', 'terminal_Anc', 'flag_pp']
cols = [c for c in cols if c in m.columns]
m[cols].to_csv(args.out, sep='\t', index=False)

# console summary
vc = m['verdict'].value_counts()
print(f"{len(m)} samples merged")
for k, v in vc.items():
    print(f"  {k}: {v}")
print(f"-> {args.out}")
