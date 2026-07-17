#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Compare pathPhynder's modern-tree assignment with the derived "new branches"
# (absent from the modern tree, marked "+ ") added by pairwise comparison.
# Pierre Justeau / revised
#
# Columns:
#   HG_modern_tree            : pathPhynder ISOGG assignment ("Haplogroup:" line)
#   modern_uncertain          : 1 if that label carries '~'
#   n_new_branches            : number of distinct "+ " haplogroups
#   new_branches              : full deduplicated list (rootward -> deep)
#   most_derived_new          : deepest new branch(es), by prefix-nesting
#   most_derived_new_no_conflict : deepest branch with Der > Anc; falls back to a
#                               shallower new branch, or the modern-tree HG if every
#                               new branch conflicts. A trailing '~' means that
#                               placement rests only on uncertain positions.
#   terminal_Der / terminal_Anc : support / conflict at most_derived_new
#   flag                      : conflict if Anc >= Der
#for x in /home/justeau/Bureau/softwares/pathPhynder/results_folder_I2a1a_nolc_merge/*_hg_determination.txt;do python 2_get_hg_pp_v3.py -i ${x} -o HG_pathPhynder.tsv;done
import argparse, csv, os

ap = argparse.ArgumentParser()
ap.add_argument('-i', dest='infile', required=True)
ap.add_argument('-o', dest='outfile', required=True)
args = ap.parse_args()

with open(args.infile) as fi:
    rows = [r for r in csv.reader(fi, delimiter='\t') if r and r[0].strip()]

def num(x):
    try: return int(x)
    except (ValueError, TypeError): return 0

modern_hg = ''
# base_label -> {'Der','Anc','conf'(any non-~ line),'unc'(any ~ line)}
agg = {}
for r in rows:
    cell = r[0].strip()
    if cell.startswith('Haplogroup'):
        modern_hg = r[1].strip() if len(r) > 1 else ''
    elif cell.startswith('+'):                       # new branch (not on modern tree)
        label = cell.lstrip('+').strip()
        if not label:
            continue
        base = label.split('~')[0]
        d = num(r[1]) if len(r) > 1 else 0
        a = num(r[2]) if len(r) > 2 else 0
        e = agg.setdefault(base, {'Der': 0, 'Anc': 0, 'conf': False, 'unc': False})
        e['Der'] += d; e['Anc'] += a
        if '~' in label: e['unc'] = True
        else:            e['conf'] = True

bases = list(agg)
def disp(b):                              # mark '~' if support is uncertain-only
    return b + '~' if (agg[b]['unc'] and not agg[b]['conf']) else b
def deepest(subset):                      # leaves: not a prefix of another in subset
    lv = [b for b in subset if not any(o != b and o.startswith(b) for o in subset)]
    return sorted(lv, key=len)

sid = os.path.basename(args.infile).split('.')[0]
modern_unc = 1 if '~' in modern_hg else 0

if not bases:
    md = md_nc = 'NA'; ter_d = ter_a = 0; flag = 'no_new_branch'
else:
    leaves = deepest(bases)
    md   = ';'.join(disp(b) for b in leaves)
    ter_d = ';'.join(str(agg[b]['Der']) for b in leaves)
    ter_a = ';'.join(str(agg[b]['Anc']) for b in leaves)
    perflag = ['conflict' if agg[b]['Anc'] >= agg[b]['Der']
               else ('some_conflict' if agg[b]['Anc'] > 0 else 'ok') for b in leaves]
    flag = 'conflict' if 'conflict' in perflag else \
           ('some_conflict' if 'some_conflict' in perflag else 'ok')

    # most derived WITHOUT conflict (Der > Anc); fall back to modern HG
    clean = [b for b in bases if agg[b]['Der'] > agg[b]['Anc']]
    clean_leaves = deepest(clean)
    md_nc = ';'.join(disp(b) for b in clean_leaves) if clean_leaves else (modern_hg or 'NA')

new_list = ','.join(sorted(bases, key=len)) if bases else 'NA'

header = ('Sample\tHG_modern_tree\tmodern_uncertain\tn_new_branches\tnew_branches\t'
          'most_derived_new\tmost_derived_new_no_conflict\tterminal_Der\tterminal_Anc\tflag\n')
new = not os.path.exists(args.outfile)
with open(args.outfile, 'a') as o:
    if new: o.write(header)
    o.write(f'{sid}\t{modern_hg}\t{modern_unc}\t{len(bases)}\t{new_list}\t'
            f'{md}\t{md_nc}\t{ter_d}\t{ter_a}\t{flag}\n')

print(f'{sid}: most_derived_new={md} ({ter_d}/{ter_a}, {flag}) | '
      f'no_conflict={md_nc}')
