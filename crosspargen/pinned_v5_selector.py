#!/usr/bin/env python3
"""
xlink_full_pipeline_fixed.py

Full pipeline for inserting 2C crosslinks with corrected mapping and robust checks.

Outputs:
- out_with_2C.pdb
- insertion_map.csv  (includes target_old_serial and target_new_serial)
- endpoint_mapping.csv
- specbond_suggestions.txt
- insert_log.txt
- check_report.csv
- conflict_list.txt
- failed_alignments.txt (if any)

Usage example:
python3 xlink_full_pipeline_fixed.py --main main.pdb --template 2C_template.pdb --n_links 66 --min_A 17.0 --max_A 25.0 --min_sep 4 --threshold_nm 0.01 --selection balanced
"""
import sys, os, math, argparse, random, re, csv, subprocess
from collections import defaultdict, OrderedDict
import numpy as np
try:
   from tqdm import tqdm
   TQDM = True
except:
   TQDM = False

# ---------- GROMACS specbond support ----------
def _specbond_key(line):
   parts = line.split()
   if len(parts) < 9:
       return None
   return (parts[0], parts[1], parts[2], parts[3], parts[4], parts[5], parts[7], parts[8])

def ensure_local_specbond_rules(crosslinker_resname, margin):
   """Make pdb2gmx use the current crosslinker rules from local specbond.dat."""
   required = [
       f"2CU C0Y 1 {crosslinker_resname} C01 1 {margin:.6f} 2CU {crosslinker_resname}",
       f"2CD C0X 1 {crosslinker_resname} C02 1 {margin:.6f} 2CD {crosslinker_resname}",
       f"2CU C0Y 1 {crosslinker_resname} C03 1 {margin:.6f} 2CU {crosslinker_resname}",
       f"2CD C0X 1 {crosslinker_resname} C04 1 {margin:.6f} 2CD {crosslinker_resname}",
   ]
   local_path = 'specbond.dat'
   ff_path = os.path.join('10Q5.ff', 'specbond.dat')
   if os.path.exists(local_path):
       with open(local_path) as f:
           lines = [ln.rstrip('\n') for ln in f]
   elif os.path.exists(ff_path):
       with open(ff_path) as f:
           lines = [ln.rstrip('\n') for ln in f]
   else:
       lines = ['0']

   body = lines[1:] if lines and lines[0].strip().isdigit() else lines[:]
   existing = set()
   for ln in body:
       key = _specbond_key(ln)
       if key:
           existing.add(key)

   missing = [ln for ln in required if _specbond_key(ln) not in existing]
   if not missing and lines and lines[0].strip().isdigit():
       return

   body = [ln for ln in body if ln.strip()]
   body.extend(missing)
   with open(local_path, 'w') as f:
       f.write(str(len(body)) + '\n')
       for ln in body:
           f.write(ln + '\n')
   if missing:
       print(f"Updated local specbond.dat with {len(missing)} {crosslinker_resname} crosslink rules.")

# ---------- utilities ----------
def parse_pdb_atoms_and_conect(fn):
   atoms = []
   conect_lines = []
   cryst = None
   with open(fn) as f:
       for ln in f:
           if ln.startswith('CRYST1'):
               try:
                   a = float(ln[6:15].strip()); b = float(ln[15:24].strip()); c = float(ln[24:33].strip())
                   cryst = (a,b,c)
               except:
                   cryst = None
           if ln.startswith('ATOM') or ln.startswith('HETATM'):
               try:
                   serial = int(ln[6:11].strip())
               except:
                   serial = None
               atomname = ln[12:16].strip()
               resname = ln[17:21].strip()   # 兼容3/4字符残基名
               chain = ln[21].strip() or ''
               resseq = ln[22:26].strip()
               try:
                   x = float(ln[30:38].strip()); y = float(ln[38:46].strip()); z = float(ln[46:54].strip())
               except:
                   continue
               atoms.append({'serial':serial,'atomname':atomname,'resname':resname,
                             'chain':chain,'resseq':resseq,'x':x,'y':y,'z':z,'line':ln.rstrip('\n')})
           elif ln.startswith('CONECT'):
               conect_lines.append(ln.rstrip('\n'))
   conect = defaultdict(set)
   for ln in conect_lines:
       parts = ln.split()
       if len(parts) >= 2:
           try:
               a = int(parts[1])
           except:
               continue
           for p in parts[2:]:
               try:
                   b = int(p)
               except:
                   continue
               conect[a].add(b); conect[b].add(a)
   return atoms, conect, cryst

def build_maps(atoms):
   serial_map = {a['serial']:a for a in atoms if a.get('serial') is not None}
   resmap = defaultdict(list)
   resorder = OrderedDict()
   for a in atoms:
       key = (a['chain'], a['resseq'])
       resmap[key].append(a)
       if key not in resorder:
           resorder[key] = len(resorder)
   return serial_map, resmap, list(resorder.keys())

def mic_disp(delta, L):
   if L is None or L == 0: return delta
   return delta - round(delta / L) * L

def normalize_pbc_dimensions(pbc_dimensions):
   dims = ''.join(ch for ch in str(pbc_dimensions or 'xyz').lower() if ch in 'xyz')
   return dims or 'xyz'

def mic_vec(delta, box, pbc_dimensions='xyz'):
   if box is None:
       return np.array(delta, dtype=float)
   dims = normalize_pbc_dimensions(pbc_dimensions)
   out = np.array(delta, dtype=float).copy()
   for i, axis in enumerate('xyz'):
       if axis in dims:
           out[i] = mic_disp(out[i], box[i])
   return out

def vec_mic(a, b, box_A, pbc_dimensions='xyz'):
   d = np.array(b) - np.array(a)
   if box_A:
       d = mic_vec(d, box_A, pbc_dimensions)
   return d

def dist_pbc_A(aA, bA, box_A, pbc_dimensions='xyz'):
   dA = vec_mic(aA, bA, box_A, pbc_dimensions)
   return float(np.linalg.norm(dA))

def rotation_matrix_from_vectors(v, u):
   v = np.array(v); u = np.array(u)
   vn = np.linalg.norm(v); un = np.linalg.norm(u)
   if vn == 0 or un == 0:
       return np.eye(3)
   v_unit = v / vn; u_unit = u / un
   cross = np.cross(v_unit, u_unit)
   dot = float(np.dot(v_unit, u_unit))
   if dot > 0.999999:
       return np.eye(3)
   if dot < -0.999999:
       axis = np.array([1.0,0.0,0.0])
       if abs(v_unit[0]) > 0.9:
           axis = np.array([0.0,1.0,0.0])
       axis = axis - v_unit * np.dot(axis, v_unit)
       axis = axis / np.linalg.norm(axis)
       K = np.array([[0,-axis[2],axis[1]],[axis[2],0,-axis[0]],[-axis[1],axis[0],0]])
       R = np.eye(3) + 2 * (K @ K)
       return R
   s = np.linalg.norm(cross)
   k = cross / s
   K = np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]])
   theta = math.acos(max(-1.0, min(1.0, dot)))
   R = np.eye(3) + math.sin(theta) * K + (1 - math.cos(theta)) * (K @ K)
   return R

# ---------- selection helpers ----------
def find_2R_N2_atoms(resmap, resorder_keys):
   n2_atoms = []
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   for key, atoms in resmap.items():
       if not atoms or atoms[0]['resname'] != '2R': continue
       idx = key_index.get(key)
       if idx is None or idx-1 < 0 or idx+1 >= len(resorder_keys): continue
       prev_key = resorder_keys[idx-1]; next_key = resorder_keys[idx+1]
       prev_atoms = resmap.get(prev_key, []); next_atoms = resmap.get(next_key, [])
       if not prev_atoms or not next_atoms: continue
       if prev_atoms[0]['resname'] != '2R' or next_atoms[0]['resname'] != '2R': continue
       n2 = next((a for a in atoms if a['atomname'] == 'N2'), None)
       if n2: n2_atoms.append(n2)
   return n2_atoms

def build_candidate_pairs(n2_atoms, box_A, minA, maxA, candidate_pool=0, pbc_dimensions='xyz'):
   cand = []
   if not n2_atoms:
       return cand

   coords = np.asarray([[a['x'], a['y'], a['z']] for a in n2_atoms], dtype=float)
   chain_to_indices = defaultdict(list)
   for idx, atom in enumerate(n2_atoms):
       chain_to_indices[atom['chain']].append(idx)

   chains = sorted(chain_to_indices)
   box_vec = np.asarray(box_A, dtype=float) if box_A else None
   pbc_dims = normalize_pbc_dimensions(pbc_dimensions)
   pbc_mask = np.asarray([axis in pbc_dims for axis in 'xyz'], dtype=bool)
   chunk = 128
   min2 = (minA - 1e-12) ** 2
   max2 = (maxA + 1e-12) ** 2
   n_chain_pairs = max(1, len(chains) * (len(chains) - 1) // 2)
   if candidate_pool and candidate_pool > 0:
       per_pair_keep = max(1000, int(math.ceil(float(candidate_pool) / n_chain_pairs)) * 4)
   else:
       per_pair_keep = 0

   for ia_chain, chain_a in enumerate(chains):
       idx_a_all = np.asarray(chain_to_indices[chain_a], dtype=int)
       for chain_b in chains[ia_chain + 1:]:
           idx_b_all = np.asarray(chain_to_indices[chain_b], dtype=int)
           pb = coords[idx_b_all]
           pair_hits = []
           for start in range(0, len(idx_a_all), chunk):
               idx_a = idx_a_all[start:start + chunk]
               pa = coords[idx_a]
               delta = pb[None, :, :] - pa[:, None, :]
               if box_vec is not None:
                   delta[:, :, pbc_mask] = delta[:, :, pbc_mask] - np.round(delta[:, :, pbc_mask] / box_vec[pbc_mask]) * box_vec[pbc_mask]
               d2 = np.einsum('ijk,ijk->ij', delta, delta)
               hit_a, hit_b = np.nonzero((d2 >= min2) & (d2 <= max2))
               for local_a, local_b in zip(hit_a, hit_b):
                   ai_idx = int(idx_a[local_a])
                   bj_idx = int(idx_b_all[local_b])
                   pair_hits.append({
                       'a': n2_atoms[ai_idx],
                       'b': n2_atoms[bj_idx],
                       'dist': float(math.sqrt(float(d2[local_a, local_b]))),
                       'pbc_dimensions': pbc_dims
                   })
           if per_pair_keep and len(pair_hits) > per_pair_keep:
               pair_hits.sort(key=lambda x: x['dist'])
               pair_hits = pair_hits[:per_pair_keep]
           cand.extend(pair_hits)

   cand.sort(key=lambda x: x['dist'])
   return cand

def resseq_int(resseq):
   m = re.search(r'(-?\d+)', str(resseq))
   return int(m.group(1)) if m else 0

def xy_bin_for_pair(c, box_A, xy_bins):
   if not box_A or xy_bins <= 1:
       return (0, 0)
   p1 = np.array([c['a']['x'], c['a']['y'], c['a']['z']], dtype=float)
   p2_raw = np.array([c['b']['x'], c['b']['y'], c['b']['z']], dtype=float)
   p2 = p1 + vec_mic(p1, p2_raw, box_A, c.get('pbc_dimensions', 'xyz'))
   mid = (p1 + p2) / 2.0
   x = mid[0] % box_A[0]
   y = mid[1] % box_A[1]
   ix = min(xy_bins - 1, max(0, int((x / box_A[0]) * xy_bins)))
   iy = min(xy_bins - 1, max(0, int((y / box_A[1]) * xy_bins)))
   return (ix, iy)

def infer_membrane_z_frame(n2_atoms, box_A, lower_q=0.02, upper_q=0.98):
   """Return a PBC-aware membrane-relative z frame from eligible polymer sites."""
   if not box_A or not n2_atoms:
       return None
   L = float(box_A[2])
   wrapped = np.sort(np.mod([a['z'] for a in n2_atoms], L))
   if len(wrapped) < 2:
       return (0.0, 0.0, L, L)
   gaps = np.diff(np.r_[wrapped, wrapped[0] + L])
   start = float(wrapped[(int(np.argmax(gaps)) + 1) % len(wrapped)])
   unwrapped = np.mod(wrapped - start, L)
   low = float(np.quantile(unwrapped, lower_q))
   high = float(np.quantile(unwrapped, upper_q))
   if high - low < 1e-6:
       low, high = 0.0, L
   return (start, low, high, L)


def z_bin_for_pair(c, box_A, z_bins, z_frame=None):
   if not box_A or z_bins <= 1:
       return 0
   center = midpoint_A_for_pair(c, box_A)
   if z_frame is None:
       rel = center[2] % box_A[2]
       low, high = 0.0, float(box_A[2])
   else:
       start, low, high, L = z_frame
       rel = (center[2] - start) % L
   fraction = (rel - low) / max(high - low, 1e-12)
   return min(z_bins - 1, max(0, int(fraction * z_bins)))

def z_bin_for_atom_position(atom, box_A, z_bins, z_frame=None):
   if not box_A or z_bins <= 1:
       return 0
   if z_frame is None:
       rel = float(atom['z']) % box_A[2]
       low, high = 0.0, float(box_A[2])
   else:
       start, low, high, L = z_frame
       rel = (float(atom['z']) - start) % L
   fraction = (rel - low) / max(high - low, 1e-12)
   return min(z_bins - 1, max(0, int(fraction * z_bins)))

def endpoint_z_bins_for_pair(c, box_A, z_bins, z_frame=None):
   return (z_bin_for_atom_position(c['a'], box_A, z_bins, z_frame),
           z_bin_for_atom_position(c['b'], box_A, z_bins, z_frame))

def availability_aware_bin_targets(available_counts, total_count):
   """Return near-uniform integer targets capped by per-bin availability."""
   n_bins = len(available_counts)
   if n_bins <= 0:
       return []
   total_count = int(total_count)
   if total_count <= 0:
       return [0] * n_bins
   if sum(available_counts) < total_count:
       return list(available_counts)

   base = total_count // n_bins
   remainder = total_count % n_bins
   targets = [min(int(available_counts[i]), base + (1 if i < remainder else 0))
              for i in range(n_bins)]
   remaining = total_count - sum(targets)
   guard = 0
   while remaining > 0:
       guard += 1
       if guard > total_count * max(1, n_bins):
           break
       choices = [i for i in range(n_bins) if targets[i] < available_counts[i]]
       if not choices:
           break
       # Add to the least-filled bins first.  The availability tie-break avoids
       # wasting increments on bins that are already close to their capacity.
       choices.sort(key=lambda i: (targets[i], targets[i] / max(1, available_counts[i]), -available_counts[i], i))
       targets[choices[0]] += 1
       remaining -= 1
   return targets

def availability_aware_bin_caps(targets, available_counts, cap_tolerance, total_count):
   """Build endpoint z hard caps; relax just enough that sum(caps) can fit all endpoints."""
   caps = [min(int(avail), int(target) + int(cap_tolerance))
           for target, avail in zip(targets, available_counts)]
   if sum(caps) >= total_count:
       return caps
   remaining = total_count - sum(caps)
   guard = 0
   while remaining > 0:
       guard += 1
       if guard > total_count * max(1, len(caps)):
           break
       choices = [i for i in range(len(caps)) if caps[i] < available_counts[i]]
       if not choices:
           break
       choices.sort(key=lambda i: (caps[i] - targets[i], caps[i] / max(1, available_counts[i]), i))
       caps[choices[0]] += 1
       remaining -= 1
   return caps

def seq_bin_for_atom(atom, seq_min, seq_span, seq_bins):
   if seq_bins <= 1 or seq_span <= 0:
       return 0
   pos = resseq_int(atom['resseq']) - seq_min
   return min(seq_bins - 1, max(0, int((pos / float(seq_span + 1)) * seq_bins)))

def midpoint_A_for_pair(c, box_A):
   p1 = np.array([c['a']['x'], c['a']['y'], c['a']['z']], dtype=float)
   p2_raw = np.array([c['b']['x'], c['b']['y'], c['b']['z']], dtype=float)
   p2 = p1 + vec_mic(p1, p2_raw, box_A, c.get('pbc_dimensions', 'xyz')) if box_A else p2_raw
   return (p1 + p2) / 2.0

def greedy_nonoverlap_with_minsep(candidates, n_target, resorder_keys, min_sep):
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   selected = []
   per_chain_indices = defaultdict(list)
   used_res = set()
   for c in candidates:
       ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
       if ka in used_res or kb in used_res: continue
       ia = key_index.get(ka); ib = key_index.get(kb)
       if ia is None or ib is None: continue
       okA = all(abs(ia - t) >= min_sep for t in per_chain_indices[c['a']['chain']])
       okB = all(abs(ib - t) >= min_sep for t in per_chain_indices[c['b']['chain']])
       if not (okA and okB): continue
       selected.append((c['a'], c['b'], c['dist']))
       used_res.add(ka); used_res.add(kb)
       per_chain_indices[c['a']['chain']].append(ia)
       per_chain_indices[c['b']['chain']].append(ib)
       if len(selected) >= n_target: break
   return selected

def balanced_chain_endpoint_quotas(chains, n_target):
   """Return per-chain endpoint quotas whose sum is exactly 2*n_target."""
   if not chains:
       return {}
   total_endpoints = 2 * int(n_target)
   base = total_endpoints // len(chains)
   remainder = total_endpoints % len(chains)
   order = list(chains)
   random.shuffle(order)
   extra = set(order[:remainder])
   return {ch: base + (1 if ch in extra else 0) for ch in chains}

def selection_balance_score(records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins,
                            chain_quotas=None, z_counts=None, z_bins=0, endpoint_z_counts=None):
   def cv(values):
       if not values:
           return 0.0
       mean = sum(values) / float(len(values))
       if mean <= 0:
           return 0.0
       var = sum((x - mean) ** 2 for x in values) / float(len(values))
       return math.sqrt(var) / mean
   chain_values = [chain_counts[ch] for ch in chains]
   seq_values = [seq_counts[(ch,b)] for ch in chains for b in range(seq_bins)]
   xy_values = [xy_counts[(ix,iy)] for ix in range(xy_bins) for iy in range(xy_bins)]
   all_pairs = [(a, b) for i, a in enumerate(chains) for b in chains[i+1:]]
   pair_values = [pair_counts[pair] for pair in all_pairs]
   z_values = [z_counts[b] for b in range(z_bins)] if z_counts is not None and z_bins > 1 else []
   endpoint_z_values = [endpoint_z_counts[b] for b in range(z_bins)] if endpoint_z_counts is not None and z_bins > 1 else []
   quota_mismatch = 0.0
   if chain_quotas:
       quota_mismatch = sum(abs(chain_counts[ch] - chain_quotas[ch]) for ch in chains)
   return (50.0 * quota_mismatch + 10.0 * cv(chain_values) + 4.0 * cv(seq_values)
           + 4.0 * cv(xy_values) + 3.0 * cv(z_values) + 3.0 * cv(pair_values)
           + 5.0 * cv(endpoint_z_values)
           + 0.001 * sum(r.get('dist_A', 0.0) for r in records))

def hard_quota_balanced_nonoverlap_with_minsep(candidates, n_target, resorder_keys, min_sep, box_A,
                                               seq_bin_size=30, xy_bins=4, candidate_pool=5000,
                                               chain_weight=5.0, seq_weight=3.0, xy_weight=2.0,
                                               pair_weight=1.5, cluster_weight=6.0,
                                               distance_weight=0.5, min_center_A=4.0,
                                               quota_trials=40, quota_jitter=0.25):
   """Balanced 2D selection with strict per-chain endpoint quotas.

   The selector is still greedy inside each trial, but it restarts with random
   score jitter and only accepts complete selections that meet all chain quotas.
   """
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   chains = sorted({k[0] for k in resorder_keys if k[0]})
   chain_quotas = balanced_chain_endpoint_quotas(chains, n_target)
   resseq_vals = [resseq_int(k[1]) for k in resorder_keys if resseq_int(k[1]) > 0]
   seq_min = min(resseq_vals) if resseq_vals else 1
   seq_max = max(resseq_vals) if resseq_vals else seq_bin_size
   seq_span = max(1, seq_max - seq_min)
   seq_bins = max(1, int(math.ceil((seq_span + 1) / float(seq_bin_size))))
   target_seq = (2.0 * n_target / max(1, len(chains) * seq_bins))
   n_pairs_possible = max(1, len(chains) * (len(chains) - 1) / 2.0)
   target_pair = n_target / n_pairs_possible
   target_xy = n_target / float(max(1, xy_bins * xy_bins))
   max_dist = max((c['dist'] for c in candidates), default=1.0)
   min_dist = min((c['dist'] for c in candidates), default=0.0)
   dist_span = max(1e-12, max_dist - min_dist)
   pool_limit = candidate_pool if candidate_pool and candidate_pool > 0 else len(candidates)
   if pool_limit < len(candidates):
       # A global shortest-distance truncation can erase less-common chain pairs.
       # Reserve an equal distance-sorted share for every feasible pair first.
       by_pair = defaultdict(list)
       for c in candidates:
           by_pair[tuple(sorted((c['a']['chain'], c['b']['chain'])))].append(c)
       per_pair_limit = max(1, pool_limit // max(1, len(by_pair)))
       base_pool = []
       selected_ids = set()
       for pair in sorted(by_pair):
           for c in by_pair[pair][:per_pair_limit]:
               base_pool.append(c)
               selected_ids.add(id(c))
       if len(base_pool) < pool_limit:
           for c in candidates:
               if id(c) in selected_ids:
                   continue
               base_pool.append(c)
               if len(base_pool) >= pool_limit:
                   break
       base_pool.sort(key=lambda c: c['dist'])
   else:
       base_pool = list(candidates)

   best_complete = None
   best_complete_score = None
   best_partial = None
   best_partial_len = -1

   for trial in range(max(1, quota_trials)):
       active = list(base_pool)
       if trial > 0:
           random.shuffle(active)
           active.sort(key=lambda c: c['dist'] + random.random() * quota_jitter * max(1.0, dist_span))

       selected = []
       selected_records = []
       per_chain_indices = defaultdict(list)
       chain_counts = defaultdict(int)
       seq_counts = defaultdict(int)
       xy_counts = defaultdict(int)
       pair_counts = defaultdict(int)
       used_res = set()
       centers = []

       while len(selected) < n_target:
           best_i = None
           best_score = None
           for idx, c in enumerate(active):
               ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
               if ka in used_res or kb in used_res:
                   continue
               ia = key_index.get(ka); ib = key_index.get(kb)
               if ia is None or ib is None:
                   continue
               if not all(abs(ia - t) >= min_sep for t in per_chain_indices[c['a']['chain']]):
                   continue
               if not all(abs(ib - t) >= min_sep for t in per_chain_indices[c['b']['chain']]):
                   continue

               ch_a, ch_b = c['a']['chain'], c['b']['chain']
               if chain_counts[ch_a] + 1 > chain_quotas.get(ch_a, 0):
                   continue
               if chain_counts[ch_b] + 1 > chain_quotas.get(ch_b, 0):
                   continue

               pair_key = tuple(sorted((ch_a, ch_b)))
               sba = seq_bin_for_atom(c['a'], seq_min, seq_span, seq_bins)
               sbb = seq_bin_for_atom(c['b'], seq_min, seq_span, seq_bins)
               xy_key = xy_bin_for_pair(c, box_A, xy_bins)
               center = midpoint_A_for_pair(c, box_A)

               quota_a = max(1, chain_quotas[ch_a])
               quota_b = max(1, chain_quotas[ch_b])
               chain_pen = ((chain_counts[ch_a] + 1) / quota_a) ** 2 + ((chain_counts[ch_b] + 1) / quota_b) ** 2
               seq_pen = ((seq_counts[(ch_a, sba)] + 1) / target_seq) ** 2 + ((seq_counts[(ch_b, sbb)] + 1) / target_seq) ** 2
               xy_pen = ((xy_counts[xy_key] + 1) / target_xy) ** 2
               pair_pen = ((pair_counts[pair_key] + 1) / target_pair) ** 2
               dist_pen = (c['dist'] - min_dist) / dist_span

               cluster_pen = 0.0
               if centers and min_center_A > 0:
                   nearest = float('inf')
                   for prev in centers:
                       dvec = center - prev
                       if box_A:
                           dvec = np.array([mic_disp(dvec[i], box_A[i]) for i in range(3)])
                       nearest = min(nearest, float(np.linalg.norm(dvec)))
                   if nearest < min_center_A:
                       cluster_pen = ((min_center_A - nearest) / max(min_center_A, 1e-12)) ** 2

               rem_a = chain_quotas[ch_a] - chain_counts[ch_a]
               rem_b = chain_quotas[ch_b] - chain_counts[ch_b]
               deficit_bonus = -0.15 * (rem_a / quota_a + rem_b / quota_b)
               score = (chain_weight * chain_pen + seq_weight * seq_pen + xy_weight * xy_pen
                        + pair_weight * pair_pen + cluster_weight * cluster_pen
                        + distance_weight * dist_pen + deficit_bonus
                        + random.random() * quota_jitter)
               if best_score is None or score < best_score:
                   best_score = score
                   best_i = idx

           if best_i is None:
               break

           c = active.pop(best_i)
           ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
           ia = key_index[ka]; ib = key_index[kb]
           ch_a, ch_b = c['a']['chain'], c['b']['chain']
           pair_key = tuple(sorted((ch_a, ch_b)))
           sba = seq_bin_for_atom(c['a'], seq_min, seq_span, seq_bins)
           sbb = seq_bin_for_atom(c['b'], seq_min, seq_span, seq_bins)
           xy_key = xy_bin_for_pair(c, box_A, xy_bins)
           center = midpoint_A_for_pair(c, box_A)

           selected.append((c['a'], c['b'], c['dist']))
           selected_records.append({
               'rank': len(selected), 'chain_a': ch_a, 'resseq_a': c['a']['resseq'],
               'chain_b': ch_b, 'resseq_b': c['b']['resseq'], 'dist_A': c['dist'],
               'seq_bin_a': sba, 'seq_bin_b': sbb, 'xy_bin_x': xy_key[0], 'xy_bin_y': xy_key[1],
               'center_x_A': center[0], 'center_y_A': center[1], 'center_z_A': center[2],
               'score': best_score
           })
           used_res.add(ka); used_res.add(kb)
           per_chain_indices[ch_a].append(ia); per_chain_indices[ch_b].append(ib)
           chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
           seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
           xy_counts[xy_key] += 1
           pair_counts[pair_key] += 1
           centers.append(center)

       if len(selected) > best_partial_len:
           best_partial_len = len(selected)
           best_partial = (selected, selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chain_quotas, seq_bins)

       quota_ok = len(selected) == n_target and all(chain_counts[ch] == chain_quotas[ch] for ch in chains)
       if quota_ok:
           score = selection_balance_score(selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins, chain_quotas)
           if best_complete_score is None or score < best_complete_score:
               best_complete_score = score
               best_complete = (selected, selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chain_quotas, seq_bins)

   chosen = best_complete if best_complete is not None else best_partial
   if chosen is None:
       write_selection_report([], defaultdict(int), defaultdict(int), defaultdict(int), defaultdict(int), chains, seq_bins, xy_bins, chain_quotas)
       return []

   selected, selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chain_quotas, seq_bins = chosen
   write_selection_report(selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins, chain_quotas)
   if best_complete is None:
       print(f"Hard quota selector did not find a complete solution after {quota_trials} trials; best partial selected {len(selected)} / {n_target}.")
   else:
       print(f"Hard quota selector accepted a complete solution after {quota_trials} trials.")
   return selected

def hard_quota_chain_driven_balanced_nonoverlap_with_minsep(candidates, n_target, resorder_keys, min_sep, box_A,
                                                           seq_bin_size=30, xy_bins=4, candidate_pool=8000,
                                                           z_bins=1, chain_weight=5.0, seq_weight=3.0, xy_weight=2.0,
                                                           z_weight=2.0,
                                                           pair_weight=1.5, cluster_weight=0.0,
                                                           distance_weight=0.5, min_center_A=0.0,
                                                           quota_trials=40, quota_jitter=0.20,
                                                           max_pair_count=0, max_xy_per_bin=0,
                                                           max_z_per_bin=0, max_seq_per_chain_bin=0,
                                                           hard_min_center=False, z_frame=None,
                                                           min_pair_coverage=0, min_partner_degree=0,
                                                           min_z_per_bin=0, pair_coverage_weight=0.0):
   """Fast strict-quota selector.

   Each step starts from the chain with the largest remaining endpoint deficit,
   so exact chain endpoint quotas are treated as the primary constraint rather
   than as a late-stage penalty.
   """
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   chains = sorted({k[0] for k in resorder_keys if k[0]})
   chain_quotas = balanced_chain_endpoint_quotas(chains, n_target)
   resseq_vals = [resseq_int(k[1]) for k in resorder_keys if resseq_int(k[1]) > 0]
   seq_min = min(resseq_vals) if resseq_vals else 1
   seq_max = max(resseq_vals) if resseq_vals else seq_bin_size
   seq_span = max(1, seq_max - seq_min)
   seq_bins = max(1, int(math.ceil((seq_span + 1) / float(seq_bin_size))))
   target_seq = (2.0 * n_target / max(1, len(chains) * seq_bins))
   n_pairs_possible = max(1, len(chains) * (len(chains) - 1) / 2.0)
   target_pair = n_target / n_pairs_possible
   target_xy = n_target / float(max(1, xy_bins * xy_bins))
   target_z = n_target / float(max(1, z_bins))
   target_endpoint_z = 2.0 * n_target / float(max(1, z_bins))
   endpoint_z_available = [0] * max(1, z_bins)
   endpoint_seen = set()
   if z_bins > 1:
       for c in candidates:
           for atom in (c['a'], c['b']):
               key = (atom['chain'], atom['resseq'])
               if key in endpoint_seen:
                   continue
               endpoint_seen.add(key)
               endpoint_z_available[z_bin_for_atom_position(atom, box_A, z_bins, z_frame)] += 1
   else:
       endpoint_z_available[0] = len({(c['a']['chain'], c['a']['resseq']) for c in candidates} |
                                     {(c['b']['chain'], c['b']['resseq']) for c in candidates})
   endpoint_z_targets = availability_aware_bin_targets(endpoint_z_available, 2 * n_target)
   try:
       endpoint_z_cap_tolerance = max(0, int(os.environ.get('XLINK_ENDPOINT_Z_CAP_TOL', '12') or '12'))
   except ValueError:
       endpoint_z_cap_tolerance = 12
   endpoint_z_caps = availability_aware_bin_caps(endpoint_z_targets, endpoint_z_available,
                                                 endpoint_z_cap_tolerance, 2 * n_target)
   dynamic_endpoint_z_cap = os.environ.get('XLINK_ENDPOINT_Z_DYNAMIC_CAP', '0').strip() != '0'
   if z_bins > 1:
       print("Endpoint z-bin availability-aware targets enabled:")
       print(f"  available min/max={min(endpoint_z_available)}/{max(endpoint_z_available)}, "
             f"target min/max={min(endpoint_z_targets)}/{max(endpoint_z_targets)}, "
             f"cap min/max={min(endpoint_z_caps)}/{max(endpoint_z_caps)}, "
             f"cap_tolerance={endpoint_z_cap_tolerance}, hard_cap={int(dynamic_endpoint_z_cap)}")
   try:
       max_endpoint_z_per_bin = max(0, int(os.environ.get('XLINK_MAX_ENDPOINT_Z_PER_BIN', '0') or '0'))
   except ValueError:
       max_endpoint_z_per_bin = 0
   if max_endpoint_z_per_bin > 0:
       print(f"Hard endpoint z-bin cap: max_endpoint_z_per_bin={max_endpoint_z_per_bin}")

   def endpoint_z_target(bin_idx):
       if z_bins <= 1:
           return max(1.0, target_endpoint_z)
       return max(1.0, float(endpoint_z_targets[int(bin_idx)]))

   def endpoint_z_cap(bin_idx):
       hard = max_endpoint_z_per_bin if max_endpoint_z_per_bin > 0 else None
       dynamic = endpoint_z_caps[int(bin_idx)] if dynamic_endpoint_z_cap and z_bins > 1 else None
       vals = [v for v in (hard, dynamic) if v is not None and v > 0]
       return min(vals) if vals else 0

   def endpoint_z_cap_allows(counts, za_key, zb_key):
       if z_bins <= 1:
           return True
       increments = defaultdict(int)
       increments[za_key] += 1
       increments[zb_key] += 1
       for bin_idx, inc in increments.items():
           cap = endpoint_z_cap(bin_idx)
           if cap > 0 and counts[bin_idx] + inc > cap:
               return False
       return True

   def endpoint_z_overflow_after(counts, za_key, zb_key):
       if z_bins <= 1:
           return 0.0
       increments = defaultdict(int)
       increments[za_key] += 1
       increments[zb_key] += 1
       overflow = 0.0
       for bin_idx, inc in increments.items():
           cap = endpoint_z_cap(bin_idx)
           if cap > 0:
               overflow += max(0.0, counts[bin_idx] + inc - cap) ** 2
       return overflow
   max_dist = max((c['dist'] for c in candidates), default=1.0)
   min_dist = min((c['dist'] for c in candidates), default=0.0)
   dist_span = max(1e-12, max_dist - min_dist)
   pool_limit = candidate_pool if candidate_pool and candidate_pool > 0 else len(candidates)
   if pool_limit < len(candidates):
       by_pair = defaultdict(list)
       for c in candidates:
           by_pair[tuple(sorted((c['a']['chain'], c['b']['chain'])))].append(c)
       per_pair_limit = max(1, pool_limit // max(1, len(by_pair)))
       base_pool = []
       selected_ids = set()
       for pair in sorted(by_pair):
           for c in by_pair[pair][:per_pair_limit]:
               base_pool.append(c)
               selected_ids.add(id(c))
       if len(base_pool) < pool_limit:
           for c in candidates:
               if id(c) in selected_ids:
                   continue
               base_pool.append(c)
               if len(base_pool) >= pool_limit:
                   break
       if z_bins > 1:
           try:
               z_extra_per_bin = max(0, int(os.environ.get('XLINK_Z_POOL_EXTRA_PER_BIN', '120') or '120'))
           except ValueError:
               z_extra_per_bin = 120
           if z_extra_per_bin > 0:
               by_z = defaultdict(list)
               for c in candidates:
                   by_z[z_bin_for_pair(c, box_A, z_bins, z_frame)].append(c)
               z_added = 0
               for z_key in range(z_bins):
                   z_candidates = by_z.get(z_key, [])
                   if not z_candidates:
                       continue
                   z_candidates.sort(key=lambda c: c['dist'])
                   kept = 0
                   for c in z_candidates:
                       if id(c) in selected_ids:
                           continue
                       base_pool.append(c)
                       selected_ids.add(id(c))
                       kept += 1
                       z_added += 1
                       if kept >= z_extra_per_bin:
                           break
               if z_added:
                   print(f"Added {z_added} z-balanced extra candidates to the selection pool "
                         f"({z_extra_per_bin} per z-bin target).")
       base_pool.sort(key=lambda c: c['dist'])
   else:
       base_pool = list(candidates)
   candidates_by_chain = defaultdict(list)
   for c in base_pool:
       candidates_by_chain[c['a']['chain']].append(c)
       candidates_by_chain[c['b']['chain']].append(c)
   env_scan_limit = os.environ.get('XLINK_CHAIN_SCAN_LIMIT', '').strip()
   if env_scan_limit:
       try:
           chain_scan_limit = max(20, int(env_scan_limit))
       except ValueError:
           chain_scan_limit = 300
   else:
       chain_scan_limit = min(600, max(240, int(math.ceil(float(pool_limit) / max(1, len(chains)) * 0.9))))
   for ch in list(candidates_by_chain):
       if len(candidates_by_chain[ch]) > chain_scan_limit:
           candidates_by_chain[ch] = candidates_by_chain[ch][:chain_scan_limit]
   print(f"Per-chain candidate scan limit: {chain_scan_limit}")
   primary_scan_limit_env = os.environ.get('XLINK_PRIMARY_SCAN_LIMIT', '').strip()
   if primary_scan_limit_env:
       try:
           primary_scan_limit = max(1, int(primary_scan_limit_env))
       except ValueError:
           primary_scan_limit = 1
   else:
       primary_scan_limit = min(5, max(2, int(math.ceil(len(chains) / 10.0))))
   print(f"Primary deficient-chain scan limit: {primary_scan_limit}")

   def rebuild_state_from_selected(selected_pairs):
       selected_records = []
       per_chain_indices = defaultdict(list)
       chain_counts = defaultdict(int)
       seq_counts = defaultdict(int)
       xy_counts = defaultdict(int)
       z_counts = defaultdict(int)
       endpoint_z_counts = defaultdict(int)
       pair_counts = defaultdict(int)
       used_res = set()
       centers = []
       for rank, (a, b, dist) in enumerate(selected_pairs, start=1):
           ka = (a['chain'], a['resseq']); kb = (b['chain'], b['resseq'])
           ch_a, ch_b = a['chain'], b['chain']
           ia = key_index.get(ka); ib = key_index.get(kb)
           pair_key = tuple(sorted((ch_a, ch_b)))
           c_like = {'a': a, 'b': b, 'dist': dist}
           sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
           sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
           xy_key = xy_bin_for_pair(c_like, box_A, xy_bins)
           z_key = z_bin_for_pair(c_like, box_A, z_bins, z_frame)
           za_key, zb_key = endpoint_z_bins_for_pair(c_like, box_A, z_bins, z_frame)
           center = midpoint_A_for_pair(c_like, box_A)
           selected_records.append({
               'rank': rank, 'chain_a': ch_a, 'resseq_a': a['resseq'],
               'chain_b': ch_b, 'resseq_b': b['resseq'], 'dist_A': dist,
               'seq_bin_a': sba, 'seq_bin_b': sbb, 'xy_bin_x': xy_key[0], 'xy_bin_y': xy_key[1],
               'z_bin': z_key, 'endpoint_z_bin_a': za_key, 'endpoint_z_bin_b': zb_key,
               'center_x_A': center[0], 'center_y_A': center[1], 'center_z_A': center[2],
               'score': 0.0
           })
           used_res.add(ka); used_res.add(kb)
           if ia is not None:
               per_chain_indices[ch_a].append(ia)
           if ib is not None:
               per_chain_indices[ch_b].append(ib)
           chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
           seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
           xy_counts[xy_key] += 1
           z_counts[z_key] += 1
           endpoint_z_counts[za_key] += 1
           endpoint_z_counts[zb_key] += 1
           pair_counts[pair_key] += 1
           centers.append(center)
       return selected_records, per_chain_indices, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, used_res, centers, endpoint_z_counts

   base_pool_by_pair = defaultdict(list)
   for c in base_pool:
       base_pool_by_pair[tuple(sorted((c['a']['chain'], c['b']['chain'])))].append(c)
   repair_pool_by_pair = defaultdict(list)
   for c in candidates:
       repair_pool_by_pair[tuple(sorted((c['a']['chain'], c['b']['chain'])))].append(c)

   def candidate_fits_state(c, state, pair_cap_extra=0):
       (_records, per_chain_indices, chain_counts, seq_counts,
        xy_counts, z_counts, pair_counts, used_res, _centers, _endpoint_z_counts) = state
       a, b = c['a'], c['b']
       ka = (a['chain'], a['resseq'])
       kb = (b['chain'], b['resseq'])
       if ka in used_res or kb in used_res:
           return False
       ch_a, ch_b = a['chain'], b['chain']
       if chain_counts[ch_a] + 1 > chain_quotas.get(ch_a, 0):
           return False
       if chain_counts[ch_b] + 1 > chain_quotas.get(ch_b, 0):
           return False
       ia = key_index.get(ka)
       ib = key_index.get(kb)
       if ia is None or ib is None:
           return False
       if not all(abs(ia - t) >= min_sep for t in per_chain_indices[ch_a]):
           return False
       if not all(abs(ib - t) >= min_sep for t in per_chain_indices[ch_b]):
           return False
       pair_key = tuple(sorted((ch_a, ch_b)))
       pair_cap = max_pair_count + max(0, pair_cap_extra)
       if max_pair_count > 0 and pair_counts[pair_key] + 1 > pair_cap:
           return False
       sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
       sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
       xy_key = xy_bin_for_pair(c, box_A, xy_bins)
       z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
       za_key, zb_key = endpoint_z_bins_for_pair(c, box_A, z_bins, z_frame)
       if max_xy_per_bin > 0 and xy_counts[xy_key] + 1 > max_xy_per_bin:
           return False
       if max_z_per_bin > 0 and z_counts[z_key] + 1 > max_z_per_bin:
           return False
       if not endpoint_z_cap_allows(endpoint_z_counts, za_key, zb_key):
           return False
       if max_seq_per_chain_bin > 0:
           if seq_counts[(ch_a, sba)] + 1 > max_seq_per_chain_bin:
               return False
           if seq_counts[(ch_b, sbb)] + 1 > max_seq_per_chain_bin:
               return False
       return True

   def tail_repair_score(c, state):
       (_records, _per_chain_indices, chain_counts, seq_counts,
        xy_counts, z_counts, pair_counts, _used_res, _centers, endpoint_z_counts) = state
       a, b = c['a'], c['b']
       ch_a, ch_b = a['chain'], b['chain']
       pair_key = tuple(sorted((ch_a, ch_b)))
       sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
       sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
       xy_key = xy_bin_for_pair(c, box_A, xy_bins)
       z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
       za_key, zb_key = endpoint_z_bins_for_pair(c, box_A, z_bins, z_frame)
       endpoint_def = ((chain_quotas[ch_a] - chain_counts[ch_a]) +
                       (chain_quotas[ch_b] - chain_counts[ch_b]))
       z_def = max(0.0, (min_z_per_bin if min_z_per_bin > 0 else target_z) - z_counts[z_key])
       endpoint_z_def = (max(0.0, endpoint_z_target(za_key) - endpoint_z_counts[za_key]) +
                         max(0.0, endpoint_z_target(zb_key) - endpoint_z_counts[zb_key]))
       endpoint_z_over = endpoint_z_overflow_after(endpoint_z_counts, za_key, zb_key)
       xy_def = max(0.0, target_xy - xy_counts[xy_key])
       seq_def = (max(0.0, target_seq - seq_counts[(ch_a, sba)]) +
                  max(0.0, target_seq - seq_counts[(ch_b, sbb)]))
       return (-10.0 * endpoint_def - 4.0 * z_def - 8.0 * endpoint_z_def
               - 2.0 * xy_def - 1.0 * seq_def
               + 100.0 * endpoint_z_over
               + 5.0 * pair_counts[pair_key] + c['dist'] / max(1.0, max_dist)
               + random.random() * max(0.01, quota_jitter))

   def chain_pair_candidates(ch1, ch2, state, limit, pair_cap_extra=0):
       if ch1 == ch2:
           return []
       pair_key = tuple(sorted((ch1, ch2)))
       scored = []
       repair_limit = int(os.environ.get('XLINK_TAIL_REPAIR_FULL_PAIR_LIMIT', '0') or '0')
       pool = repair_pool_by_pair.get(pair_key, [])
       if repair_limit > 0:
           pool = pool[:repair_limit]
       for c in pool:
           if candidate_fits_state(c, state, pair_cap_extra=pair_cap_extra):
               scored.append((tail_repair_score(c, state), c))
       scored.sort(key=lambda x: x[0])
       return [c for _score, c in scored[:limit]]

   def targeted_tail_augment(selected_pairs):
       """Repair a near-complete selection by replacing one full-full edge with two deficit-full edges."""
       selected_work = list(selected_pairs)
       max_passes = int(os.environ.get('XLINK_TAIL_REPAIR_PASSES', '80') or '80')
       per_pair_limit = int(os.environ.get('XLINK_TAIL_REPAIR_PAIR_LIMIT', '80') or '80')
       max_pair_cap_extra = int(os.environ.get('XLINK_TAIL_REPAIR_PAIR_CAP_EXTRA', '0') or '0')
       local_rebuild_trials = int(os.environ.get('XLINK_TAIL_LOCAL_REBUILD_TRIALS', '120') or '120')
       total_gain = 0
       relaxed_gain = 0

       def topology_complete(state, selected_len):
           (_records, _pci, chain_counts, _seq_counts, _xy_counts,
            z_counts, pair_counts, _used, _centers, endpoint_z_counts) = state
           positive_pairs = [pair for pair in ((a, b) for i, a in enumerate(chains) for b in chains[i+1:])
                             if pair_counts[pair] > 0]
           partner_degree = {ch: 0 for ch in chains}
           for a, b in positive_pairs:
               partner_degree[a] += 1
               partner_degree[b] += 1
           z_ok = (min_z_per_bin <= 0 or z_bins <= 1 or
                   all(z_counts[b] >= min_z_per_bin for b in range(z_bins)))
           return (selected_len == n_target and
                   all(chain_counts[ch] == chain_quotas[ch] for ch in chains) and
                   len(positive_pairs) >= min_pair_coverage and
                   min(partner_degree.values(), default=0) >= min_partner_degree and
                   z_ok)

       def greedy_fill_from_base(base_pairs):
           work = list(base_pairs)
           while len(work) < n_target:
               state = rebuild_state_from_selected(work)
               _records, _pci, chain_counts, _seq_counts, _xy_counts, _z_counts, _pair_counts, _used, _centers, _endpoint_z_counts = state
               deficit_chains = [ch for ch in chains if chain_counts[ch] < chain_quotas[ch]]
               if len(deficit_chains) < 2:
                   break
               best = None
               seen = set()
               random.shuffle(deficit_chains)
               for primary in deficit_chains:
                   scanned = 0
                   for c in candidates_by_chain.get(primary, []):
                       scanned += 1
                       if scanned > chain_scan_limit:
                           break
                       ch_a, ch_b = c['a']['chain'], c['b']['chain']
                       if ch_a not in deficit_chains or ch_b not in deficit_chains:
                           continue
                       cid = id(c)
                       if cid in seen:
                           continue
                       seen.add(cid)
                       if not candidate_fits_state(c, state):
                           continue
                       score = tail_repair_score(c, state)
                       if best is None or score < best[0]:
                           best = (score, c)
               if best is None:
                   break
               c = best[1]
               work.append((c['a'], c['b'], c['dist']))
           return work

       def local_rebuild_tail(selected_now):
           if local_rebuild_trials <= 0:
               return selected_now
           state0 = rebuild_state_from_selected(selected_now)
           if topology_complete(state0, len(selected_now)):
               return selected_now
           _records, _pci, chain_counts0, _seq_counts, xy_counts0, z_counts0, pair_counts0, _used0, _centers0, endpoint_z_counts0 = state0
           original_deficits = {ch for ch in chains if chain_counts0[ch] < chain_quotas[ch]}
           if not original_deficits:
               return selected_now
           best = list(selected_now)
           for attempt in range(local_rebuild_trials):
               state = rebuild_state_from_selected(best)
               if topology_complete(state, len(best)):
                   return best
               _records, _pci, chain_counts, _seq_counts, xy_counts, z_counts, pair_counts, _used, _centers, endpoint_z_counts = state
               ranked = []
               deficit_set = {ch for ch in chains if chain_counts[ch] < chain_quotas[ch]} | original_deficits
               for idx, (a, b, dist) in enumerate(selected_now):
                   ch_a, ch_b = a['chain'], b['chain']
                   pair_key = tuple(sorted((ch_a, ch_b)))
                   c_like = {'a': a, 'b': b, 'dist': dist}
                   xy_key = xy_bin_for_pair(c_like, box_A, xy_bins)
                   z_key = z_bin_for_pair(c_like, box_A, z_bins, z_frame)
                   touches_deficit = int(ch_a in deficit_set) + int(ch_b in deficit_set)
                   pair_repeat = max(0, pair_counts0[pair_key] - 1)
                   xy_surplus = max(0.0, xy_counts0[xy_key] - target_xy)
                   z_surplus = max(0.0, z_counts0[z_key] - target_z)
                   score = (5.0 * touches_deficit + 1.2 * pair_repeat +
                            0.5 * xy_surplus + 0.5 * z_surplus +
                            random.random())
                   ranked.append((score, idx))
               ranked.sort(reverse=True)
               remove_n = min(len(selected_now), 2 + (attempt % 5))
               if attempt >= local_rebuild_trials // 2:
                   remove_n = min(len(selected_now), remove_n + 2)
               remove_idx = {idx for _score, idx in ranked[:remove_n]}
               base = [p for idx, p in enumerate(selected_now) if idx not in remove_idx]
               rebuilt = greedy_fill_from_base(base)
               rebuilt_state = rebuild_state_from_selected(rebuilt)
               if topology_complete(rebuilt_state, len(rebuilt)):
                   print(f"Targeted tail local rebuild completed selection by removing {remove_n} links and refilling.")
                   return rebuilt
               if len(rebuilt) > len(best):
                   best = rebuilt
           return best

       for _pass in range(max(0, max_passes)):
           if len(selected_work) >= n_target:
               break
           state = rebuild_state_from_selected(selected_work)
           _records, _pci, chain_counts, _seq_counts, _xy_counts, z_counts, pair_counts, _used, _centers, endpoint_z_counts = state
           deficit_slots = []
           for ch in chains:
               deficit_slots.extend([ch] * max(0, chain_quotas[ch] - chain_counts[ch]))
           if len(deficit_slots) < 2:
               break
           slot_pairs = []
           for i, d1 in enumerate(deficit_slots):
               for d2 in deficit_slots[i+1:]:
                   slot_pairs.append((d1, d2))
           random.shuffle(slot_pairs)

           improved = False
           state = rebuild_state_from_selected(selected_work)
           for d1, d2 in slot_pairs:
               if d1 == d2:
                   continue
               direct = chain_pair_candidates(d1, d2, state, per_pair_limit)
               if direct:
                   c = direct[0]
                   selected_work.append((c['a'], c['b'], c['dist']))
                   total_gain += 1
                   improved = True
                   break
           if improved:
               continue

           donor_indices = []
           deficit_set = set(deficit_slots)
           for idx, (a, b, dist) in enumerate(selected_work):
               ch_a, ch_b = a['chain'], b['chain']
               if ch_a in deficit_set or ch_b in deficit_set:
                   continue
               c_like = {'a': a, 'b': b, 'dist': dist}
               z_key = z_bin_for_pair(c_like, box_A, z_bins, z_frame)
               z_surplus = z_counts[z_key] - (min_z_per_bin if min_z_per_bin > 0 else target_z)
               pair_key = tuple(sorted((ch_a, ch_b)))
               donor_indices.append((z_surplus, pair_counts[pair_key], dist, idx))
           donor_indices.sort(reverse=True)

           for pair_cap_extra in range(0, max(0, max_pair_cap_extra) + 1):
               if improved:
                   break
               if pair_cap_extra > 0 and max_pair_count <= 0:
                   continue
               for d1, d2 in slot_pairs:
                   if improved:
                       break
                   for _z_surplus, _pair_count, _dist, old_idx in donor_indices[:250]:
                       old_a, old_b, _old_dist = selected_work[old_idx]
                       x, y = old_a['chain'], old_b['chain']
                       base = selected_work[:old_idx] + selected_work[old_idx+1:]
                       for left, right in ((x, y), (y, x)):
                           state1 = rebuild_state_from_selected(base)
                           cands1 = chain_pair_candidates(d1, left, state1, per_pair_limit, pair_cap_extra=pair_cap_extra)
                           for c1 in cands1:
                               base1 = base + [(c1['a'], c1['b'], c1['dist'])]
                               state2 = rebuild_state_from_selected(base1)
                               cands2 = chain_pair_candidates(d2, right, state2, per_pair_limit, pair_cap_extra=pair_cap_extra)
                               for c2 in cands2:
                                   selected_work = base1 + [(c2['a'], c2['b'], c2['dist'])]
                                   total_gain += 1
                                   if pair_cap_extra > 0:
                                       relaxed_gain += 1
                                   improved = True
                                   break
                               if improved:
                                   break
                           if improved:
                               break
                       if improved:
                           break
           if not improved:
               break
       if len(selected_work) < n_target:
           rebuilt = local_rebuild_tail(selected_work)
           if len(rebuilt) > len(selected_work):
               total_gain += len(rebuilt) - len(selected_work)
               selected_work = rebuilt
       if total_gain:
           print(f"Targeted tail augment added {total_gain} net crosslink pairs; selected {len(selected_work)} / {n_target}.")
           if relaxed_gain:
               print(f"Targeted tail augment used pair-count cap relaxation for {relaxed_gain} repair steps; allowed extra cap={max_pair_cap_extra}.")
       return selected_work

   best_complete = None
   best_complete_score = None
   best_partial = None
   best_partial_len = -1

   for trial in range(max(1, quota_trials)):
       selected = []
       selected_records = []
       per_chain_indices = defaultdict(list)
       chain_counts = defaultdict(int)
       seq_counts = defaultdict(int)
       xy_counts = defaultdict(int)
       z_counts = defaultdict(int)
       endpoint_z_counts = defaultdict(int)
       pair_counts = defaultdict(int)
       used_res = set()
       centers = []
       repair_attempts = 0
       max_repair_attempts = 30

       while len(selected) < n_target:
           z_priority = []
           if z_bins > 1:
               if min_z_per_bin > 0:
                   z_priority = [b for b in range(z_bins) if z_counts[b] < min_z_per_bin]
               if not z_priority:
                   z_priority = sorted(range(z_bins),
                                       key=lambda b: ((endpoint_z_counts[b] - endpoint_z_target(b)) / endpoint_z_target(b),
                                                      endpoint_z_counts[b]))
               z_priority = z_priority[:max(1, min(3, len(z_priority)))]
               z_priority_set = set(z_priority)
           else:
               z_priority_set = set()
           chain_order = sorted(chains, key=lambda ch: (chain_quotas[ch] - chain_counts[ch], random.random()), reverse=True)
           best_tuple = None
           primary_scanned = 0
           for primary in chain_order:
               if chain_counts[primary] >= chain_quotas[primary]:
                   continue
               primary_scanned += 1
               if primary_scanned > primary_scan_limit:
                   break
               local_candidates = candidates_by_chain.get(primary, [])
               if trial > 0 and len(local_candidates) > 1:
                   local_candidates = sorted(local_candidates, key=lambda c: c['dist'] + random.random() * quota_jitter * max(1.0, dist_span))
               for c in local_candidates:
                   ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
                   if ka in used_res or kb in used_res:
                       continue
                   ch_a, ch_b = c['a']['chain'], c['b']['chain']
                   if primary not in (ch_a, ch_b):
                       continue
                   if chain_counts[ch_a] + 1 > chain_quotas.get(ch_a, 0):
                       continue
                   if chain_counts[ch_b] + 1 > chain_quotas.get(ch_b, 0):
                       continue
                   ia = key_index.get(ka); ib = key_index.get(kb)
                   if ia is None or ib is None:
                       continue
                   if not all(abs(ia - t) >= min_sep for t in per_chain_indices[ch_a]):
                       continue
                   if not all(abs(ib - t) >= min_sep for t in per_chain_indices[ch_b]):
                       continue

                   pair_key = tuple(sorted((ch_a, ch_b)))
                   sba = seq_bin_for_atom(c['a'], seq_min, seq_span, seq_bins)
                   sbb = seq_bin_for_atom(c['b'], seq_min, seq_span, seq_bins)
                   xy_key = xy_bin_for_pair(c, box_A, xy_bins)
                   z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
                   za_key, zb_key = endpoint_z_bins_for_pair(c, box_A, z_bins, z_frame)
                   center = midpoint_A_for_pair(c, box_A)
                   if max_pair_count > 0 and pair_counts[pair_key] + 1 > max_pair_count:
                       continue
                   if max_xy_per_bin > 0 and xy_counts[xy_key] + 1 > max_xy_per_bin:
                       continue
                   if max_z_per_bin > 0 and z_counts[z_key] + 1 > max_z_per_bin:
                       continue
                   if not endpoint_z_cap_allows(endpoint_z_counts, za_key, zb_key):
                       continue
                   if max_seq_per_chain_bin > 0:
                       if seq_counts[(ch_a, sba)] + 1 > max_seq_per_chain_bin:
                           continue
                       if seq_counts[(ch_b, sbb)] + 1 > max_seq_per_chain_bin:
                           continue

                   quota_a = max(1, chain_quotas[ch_a])
                   quota_b = max(1, chain_quotas[ch_b])
                   chain_pen = ((chain_counts[ch_a] + 1) / quota_a) ** 2 + ((chain_counts[ch_b] + 1) / quota_b) ** 2
                   seq_pen = ((seq_counts[(ch_a, sba)] + 1) / target_seq) ** 2 + ((seq_counts[(ch_b, sbb)] + 1) / target_seq) ** 2
                   xy_pen = ((xy_counts[xy_key] + 1) / target_xy) ** 2
                   z_pen = ((z_counts[z_key] + 1) / target_z) ** 2
                   endpoint_z_pen = (((endpoint_z_counts[za_key] + 1) / endpoint_z_target(za_key)) ** 2 +
                                     ((endpoint_z_counts[zb_key] + 1) / endpoint_z_target(zb_key)) ** 2)
                   endpoint_z_def = (max(0.0, endpoint_z_target(za_key) - endpoint_z_counts[za_key]) +
                                     max(0.0, endpoint_z_target(zb_key) - endpoint_z_counts[zb_key]))
                   endpoint_z_over = endpoint_z_overflow_after(endpoint_z_counts, za_key, zb_key)
                   z_deficit_bonus = -6.0 if z_key in z_priority_set else 0.0
                   endpoint_z_deficit_bonus = -endpoint_z_def / max(1.0, endpoint_z_target(za_key) + endpoint_z_target(zb_key))
                   pair_pen = ((pair_counts[pair_key] + 1) / target_pair) ** 2
                   pair_coverage_bonus = -pair_coverage_weight if pair_counts[pair_key] == 0 else 0.0
                   dist_pen = (c['dist'] - min_dist) / dist_span

                   cluster_pen = 0.0
                   if centers and min_center_A > 0:
                       nearest = float('inf')
                       for prev in centers:
                           dvec = center - prev
                           if box_A:
                               dvec = np.array([mic_disp(dvec[i], box_A[i]) for i in range(3)])
                           nearest = min(nearest, float(np.linalg.norm(dvec)))
                       if nearest < min_center_A:
                           if hard_min_center:
                               continue
                           cluster_pen = ((min_center_A - nearest) / max(min_center_A, 1e-12)) ** 2

                   rem_a = chain_quotas[ch_a] - chain_counts[ch_a]
                   rem_b = chain_quotas[ch_b] - chain_counts[ch_b]
                   deficit_bonus = -0.35 * (rem_a / quota_a + rem_b / quota_b)
                   score = (chain_weight * chain_pen + seq_weight * seq_pen + xy_weight * xy_pen
                            + 0.35 * z_weight * z_pen + z_weight * endpoint_z_pen
                            + z_weight * z_deficit_bonus
                            + 2.0 * z_weight * endpoint_z_deficit_bonus
                            + 120.0 * z_weight * endpoint_z_over
                            + pair_weight * pair_pen + pair_coverage_bonus + cluster_weight * cluster_pen
                            + distance_weight * dist_pen + deficit_bonus
                            + random.random() * quota_jitter)
                   if best_tuple is None or score < best_tuple[0]:
                       best_tuple = (score, c, ka, kb, ia, ib, ch_a, ch_b,
                                     pair_key, sba, sbb, xy_key, z_key, za_key, zb_key, center)

           if best_tuple is None:
               if selected and repair_attempts < max_repair_attempts:
                   repair_attempts += 1
                   repair_depth = min(len(selected), 4 + 2 * (repair_attempts % 6))
                   del selected[-repair_depth:]
                   (selected_records, per_chain_indices, chain_counts, seq_counts,
                    xy_counts, z_counts, pair_counts, used_res, centers, endpoint_z_counts) = rebuild_state_from_selected(selected)
                   continue
               break

           best_score, c, ka, kb, ia, ib, ch_a, ch_b, pair_key, sba, sbb, xy_key, z_key, za_key, zb_key, center = best_tuple
           selected.append((c['a'], c['b'], c['dist']))
           selected_records.append({
               'rank': len(selected), 'chain_a': ch_a, 'resseq_a': c['a']['resseq'],
               'chain_b': ch_b, 'resseq_b': c['b']['resseq'], 'dist_A': c['dist'],
               'seq_bin_a': sba, 'seq_bin_b': sbb, 'xy_bin_x': xy_key[0], 'xy_bin_y': xy_key[1],
               'z_bin': z_key, 'endpoint_z_bin_a': za_key, 'endpoint_z_bin_b': zb_key,
               'center_x_A': center[0], 'center_y_A': center[1], 'center_z_A': center[2],
               'score': best_score
           })
           used_res.add(ka); used_res.add(kb)
           per_chain_indices[ch_a].append(ia); per_chain_indices[ch_b].append(ib)
           chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
           seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
           xy_counts[xy_key] += 1
           z_counts[z_key] += 1
           endpoint_z_counts[za_key] += 1
           endpoint_z_counts[zb_key] += 1
           pair_counts[pair_key] += 1
           centers.append(center)

       if len(selected) < n_target:
           selected = targeted_tail_augment(selected)
           (selected_records, per_chain_indices, chain_counts, seq_counts,
            xy_counts, z_counts, pair_counts, used_res, centers, endpoint_z_counts) = rebuild_state_from_selected(selected)

       if len(selected) > best_partial_len:
           best_partial_len = len(selected)
           best_partial = (selected, selected_records, chain_counts, seq_counts, xy_counts, z_counts, endpoint_z_counts, pair_counts, chain_quotas, seq_bins)

       positive_pairs = [pair for pair in ((a, b) for i, a in enumerate(chains) for b in chains[i+1:])
                         if pair_counts[pair] > 0]
       partner_degree = {ch: 0 for ch in chains}
       for a, b in positive_pairs:
           partner_degree[a] += 1
           partner_degree[b] += 1
       z_ok = (min_z_per_bin <= 0 or z_bins <= 1 or
               all(z_counts[b] >= min_z_per_bin for b in range(z_bins)))
       topology_ok = (len(positive_pairs) >= min_pair_coverage and
                      min(partner_degree.values(), default=0) >= min_partner_degree)
       quota_ok = (len(selected) == n_target and
                   all(chain_counts[ch] == chain_quotas[ch] for ch in chains) and
                   z_ok and topology_ok)
       if quota_ok:
           score = selection_balance_score(selected_records, chain_counts, seq_counts, xy_counts, pair_counts,
                                           chains, seq_bins, xy_bins, chain_quotas, z_counts, z_bins,
                                           endpoint_z_counts=endpoint_z_counts)
           if best_complete_score is None or score < best_complete_score:
               best_complete_score = score
               best_complete = (selected, selected_records, chain_counts, seq_counts, xy_counts, z_counts, endpoint_z_counts, pair_counts, chain_quotas, seq_bins)
           if os.environ.get('XLINK_STOP_AFTER_FIRST_COMPLETE', '1') == '1':
               break

   chosen = best_complete if best_complete is not None else best_partial
   if chosen is None:
       write_selection_report([], defaultdict(int), defaultdict(int), defaultdict(int), defaultdict(int), chains, seq_bins, xy_bins, chain_quotas, defaultdict(int), z_bins)
       return []

   selected, selected_records, chain_counts, seq_counts, xy_counts, z_counts, endpoint_z_counts, pair_counts, chain_quotas, seq_bins = chosen
   write_selection_report(selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins, chain_quotas, z_counts, z_bins, endpoint_z_counts=endpoint_z_counts)
   if best_complete is None:
       print(f"Chain-driven hard quota selector did not find a complete solution after {quota_trials} trials; best partial selected {len(selected)} / {n_target}.")
       print("The best partial solution did not satisfy all chain, z-bin, pair-coverage, and partner-degree requirements.")
       return []
   else:
       print(f"Chain-driven hard quota selector accepted a complete solution after {quota_trials} trials.")
   return selected

# Optional pair-quota selector.  It plans the chain-pair graph before choosing
# endpoints, but is slower than the chain-driven production selector.
def experimental_pair_quota_balanced_nonoverlap_with_minsep(candidates, n_target, resorder_keys, min_sep, box_A,
                                                           seq_bin_size=30, xy_bins=4, candidate_pool=8000,
                                                           z_bins=1, chain_weight=5.0, seq_weight=3.0, xy_weight=2.0,
                                                           z_weight=2.0,
                                                           pair_weight=1.5, cluster_weight=0.0,
                                                           distance_weight=0.5, min_center_A=0.0,
                                                           quota_trials=40, quota_jitter=0.20,
                                                           max_pair_count=0, max_xy_per_bin=0,
                                                           max_z_per_bin=0, max_seq_per_chain_bin=0,
                                                           hard_min_center=False, z_frame=None,
                                                           min_pair_coverage=0, min_partner_degree=0,
                                                           min_z_per_bin=0, pair_coverage_weight=0.0):
   """Strict topology-quota selector with spatially balanced endpoint choice."""
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   chains = sorted({k[0] for k in resorder_keys if k[0]})
   chain_quotas = balanced_chain_endpoint_quotas(chains, n_target)
   resseq_vals = [resseq_int(k[1]) for k in resorder_keys if resseq_int(k[1]) > 0]
   seq_min = min(resseq_vals) if resseq_vals else 1
   seq_max = max(resseq_vals) if resseq_vals else seq_bin_size
   seq_span = max(1, seq_max - seq_min)
   seq_bins = max(1, int(math.ceil((seq_span + 1) / float(seq_bin_size))))
   target_seq = (2.0 * n_target / max(1, len(chains) * seq_bins))
   target_xy = n_target / float(max(1, xy_bins * xy_bins))
   target_z = n_target / float(max(1, z_bins))
   all_pairs = [(a, b) for i, a in enumerate(chains) for b in chains[i+1:]]
   min_pair_coverage = min(max(0, min_pair_coverage), len(all_pairs), n_target)
   min_partner_degree = min(max(0, min_partner_degree), max(0, len(chains) - 1))
   pair_cap_default = max_pair_count if max_pair_count and max_pair_count > 0 else n_target
   max_dist = max((c['dist'] for c in candidates), default=1.0)
   min_dist = min((c['dist'] for c in candidates), default=0.0)
   dist_span = max(1e-12, max_dist - min_dist)

   pool_limit = candidate_pool if candidate_pool and candidate_pool > 0 else len(candidates)
   by_pair_all = defaultdict(list)
   for c in candidates:
       pair = tuple(sorted((c['a']['chain'], c['b']['chain'])))
       by_pair_all[pair].append(c)
   for pair in list(by_pair_all):
       by_pair_all[pair].sort(key=lambda c: c['dist'])

   if pool_limit < len(candidates):
       per_pair_limit = max(300, int(math.ceil(float(pool_limit) / max(1, len(by_pair_all)))))
       base_pool = []
       seen = set()
       for pair in sorted(by_pair_all):
           for c in by_pair_all[pair][:per_pair_limit]:
               base_pool.append(c)
               seen.add(id(c))
       if len(base_pool) < pool_limit:
           for c in candidates:
               if id(c) in seen:
                   continue
               base_pool.append(c)
               if len(base_pool) >= pool_limit:
                   break
   else:
       base_pool = list(candidates)
   by_pair = defaultdict(list)
   for c in base_pool:
       pair = tuple(sorted((c['a']['chain'], c['b']['chain'])))
       by_pair[pair].append(c)
   for pair in list(by_pair):
       by_pair[pair].sort(key=lambda c: c['dist'])
   feasible_pairs = [p for p in all_pairs if by_pair.get(p)]
   pair_capacity = {p: min(pair_cap_default, len(by_pair.get(p, []))) for p in all_pairs}
   print(f"Topology-quota selector candidate pool: {len(base_pool)} / {len(candidates)}; feasible chain pairs: {len(feasible_pairs)} / {len(all_pairs)}")

   def rebuild_state(selected_candidates):
       records = []
       per_chain_indices = defaultdict(list)
       chain_counts = defaultdict(int)
       seq_counts = defaultdict(int)
       xy_counts = defaultdict(int)
       z_counts = defaultdict(int)
       pair_counts = defaultdict(int)
       used_res = set()
       used_ids = set()
       centers = []
       for rank, c in enumerate(selected_candidates, start=1):
           a, b = c['a'], c['b']
           ka = (a['chain'], a['resseq']); kb = (b['chain'], b['resseq'])
           ch_a, ch_b = a['chain'], b['chain']
           ia = key_index.get(ka); ib = key_index.get(kb)
           pair_key = tuple(sorted((ch_a, ch_b)))
           sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
           sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
           xy_key = xy_bin_for_pair(c, box_A, xy_bins)
           z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
           center = midpoint_A_for_pair(c, box_A)
           records.append({
               'rank': rank, 'chain_a': ch_a, 'resseq_a': a['resseq'],
               'chain_b': ch_b, 'resseq_b': b['resseq'], 'dist_A': c['dist'],
               'seq_bin_a': sba, 'seq_bin_b': sbb, 'xy_bin_x': xy_key[0], 'xy_bin_y': xy_key[1],
               'z_bin': z_key,
               'center_x_A': center[0], 'center_y_A': center[1], 'center_z_A': center[2],
               'score': c.get('_last_score', 0.0)
           })
           used_res.add(ka); used_res.add(kb)
           used_ids.add(id(c))
           if ia is not None:
               per_chain_indices[ch_a].append(ia)
           if ib is not None:
               per_chain_indices[ch_b].append(ib)
           chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
           seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
           xy_counts[xy_key] += 1
           z_counts[z_key] += 1
           pair_counts[pair_key] += 1
           centers.append(center)
       return records, per_chain_indices, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, used_res, used_ids, centers

   def topology_ok(pair_counts):
       positive = [p for p in all_pairs if pair_counts[p] > 0]
       degrees = {ch: 0 for ch in chains}
       for a, b in positive:
           degrees[a] += 1
           degrees[b] += 1
       return (len(positive) >= min_pair_coverage and
               min(degrees.values(), default=0) >= min_partner_degree)

   def generate_pair_quotas():
       if sum(pair_capacity[p] for p in feasible_pairs) < n_target:
           return None
       for _attempt in range(600):
           quotas = defaultdict(int)
           rem = dict(chain_quotas)
           partners = {ch: set() for ch in chains}

           def add_pair(pair):
               a, b = pair
               if rem[a] <= 0 or rem[b] <= 0:
                   return False
               if quotas[pair] >= pair_capacity.get(pair, 0):
                   return False
               quotas[pair] += 1
               rem[a] -= 1; rem[b] -= 1
               partners[a].add(b); partners[b].add(a)
               return True

           # Degree seeding uses only new chain pairs, so partner degree is not
           # left to the endpoint-fill stage.
           degree_guard = 0
           while min((len(partners[ch]) for ch in chains), default=0) < min_partner_degree:
               degree_guard += 1
               if degree_guard > len(chains) * max(1, min_partner_degree) * 8:
                   break
               need_chains = [ch for ch in chains if len(partners[ch]) < min_partner_degree and rem[ch] > 0]
               if not need_chains:
                   break
               ch = min(need_chains, key=lambda x: (len(partners[x]), -rem[x], random.random()))
               opts = []
               for other in chains:
                   if other == ch or other in partners[ch] or rem[other] <= 0:
                       continue
                   pair = tuple(sorted((ch, other)))
                   if pair_capacity.get(pair, 0) <= quotas[pair]:
                       continue
                   opts.append(pair)
               if not opts:
                   break
               opts.sort(key=lambda p: (len(partners[p[0]]) + len(partners[p[1]]),
                                        -(rem[p[0]] + rem[p[1]]), random.random()))
               if not add_pair(opts[0]):
                   break

           # Coverage seeding spreads the graph before any pair can receive
           # repeated crosslinks.
           coverage_guard = 0
           while sum(1 for p in all_pairs if quotas[p] > 0) < min_pair_coverage:
               coverage_guard += 1
               if coverage_guard > len(all_pairs) * 4:
                   break
               opts = []
               for p in feasible_pairs:
                   a, b = p
                   if quotas[p] > 0 or rem[a] <= 0 or rem[b] <= 0:
                       continue
                   if quotas[p] >= pair_capacity.get(p, 0):
                       continue
                   opts.append(p)
               if not opts:
                   break
               opts.sort(key=lambda p: (len(partners[p[0]]) + len(partners[p[1]]),
                                        -(rem[p[0]] + rem[p[1]]), random.random()))
               if not add_pair(opts[0]):
                   break

           fill_guard = 0
           while sum(rem.values()) > 0:
               fill_guard += 1
               if fill_guard > n_target * 8:
                   break
               opts = []
               for p in feasible_pairs:
                   a, b = p
                   if rem[a] <= 0 or rem[b] <= 0:
                       continue
                   if quotas[p] >= pair_capacity.get(p, 0):
                       continue
                   # Penalize repeatedly using one chain pair, but keep the
                   # hard maximum as the real guard.
                   score = (1.8 * quotas[p]
                            - 0.35 * (rem[a] + rem[b])
                            - 0.6 * (1 if quotas[p] == 0 else 0)
                            - pair_coverage_weight * (1 if quotas[p] == 0 else 0)
                            + random.random() * max(0.01, quota_jitter))
                   opts.append((score, p))
               if not opts:
                   break
               opts.sort(key=lambda x: x[0])
               add_pair(opts[0][1])

           if all(rem[ch] == 0 for ch in chains):
               pc = defaultdict(int, quotas)
               if topology_ok(pc) and sum(pc.values()) == n_target:
                   return pc
       return None

   def candidate_fits(c, selected_candidates, state):
       (_records, per_chain_indices, chain_counts, seq_counts, xy_counts,
        z_counts, pair_counts, used_res, used_ids, centers) = state
       if id(c) in used_ids:
           return False
       a, b = c['a'], c['b']
       ka = (a['chain'], a['resseq']); kb = (b['chain'], b['resseq'])
       if ka in used_res or kb in used_res:
           return False
       ia = key_index.get(ka); ib = key_index.get(kb)
       if ia is None or ib is None:
           return False
       ch_a, ch_b = a['chain'], b['chain']
       if not all(abs(ia - t) >= min_sep for t in per_chain_indices[ch_a]):
           return False
       if not all(abs(ib - t) >= min_sep for t in per_chain_indices[ch_b]):
           return False
       sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
       sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
       xy_key = xy_bin_for_pair(c, box_A, xy_bins)
       z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
       if max_xy_per_bin > 0 and xy_counts[xy_key] + 1 > max_xy_per_bin:
           return False
       if max_z_per_bin > 0 and z_counts[z_key] + 1 > max_z_per_bin:
           return False
       if max_seq_per_chain_bin > 0:
           if seq_counts[(ch_a, sba)] + 1 > max_seq_per_chain_bin:
               return False
           if seq_counts[(ch_b, sbb)] + 1 > max_seq_per_chain_bin:
               return False
       if hard_min_center and min_center_A > 0 and centers:
           center = midpoint_A_for_pair(c, box_A)
           for prev in centers:
               dvec = center - prev
               if box_A:
                   dvec = np.array([mic_disp(dvec[i], box_A[i]) for i in range(3)])
               if float(np.linalg.norm(dvec)) < min_center_A:
                   return False
       return True

   def candidate_score(c, pair_quotas, state, trial):
       (_records, _per_chain_indices, _chain_counts, seq_counts, xy_counts,
        z_counts, _pair_counts, _used_res, _used_ids, centers) = state
       a, b = c['a'], c['b']
       ch_a, ch_b = a['chain'], b['chain']
       sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
       sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
       xy_key = xy_bin_for_pair(c, box_A, xy_bins)
       z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
       z_def = max(0.0, (min_z_per_bin if min_z_per_bin > 0 else target_z) - z_counts[z_key])
       xy_def = max(0.0, target_xy - xy_counts[xy_key])
       seq_def = (max(0.0, target_seq - seq_counts[(ch_a, sba)]) +
                  max(0.0, target_seq - seq_counts[(ch_b, sbb)]))
       z_pen = ((z_counts[z_key] + 1) / max(1e-12, target_z)) ** 2
       xy_pen = ((xy_counts[xy_key] + 1) / max(1e-12, target_xy)) ** 2
       seq_pen = (((seq_counts[(ch_a, sba)] + 1) / max(1e-12, target_seq)) ** 2 +
                  ((seq_counts[(ch_b, sbb)] + 1) / max(1e-12, target_seq)) ** 2)
       dist_pen = (c['dist'] - min_dist) / dist_span
       cluster_pen = 0.0
       if centers and min_center_A > 0:
           center = midpoint_A_for_pair(c, box_A)
           nearest = float('inf')
           for prev in centers:
               dvec = center - prev
               if box_A:
                   dvec = np.array([mic_disp(dvec[i], box_A[i]) for i in range(3)])
               nearest = min(nearest, float(np.linalg.norm(dvec)))
           if nearest < min_center_A:
               cluster_pen = ((min_center_A - nearest) / max(min_center_A, 1e-12)) ** 2
       return (seq_weight * seq_pen + xy_weight * xy_pen + z_weight * z_pen
               + cluster_weight * cluster_pen + distance_weight * dist_pen
               - 1.7 * z_weight * z_def / max(1.0, min_z_per_bin if min_z_per_bin > 0 else target_z)
               - 0.6 * xy_weight * xy_def / max(1.0, target_xy)
               - 0.3 * seq_weight * seq_def / max(1.0, target_seq)
               + random.random() * quota_jitter * (1 + trial))

   def try_same_pair_z_swaps(selected_candidates, pair_quotas):
       if min_z_per_bin <= 0 or z_bins <= 1:
           return selected_candidates
       changed = True
       passes = 0
       while changed and passes < 3:
           changed = False
           passes += 1
           state = rebuild_state(selected_candidates)
           z_counts = state[5]
           under = [z for z in range(z_bins) if z_counts[z] < min_z_per_bin]
           if not under:
               break
           for need_z in under:
               made_swap = False
               # Remove a selected pair from an overfilled z-bin and replace it
               # with an unselected candidate from the same chain pair in need_z.
               donor_indices = []
               for idx, old in enumerate(selected_candidates):
                   old_z = z_bin_for_pair(old, box_A, z_bins, z_frame)
                   if old_z != need_z and z_counts[old_z] > min_z_per_bin:
                       donor_indices.append(idx)
               donor_indices.sort(key=lambda idx: selected_candidates[idx]['dist'], reverse=True)
               for idx in donor_indices:
                   old = selected_candidates[idx]
                   pair = tuple(sorted((old['a']['chain'], old['b']['chain'])))
                   trial_selected = selected_candidates[:idx] + selected_candidates[idx+1:]
                   trial_state = rebuild_state(trial_selected)
                   pool = [c for c in by_pair.get(pair, []) if z_bin_for_pair(c, box_A, z_bins, z_frame) == need_z]
                   pool.sort(key=lambda c: candidate_score(c, pair_quotas, trial_state, passes))
                   for c in pool[:250]:
                       if candidate_fits(c, trial_selected, trial_state):
                           selected_candidates = trial_selected + [c]
                           changed = True
                           made_swap = True
                           break
                   if made_swap:
                       break
       return selected_candidates

   def select_for_pair_quotas(pair_quotas, trial):
       selected_candidates = []
       stuck_rips = defaultdict(int)
       global_rips = 0

       def scored_candidates_for_pair(pair, state, probe_limit=1200):
           pool = by_pair.get(pair, [])
           if trial > 0:
               pool = sorted(pool, key=lambda c: c['dist'] + random.random() * quota_jitter * max(1.0, dist_span))
           scored = []
           checked = 0
           for c in pool:
               checked += 1
               if candidate_fits(c, selected_candidates, state):
                   scored.append((candidate_score(c, pair_quotas, state, trial), c))
                   if len(scored) >= 80:
                       break
               if checked >= probe_limit and scored:
                   break
           scored.sort(key=lambda x: x[0])
           return scored

       def rip_for_blocked_pairs(blocked_pairs, remaining_pairs):
           nonlocal global_rips, selected_candidates
           if not selected_candidates or global_rips >= 160:
               return False
           state_now = rebuild_state(selected_candidates)
           xy_counts = state_now[4]; z_counts = state_now[5]; pair_counts = state_now[6]
           blocked_chains = set()
           for p in blocked_pairs or remaining_pairs:
               blocked_chains.update(p)
           ranked = []
           for idx, old in enumerate(selected_candidates):
               pair = tuple(sorted((old['a']['chain'], old['b']['chain'])))
               z_key = z_bin_for_pair(old, box_A, z_bins, z_frame)
               xy_key = xy_bin_for_pair(old, box_A, xy_bins)
               chain_hit = ((old['a']['chain'] in blocked_chains) +
                            (old['b']['chain'] in blocked_chains))
               over_z = max(0, z_counts[z_key] - max(1, min_z_per_bin))
               over_xy = max(0.0, xy_counts[xy_key] - target_xy)
               repeated_pair = max(0, pair_counts[pair] - 1)
               score = (5.0 * chain_hit + 1.8 * over_z + 0.9 * over_xy
                        + 0.7 * repeated_pair + old['dist'] / max(1e-12, max_dist)
                        + random.random() * 0.05)
               ranked.append((score, idx))
           if not ranked:
               return False
           ranked.sort(reverse=True)
           rip_n = 1 + (global_rips % 4 == 3)
           for _score, idx in sorted(ranked[:rip_n], key=lambda x: x[1], reverse=True):
               if 0 <= idx < len(selected_candidates):
                   del selected_candidates[idx]
           global_rips += 1
           return True

       while len(selected_candidates) < n_target:
           state = rebuild_state(selected_candidates)
           pair_counts = state[6]
           remaining_pairs = [p for p in all_pairs if pair_counts[p] < pair_quotas[p]]
           if not remaining_pairs:
               break
           pair_feasible = []
           zero_pairs = []
           for p in remaining_pairs:
               scored = scored_candidates_for_pair(p, state, probe_limit=900)
               if not scored:
                   zero_pairs.append(p)
               pair_feasible.append((len(scored), len(by_pair.get(p, [])) / max(1, pair_quotas[p]), p, scored))
           if zero_pairs:
               # If a required chain pair has no feasible endpoint under the
               # current selection, repair first; filling an easier pair would
               # normally make the dead end worse.
               if rip_for_blocked_pairs(zero_pairs, remaining_pairs):
                   continue
               break
           pair_feasible.sort(key=lambda x: (x[0], x[1], pair_counts[x[2]] - pair_quotas[x[2]], random.random()))
           progressed = False
           for _n_feas, _scarcity, pair, scored in pair_feasible:
               if scored:
                   scored.sort(key=lambda x: x[0])
                   picked = scored[0][1]
                   picked['_last_score'] = scored[0][0]
                   selected_candidates.append(picked)
                   progressed = True
                   break
               # Local same-pair rip-up: keep the topology quota unchanged, but
               # replace one already selected endpoint pair by a different one.
               if stuck_rips[pair] < 8:
                   same_pair_idx = [i for i, c in enumerate(selected_candidates)
                                    if tuple(sorted((c['a']['chain'], c['b']['chain']))) == pair]
                   if same_pair_idx:
                       state_now = rebuild_state(selected_candidates)
                       z_counts = state_now[5]; xy_counts = state_now[4]
                       same_pair_idx.sort(key=lambda i: (
                           z_counts[z_bin_for_pair(selected_candidates[i], box_A, z_bins, z_frame)],
                           xy_counts[xy_bin_for_pair(selected_candidates[i], box_A, xy_bins)],
                           selected_candidates[i]['dist']), reverse=True)
                       del selected_candidates[same_pair_idx[0]]
                       stuck_rips[pair] += 1
                       progressed = True
                       break
           if not progressed:
               if rip_for_blocked_pairs([], remaining_pairs):
                   continue
               break

       selected_candidates = try_same_pair_z_swaps(selected_candidates, pair_quotas)
       return selected_candidates

   best_complete = None
   best_complete_score = None
   best_partial = None
   best_partial_len = -1

   def matching_pool_complete_selector():
       try:
           import networkx as nx
       except Exception as exc:
           print(f"NetworkX fallback selector is unavailable: {exc}")
           return None

       graph = nx.Graph()
       for c in base_pool:
           ka = (c['a']['chain'], c['a']['resseq'])
           kb = (c['b']['chain'], c['b']['resseq'])
           z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
           z_center_bonus = -abs(z_key - (z_bins - 1) / 2.0) if z_bins > 1 else 0.0
           graph.add_edge(ka, kb, weight=100000.0 - 5.0 * c['dist'] + 8.0 * z_center_bonus + random.random(), c=c)
       if graph.number_of_edges() == 0:
           return None
       raw_matching = nx.algorithms.matching.max_weight_matching(graph, maxcardinality=True, weight='weight')
       matching_edges = [graph.get_edge_data(u, v)['c'] for u, v in raw_matching]
       if len(matching_edges) < n_target:
           print(f"NetworkX fallback matching has only {len(matching_edges)} non-overlapping edges.")
           return None
       print(f"NetworkX fallback matching pool has {len(matching_edges)} non-overlapping candidate edges.")

       def fallback_state(selected):
           chain_counts = defaultdict(int)
           pair_counts = defaultdict(int)
           seq_counts = defaultdict(int)
           xy_counts = defaultdict(int)
           z_counts = defaultdict(int)
           per_chain_indices = defaultdict(list)
           used_res = set()
           for c in selected:
               a, b = c['a'], c['b']
               ka = (a['chain'], a['resseq']); kb = (b['chain'], b['resseq'])
               ch_a, ch_b = a['chain'], b['chain']
               pair = tuple(sorted((ch_a, ch_b)))
               sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
               sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
               xy_key = xy_bin_for_pair(c, box_A, xy_bins)
               z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
               ia = key_index.get(ka); ib = key_index.get(kb)
               chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
               pair_counts[pair] += 1
               seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
               xy_counts[xy_key] += 1; z_counts[z_key] += 1
               used_res.add(ka); used_res.add(kb)
               if ia is not None:
                   per_chain_indices[ch_a].append(ia)
               if ib is not None:
                   per_chain_indices[ch_b].append(ib)
           return chain_counts, pair_counts, seq_counts, xy_counts, z_counts, per_chain_indices, used_res

       def fallback_fits(c, selected, state, relax_spatial=False):
           chain_counts, pair_counts, seq_counts, xy_counts, z_counts, per_chain_indices, used_res = state
           a, b = c['a'], c['b']
           ka = (a['chain'], a['resseq']); kb = (b['chain'], b['resseq'])
           if ka in used_res or kb in used_res:
               return False
           ch_a, ch_b = a['chain'], b['chain']
           if chain_counts[ch_a] >= chain_quotas[ch_a] or chain_counts[ch_b] >= chain_quotas[ch_b]:
               return False
           pair = tuple(sorted((ch_a, ch_b)))
           if max_pair_count > 0 and pair_counts[pair] + 1 > max_pair_count:
               return False
           ia = key_index.get(ka); ib = key_index.get(kb)
           if ia is None or ib is None:
               return False
           if not all(abs(ia - t) >= min_sep for t in per_chain_indices[ch_a]):
               return False
           if not all(abs(ib - t) >= min_sep for t in per_chain_indices[ch_b]):
               return False
           if not relax_spatial:
               sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
               sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
               xy_key = xy_bin_for_pair(c, box_A, xy_bins)
               z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
               if max_xy_per_bin > 0 and xy_counts[xy_key] + 1 > max_xy_per_bin:
                   return False
               if max_z_per_bin > 0 and z_counts[z_key] + 1 > max_z_per_bin:
                   return False
               if max_seq_per_chain_bin > 0:
                   if seq_counts[(ch_a, sba)] + 1 > max_seq_per_chain_bin:
                       return False
                   if seq_counts[(ch_b, sbb)] + 1 > max_seq_per_chain_bin:
                       return False
           return True

       def fallback_score(c, state):
           chain_counts, pair_counts, seq_counts, xy_counts, z_counts, _pci, _used = state
           a, b = c['a'], c['b']
           ch_a, ch_b = a['chain'], b['chain']
           pair = tuple(sorted((ch_a, ch_b)))
           sba = seq_bin_for_atom(a, seq_min, seq_span, seq_bins)
           sbb = seq_bin_for_atom(b, seq_min, seq_span, seq_bins)
           xy_key = xy_bin_for_pair(c, box_A, xy_bins)
           z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
           endpoint_def = ((chain_quotas[ch_a] - chain_counts[ch_a]) +
                           (chain_quotas[ch_b] - chain_counts[ch_b]))
           z_def = max(0.0, (min_z_per_bin if min_z_per_bin > 0 else target_z) - z_counts[z_key])
           xy_def = max(0.0, target_xy - xy_counts[xy_key])
           seq_def = (max(0.0, target_seq - seq_counts[(ch_a, sba)]) +
                      max(0.0, target_seq - seq_counts[(ch_b, sbb)]))
           return (-8.0 * endpoint_def - 5.0 * z_def - 1.4 * xy_def - 0.8 * seq_def
                   + 4.0 * pair_counts[pair] + c['dist'] / max(1.0, max_dist)
                   + random.random() * max(0.01, quota_jitter))

       best = None
       best_len = -1
       edge_pool = list(matching_edges)
       for restart in range(max(4, quota_trials * 2)):
           selected = []
           pool = list(edge_pool)
           if restart:
               random.shuffle(pool)
           while len(selected) < n_target:
               state = fallback_state(selected)
               scored = []
               relax_spatial = restart >= max(8, quota_trials * 3)
               for c in pool:
                   if fallback_fits(c, selected, state, relax_spatial=relax_spatial):
                       scored.append((fallback_score(c, state), c))
               if not scored:
                   break
               scored.sort(key=lambda x: x[0])
               picked = scored[0][1]
               selected.append(picked)
               pool = [c for c in pool if id(c) != id(picked)]

           improved = True
           augment_pass = 0
           while len(selected) < n_target and improved and augment_pass < 30:
               augment_pass += 1
               improved = False
               state = fallback_state(selected)
               chain_counts, pair_counts, _seq_counts, _xy_counts, _z_counts, _pci, _used = state
               deficits = [ch for ch in chains if chain_counts[ch] < chain_quotas[ch]]
               if not deficits:
                   break
               # Direct add if two deficient chains still have a clean edge.
               for c in edge_pool:
                   if len(selected) >= n_target:
                       break
                   ca, cb = c['a']['chain'], c['b']['chain']
                   if ca not in deficits or cb not in deficits:
                       continue
                   state = fallback_state(selected)
                   if fallback_fits(c, selected, state, relax_spatial=True):
                       selected.append(c)
                       improved = True
                       break
               if improved:
                   continue

               # 2-for-1 augment: remove X-Y and add d1-X plus d2-Y.
               state = fallback_state(selected)
               chain_counts = state[0]
               deficits = [ch for ch in chains if chain_counts[ch] < chain_quotas[ch]]
               if len(deficits) < 2:
                   break
               for i in range(len(deficits)):
                   if improved:
                       break
                   for j in range(i + 1, len(deficits)):
                       d1, d2 = deficits[i], deficits[j]
                       donor_order = list(range(len(selected)))
                       random.shuffle(donor_order)
                       for old_idx in donor_order:
                           old = selected[old_idx]
                           x, y = old['a']['chain'], old['b']['chain']
                           if x in (d1, d2) or y in (d1, d2):
                               continue
                           base = selected[:old_idx] + selected[old_idx+1:]
                           for left, right in ((x, y), (y, x)):
                               state1 = fallback_state(base)
                               cand1 = [c for c in edge_pool if {c['a']['chain'], c['b']['chain']} == {d1, left}]
                               cand1.sort(key=lambda c: fallback_score(c, state1))
                               for c1 in cand1[:40]:
                                   if not fallback_fits(c1, base, state1, relax_spatial=True):
                                       continue
                                   base1 = base + [c1]
                                   state2 = fallback_state(base1)
                                   cand2 = [c for c in edge_pool if {c['a']['chain'], c['b']['chain']} == {d2, right}]
                                   cand2.sort(key=lambda c: fallback_score(c, state2))
                                   for c2 in cand2[:40]:
                                       if fallback_fits(c2, base1, state2, relax_spatial=True):
                                           selected = base1 + [c2]
                                           improved = True
                                           break
                                   if improved:
                                       break
                               if improved:
                                   break
                           if improved:
                               break

           state = fallback_state(selected)
           chain_counts, pair_counts, seq_counts, xy_counts, z_counts, _pci, _used = state
           if len(selected) > best_len:
               records, _pci2, cc2, sc2, xc2, zc2, pc2, _ur2, _ui2, _ce2 = rebuild_state(selected)
               best = (selected, records, cc2, sc2, xc2, zc2, pc2, chain_quotas, seq_bins)
               best_len = len(selected)
           complete = (len(selected) == n_target and
                       all(chain_counts[ch] == chain_quotas[ch] for ch in chains) and
                       (max_pair_count <= 0 or all(pair_counts[p] <= max_pair_count for p in all_pairs)) and
                       topology_ok(pair_counts))
           if complete:
               records, _pci2, cc2, sc2, xc2, zc2, pc2, _ur2, _ui2, _ce2 = rebuild_state(selected)
               z_ok = (min_z_per_bin <= 0 or z_bins <= 1 or
                       all(zc2[b] >= min_z_per_bin for b in range(z_bins)))
               if z_ok:
                   print("NetworkX fallback completed all hard topology quotas and z-bin lower bounds.")
               else:
                   print("NetworkX fallback completed hard topology quotas; z-bin lower bounds are reported but treated as soft.")
               return (selected, records, cc2, sc2, xc2, zc2, pc2, chain_quotas, seq_bins)
       if best is not None and best_len >= n_target - 6:
           selected = list(best[0])
           cap_relax = (max_pair_count + 1) if max_pair_count > 0 else n_target
           print(f"NetworkX fallback best partial selected {best_len} / {n_target}; trying emergency cap+1 fill.")
           emergency_guard = 0
           while len(selected) < n_target and emergency_guard < 100:
               emergency_guard += 1
               state = fallback_state(selected)
               chain_counts, pair_counts, _seq_counts, _xy_counts, z_counts, _pci, used_res = state
               deficits = [ch for ch in chains if chain_counts[ch] < chain_quotas[ch]]
               if len(deficits) < 2:
                   break
               picked = None
               scored = []
               for c in base_pool:
                   ca, cb = c['a']['chain'], c['b']['chain']
                   if ca not in deficits or cb not in deficits:
                       continue
                   ka = (c['a']['chain'], c['a']['resseq'])
                   kb = (c['b']['chain'], c['b']['resseq'])
                   if ka in used_res or kb in used_res:
                       continue
                   pair = tuple(sorted((ca, cb)))
                   if pair_counts[pair] + 1 > cap_relax:
                       continue
                   z_key = z_bin_for_pair(c, box_A, z_bins, z_frame)
                   z_def = max(0, (min_z_per_bin if min_z_per_bin > 0 else target_z) - z_counts[z_key])
                   scored.append((-z_def + c['dist'] / max(1.0, max_dist), c))
               if scored:
                   scored.sort(key=lambda x: x[0])
                   picked = scored[0][1]
               else:
                   break
               selected.append(picked)
           state = fallback_state(selected)
           chain_counts, pair_counts, seq_counts, xy_counts, z_counts, _pci, _used = state
           complete = (len(selected) == n_target and
                       all(chain_counts[ch] == chain_quotas[ch] for ch in chains))
           if complete:
               if max_pair_count > 0 and max(pair_counts.values() or [0]) > max_pair_count:
                   print(f"Emergency fill used pair-count cap relaxation: requested {max_pair_count}, actual max {max(pair_counts.values())}.")
               records, _pci2, cc2, sc2, xc2, zc2, pc2, _ur2, _ui2, _ce2 = rebuild_state(selected)
               return (selected, records, cc2, sc2, xc2, zc2, pc2, chain_quotas, seq_bins)
       if best is not None:
           print(f"NetworkX fallback best partial selected {best_len} / {n_target}.")
       return best

   enable_strict_selector = os.environ.get('XLINK_ENABLE_STRICT_TOPOLOGY_SELECTOR', '1') == '1'
   if enable_strict_selector:
       for trial in range(max(1, quota_trials)):
           pair_quotas = generate_pair_quotas()
           if pair_quotas is None:
               continue
           selected_candidates = select_for_pair_quotas(pair_quotas, trial)
           records, _pci, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, _used_res, _used_ids, _centers = rebuild_state(selected_candidates)
           if len(selected_candidates) > best_partial_len:
               best_partial_len = len(selected_candidates)
               best_partial = (selected_candidates, records, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, chain_quotas, seq_bins)
           z_ok = (min_z_per_bin <= 0 or z_bins <= 1 or
                   all(z_counts[b] >= min_z_per_bin for b in range(z_bins)))
           quota_ok = (len(selected_candidates) == n_target and
                       all(chain_counts[ch] == chain_quotas[ch] for ch in chains) and
                       all(pair_counts[p] == pair_quotas[p] for p in all_pairs) and
                       topology_ok(pair_counts) and z_ok)
           if quota_ok:
               score = selection_balance_score(records, chain_counts, seq_counts, xy_counts, pair_counts,
                                               chains, seq_bins, xy_bins, chain_quotas, z_counts, z_bins)
               if best_complete_score is None or score < best_complete_score:
                   best_complete_score = score
                   best_complete = (selected_candidates, records, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, chain_quotas, seq_bins)
   else:
       print("Strict topology-quota selector is disabled by default; using matching-pool augmenting selector.")

   chosen = best_complete if best_complete is not None else None
   if chosen is None:
       if os.environ.get('XLINK_ENABLE_MATCHING_FALLBACK', '0') == '1':
           print("Trying NetworkX matching-pool augmenting selector.")
           chosen = matching_pool_complete_selector()
       else:
           print("NetworkX matching-pool fallback is disabled by default.")
   if chosen is None:
       if best_partial is not None:
           selected_candidates, records, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, chain_quotas, seq_bins = best_partial
           write_selection_report(records, chain_counts, seq_counts, xy_counts, pair_counts,
                                  chains, seq_bins, xy_bins, chain_quotas, z_counts, z_bins)
           print(f"Topology-quota selector did not find a complete solution after {quota_trials} trials; best partial selected {len(selected_candidates)} / {n_target}.")
           print("The best partial solution is reported for diagnosis, but it is not accepted.")
       else:
           write_selection_report([], defaultdict(int), defaultdict(int), defaultdict(int), defaultdict(int),
                                  chains, seq_bins, xy_bins, chain_quotas, defaultdict(int), z_bins)
           print(f"Topology-quota selector did not find any partial solution after {quota_trials} trials.")
       print("Refusing to fall back to a quota-breaking fast selector.")
       raise SystemExit(2)

   selected_candidates, records, chain_counts, seq_counts, xy_counts, z_counts, pair_counts, chain_quotas, seq_bins = chosen
   write_selection_report(records, chain_counts, seq_counts, xy_counts, pair_counts,
                          chains, seq_bins, xy_bins, chain_quotas, z_counts, z_bins)
   if best_complete is None:
       print(f"Topology-quota selector did not find a complete solution after {quota_trials} trials; best partial selected {len(selected_candidates)} / {n_target}.")
       print("The best partial solution did not satisfy all endpoint, chain-pair, z-bin, xy-bin, and sequence-bin constraints.")
       print("Refusing to fall back to a quota-breaking fast selector.")
       raise SystemExit(2)
   print(f"Topology-quota selector accepted a complete solution after {quota_trials} trials.")
   return [(c['a'], c['b'], c['dist']) for c in selected_candidates]

def balanced_nonoverlap_with_minsep(candidates, n_target, resorder_keys, min_sep, box_A,
                                    seq_bin_size=30, xy_bins=4, candidate_pool=0,
                                    chain_weight=5.0, seq_weight=3.0, xy_weight=2.0,
                                    pair_weight=1.5, cluster_weight=6.0,
                                    distance_weight=0.5, min_center_A=4.0):
   key_index = {k:i for i,k in enumerate(resorder_keys)}
   chains = sorted({k[0] for k in resorder_keys if k[0]})
   resseq_vals = [resseq_int(k[1]) for k in resorder_keys if resseq_int(k[1]) > 0]
   seq_min = min(resseq_vals) if resseq_vals else 1
   seq_max = max(resseq_vals) if resseq_vals else seq_bin_size
   seq_span = max(1, seq_max - seq_min)
   seq_bins = max(1, int(math.ceil((seq_span + 1) / float(seq_bin_size))))
   target_chain = (2.0 * n_target / max(1, len(chains)))
   target_seq = (2.0 * n_target / max(1, len(chains) * seq_bins))
   n_pairs_possible = max(1, len(chains) * (len(chains) - 1) / 2.0)
   target_pair = n_target / n_pairs_possible
   target_xy = n_target / float(max(1, xy_bins * xy_bins))
   max_dist = max((c['dist'] for c in candidates), default=1.0)
   min_dist = min((c['dist'] for c in candidates), default=0.0)
   dist_span = max(1e-12, max_dist - min_dist)
   active = candidates[:candidate_pool] if candidate_pool and candidate_pool > 0 else list(candidates)

   selected = []
   selected_records = []
   per_chain_indices = defaultdict(list)
   chain_counts = defaultdict(int)
   seq_counts = defaultdict(int)
   xy_counts = defaultdict(int)
   pair_counts = defaultdict(int)
   used_res = set()
   centers = []

   while len(selected) < n_target:
       best_i = None
       best_score = None
       for idx, c in enumerate(active):
           ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
           if ka in used_res or kb in used_res:
               continue
           ia = key_index.get(ka); ib = key_index.get(kb)
           if ia is None or ib is None:
               continue
           if not all(abs(ia - t) >= min_sep for t in per_chain_indices[c['a']['chain']]):
               continue
           if not all(abs(ib - t) >= min_sep for t in per_chain_indices[c['b']['chain']]):
               continue

           ch_a, ch_b = c['a']['chain'], c['b']['chain']
           pair_key = tuple(sorted((ch_a, ch_b)))
           sba = seq_bin_for_atom(c['a'], seq_min, seq_span, seq_bins)
           sbb = seq_bin_for_atom(c['b'], seq_min, seq_span, seq_bins)
           xy_key = xy_bin_for_pair(c, box_A, xy_bins)
           center = midpoint_A_for_pair(c, box_A)

           chain_pen = ((chain_counts[ch_a] + 1) / target_chain) ** 2 + ((chain_counts[ch_b] + 1) / target_chain) ** 2
           seq_pen = ((seq_counts[(ch_a, sba)] + 1) / target_seq) ** 2 + ((seq_counts[(ch_b, sbb)] + 1) / target_seq) ** 2
           xy_pen = ((xy_counts[xy_key] + 1) / target_xy) ** 2
           pair_pen = ((pair_counts[pair_key] + 1) / target_pair) ** 2
           dist_pen = (c['dist'] - min_dist) / dist_span

           cluster_pen = 0.0
           if centers:
               nearest = float('inf')
               for prev in centers:
                   dvec = center - prev
                   if box_A:
                       dvec = np.array([mic_disp(dvec[i], box_A[i]) for i in range(3)])
                   nearest = min(nearest, float(np.linalg.norm(dvec)))
               if nearest < min_center_A:
                   cluster_pen = ((min_center_A - nearest) / max(min_center_A, 1e-12)) ** 2

           score = (chain_weight * chain_pen + seq_weight * seq_pen + xy_weight * xy_pen
                    + pair_weight * pair_pen + cluster_weight * cluster_pen
                    + distance_weight * dist_pen + random.random() * 1e-9)
           if best_score is None or score < best_score:
               best_score = score
               best_i = idx

       if best_i is None:
           break

       c = active.pop(best_i)
       ka = (c['a']['chain'], c['a']['resseq']); kb = (c['b']['chain'], c['b']['resseq'])
       ia = key_index[ka]; ib = key_index[kb]
       ch_a, ch_b = c['a']['chain'], c['b']['chain']
       pair_key = tuple(sorted((ch_a, ch_b)))
       sba = seq_bin_for_atom(c['a'], seq_min, seq_span, seq_bins)
       sbb = seq_bin_for_atom(c['b'], seq_min, seq_span, seq_bins)
       xy_key = xy_bin_for_pair(c, box_A, xy_bins)
       center = midpoint_A_for_pair(c, box_A)

       selected.append((c['a'], c['b'], c['dist']))
       selected_records.append({
           'rank': len(selected), 'chain_a': ch_a, 'resseq_a': c['a']['resseq'],
           'chain_b': ch_b, 'resseq_b': c['b']['resseq'], 'dist_A': c['dist'],
           'seq_bin_a': sba, 'seq_bin_b': sbb, 'xy_bin_x': xy_key[0], 'xy_bin_y': xy_key[1],
           'center_x_A': center[0], 'center_y_A': center[1], 'center_z_A': center[2],
           'score': best_score
       })
       used_res.add(ka); used_res.add(kb)
       per_chain_indices[ch_a].append(ia); per_chain_indices[ch_b].append(ib)
       chain_counts[ch_a] += 1; chain_counts[ch_b] += 1
       seq_counts[(ch_a, sba)] += 1; seq_counts[(ch_b, sbb)] += 1
       xy_counts[xy_key] += 1
       pair_counts[pair_key] += 1
       centers.append(center)

   write_selection_report(selected_records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins)
   return selected

def write_selection_report(records, chain_counts, seq_counts, xy_counts, pair_counts, chains, seq_bins, xy_bins, chain_quotas=None, z_counts=None, z_bins=0, endpoint_z_counts=None):
   with open('xlink_selection_report.csv', 'w', newline='') as f:
       if records:
           fields = ['rank','chain_a','resseq_a','chain_b','resseq_b','dist_A','seq_bin_a','seq_bin_b',
                     'xy_bin_x','xy_bin_y','z_bin','endpoint_z_bin_a','endpoint_z_bin_b',
                     'center_x_A','center_y_A','center_z_A','score']
           w = csv.DictWriter(f, fieldnames=fields)
           w.writeheader()
           for r in records:
               w.writerow(r)
   with open('xlink_balance_summary.csv', 'w', newline='') as f:
       w = csv.writer(f)
       w.writerow(['metric','key','count'])
       for ch in chains:
           w.writerow(['chain_segments', ch, chain_counts[ch]])
       if chain_quotas:
           for ch in chains:
               w.writerow(['chain_endpoint_quota', ch, chain_quotas[ch]])
       for ch in chains:
           for b in range(seq_bins):
               w.writerow(['chain_sequence_bin', f"{ch}:{b}", seq_counts[(ch,b)]])
       for ix in range(xy_bins):
           for iy in range(xy_bins):
               w.writerow(['xy_bin', f"{ix}:{iy}", xy_counts[(ix,iy)]])
       if z_counts is not None and z_bins and z_bins > 1:
           for iz in range(z_bins):
               w.writerow(['z_bin', str(iz), z_counts[iz]])
       if endpoint_z_counts is not None and z_bins and z_bins > 1:
           for iz in range(z_bins):
               w.writerow(['endpoint_z_bin', str(iz), endpoint_z_counts[iz]])
       positive_pairs = 0
       partner_degree = {ch: 0 for ch in chains}
       for i, a in enumerate(chains):
           for b in chains[i+1:]:
               pair = (a, b)
               count = pair_counts[pair]
               w.writerow(['chain_pair', '-'.join(pair), count])
               if count > 0:
                   positive_pairs += 1
                   partner_degree[a] += 1
                   partner_degree[b] += 1
       w.writerow(['chain_pair_coverage', 'positive_pairs', positive_pairs])
       w.writerow(['chain_pair_coverage', 'possible_pairs', len(chains) * (len(chains) - 1) // 2])
       for ch in chains:
           w.writerow(['chain_partner_degree', ch, partner_degree[ch]])

# ---------- renaming helpers ----------
def check_rename_status(atoms_list, res_key, desired_resname, change_map):
   ch, rs = res_key
   found = [a for a in atoms_list if a['chain']==ch and a['resseq']==rs]
   if not found:
       return 'no_residue', f"Residue {res_key} not found"
   current_resname = found[0]['resname']
   if current_resname != desired_resname and current_resname in ('2CU','2CD'):
       return 'conflict', f"Residue {res_key} already renamed to {current_resname}"
   missing_atoms = []
   for oldname in change_map.keys():
       if not any(a['atomname']==oldname for a in found):
           missing_atoms.append(oldname)
   if missing_atoms:
       return 'missing_atom', f"Residue {res_key} missing atoms {missing_atoms}"
   if current_resname == desired_resname:
       return 'already_same', f"Residue {res_key} already {desired_resname}"
   return 'ok', f"Residue {res_key} can be renamed to {desired_resname}"

def apply_rename(atoms_list, res_key, desired_resname, change_map):
   ch, rs = res_key
   msgs = []
   for a in atoms_list:
       if a['chain']==ch and a['resseq']==rs:
           if a['resname'] != desired_resname:
               a['resname'] = desired_resname
           if a['atomname'] in change_map:
               oldan = a['atomname']; a['atomname'] = change_map[oldan]
               msgs.append(f"{oldan}->{change_map[oldan]}")
   if not msgs:
       return f"No atom renames needed for {res_key}"
   return ";".join(msgs)

def write_pdb_with_conect(fname, atoms_list, conect_map, cryst):
   with open(fname,'w') as f:
       if cryst:
           a,b,c = cryst
           f.write(f"CRYST1{a:9.3f}{b:9.3f}{c:9.3f}  90.00  90.00  90.00 P 1           1\n")
       f.write("MODEL        1\n")
       for a in atoms_list:
           s = a['new_serial']
           name = str(a['atomname'])[:4]
           resn = str(a['resname']).strip()
           chain = (a['chain'] or ' ')[:1]
           try:
               rint = int(re.search(r'-?\d+', str(a['resseq'])).group(0))
           except:
               rint = 0
           x, y, z = a['x'], a['y'], a['z']
       
           # 兼容 3 字符和 4 字符残基名
           if len(resn) <= 3:
               # 常规 PDB 风格：resname 3字符，后面留1格再写 chain
               f.write("ATOM  %5d %4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n" %
                       (s, name, resn, chain, rint, x, y, z))
           else:
               # 扩展格式：resname 4字符，紧接 chain
               resn = resn[:4]
               f.write("ATOM  %5d %4s %4s%1s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n" %
                       (s, name, resn, chain, rint, x, y, z))
       f.write("ENDMDL\n")
       f.write("REMARK   --- CONECT follows ---\n")
       for na in sorted(conect_map.keys()):
           neighs = sorted(conect_map[na])
           if not neighs: continue
           line = "CONECT%5d" % na
           for nb in neighs: line += "%5d" % nb
           f.write(line + "\n")

def _parse_pdb_box_A(lines):
   for ln in lines:
       if ln.startswith('CRYST1'):
           try:
               return np.array([float(ln[6:15]), float(ln[15:24]), float(ln[24:33])], dtype=float)
           except Exception:
               return None
   return None

def reimage_crosslink_endpoints_for_pdb2gmx(in_pdb, out_pdb, insertion_csv, pbc_dimensions='xyz'):
   """Write a pdb2gmx-facing PDB where expected specbond atoms are direct-space neighbors."""
   lines = open(in_pdb, encoding='utf-8', errors='replace').read().splitlines(True)
   box_A = _parse_pdb_box_A(lines)
   if box_A is None or np.any(box_A <= 0):
       raise RuntimeError(f"Cannot reimage {in_pdb}: missing/invalid CRYST1 box")
   pbc_dimensions = normalize_pbc_dimensions(pbc_dimensions)

   atom_line_by_serial = {}
   coord_by_serial = {}
   for idx, ln in enumerate(lines):
       if not ln.startswith(('ATOM  ', 'HETATM')):
           continue
       try:
           serial = int(ln[6:11])
           xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=float)
       except Exception:
           continue
       atom_line_by_serial[serial] = idx
       coord_by_serial[serial] = xyz

   moved = 0
   with open(insertion_csv, newline='') as fh:
       reader = csv.DictReader(fh)
       for row in reader:
           try:
               ep = int(row['new_serial'])
               tgt = int(row['target_new_serial'])
           except Exception:
               continue
           if ep not in coord_by_serial or tgt not in coord_by_serial or ep not in atom_line_by_serial:
               continue
           delta = coord_by_serial[ep] - coord_by_serial[tgt]
           delta_mic = mic_vec(delta, box_A, pbc_dimensions)
           new_xyz = coord_by_serial[tgt] + delta_mic
           idx = atom_line_by_serial[ep]
           old = lines[idx].rstrip('\n')
           lines[idx] = f"{old[:30]}{new_xyz[0]:8.3f}{new_xyz[1]:8.3f}{new_xyz[2]:8.3f}{old[54:]}\n"
           coord_by_serial[ep] = new_xyz
           moved += 1

   with open(out_pdb, 'w', encoding='utf-8') as fh:
       fh.writelines(lines)
   print(f"Wrote {out_pdb} with {moved} reimaged crosslink endpoints for pdb2gmx specbond matching using {pbc_dimensions} PBC.")

# ---------- main ----------
def main():
   ap = argparse.ArgumentParser()
   ap.add_argument('--main', required=True, help='main pdb with CRYST1 and CONECT')
   ap.add_argument('--template', required=True, help='2C template pdb with C01..C04 and N3,N4')
   ap.add_argument('--out', default='out_with_2C.pdb')
   ap.add_argument('--n_links', type=int, default=66)
   ap.add_argument('--min_A', type=float, default=17.0, help='Å')
   ap.add_argument('--max_A', type=float, default=25.0, help='Å')
   ap.add_argument('--pbc_dimensions', choices=('xyz','xy'), default='xyz',
                   help='PBC dimensions used for crosslink candidate distances and endpoint reimaging; xy preserves a 2D membrane by forbidding z-boundary crosslinks')
   ap.add_argument('--min_sep', type=int, default=4)
   ap.add_argument('--threshold_nm', type=float, default=0.01, help='nm for final check and endpoint placement')
   ap.add_argument('--specbond_margin', type=float, default=0.01, help='nm to write into specbond suggestions')
   ap.add_argument('--seed', type=int, default=42)
   ap.add_argument('--selection', choices=('balanced','distance'), default='balanced',
                   help='balanced spreads crosslinks across chains, sequence bins, xy bins, and chain pairs; distance keeps the old shortest-pair greedy behavior')
   ap.add_argument('--seq_bin_size', type=int, default=30, help='Residue-index bin size used by balanced selection')
   ap.add_argument('--xy_bins', type=int, default=4, help='Number of x/y grid bins per dimension used by balanced selection')
   ap.add_argument('--z_bins', type=int, default=1, help='Number of z bins used by balanced selection')
   ap.add_argument('--balance_pool', type=int, default=5000, help='Limit balanced selection to the first N distance-sorted candidates; 0 uses all candidates')
   ap.add_argument('--min_center_A', type=float, default=4.0, help='Soft minimum spacing between selected crosslink centers in Angstrom')
   ap.add_argument('--chain_weight', type=float, default=5.0)
   ap.add_argument('--seq_weight', type=float, default=3.0)
   ap.add_argument('--xy_weight', type=float, default=2.0)
   ap.add_argument('--z_weight', type=float, default=2.0)
   ap.add_argument('--pair_weight', type=float, default=1.5)
   ap.add_argument('--cluster_weight', type=float, default=6.0)
   ap.add_argument('--distance_weight', type=float, default=0.5)
   ap.add_argument('--hard_chain_quota', action='store_true',
                   help='Strictly enforce per-chain endpoint quotas in balanced selection')
   ap.add_argument('--quota_trials', type=int, default=40,
                   help='Number of randomized hard-quota selection attempts')
   ap.add_argument('--quota_jitter', type=float, default=0.25,
                   help='Random score jitter used by hard-quota selection attempts')
   ap.add_argument('--max_pair_count', type=int, default=0,
                   help='Hard upper limit for crosslinks between any chain pair; 0 disables')
   ap.add_argument('--max_xy_per_bin', type=int, default=0,
                   help='Hard upper limit for selected crosslink centers in each xy bin; 0 disables')
   ap.add_argument('--max_z_per_bin', type=int, default=0,
                   help='Hard upper limit for selected crosslink centers in each z bin; 0 disables')
   ap.add_argument('--min_z_per_bin', type=int, default=0,
                   help='Minimum selected crosslink centers required in every membrane-relative z bin')
   ap.add_argument('--z_lower_quantile', type=float, default=0.02)
   ap.add_argument('--z_upper_quantile', type=float, default=0.98)
   ap.add_argument('--min_pair_coverage', type=int, default=0,
                   help='Minimum number of positive chain pairs required in a complete solution')
   ap.add_argument('--min_partner_degree', type=int, default=0,
                   help='Minimum number of distinct partner chains required for every chain')
   ap.add_argument('--pair_coverage_weight', type=float, default=0.0,
                   help='Score bonus for selecting a previously unused chain pair')
   ap.add_argument('--max_seq_per_chain_bin', type=int, default=0,
                   help='Hard upper limit for selected endpoints in each chain/sequence bin; 0 disables')
   ap.add_argument('--hard_min_center', action='store_true',
                   help='Treat --min_center_A as a hard minimum spacing between selected crosslink centers')
   ap.add_argument('--no_gmx_post', action='store_true', help='Only write crosslinked PDB and topology reports; skip gmx insert/select/trjconv/pdb2gmx post-processing')
   args = ap.parse_args()
   args.pbc_dimensions = normalize_pbc_dimensions(args.pbc_dimensions)

   random.seed(args.seed)

   atoms, conect, cryst_A = parse_pdb_atoms_and_conect(args.main)
   if not atoms:
       print("No atoms parsed from main pdb. Exiting."); return
   serial_map, resmap, resorder_keys = build_maps(atoms)
   box_A = cryst_A
   box_nm = (box_A[0]/10.0, box_A[1]/10.0, box_A[2]/10.0) if box_A else None

   templ_atoms, templ_conect, _ = parse_pdb_atoms_and_conect(args.template)
   templ_by_name = {a['atomname']:a for a in templ_atoms}
   for nm in ('C01','C02','C03','C04','N3','N4'):
       if nm not in templ_by_name:
           print(f"Template missing atom {nm}; abort."); return

   # find 2R candidates
   n2_list = find_2R_N2_atoms(resmap, resorder_keys)
   print(f"Found {len(n2_list)} eligible 2R residues.")
   if len(n2_list) < 2:
       print("Too few candidates; exit."); return
   z_frame = infer_membrane_z_frame(n2_list, box_A, args.z_lower_quantile, args.z_upper_quantile)
   if z_frame is not None:
       start, z_low, z_high, z_period = z_frame
       print(f"Membrane-relative z frame: start={start:.3f} A, low={z_low:.3f} A, high={z_high:.3f} A, thickness={z_high-z_low:.3f} A")

   if 2 * args.n_links > len(n2_list):
       raise SystemExit(
           f"Infeasible crosslink request: {args.n_links} links need {2 * args.n_links} distinct endpoints, "
           f"but only {len(n2_list)} eligible 2R residues exist.")
   if args.max_xy_per_bin > 0:
       xy_capacity = args.xy_bins * args.xy_bins * args.max_xy_per_bin
       if args.n_links > xy_capacity:
           raise SystemExit(
               f"Infeasible xy-bin constraint: {args.n_links} links exceed the total capacity "
               f"{args.xy_bins}x{args.xy_bins}x{args.max_xy_per_bin}={xy_capacity}.")
   if args.max_z_per_bin > 0:
       z_capacity = args.z_bins * args.max_z_per_bin
       if args.n_links > z_capacity:
           raise SystemExit(
               f"Infeasible z-bin constraint: {args.n_links} links exceed the total capacity "
               f"{args.z_bins}x{args.max_z_per_bin}={z_capacity}.")
   if args.min_z_per_bin > 0 and args.z_bins * args.min_z_per_bin > args.n_links:
       raise SystemExit(
           f"Infeasible minimum z-bin constraint: {args.z_bins}x{args.min_z_per_bin} "
           f"exceeds {args.n_links} links.")
   if args.hard_chain_quota:
       chains = sorted({a['chain'] for a in n2_list})
       quotas = balanced_chain_endpoint_quotas(chains, args.n_links)
       key_index = {k:i for i,k in enumerate(resorder_keys)}
       eligible_indices = defaultdict(list)
       for atom in n2_list:
           eligible_indices[atom['chain']].append(key_index[(atom['chain'], atom['resseq'])])
       for chain in chains:
           capacity = 0
           last_selected = None
           for idx in sorted(eligible_indices[chain]):
               if last_selected is None or idx - last_selected >= args.min_sep:
                   capacity += 1
                   last_selected = idx
           if quotas[chain] > capacity:
               raise SystemExit(
                   f"Infeasible chain quota: chain {chain!r} needs {quotas[chain]} endpoints, "
                   f"but min_sep={args.min_sep} permits at most {capacity} among its eligible sites.")

   print(f"Crosslink candidate PBC dimensions: {args.pbc_dimensions}")
   candidates = build_candidate_pairs(n2_list, box_A, args.min_A, args.max_A, args.balance_pool, args.pbc_dimensions)
   print(f"Candidate pairs in window: {len(candidates)}")
   if not candidates:
       print("No candidate pairs in distance window; exit."); return

   if args.selection == 'balanced':
       if args.hard_chain_quota:
           topology_selector = os.environ.get('XLINK_TOPOLOGY_SELECTOR', 'chain_driven').strip().lower().replace('-', '_')
           print(f"Topology selector: {topology_selector}")
           if topology_selector == 'pair_quota':
               selected_pairs = experimental_pair_quota_balanced_nonoverlap_with_minsep(
                   candidates, args.n_links, resorder_keys, args.min_sep, box_A,
                   seq_bin_size=args.seq_bin_size, xy_bins=args.xy_bins, z_bins=args.z_bins, candidate_pool=args.balance_pool,
                   chain_weight=args.chain_weight, seq_weight=args.seq_weight, xy_weight=args.xy_weight,
                   z_weight=args.z_weight,
                   pair_weight=args.pair_weight, cluster_weight=args.cluster_weight,
                   distance_weight=args.distance_weight, min_center_A=args.min_center_A,
                   quota_trials=args.quota_trials, quota_jitter=args.quota_jitter,
                   max_pair_count=args.max_pair_count, max_xy_per_bin=args.max_xy_per_bin,
                   max_z_per_bin=args.max_z_per_bin, max_seq_per_chain_bin=args.max_seq_per_chain_bin,
                   hard_min_center=args.hard_min_center, z_frame=z_frame,
                   min_pair_coverage=args.min_pair_coverage, min_partner_degree=args.min_partner_degree,
                   min_z_per_bin=args.min_z_per_bin, pair_coverage_weight=args.pair_coverage_weight)
           elif topology_selector == 'chain_driven':
               selected_pairs = hard_quota_chain_driven_balanced_nonoverlap_with_minsep(
                   candidates, args.n_links, resorder_keys, args.min_sep, box_A,
                   seq_bin_size=args.seq_bin_size, xy_bins=args.xy_bins, z_bins=args.z_bins, candidate_pool=args.balance_pool,
                   chain_weight=args.chain_weight, seq_weight=args.seq_weight, xy_weight=args.xy_weight,
                   z_weight=args.z_weight,
                   pair_weight=args.pair_weight, cluster_weight=args.cluster_weight,
                   distance_weight=args.distance_weight, min_center_A=args.min_center_A,
                   quota_trials=args.quota_trials, quota_jitter=args.quota_jitter,
                   max_pair_count=args.max_pair_count, max_xy_per_bin=args.max_xy_per_bin,
                   max_z_per_bin=args.max_z_per_bin, max_seq_per_chain_bin=args.max_seq_per_chain_bin,
                   hard_min_center=args.hard_min_center, z_frame=z_frame,
                   min_pair_coverage=args.min_pair_coverage, min_partner_degree=args.min_partner_degree,
                   min_z_per_bin=args.min_z_per_bin, pair_coverage_weight=args.pair_coverage_weight)
           else:
               raise SystemExit(
                   "Unknown XLINK_TOPOLOGY_SELECTOR={!r}; use 'chain_driven' or 'pair_quota'.".format(
                       topology_selector))
       else:
           selected_pairs = balanced_nonoverlap_with_minsep(
               candidates, args.n_links, resorder_keys, args.min_sep, box_A,
               seq_bin_size=args.seq_bin_size, xy_bins=args.xy_bins, candidate_pool=args.balance_pool,
               chain_weight=args.chain_weight, seq_weight=args.seq_weight, xy_weight=args.xy_weight,
               pair_weight=args.pair_weight, cluster_weight=args.cluster_weight,
               distance_weight=args.distance_weight, min_center_A=args.min_center_A)
       print(f"Selected {len(selected_pairs)} balanced pairs with min_sep={args.min_sep}, seq_bin_size={args.seq_bin_size}, xy_bins={args.xy_bins}")
       if args.hard_chain_quota:
           print("Hard per-chain endpoint quota was requested; verify actual counts in xlink_balance_summary.csv.")
       print("Wrote: xlink_selection_report.csv, xlink_balance_summary.csv")
   else:
       selected_pairs = greedy_nonoverlap_with_minsep(candidates, args.n_links, resorder_keys, args.min_sep)
       print(f"Selected {len(selected_pairs)} distance-greedy pairs with min_sep={args.min_sep}")

   if len(selected_pairs) < args.n_links:
       print(f"ERROR: selected only {len(selected_pairs)} crosslink pairs, requested {args.n_links}.")
       print("Refusing to continue with a partially crosslinked membrane.")
       raise SystemExit(2)
   if args.hard_chain_quota:
       chains = sorted({a['chain'] for a in n2_list})
       quotas = balanced_chain_endpoint_quotas(chains, args.n_links)
       actual = defaultdict(int)
       for a_atom, b_atom, _dist in selected_pairs:
           actual[a_atom['chain']] += 1
           actual[b_atom['chain']] += 1
       bad = [(ch, actual[ch], quotas[ch]) for ch in chains if actual[ch] != quotas[ch]]
       if bad:
           print("ERROR: selected pairs violate hard per-chain endpoint quotas.")
           for ch, got, need in bad:
               print(f"  chain {ch}: got {got}, required {need}")
           print("Refusing to continue with a topology-imbalanced crosslinked membrane.")
           raise SystemExit(2)

   key_index = {k:i for i,k in enumerate(resorder_keys)}
   def find_atom_in_res(res_key, atomname):
       for a in resmap.get(res_key, []):
           if a['atomname'] == atomname: return a
       return None

   precomputed = []
   failed_align = []
   for (a_atom, b_atom, dist) in selected_pairs:
       kA = (a_atom['chain'], a_atom['resseq']); kB = (b_atom['chain'], b_atom['resseq'])
       ia = key_index.get(kA); ib = key_index.get(kB)
       if ia-1 < 0 or ia+1 >= len(resorder_keys) or ib-1 < 0 or ib+1 >= len(resorder_keys):
           failed_align.append((kA,kB,'MISSING_NEIGH_INDEX')); continue
       prevA = resorder_keys[ia-1]; nextA = resorder_keys[ia+1]
       prevB = resorder_keys[ib-1]; nextB = resorder_keys[ib+1]
       if resmap[prevA][0]['resname']!='2R' or resmap[nextA][0]['resname']!='2R'           or resmap[prevB][0]['resname']!='2R' or resmap[nextB][0]['resname']!='2R':
           failed_align.append((kA,kB,'NEIGH_NOT_2R')); continue
       # use prev.C2 and next.C1
       A_prev_C2 = find_atom_in_res(prevA, 'C2'); A_next_C1 = find_atom_in_res(nextA, 'C1')
       B_prev_C2 = find_atom_in_res(prevB, 'C2'); B_next_C1 = find_atom_in_res(nextB, 'C1')
       NA = find_atom_in_res(kA, 'N2'); NB = find_atom_in_res(kB, 'N2')
       if not (A_prev_C2 and A_next_C1 and B_prev_C2 and B_next_C1 and NA and NB):
           failed_align.append((kA,kB,'MISSING_REQUIRED_ATOMS')); continue
       NA_A = (NA['x'],NA['y'],NA['z']); NB_A = (NB['x'],NB['y'],NB['z'])
       dvec = vec_mic(NA_A, NB_A, box_A)
       midA = (np.array(NA_A) + np.array(NA_A) + np.array(dvec))/2.0
       precomputed.append({
           'pair': (kA, kB),
           'NA': NA, 'NB': NB,
           'prevA_key': prevA, 'nextA_key': nextA, 'prevB_key': prevB, 'nextB_key': nextB,
           'A_prev_C2': A_prev_C2, 'A_next_C1': A_next_C1,
           'B_prev_C2': B_prev_C2, 'B_next_C1': B_next_C1,
           'midpoint_A': midA,
           'v_target_A': dvec,
           'dist': dist
       })
   if failed_align:
       with open('failed_alignments.txt','w') as ff:
           for it in failed_align: ff.write(str(it)+"\n")
       print(f"{len(failed_align)} precompute failures -> failed_alignments.txt")

   if not precomputed:
       print("No valid precomputed pairs; exit."); return

   # prepare insertion
   current_atoms = [a.copy() for a in atoms]
   removed_serials = set()
   insertions = []
   log_lines = []
   spec_lines = []
   tN3 = np.array([templ_by_name['N3']['x'],templ_by_name['N3']['y'],templ_by_name['N3']['z']]) / 10.0
   tN4 = np.array([templ_by_name['N4']['x'],templ_by_name['N4']['y'],templ_by_name['N4']['z']]) / 10.0
   mid_temp = (tN3 + tN4) / 2.0
   v_temp = tN4 - tN3
   templ_old_serials = [ta['serial'] for ta in templ_atoms]

   def resnum_int(resstr):
       m = re.search(r'(-?\d+)', str(resstr))
       return int(m.group(1)) if m else 0
   max_resnum = max([resnum_int(k[1]) for k in resorder_keys]) if resorder_keys else 0
   next_new_resnum = max_resnum + 1

   to_process = precomputed[:args.n_links]
   iterator = tqdm(to_process, desc="Inserting links") if TQDM else to_process

   # DESIRED distance (nm) to place endpoints from their target
   DESIRED_D_NM = args.threshold_nm

   for pc in iterator:
       kA, kB = pc['pair']
       # rename prev->2CU (C2->C0Y), next->2CD (C1->C0X)
       rename_requests = [
           (pc['prevA_key'], '2CU', {'C2':'C0Y'}),
           (pc['nextA_key'], '2CD', {'C1':'C0X'}),
           (pc['prevB_key'], '2CU', {'C2':'C0Y'}),
           (pc['nextB_key'], '2CD', {'C1':'C0X'})
       ]
       pre_ok = True; pre_msgs = []
       for rk, desired_name, cmap in rename_requests:
           st, msg = check_rename_status(current_atoms, rk, desired_name, cmap)
           if st == 'ok':
               pre_msgs.append(f"OK {rk}->{desired_name}")
           elif st == 'already_same':
               pre_msgs.append(f"ALREADY {rk}->{desired_name}")
           else:
               pre_msgs.append(f"{st.upper()} {rk}: {msg}")
               pre_ok = False
       if not pre_ok:
           log_lines.append(f"SKIP_PAIR {kA} <-> {kB} due to precheck: {' | '.join(pre_msgs)}")
           continue
       for rk, desired_name, cmap in rename_requests:
           if check_rename_status(current_atoms, rk, desired_name, cmap)[0] == 'already_same':
               log_lines.append(f"NOTE: {rk} already {desired_name} (attempted again)")
           apply_msg = apply_rename(current_atoms, rk, desired_name, cmap)
           log_lines.append(f"APPLY_RENAME {rk} -> {desired_name}: {apply_msg}")

       # compute transform aligned by N3-N4 -> NA-NB (all in nm)
       NA_A = np.array([pc['NA']['x'], pc['NA']['y'], pc['NA']['z']]) / 10.0
       NB_A_raw = np.array([pc['NB']['x'], pc['NB']['y'], pc['NB']['z']]) / 10.0
       if box_nm:
           NB_nm = NA_A + mic_vec(NB_A_raw - NA_A, box_nm, args.pbc_dimensions)
       else:
           NB_nm = NB_A_raw.copy()
       v_target = NB_nm - NA_A
       R = rotation_matrix_from_vectors(v_temp, v_target)
       mid_target = (NA_A + NB_nm) / 2.0

       transformed = []
       for ta in templ_atoms:
           p_src_nm = np.array([ta['x'],ta['y'],ta['z']]) / 10.0
           rel = p_src_nm - mid_temp
           p_rot = R.dot(rel)
           p_new = p_rot + mid_target
           transformed.append({'orig':ta, 'pos_nm':p_new.copy()})

       # compute neighbor targets in nm and move the endpoints **to DESIRED_D_NM away**, not overlap
       A_prevC_nm = (np.array([pc['A_prev_C2']['x'],pc['A_prev_C2']['y'],pc['A_prev_C2']['z']]) / 10.0)
       A_nextC_nm = (np.array([pc['A_next_C1']['x'],pc['A_next_C1']['y'],pc['A_next_C1']['z']]) / 10.0)
       B_prevC_nm = (np.array([pc['B_prev_C2']['x'],pc['B_prev_C2']['y'],pc['B_prev_C2']['z']]) / 10.0)
       B_nextC_nm = (np.array([pc['B_next_C1']['x'],pc['B_next_C1']['y'],pc['B_next_C1']['z']]) / 10.0)
       def to_near(ref_nm, pos_nm):
           if box_nm:
               return ref_nm + mic_vec(pos_nm - ref_nm, box_nm, args.pbc_dimensions)
           else:
               return pos_nm
       A_prevC_nm_im = to_near(NA_A, A_prevC_nm)
       A_nextC_nm_im = to_near(NA_A, A_nextC_nm)
       B_prevC_nm_im = to_near(NA_A, B_prevC_nm)
       B_nextC_nm_im = to_near(NA_A, B_nextC_nm)

       # IMPORTANT mapping (as you requested): C01->prev.C2, C02->next.C1, C03->prev.C2, C04->next.C1
       target_map = {'C01':A_prevC_nm_im, 'C02':A_nextC_nm_im, 'C03':B_prevC_nm_im, 'C04':B_nextC_nm_im}

       # Move ONLY endpoints C01..C04 to DESIRED_D_NM away from their target.
       for t in transformed:
           name = t['orig']['atomname']
           if name in target_map:
               tgt = target_map[name]  # target position in nm
               ep_current = t['pos_nm']
               # compute direction ep_current -> tgt (we want to place ep at tgt + unit * DESIRED_D_NM)
               v = ep_current - tgt
               norm = np.linalg.norm(v)
               if norm < 1e-8:
                   # fallback direction: use v_target (NB_nm - NA_A) if available, else x-axis
                   dbackup = v_target.copy()
                   dn = np.linalg.norm(dbackup)
                   if dn > 1e-8:
                       unit = dbackup / dn
                   else:
                       unit = np.array([1.0,0.0,0.0])
               else:
                   unit = v / norm
               # place endpoint at target + unit * DESIRED_D_NM (units: nm)
               new_ep_nm = tgt + unit * DESIRED_D_NM
               # put into same image (wrap not necessary here; we will convert to Å later and allow wrap via final PDB modulo)
               t['pos_nm'] = new_ep_nm

       # remove old residues kA and kB
       del_serials = [at['serial'] for at in resmap[kA]] + [at['serial'] for at in resmap[kB]]
       for s in del_serials:
           removed_serials.add(s)
       current_atoms = [a for a in current_atoms if a['serial'] not in removed_serials]

       # append template as new residue with resseq = next_new_resnum
       new_atoms = []
       for t in transformed:
           ta = t['orig']; posA = t['pos_nm'] * 10.0
           new_atoms.append({'serial': None, 'atomname': ta['atomname'], 'resname': '2C5', 'chain': 'L',
                             'resseq': str(next_new_resnum),
                             'x': float(posA[0]), 'y': float(posA[1]), 'z': float(posA[2]),
                             'orig_template_serial': ta['serial']})
       current_atoms.extend(new_atoms)

       # record mapping to old serials (use the ORIGINAL old serials for targets)
       ext_old = {'C01_target': pc['A_prev_C2']['serial'],
                  'C02_target': pc['A_next_C1']['serial'],
                  'C03_target': pc['B_prev_C2']['serial'],
                  'C04_target': pc['B_next_C1']['serial']}
       insertions.append({'new_resnum': next_new_resnum, 'external_old_serials': ext_old})

       # specbond suggestions (resnames after rename: 2CU for prev (C0Y), 2CD for next (C0X))
       # write the margin you prefer (specbond_margin) — this file is a suggestion you can paste into specbond.dat
       spec_lines.append(f"2CU C0Y 1 2C5 C01 1 {args.specbond_margin:.6f} 2CU 2C5")
       spec_lines.append(f"2CD C0X 1 2C5 C02 1 {args.specbond_margin:.6f} 2CD 2C5")
       spec_lines.append(f"2CU C0Y 1 2C5 C03 1 {args.specbond_margin:.6f} 2CU 2C5")
       spec_lines.append(f"2CD C0X 1 2C5 C04 1 {args.specbond_margin:.6f} 2CD 2C5")

       next_new_resnum += 1

   # finalize atom list, renumbering
   final_atoms = [a.copy() for a in current_atoms]
   def atom_sort_key(a):
       try:
           rint = int(re.search(r'-?\d+', str(a['resseq'])).group(0))
       except:
           rint = 0
       return (a.get('chain',''), rint, 0 if a.get('orig_template_serial') is None else 1, a.get('orig_template_serial') or 0)
   final_atoms_sorted = sorted(final_atoms, key=atom_sort_key)
   old_to_new = {}
   new_serial = 1
   for a in final_atoms_sorted:
       if a.get('serial') is not None:
           old_to_new[a['serial']] = new_serial
       a['new_serial'] = new_serial
       new_serial += 1

   # build final CONECT: keep original except removed; add template internal + external
   final_conect = defaultdict(set)
   for a_old, neighs in conect.items():
       if a_old in removed_serials: continue
       na = old_to_new.get(a_old)
       if not na: continue
       for b_old in neighs:
           if b_old in removed_serials: continue
           nb = old_to_new.get(b_old)
           if nb:
               final_conect[na].add(nb); final_conect[nb].add(na)

   # template internal conect
   templ_old_to_new = {}
   for a in final_atoms_sorted:
       if a.get('orig_template_serial') is not None:
           templ_old_to_new[a['orig_template_serial']] = a['new_serial']
   for t_old, neighs in templ_conect.items():
       if t_old not in templ_old_to_new: continue
       na = templ_old_to_new[t_old]
       for tb in neighs:
           if tb not in templ_old_to_new: continue
           nb = templ_old_to_new[tb]
           final_conect[na].add(nb); final_conect[nb].add(na)

   # add external bonds between inserted endpoints and old targets (mapped using old->new)
   for ins in insertions:
       resnum = ins['new_resnum']
       ins_atoms = [a for a in final_atoms_sorted if a['resname']=='2C5' and a['resseq']==str(resnum)]
       name_map = {a['atomname']: a['new_serial'] for a in ins_atoms}
       ext = ins['external_old_serials']
       for cname, tkey in (('C01','C01_target'),('C02','C02_target'),('C03','C03_target'),('C04','C04_target')):
           na = name_map.get(cname)
           nb = old_to_new.get(ext.get(tkey))
           if na and nb:
               final_conect[na].add(nb); final_conect[nb].add(na)

   # write final PDB
   write_pdb_with_conect(args.out, final_atoms_sorted, final_conect, cryst_A)

   # build helper lookup new_serial -> atom
   newserial_to_atom = {a['new_serial']: a for a in final_atoms_sorted}

   # write logs and specbond suggestions
   with open('insert_log.txt','w') as lf:
       lf.write("insert log (xlink_full_pipeline_fixed)\n\n")
       for ln in log_lines: lf.write(ln+"\n")
   with open('specbond_suggestions.txt','w') as sf:
       sf.write("# res1 atom1 idx1 res2 atom2 idx2 threshold_nm\n")
       for s in spec_lines: sf.write(s + "\n")

   # ---------------------- insertion_map.csv (robust: include target_new_serial) ----------------------
   with open('insertion_map.csv','w', newline='') as mf:
       w = csv.writer(mf)
       w.writerow(['new_resseq','new_chain','new_atomname','new_serial',
                   'target_old_serial','target_new_serial','target_chain','target_resseq','target_atomname_final'])
       for ins in insertions:
           resnum = ins['new_resnum']
           ins_atoms = [a for a in final_atoms_sorted if a['resname']=='2C5' and a['resseq']==str(resnum)]
           name_map = {a['atomname']: a for a in ins_atoms}
           ext = ins['external_old_serials']
           for cname, tkey in (('C01','C01_target'),('C02','C02_target'),('C03','C03_target'),('C04','C04_target')):
               a_rec = name_map.get(cname)
               if not a_rec: continue
               target_old = ext.get(tkey)
               target_new_serial = old_to_new.get(target_old) if target_old is not None else None
               if target_new_serial:
                   tgt_atom = newserial_to_atom.get(target_new_serial)
                   tgt_chain = tgt_atom['chain'] if tgt_atom else ''
                   tgt_res = tgt_atom['resseq'] if tgt_atom else ''
                   tgt_aname_final = tgt_atom['atomname'] if tgt_atom else ''
               else:
                   tgt = serial_map.get(target_old)
                   tgt_chain = tgt['chain'] if tgt else ''
                   tgt_res = tgt['resseq'] if tgt else ''
                   tgt_aname_final = ''
               w.writerow([resnum,'L',cname,a_rec['new_serial'], target_old, target_new_serial, tgt_chain, tgt_res, tgt_aname_final])

   if failed_align:
       with open('failed_alignments.txt','w') as ff:
           for it in failed_align: ff.write(str(it)+"\n")

   # ---------------------- endpoint_mapping.csv ----------------------
   endpoint_rows = []
   for ins in insertions:
       resnum = ins['new_resnum']
       ins_atoms = [a for a in final_atoms_sorted if a['resname']=='2C5' and a['resseq']==str(resnum)]
       ins_name_map = {a['atomname']: a for a in ins_atoms}
       ext = ins['external_old_serials']
       for cname, tkey in (('C01','C01_target'),('C02','C02_target'),('C03','C03_target'),('C04','C04_target')):
           ins_atom = ins_name_map.get(cname)
           if not ins_atom: continue
           ep_new_serial = ins_atom['new_serial']
           ep_pos_nm = np.array([ins_atom['x'],ins_atom['y'],ins_atom['z']]) / 10.0
           target_old = ext.get(tkey)
           target_new_serial = old_to_new.get(target_old)
           target_atom = newserial_to_atom.get(target_new_serial) if target_new_serial else None
           if target_atom:
               tgt_pos_nm = np.array([target_atom['x'],target_atom['y'],target_atom['z']]) / 10.0
               if box_nm:
                   dvec = ep_pos_nm - tgt_pos_nm
                   dvec = np.array([mic_disp(dvec[i], box_nm[i]) for i in range(3)])
                   dist_nm = float(np.linalg.norm(dvec))
               else:
                   dist_nm = float(np.linalg.norm(ep_pos_nm - tgt_pos_nm))
               pass_thr = dist_nm <= args.threshold_nm + 1e-12
               endpoint_rows.append([resnum,'L',cname,ep_new_serial,
                                     f"{ep_pos_nm[0]:.6f} {ep_pos_nm[1]:.6f} {ep_pos_nm[2]:.6f}",
                                     target_atom['resname'],target_atom['chain'],target_atom['resseq'],target_atom['atomname'],target_new_serial,
                                     f"{tgt_pos_nm[0]:.6f} {tgt_pos_nm[1]:.6f} {tgt_pos_nm[2]:.6f}",
                                     f"{dist_nm:.6e}", str(pass_thr)])
           else:
               endpoint_rows.append([resnum,'L',cname,ep_new_serial,
                                     f"{ep_pos_nm[0]:.6f} {ep_pos_nm[1]:.6f} {ep_pos_nm[2]:.6f}",
                                     'MISSING','','','','','', '', 'False'])

   with open('endpoint_mapping.csv','w', newline='') as ef:
       w = csv.writer(ef)
       w.writerow(['xlink_resseq','xlink_chain','endpoint_name','endpoint_new_serial','endpoint_pos_nm',
                   'target_resname','target_chain','target_resseq','target_atomname','target_new_serial','target_pos_nm',
                   'distance_nm','pass_threshold'])
       for row in endpoint_rows:
           w.writerow(row)

   # ---------------------- integrated check (robust: use old->new mapping) ----------------------
   # Read insertion_map.csv
   map_rows = []
   with open('insertion_map.csv') as mf:
       rdr = csv.DictReader(mf)
       for r in rdr:
           map_rows.append(r)

   threshold = args.threshold_nm
   pass_count = 0; fail_count = 0
   check_rows = []
   conflicts = []

   for r in map_rows:
       try:
           ins_new_serial = int(r['new_serial'])
       except:
           conflicts.append((r, "bad new_serial"))
           fail_count += 1
           continue
       ins_atom = next((a for a in final_atoms_sorted if a['new_serial'] == ins_new_serial), None)
       if ins_atom is None:
           conflicts.append((r, f"Inserted atom new_serial {ins_new_serial} not found"))
           fail_count += 1
           continue
       ins_pos = np.array([ins_atom['x'], ins_atom['y'], ins_atom['z']]) / 10.0

       target_old_serial = None
       try:
           if r.get('target_old_serial'):
               target_old_serial = int(r['target_old_serial'])
       except:
           target_old_serial = None

       tgt = None
       if target_old_serial is not None and (target_old_serial in old_to_new):
           target_new_serial = old_to_new[target_old_serial]
           tgt = newserial_to_atom.get(target_new_serial)
       if tgt is None:
           tgt = next((a for a in final_atoms_sorted
                       if a['chain'] == r.get('target_chain') and str(a['resseq']) == str(r.get('target_resseq'))), None)
       if tgt is None:
           conflicts.append((r, f"Target not found (old_serial={target_old_serial})"))
           fail_count += 1
           continue

       tgt_pos = np.array([tgt['x'], tgt['y'], tgt['z']]) / 10.0
       if box_nm:
           dvec = ins_pos - tgt_pos
           dvec = np.array([mic_disp(dvec[i], box_nm[i]) for i in range(3)])
           d_target = float(np.linalg.norm(dvec))
       else:
           d_target = float(np.linalg.norm(ins_pos - tgt_pos))

       # compute minimal distance to any other endpoint candidate
       min_other = float('inf'); min_other_info = None
       for a in final_atoms_sorted:
           if a['resname'] in ('2CU','2CD') and a['atomname'] in ('C0X','C0Y'):
               if a['chain']==tgt['chain'] and a['resseq']==tgt['resseq'] and a['atomname']==tgt['atomname']:
                   continue
               other_pos = np.array([a['x'],a['y'],a['z']]) / 10.0
               if box_nm:
                   dvec2 = ins_pos - other_pos
                   dvec2 = np.array([mic_disp(dvec2[i], box_nm[i]) for i in range(3)])
                   d = float(np.linalg.norm(dvec2))
               else:
                   d = float(np.linalg.norm(ins_pos - other_pos))
               if d < min_other:
                   min_other = d; min_other_info = (a['chain'], a['resseq'], a['atomname'])
       ok_target = (d_target <= threshold + 1e-12)
       ok_others = (min_other > threshold + 1e-12) if min_other < float('inf') else True
       passed = ok_target and ok_others
       if passed:
           pass_count += 1
       else:
           fail_count += 1
           reasons = []
           if not ok_target:
               reasons.append(f"to_target_nm={d_target:.6f}")
           if not ok_others:
               reasons.append(f"min_other_nm={min_other:.6f} (closest {min_other_info})")
           conflicts.append((r, "; ".join(reasons)))

       check_rows.append({'new_resseq': r['new_resseq'], 'new_chain': r['new_chain'], 'new_atomname': r['new_atomname'],
                          'd_target_nm': f"{d_target:.6f}", 'min_other_nm': (f"{min_other:.6f}" if min_other<float('inf') else ''), 'pass': passed})

   with open('check_report.csv','w', newline='') as cf:
       fieldnames = ['new_resseq','new_chain','new_atomname','d_target_nm','min_other_nm','pass']
       w = csv.DictWriter(cf, fieldnames=fieldnames)
       w.writeheader()
       for rr in check_rows:
           w.writerow(rr)
   with open('conflict_list.txt','w') as cf:
       cf.write(f"Threshold_nm = {threshold}\n")
       cf.write(f"Total_checked = {len(check_rows)}, pass={pass_count}, fail={fail_count}\n\n")
       for c in conflicts:
           cf.write(str(c) + "\n")

   # print summary to screen for quick feedback
   print("\n=== CHECK SUMMARY ===")
   print(f"Threshold_nm = {threshold}")
   print(f"Total checked endpoints: {len(check_rows)}")
   print(f"Passed: {pass_count}, Failed: {fail_count}")
   if fail_count > 0:
       print("See conflict_list.txt for details.")
   else:
       print("All checks passed.")

   # write insert_log note and finish
   with open('insert_log.txt','a') as lf:
       lf.write("\nSummary and checks written to check_report.csv and conflict_list.txt\n")

   print("\n=== SUMMARY ===")
   print(f"Wrote: {args.out}, insertion_map.csv, endpoint_mapping.csv, specbond_suggestions.txt, insert_log.txt")
   print("Wrote: check_report.csv, conflict_list.txt")
   if failed_align:
       print("Wrote: failed_alignments.txt")
   print("Done.")

   if args.no_gmx_post:
       print("Skipping GROMACS post-processing because --no_gmx_post was set.")
   else:
       ensure_local_specbond_rules('2C5', args.specbond_margin)
       os.system("gmx insert-molecules -f out_with_2C.pdb -ci CL.pdb -nmol " + str(2 * args.n_links) + " -o out_with_2C_CL.pdb -seed 5821 ")
       reimage_crosslink_endpoints_for_pdb2gmx('out_with_2C_CL.pdb', 'out_with_2C_CL_wrap.pdb', 'insertion_map.csv', args.pbc_dimensions)
       os.system("gmx pdb2gmx -f out_with_2C_CL_wrap.pdb -ff 10Q5 -water none -merge all >pdb2gmx.log 2>&1")

if __name__ == '__main__':
   main()
