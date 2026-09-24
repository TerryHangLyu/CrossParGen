# Formal Benchmark Table For Current xpoly Product-State Mode

Last updated: 2026-08-12

This table records the systems that have been tested with the current xpoly
product-state CRU/branch/crosslinker workflow or closely related validated
legacy workflows.  The purpose is to make the benchmark evidence auditable
before moving on to a future reaction-template network-builder mode.

## Status Definitions

| Status | Meaning |
|---|---|
| Complete mainline pass | The run has machine-readable audit evidence for RESP/charge handling, force-field mapping, topology/specbond, cleanup, and final QC. |
| Complete with caveat | The run passes structure/topology/final QC but has a documented production caveat such as a RESP frequency fallback or a true provisional parameter overlay. |
| Legacy / regression evidence | The chemistry or cleanup path was validated in older dated workflows or reproduction runs, but it has not yet been repackaged into the current uniform completion-audit format. |

## Mainline Benchmarks With Machine-Readable Audit Evidence

| ID | Benchmark system | Representative chemistry input / product abstraction | Scale tested | Literature / method relevance | Key audit evidence | Final QC | Current caveats / interpretation |
|---|---|---|---|---|---|---|---|
| B01 | PE with aromatic para-phenylene-style crosslink smoke | PE-like CRU plus predefined para-phenylene crosslinked residue/product state; special-bond/topology construction and aromatic improper handling | Smoke package in `pe_aromatic_crosslink_20260723_0/foyer_overlay_probe_v3` | Internal first aromatic/special-bond product-state benchmark; useful precursor to PS-DVB-style aromatic networks | `goal_20260723_0_completion_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `cleanup_loop_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `Fmax=97.507835`; GPU EM used | RESP production-ready; parameter audit accepted. |
| B02 | Three-CU copolymer with aromatic ester linker | `--CRU '[*]C(c1ccccc1)C[*]' '[*]CC[*]' '[*]C(O)C[*]'`; branch at CU2; linker `[*]OC(=O)c1ccc(cc1)C(=O)O[*]`; whole-CRU residue representation | 10 chains x 50 CRUs x 100 crosslinkers | Tests multi-CU CRU parsing, whole-CRU RTP generation, crosslinker insertion, aromatic/carbonyl improper coverage, and cleanup | `goal_20260724_0_completion_audit.json`, `raw_structure_audit.json`, `copolymer_topology_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `regression_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `planarity_fail=0`; `Fmax=99.572243`; GPU EM used | RESP production-ready; topology special bonds checked `200`, missing `0`; regression passed. |
| B03 | PMMA-EGDMA modest crosslinking | PMMA CRU `[*]CC(C)(C(=O)OC)[*]`; EGDMA represented as branch carbonyl plus `OCCO` linker so carbonyl impropers remain local | 4 chains x DP20 x 4 crosslinkers; 8 endpoints / 80 sites; 5.263 mol.% EGDMA precursor fraction | Methacrylate benchmark family; precursor to PMMA/PHEMA-EGDMA and PMMA-TEGDMA literature comparisons | `raw_structure_audit.json`, `copolymer_topology_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `regression_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `planarity_fail=0`; `Fmax=78.340218`; GPU EM used | Current audit marks `improper_O_C_X_Y` as provisional because xpoly generated explicit carbonyl improper quartets. Under the clarified rule, this is native GROMACS parameter / generated improper assignment, not a true force-field parameter caveat. |
| B04 | PHEMA-EGDMA modest crosslinking | PHEMA CRU with hydroxyethyl ester side chain; EGDMA crosslinker; branch/linker special-bond route | 10 chains x DP150 x 60 crosslinkers; 120 endpoints / 1500 sites; 4.167 mol.% EGDMA precursor fraction | Hydrogel/methacrylate benchmark; tests extra hydroxyl group plus ester typing/RESP/topology | `goal_20260726_0_completion_audit.json`, `raw_structure_audit.json`, `copolymer_topology_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `topology_augmentation_audit.json`, `cleanup_loop_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `planarity_fail=0`; `Fmax=95.981201`; GPU EM used | RESP production-ready. This run explicitly tested cross-residue carbonyl impropers: `required_cross_special_bond_improper_count=120`, `added_count=120`, accepted. Current improper caveat is an audit-classification issue: native GROMACS `improper_O_C_X_Y` with generated carbonyl quartets. |
| B05 | PAM-MBAA modest crosslinking | Polyacrylamide CRU with MBAA-derived branch/crosslinker state | 10 chains x DP150 x 60 crosslinkers; 120 endpoints / 1500 sites; 4.167 mol.% MBAA precursor fraction | Acrylamide hydrogel benchmark; tests amide-rich and N-CH2-N bridge environments | `goal_20260726_1_completion_audit.json`, `raw_structure_audit.json`, `copolymer_topology_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `topology_augmentation_audit.json`, `cleanup_loop_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `planarity_fail=0`; `Fmax=94.394295`; GPU EM used | Cross-residue amide carbonyl impropers were explicitly tested: `required_cross_special_bond_improper_count=120`, `added_count=120`, accepted. Complete with true provisional-force-field caveats: audited SMARTS overlay for `opls_244` and analog bonded overlays for MBAA `N-CT-N` / related torsions. Runnable and QC-clean, but not production OPLS-AA without further parameter validation. |
| B06 | PMMA-TEGDMA, GMXPolymer 20 mol.% benchmark | PMMA CRU `[*:1]CC(C)(C(=O)OC)[*:2]`; branch `[*:1]CC(C)(C(=O)[*:3])[*:2]`; TEGDMA linker `[*:1]OCCOCCOCCO[*:2]` | 10 chains x DP150 x 250 crosslinkers; 500 endpoints / 1500 sites; 20 mol.% TEGDMA precursor fraction | Direct GMXPolymer comparator; GMXPolymer reports MMA/TEGDMA PMMA networks at 1, 2, 5, 10, and 20 mol.% TEGDMA | `goal_20260811_0_completion_audit.json`, `raw_structure_audit.json`, `copolymer_topology_audit.json`, `resp_fit_audit.json`, `parameter_completeness_audit.json`, `topology_augmentation_audit.json`, `regression_audit.json`, `cleanup_loop_audit.json`, `final_qc.json` | `accepted=true`; `missing_params=0`; `bond_fail=0`; `piercing=0`; `angle_fail=0`; `planarity_fail=0`; `Fmax=91.925392`; GPU EM used | Complete with RESP caveat: `cru_branch_crosslink_resp` optimization and RESP parsing succeeded, but ORCA frequency SCF-response crashed and was accepted via explicit `optimization_resp_only` fallback. Cross-residue ester carbonyl impropers were explicitly tested: `required_cross_special_bond_improper_count=500`, `added_count=500`, accepted. The force-field improper caveat should be reclassified as native GROMACS parameter / generated improper assignment. |

## Legacy Or Regression Benchmarks To Migrate Into Uniform Mainline Table

| ID | Benchmark system | Evidence location | What passed | Migration need |
|---|---|---|---|---|
| L01 | PS crosslinked by p-DVB | `ps_dvb_crosslink_20260713/`; `xpoly_mainline_20260718/runs/reproduce/ps_dvb_*` | Fragment replacement, p-DVB insertion, `specbond`, aromatic impropers, cleanup experiments, and PS-DVB reproduction audits were developed and validated in dated workflows. | Repackage as one current-mainline run with uniform `raw_structure_audit.json`, `resp_fit_audit.json`, `copolymer_topology_audit.json`, `cleanup_loop_audit.json`, `final_qc.json`, and a completion audit. |
| L02 | Original 20260702 charged crosslinked system regression | `20260702/`; `xpoly_mainline_20260718/runs/reproduce/regression_20260702_*` | Regression runs reproduced fragment replacement/specbond behavior and cleanup on a sample of the original +2 charged crosslinked system. | Add counterion/charge-balance bookkeeping and a current uniform completion audit if this system is used as a formal benchmark. |
| L03 | Nylon-6,6 chemical-input / alternating-residue prototype | `chem_input_rules_20260715/`; `chem_input_rules_20260715/generated_rtp/nylon66_draft.rtp`; `chem_input_rules_20260715/nylon66_alternating_representation_plan.md`; `chem_input_rules_20260715/nylon66_composite_orca_blocker.json` | The 20260715 chemical-input goal generated a nylon-6,6 representation, four alternating residue states (`NY66A_HEAD`, `NY66A_MIDDLE`, `NY66B_MIDDLE`, `NY66B_TAIL`), capped model plans, draft RTP, and an RTP audit with zero total charge per state. The original full composite repeat `-NH-(CH2)6-NH-C(=O)-(CH2)4-C(=O)-` was found too flexible/slow for routine ORCA in that goal; the recommended next representation was alternating diamine-derived and diacid-derived residues. | Not a full current-mainline benchmark yet. Needs reviewed Foyer-to-GROMACS typing, real production RESP rerun on the smaller alternating capped models, inter-residue amide improper/proper torsion audit, `pdb2gmx/grompp`, and final QC before being counted as a complete pass. |
| L04 | DGEBA-DETA local epoxy-amine product feasibility | `xpoly_mainline_20260718/runs/dgeba_deta_20260729_0/` | Local epoxy-amine post-reaction product and retained-epoxide feasibility paths were explored, including RESP/topology smoke tests for selected local products. | Not a current product-state CRU benchmark. Needs future reaction-template network-builder mode for full thermoset network construction. |

## Current Benchmark Conclusions

- The current product-state mode is strongest for systems with a clear polymer
  CRU, a definable branch residue, a definable linker/crosslinker residue, and a
  moderate number of branch sites.
- The strongest complete literature-aligned benchmark so far is
  PMMA-TEGDMA 20 mol.% because it maps directly to GMXPolymer's MMA/TEGDMA
  PMMA network family.
- The native GROMACS improper macros `improper_O_C_X_Y` and
  `improper_Z_CA_X_Y` should not be treated as provisional numerical parameters
  when xpoly only generates audited atom quartets.  They should be classified as
  `native_gromacs_parameter / generated_improper_assignment`.
- True provisional parameter caveats remain important, especially PAM-MBAA's
  `opls_244` SMARTS overlay and analog `N-CT-N` bonded terms.
- Before starting the future reaction-template network-builder mode, the next
  cleanup tasks for the current mode are: fix audit classification, rerun or
  stabilize the PMMA-TEGDMA branch-crosslink frequency calculation if needed,
  standardize completion audits, and migrate PS-DVB into the uniform mainline
  benchmark format.
- Nylon-6,6 should be described as already prototyped at the chemical-input /
  alternating-residue RTP level, not as untested. It still needs migration into
  the current mainline validation path before it becomes a complete benchmark.
- Cross-residue improper support has already been implemented and tested in
  current mainline systems. PHEMA-EGDMA and PAM-MBAA each added 120
  cross-special-bond impropers after `pdb2gmx`; PMMA-TEGDMA 20 mol.% added 500.
  The topology augmentation audits accepted these additions with
  `added_count == required_cross_special_bond_improper_count`.
