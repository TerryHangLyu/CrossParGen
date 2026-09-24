# Clear-CRU Crosslinked-Polymer Landscape For xpoly

Date: 2026-08-23

## Question

How large is the chemical space in which a pre-existing polymer has a clear
constitutional repeating unit (CRU) and is converted into a covalent network
using an identifiable crosslinking agent?

There is no authoritative finite count. Polymer names, copolymer sequences,
crosslinker functionality, conversion, protonation, stereochemistry, and
formulation generate an open combinatorial space. The useful quantity for
xpoly is therefore not a count of commercial products, but a conservative
count of distinct polymer-backbone/crosslink-reaction families that can be
expressed as:

```text
ordinary CU state + crosslinker + ordinary CU state
    -> branch CU state - reacted linker - branch CU state
```

## Conservative Result

The existing project literature registry contains 44 broad crosslinked-system
classes. They include both clear-CRU polymers and out-of-scope monomer-cured
thermosets. Applying the stricter xpoly criterion gives the following defensible
conclusion:

- at least 20 distinct pre-existing backbone/CRU families are routinely
  crosslinked;
- at least 35 named backbone-crosslinker or backbone-crosslink-product pairs
  can already be listed without attempting an exhaustive industrial survey;
- roughly 12-15 of these pairs are compatible with the present product-state
  architecture directly or after a modest chemistry/force-field extension;
- the number of formulations is much larger, because each pair can vary in
  crosslinker identity, linker length, functionality, sequence, conversion,
  chain length, charge state, solvent content, and morphology.

These numbers are lower bounds, not market totals.

## Pair-Level Inventory

### A. Current Product-State Mode Or Near-Term Extension

| Polymer/CRU family | Crosslinking agent or defined bridge | Main extra issue |
|---|---|---|
| PE | direct C-C bridge | No discrete linker molecule; already a simple topology benchmark |
| PS | p-divinylbenzene (DVB) | Aromatic impropers and piercing QC |
| PMMA | EGDMA | Ester typing and cross-residue carbonyl improper |
| PMMA | TEGDMA | Longer ester/ether linker |
| PHEMA | EGDMA | Hydroxyl and ester charge/typing |
| PAAm/PAM | MBAA/BIS | Amide and N-C-N parameter provenance |
| PNIPAM | MBAA/BIS | Amide plus bulky isopropyl environment |
| PVP | MBAA | Tertiary lactam typing |
| PAA/polyacrylate | MBAA | Protonation and counterions for ionic states |
| PAA/polyacrylate | EGDE/EGDGE | Epoxide-derived ether linkage and charge state |
| PVA | glutaraldehyde | Acetal product-state definition and water loss bookkeeping |
| Poly(vinylpyridine)/poly(vinylimidazole) | bifunctional alkyl, epoxide, or polyether linker | Fixed cation charge, counterions, junction parameters |
| Poly(styrene-co-vinylbenzyl chloride) | Friedel-Crafts-type VBC-derived methylene bridge | Multiple branch-state types and H/Cl deletion |
| Poly(styrene-co-vinylbenzyl chloride-co-DVB) | VBC-derived bridge plus DVB node | Multiple reaction rules in one copolymer |
| Octene-styrene copolymer | DVB | Copolymer sequence and multiple eligible site classes |

### B. Clear CRU And Linker, But Moderate Chemistry Or Force-Field Extension

| Polymer/CRU family | Crosslinking agent | Main extra issue |
|---|---|---|
| PE | vinylsilane followed by Si-O-Si formation | Silicon force field and multistep graft/condensation chemistry |
| PE/PP/EVA | TAIC or TMPTMA coagent | Multifunctional node and radical-product-state assumptions |
| PVA | maleic acid | Esterification state and water bookkeeping |
| PVA | fumaric acid | Esterification state and water bookkeeping |
| PVA | epichlorohydrin | Epoxide/ring-opening state |
| PBI | dibromoalkane | N-alkylation, protonation, counterions |
| PBI | diepoxide | Ring-opening product and acid-doped membrane states |
| PPO-based AEM | dihalide/diamine or functional PVBC linker | Fixed cations, counterions, hydration |
| Polysulfone-based AEM | dihalide/diamine or functional PVBC linker | Same, plus aromatic engineering-polymer typing |
| PAEK/PEEK-based membrane | diamine, diol, or multifunctional alkylating linker | Substitution site and ionic state |
| Chitosan | glutaraldehyde | Stereochemistry, protonation, imine/acetal product choice |
| Chitosan | epichlorohydrin | Ring opening and heterogeneous substitution |
| Chitosan | ethylene glycol diglycidyl ether | Two epoxide reactions and substitution distribution |
| Chitosan | genipin | More complex multistep product chemistry |
| PEG/PEO prepolymer | diepoxide, diamine, or diisocyanate linker | End/side functionality and step-growth reaction state |

### C. Clear Polymer Repeat, But A New Reaction/Backend Is Needed

| Polymer/CRU family | Crosslinking agent or bridge | Why it is not a near-term current-mode case |
|---|---|---|
| Natural rubber/cis-polyisoprene | S1-Sx sulfur bridges | Variable bridge length and reaction-site distribution |
| Polybutadiene | sulfur | Sulfur typing and unsaturated-site chemistry |
| SBR/NBR | sulfur | Statistical copolymer sequence plus sulfur chemistry |
| EPDM | sulfur, peroxide/coagent, or resol | Multiple cure mechanisms and many possible products |
| PDMS | hydrosilane/Si-H crosslinker | Siloxane-specific force field and hydrosilylation |
| Radiation-grafted ETFE/PTFE-styrene | DVB or DIPB | Fluorinated backbone, graft topology, ionic post-functionalization |
| PFSA/PFIA ionomer | covalent linker | Fluorinated/ionic force field, water/proton states |
| Phenylethynyl-end-capped polyimide | thermal end-group curing | End-group reaction network rather than repeated side-site replacement |
| HTPB | TDI or IPDI | Urethane reaction templates and multifunctional formulation |
| Acrylic prepolymer coating | HMMM | Condensation network and methanol/water byproducts |

The tables intentionally exclude epoxy-amine, cyanate ester, benzoxazine,
phthalonitrile, and most classical thermosets from the strict count. Those are
large and important application fields, but they begin from multifunctional
monomers/oligomers and do not have the pre-existing linear-chain CRU assumed by
the current xpoly product-state mode.

## Evidence That The Demand Is Broad

The breadth is visible across independent application sectors:

- methacrylate resins, hydrogels, molecularly imprinted polymers, and dental
  networks use related vinyl backbones but different crosslinkers and network
  densities;
- elastomers including NR, BR, SBR, NBR, and EPDM are routinely crosslinked by
  sulfur and/or peroxide/coagent systems;
- PVA and chitosan alone each have several established small-molecule
  crosslinkers;
- ion-exchange and proton-exchange membranes use crosslinked PPO, polysulfone,
  PAEK/PEEK, PBI, fluorinated ionomers, and poly(ionic-liquid)-like backbones;
- published all-atom construction tools repeatedly target PMMA/TEGDMA,
  PS/DVB, acrylamide networks, aromatic membranes, and related families.

Therefore the scientific need is not limited to one chemistry. The recurring
manual burden is exactly the layer xpoly targets: define reacted residue
states, derive charges, assign force-field terms, build a spatially reasonable
network, generate a valid topology, and prove that the resulting geometry is
clean.

## Strategic Interpretation For xpoly

xpoly should not claim to build every crosslinked polymer. A defensible scope
is:

> An auditable all-atom builder for covalently crosslinked polymers with an
> explicit CRU/CU sequence and user-defined localized product-state chemistry.

The strongest evidence will come from chemical diversity, not merely a large
sample count. A publication-quality benchmark ladder should cover at least:

1. hydrocarbon C-C linkage: PE;
2. aromatic vinyl network: PS-DVB or OS-DVB;
3. ester-rich dimethacrylate: PMMA/PHEMA-EGDMA or PMMA-TEGDMA;
4. amide network: PAAm-MBAA and/or PNIPAM-BIS;
5. hydroxyl condensation/ring opening: PVA-GA or PVA-epichlorohydrin;
6. charged N-alkylation/epoxide junction: the 181/271/361 family or PBI;
7. multi-rule copolymer: HCP styrene/VBC/DVB;
8. a new-element stress test: sulfur rubber or silane/PDMS after the relevant
   force-field backend is ready.

Eight well-audited systems spanning these reaction classes are more convincing
than dozens of systems that all reuse the same methacrylate topology.

## Sources And Project Evidence

- Project literature landscape: `published_crosslinked_system_targets_20260810.md`
- Project literature audit: `literature_works_discussed_audit_20260810.md`
- Current validated systems: `xpoly_mainline_20260718/Formal_benchmark_table.md`
- GMXPolymer: DOI `10.1007/s00894-024-06119-4`
- HTPolyNet: DOI `10.1016/j.softx.2022.101303`
- Polymatic: DOI `10.1007/s00214-013-1334-z`
- PVA crosslinking review: *Polymers* 2024, 16, 2021
- Anion-exchange membrane crosslinking review: PMCID `PMC10051716`
- Biomedical covalent hydrogel chemistry review: DOI `10.1002/adma.202006362`
- Rubber crosslinking review evidence: PMCID `PMC8587788`
