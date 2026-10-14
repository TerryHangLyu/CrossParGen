# Tier-2 primary-source benchmark runners

These runners turn four literature-supported local reaction states into
CrossParGen force-field packages and 10 nm dry2d benchmark systems. They are
chemistry and workflow benchmarks, not claims that the finite simulation boxes
reproduce every molecular-weight, conversion, sequence-distribution, or
processing detail of the experiments. All four workflows are fail-closed:
`package-validate` must accept the immutable `.cpgpkg` before `dry2d-build`
starts.

## A01: polystyrene and p-dichloromethylbenzene

Grassie and Gilks, *Friedel-Crafts crosslinking of polystyrene*, DOI
[`10.1002/pol.1973.170110706`](https://doi.org/10.1002/pol.1973.170110706),
react pre-existing polystyrene with p-dichloromethylbenzene (DCMB) under
SnCl4-catalyzed Friedel-Crafts conditions. HCl evolution measures conversion,
and the UV analysis supports the ideal bridge containing three
para-disubstituted aromatic rings.

```text
ordinary PS CU = [*:1]C(c1ccccc1)C[*:2]
para branch CU = [*:1]C(c1ccc([*:3])cc1)C[*:2]
reacted DCMB bridge = [*:1]Cc1ccc(C[*:2])cc1
```

Replacing the aromatic H by port 3 and deleting both linker chlorides is the
fixed product state; the two HCl molecules and SnCl4 catalyst are not retained
in the dry topology. Ten DP150 chains and 120 bridges form the construction
benchmark. This is a para-site model, not a simulated distribution of every
regioisomer or intra-chain loop.

```bash
bash scripts/benchmarks/submit_a01_ps_pdcmb_nohup.sh
```

## A13: neutral PAA and BDDE

Aminyan and Bazgir, *Fabrication and characterization of nanofibrous
polyacrylic acid superabsorbent using gas-assisted electrospinning technique*,
DOI
[`10.1016/j.reactfunctpolym.2019.05.012`](https://doi.org/10.1016/j.reactfunctpolym.2019.05.012),
describe nucleophilic attack of a PAA carboxylic-acid oxygen on each BDDE
epoxide. Ring opening forms a beta-hydroxy ester at each end. The article tests
0, 15, 30, and 45% NaOH neutralization and 0.3--0.5 wt% BDDE.

The first benchmark selects the article's **0%-neutralized** PAA state so that
sodium speciation is not silently guessed:

```text
ordinary PAA CU = [*:1]CC(C(=O)O)[*:2]
ester branch CU = [*:1]CC(C(=O)O[*:3])[*:2]
opened BDDE bridge = [*:1]CC(O)COCCCCOCC(O)C[*:2]
```

Ten DP150 chains and 15 bridges give exactly three endpoints per chain. This is
richer than a literal 0.4 wt% finite-box mapping because approximately two
linkers cannot robustly connect ten chains. The enrichment is explicit
provenance, not an assertion about the source recipe.

```bash
bash scripts/benchmarks/submit_a13_paa_bdde_nohup.sh
```

## A19: cellulose C6-only surrogate and BDDE

Nicu et al., *Tailoring the Structure and Physico-Chemical Features of
Cellulose-Based Hydrogels Using Multi-Epoxy Crosslinking Agents*, DOI
[`10.3390/gels10080523`](https://doi.org/10.3390/gels10080523), use Avicel
PH-101 cellulose (reported DP 180) and BDDE under alkaline conditions. The
paper supports epoxide opening to cellulose--O--C ether bonds and identifies
C2, C6, and C3 hydroxyls as possible sites, but does not report a unique site
distribution.

The first surrogate represents a washed, neutral product, retains
beta-(1->4)-D-glucopyranose stereochemistry, and permits only the primary C6
hydroxyl to react:

```text
cellulose CU = OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@H]1[*:2]
C6 branch CU = [*:3]OC[C@H]1O[C@@H](O[*:1])[C@H](O)[C@@H](O)[C@H]1[*:2]
opened BDDE bridge = [*:1]CC(O)COCCCCOCC(O)C[*:2]
```

The anomeric oxygen at port 1 and C4 at port 2 produce the beta-(1->4)
backbone. The starting end is proton-capped, while `O[*]` restores the C4
hydroxyl at the other terminus. A two-CU fragment generated from this exact
contract has the same stereochemical InChI as PubChem beta-cellobiose (CID
10712). This check is important: the previous `[C@@H]1[*:2]` spelling inverted
C4 and was therefore retired together with its v1 package path. Ten DP180
chains match the reported source DP; 120 bridges are a network benchmark and
do not claim a measured C6 conversion. The paper's alkaline reaction-state
drawings must not be read as evidence that the washed dry product retains
stoichiometric sodium at every cellulose oxygen.

```bash
bash scripts/benchmarks/submit_a19_cellulose_bdde_nohup.sh
```

## B16: periodic-composition SBR and S3 bridges

Zhang et al., *Quantitatively predicting the mechanical behavior of elastomers
via fully atomistic molecular dynamics simulation*, DOI
[`10.1016/j.polymer.2021.123704`](https://doi.org/10.1016/j.polymer.2021.123704),
construct 100-mer random SBR containing 13.8 mol% styrene, 22.5 mol%
1,2-butadiene, 10.0 mol% cis-1,4-butadiene, and 53.7 mol%
trans-1,4-butadiene. Their SI inserts C--S--S--S--C bridges between double-bond
carbons on different chains within 4 A and removes the corresponding two H.

CrossParGen does not yet expose a seeded random-copolymer sequence generator.
The runner uses a declared ten-CU periodic motif repeated ten times:

```text
styrene / trans-1,4 / 1,2 / trans-1,4 / cis-1,4 /
trans-1,4 / 1,2 / trans-1,4 / trans-1,4 / trans-1,4
```

Its composition is 10/20/10/60 mol%, close to but not identical to the source
13.8/22.5/10.0/53.7 mol%. Only trans-1,4 sites react in this controlled state:

The benzene rings drawn in the source schematic are the phenyl substituents of
the styrene CUs, encoded by the first motif entry
`[*:1]C(c1ccccc1)C[*:2]`. They remain in the full chain but are deliberately
absent from the branch-state SMILES below because sulfur attaches to a
trans-1,4-butadiene CU, not to the styrene phenyl ring. Repeating the motif ten
times gives ten styrene CUs in each 100-CU chain.

```text
trans direct-addition branch CU = [*:1]CC([*:3])CC[*:2]
S3 bridge = [*:1]SSS[*:2]
```

The branch state follows Figure 1 and SI Figure S1: the participating C=C is
converted to C-C when one carbon receives the sulfur bond. A closed-shell
version necessarily adds one H to the other alkene carbon. The paper does not
identify that H-transfer source, while its prose instead says that two C-H
hydrogens are deleted. The runner therefore names this a
**figure-direct-addition effective-product surrogate**, records the unresolved
H-transfer explicitly, and uses a new v2 package path. It must not be described
as a unique atom-balanced mechanism. The old unsaturated
`[*:1]C/C=C([*:3])/C[*:2]` input matched that prose but contradicted the drawn
product and is no longer used by the executable benchmark. Ten 100-mer chains
and 15 S3 bridges preserve the source's smaller-system bridge count. This is an
S3-only prototype, not a model of a real sulfur-rank distribution.

```bash
bash scripts/benchmarks/submit_b16_sbr_s3_nohup.sh
```

## A47 remains blocked

Heine et al., DOI
[`10.1021/ma035760j`](https://doi.org/10.1021/ma035760j), model
**silanol-terminated** PDMS reacting with tetrakis(dimethylsiloxy)silane via
Si-H + Si-OH -> Si-O-Si + H2. The paper uses a dedicated hybrid/united-atom
Si/O potential, not the current LigParGen/RESP backend. No production runner is
provided until CrossParGen has an audited Si/O backend with nonzero Si
nonbonded parameters, Si-H typing, and complete bonded coverage.

## Chemistry audit status

The executable inputs have different evidence strengths and are deliberately
not presented as equivalent:

| ID | Fixed product contract | Audit result |
| --- | --- | --- |
| A01 | para PS--CH2--p-phenylene--CH2--PS | accepted; two HCl byproducts close atom balance |
| A13 | neutral PAA beta-hydroxy diester of BDDE | accepted as the paper's 0%-neutralized condition; finite-box linker count is enriched |
| A19 | neutral cellulose-C6 beta-hydroxy diether of BDDE | accepted surrogate after beta-cellobiose stereochemical validation; C2/C3 chemistry omitted |
| B16 | saturated S3 direct-addition product drawn in the paper | executable sensitivity surrogate; H-transfer provenance unresolved and explicitly recorded |
| A47 | four-functional siloxane network | blocked; current two-port linker contract and generic LigParGen backend are insufficient |

## Monitoring

Each submission writes a stable log, PID, and status under
`../xpoly_tier2_forcefield_packages`. For example:

```bash
tail -f ../xpoly_tier2_forcefield_packages/A01_PS_PDCMB_PARA/\
a01_forcefield_and_dry2d.nohup.log

cat ../xpoly_tier2_forcefield_packages/A01_PS_PDCMB_PARA/\
a01_forcefield_and_dry2d.status
```

Repeating the same submit command revalidates an existing package and uses the
audited dry2d automatic-resume path. A live recorded PID is rejected.
