# Human *TMEM168* Is a 12-TM Cytosolic Clan CD Pseudoprotease Assembling with *FAM174A*

Self-contained code, metazoan ortholog alignments, reference PDB, ESMFold, and AlphaFold 3 structural models, AMBER molecular mechanics and explicit-solvent MD outputs, GTEx, gnomAD v4, ClinVar, and REVEL datasets, editable Fignimble vector figures, and compiled preprint for:

> **Structure-Guided De-Orphaning Reveals Human *TMEM168* as a 12-TM Cytosolic Clan CD Pseudoprotease Assembling with *FAM174A* and Disrupted at Its C-Terminal Clasp in Brugada Syndrome**  
> Pratik Koppikar (University of Cambridge)

---

## Summary of Key Findings

1. **Hidden 650-Myr Clan CD pseudoprotease fold confirmed independently of AlphaFold:** Screening AlphaFold DB v6 models of 187 reviewed human proteins (300–2,200 aa) lacking Pfam domains and PDB structures yields 25 compact folds and identifies a Clan CD (caspase/legumain/PIGK-like) domain in *TMEM168* residues 430–635 (Foldseek probability `0.933–1.000` despite `8.8–17.3%` sequence identity). Independent single-sequence folding with **ESMFold** (zero MSA, zero AlphaFold weights) reproduces the fold (`TM-score = 0.864`, `0.81 Å` core RMSD) and aligns directly onto the experimental crystal structure of active human legumain (`4AWB`, `0.75 Å` $\beta3$–$\beta4$ RMSD), mapping `Glu547` onto catalytic `Cys189` (`0.94 Å`; `0.40–0.49 Å` to `PIGK Cys206`). Across `732` full-length metazoan orthologs (~650 Myr), `0/732` retain cysteine at position 547 and protostomes additionally lose `His505`, establishing *TMEM168* as an ancient metazoan pseudoprotease.
2. **Revised 12-TM cytosolic/nucleoplasmic ($N_{\text{in}}$–$C_{\text{in}}$) membrane topology:** Membrane-normal $Z$-profiling, ESMFold (`95–100%` $\alpha$-helical), and sequence-only membrane biophysics (Hessa–von Heijne $\Delta G_{\text{app}}$, Kyte–Doolittle hydropathy, and Eisenberg amphipathic moment $\mu_H$ across 732 species) resolve two high-confidence helices missed by UniProt (`TM4`: 118–141; `TM5`: 153–172) and reclassify annotated `TM11` (`646–666`) into a polybasic (`+7`), amphipathic (`636–679`; $\mu_H = 0.511$ human / `0.465` across 732 species) re-entrant anchor that returns the highly conserved C-terminal clasp (`680–697`) onto the Clan CD $\beta$-sheet. Universal positive-inside charge asymmetry (`732/732` species), absence of disulfides, `ECO:0000255`-only glycosylation predictions, and Type-I `FAM174A` docking polarity establish an $N_{\text{in}}$–$C_{\text{in}}$ cytosolic/nucleoplasmic orientation placing `Arg539` in the same compartment as cytosolic `CRYAB`.
3. **Conserved *TMEM168*–*FAM174A* complex and secondary Patch 1 homodimer hypothesis:** Combining a 30-job AlphaFold 3 screen (150 diffusion models) with human GTEx cardiac expression compatibility and buried interface geometry establishes `FAM174A` (3× BioPlex Co-IP, STRING `exp = 0.813`) as *TMEM168*'s primary predicted transmembrane partner: paralog-specific (`FAM174B/C` negative), conserved to `0.39 Å` across 350 Myr in *Xenopus tropicalis* (`ipTM = 0.68`, `minPAE = 3.76 Å`, `BSA = 803–840 Å²`), appreciably co-expressed in human heart (`12.73–15.82 TPM`, ~5× above `FAM174B`; while global 54-tissue Spearman correlation trails `SCN5A` and `FAM174B`), and overlapping the top nominally depleted 3D region in gnomAD v4 (`P_nom = 0.0267`, `P_adj = 0.134` across 5 pockets). As a secondary hypothesis awaiting full-length KO and biochemical testing, AF3 predicts a $C_2$-symmetric homodimer on conserved surface Patch 1 (`G464–G471/K480`, `BSA = 817 Å²`, disrupted in the truncated Clan CD `D466A/S468A` run `0.34 -> 0.09`) that co-assembles with `FAM174A` into a 2:2 heterotetramer.
4. **3.0 µs explicit-solvent MD and human genetics of Brugada-associated `p.Arg539Gln`:** Invariant `Arg539` (`732/732`) bridges `Thr497` ($\beta3$) to `Thr688.O` (C-clasp). Across **3.0 µs** of explicit-solvent NPT MD in AMBER 26 (`12 × 250 ns` at `310 K`, 50–250 ns equilibrated window in the excised, uncapped cytosolic `420–638` + `678–697` construct), `p.Arg539Gln` collapses `539–Thr688.O` heavy-atom contact occupancy (`≤ 3.5 Å`) from **`87.3 ± 14.0%`** in WT and **`91.8 ± 1.3%`** in gnomAD control `p.Pro582Leu` to **`28.3 ± 21.0%`** (Welch `P = 0.020` vs. WT; exact Mann–Whitney `P = 0.024` vs. non-junction controls) and drives a `+1.07 Å` drift of the Clan CD core (`3.41 ± 0.24 Å` vs. `2.33 ± 0.17 Å` WT, Welch `P = 0.0048`), whereas `p.Thr497Met` selectively breaks the $\beta3$ `539–497` arm (`93.8% -> 1.7%`, Welch `P = 0.0020`) while keeping the clasp latch at `73.4%` (`core = 2.44 ± 0.01 Å`). In gnomAD v4, purifying selection holds after amino-acid codon-degeneracy normalization (`Invariant O/E = 0.54`, exact binomial `P = 0.0031`), after removing CpG-containing `C>T`/`G>A` transitions (`P = 0.0087`), and continuously across all 697 residues (`P = 0.0022`), while descriptive `REVEL` annotations span `0.660` (`0.390–0.777`) for `p.Arg539Gln` + six zero-gnomAD ClinVar VUSs (`p.Gly504Arg`, `p.Glu393Lys`, `p.Ser503Gly`, `p.Asp576Val`, `p.His628Tyr`, `p.His505Asn`) versus `0.108` (`0.043–0.695`) across the top 10 highest-AC missense variants (`AC >= 60`) in residues 430–697.

---

## Repository Layout

```text
tmem168-clancd-pseudoprotease/
├── preprint/
│   ├── tmem168_preprint.tex               # Preprint LaTeX manuscript (pure black Helvetica + Menlo typography)
│   ├── tmem168_preprint.pdf               # Compiled 14-page vector PDF
│   ├── tmem168_supplement.tex             # Supplementary Tables S1-S6 & Note S1
│   ├── tmem168_supplement.pdf             # Compiled 6-page vector PDF
│   └── figures/                           # Native Fignimble (pachterlab/Fignimble) project
│       ├── style.py                       # Shared Nature styling, matte palette, and relative paths
│       ├── graphical_abstract.py          # Graphical Abstract
│       ├── fig1.py ... fig4.py            # Main Figures 1-4 (183 mm double-column layout)
│       ├── panels/                        # Modular Matplotlib + py2Dmol-style 3D vector cartoon panels
│       ├── rendered/                      # Exported vector PDFs
│       └── build_all.sh                   # One-command preflight check + export script
├── data/
│   ├── fig_datasets.json                  # Unified verified figure dataset regenerated by script 01
│   ├── orthogonal/                        # Orthogonal ESMFold/GTEx/VEP, sequence biophysics, AMBER ddG, and Biowulf 3.0 us MD summary JSON
│   ├── structures/                        # AFDB/PDB models (human TMEM168, PIGK, 4AWB, 8 orthologs, ESMFold PDBs)
│   ├── af3_server_inputs/                 # Official AlphaFold Server JSON inputs (Jobs 01-32)
│   ├── af3_models/                        # Summary confidences (all 30 jobs) + key model CIFs
│   ├── tmem168_orthologs_mafft.afa        # 754-species IPR029713 MAFFT alignment
│   ├── gnomad_v4_tmem168.json             # gnomAD v4 coding variants and gene constraint metrics
│   └── clinvar_missense_mapped.json       # Mapped 88 ClinVar missense variants
├── scripts/
│   ├── 01_export_figure_data.py           # Self-contained figure dataset generator
│   ├── 02_dark_fold_proteome_scan.py      # Upstream 13,577-protein dark-fold filter
│   ├── 03_find_globular_dark_domains.py   # Compact globular domain detector on AFDB v6
│   ├── 04_foldseek_dark_domains.py        # Foldseek structural homology queries
│   ├── 05_fetch_orthologs_and_variants.py # UniProt, MAFFT, gnomAD v4, ClinVar, STRING/IntAct fetch
│   ├── 06_tmem168_evolution_and_topology.py # Full evolutionary, positive-inside, and variant analysis
│   ├── 07_generate_af3_inputs_batch1_2.py # AlphaFold Server JSON builder (Jobs 01-24)
│   ├── 08_generate_af3_inputs_batch3.py   # AlphaFold Server JSON builder (Jobs 25-30)
│   ├── 09_audit_af3_results.py            # Programmatic AF3 interface/PAE/Jaccard audit
│   ├── 10_triple_check_audit.py           # Independent numerical and geometric triple-check
│   ├── 11_sequence_membrane_biophysics.py # Pure sequence-only Hessa dG_app, KD, and Eisenberg mu_H
│   ├── 12_upgraded_gnomad_constraint.py   # CpG-free trend, continuous AC, and 3D spatial depletion
│   ├── 13_esmfold_gtex_vep_validation.py  # ESMFold, GTEx 54-tissue, OpenTargets, and Ensembl VEP
│   ├── 14_amber_ddg_and_interfaces.py     # OpenMM AMBER ff14SB + GBn2 C-clasp ddG and interface BSA
│   └── 15_explicit_solvent_md.py          # Multi-replicate explicit-solvent NPT MD (AMBER ff14SB + TIP3P-FB)
├── CITATION.cff
└── LICENSE
```

---

## Reproducing Figures and the Preprint

### 1. Regenerate the unified figure dataset

```bash
python3 scripts/01_export_figure_data.py
```

### 2. Re-render all vector figures with Fignimble

```bash
uv tool install "git+https://github.com/pachterlab/Fignimble.git"
bash preprint/figures/build_all.sh
```

### 3. Compile the preprint PDF

```bash
cd preprint
tectonic tmem168_preprint.tex
```

---

## License and Data Provenance

- Code, figures, and manuscript text: **MIT License** (`LICENSE`).
- Upstream public reference databases and tools: AlphaFold Protein Structure Database v6 (`CC-BY-4.0`), AlphaFold Server (AlphaFold 3), ESMFold / ESM Atlas, Foldseek, OpenMM 8, UniProtKB (`CC-BY-4.0`), InterPro, CATH-TED, GTEx v8, gnomAD v4 (`CC0`), NCBI ClinVar, Ensembl VEP / REVEL, STRING v12, EBI IntAct, BioPlex 2.0/3.0, and Human Protein Atlas.
