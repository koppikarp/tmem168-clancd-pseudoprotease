# Human *TMEM168* Is a 12-TM Cytosolic Clan CD Pseudoprotease Assembling with *FAM174A*

Self-contained code, metazoan ortholog alignments, reference and AlphaFold 3 structural models, gnomAD v4 and ClinVar datasets, editable Fignimble vector figures, and compiled preprint for:

> **Structure-Guided De-Orphaning Reveals Human *TMEM168* as a 12-TM Cytosolic Clan CD Pseudoprotease Assembling with *FAM174A* and Disrupted at Its C-Terminal Clasp in Brugada Syndrome**  
> Pratik Koppikar (University of Cambridge)

---

## Summary of Key Findings

1. **Hidden 650-Myr Clan CD pseudoprotease domain inside human *TMEM168*:** Screening AlphaFold DB v6 models of all 187 reviewed human proteins (300–2,200 aa) lacking Pfam domains and PDB structures identifies an uncharacterized Clan CD (caspase/legumain/PIGK-like) fold in *TMEM168* residues 430–635 (Foldseek probability `0.941–1.000` across paracaspase, `PIGK`, caspase-8, legumain, Raptor, GPI-T, and butelase-1 despite `10–19%` sequence identity; N-terminal 12-TM best non-self hit `0.382`, `E = 2.11`). Sub-Ångström superposition over the 17-residue $\beta3$–$\beta4$ core (`0.61 Å` to `PIGK`, `0.83 Å` to legumain `4AWB`) aligns `Glu547` directly onto the canonical catalytic cysteine (`PIGK Cys206`, `0.49 Å` AF2 / `0.41 Å` AF3). Across `732` full-length metazoan orthologs spanning ~650 Myr (Cnidaria to Mammalia), `0/732` (`0.0%`) retain cysteine at position 547 (`83.3% Glu`, `8.3% Asp`), and protostomes additionally lose `His505`, establishing *TMEM168* as an ancient metazoan pseudoprotease.
2. **Revised 12-TM cytosolic/nucleoplasmic ($N_{\text{in}}$–$C_{\text{in}}$) membrane topology:** Membrane-normal $Z$-profiling resolves two high-confidence helices missed by UniProt (`TM4`: 118–141; `TM5`: 153–172; `pLDDT 88–96`), revealing a 12-TM bundle (`36–400`) containing a buried, 650-Myr-conserved intramembrane polar triad (`His309` 99.2% – `Thr367` 97.5% – `Glu393` 99.3%, flanked by 100% `Trp305`). Annotated `TM11` (`646–666`) does not span the bilayer; it forms a polybasic (`+7`) re-entrant anchor that returns the most conserved segment in the protein, the C-terminal clasp (`680–697`, conservation `0.777`), onto the Clan CD $\beta$-sheet. All three UniProt glycosylation sites carry automated `ECO:0000255` annotations only, while universal metazoan positive-inside asymmetry (`732/732` species, mean `+14.05` vs. `-0.96`), zero intramolecular disulfides across eight divergent ortholog structures, lack of a signal peptide, and Type-I `FAM174A` docking polarity establish an $N_{\text{in}}$–$C_{\text{in}}$ cytosolic/nucleoplasmic orientation that places `Arg539` in the same compartment as cytosolic `CRYAB`.
3. **Paralog-specific 350-Myr *TMEM168*–*FAM174A* complex and Patch 1 homodimer:** A 30-job AlphaFold 3 interactome and mutagenesis screen (150 diffusion models) identifies two specific, non-overlapping assemblies: (i) a paralog-specific transmembrane complex between `TM2/TM3/TM5` and *TMEM168*'s top BioPlex partner `FAM174A` (trimmed human `ipTM = 0.62`, `minPAE = 5.46 Å`, 5-model `Jaccard = 0.95`; negative in paralogs `FAM174B/C`, `ipTM = 0.14–0.15`), reproduced across 350 Myr in *Xenopus tropicalis* (`ipTM = 0.68`, `minPAE = 3.76 Å`, joint 93-residue interface C$\alpha$ `RMSD = 0.39 Å`, conserved `Trp98–Ser132` and `TM5 Thr170–Ala124` contacts); and (ii) a $C_2$-symmetric homodimer on conserved surface Patch 1 (`G464–S470/K480`, `minPAE = 3.24 Å`, `Jaccard = 0.93`, abolished by `D466A/S468A` mutagenesis, `ipTM 0.38 -> 0.09`), co-assembling with `FAM174A` into a 2:2 *TMEM168*$_2$–*FAM174A*$_2$ heterotetramer (`~12.8 nm` TM midplane span).
4. **Atomic mechanism of Brugada `p.Arg539Gln` and human missense constraint:** Invariant `Arg539` (`732/732`, `100.0%`) staples strand $\beta3$ (`Thr497.OG1`, `2.79 Å`) to the returning C-terminal clasp (`Thr688.O`, `2.68 Å`). Brugada `p.Arg539Gln` retains `Thr497` (`2.70 Å`) and `FAM174A` binding (`ipTM = 0.43`) while selectively severing the `539–Thr688.O` clasp bond by `+1.02 Å` (`2.68 -> 3.69 Å`) in `5/5` AF3 models. Across 807,162 exomes/genomes in gnomAD v4, 650-Myr invariant sites show significant missense depletion (`Mis/Syn = 1.83` vs. `3.36`, two-sided Fisher `P = 0.011`), prioritizing six zero-gnomAD ClinVar VUSs (`p.Gly504Arg`, `p.Glu393Lys`, `p.Ser503Gly`, `p.Asp576Val`, `p.His628Tyr`, and `p.His505Asn`) for future functional testing.

---

## Repository Layout

```text
tmem168-clancd-pseudoprotease/
├── preprint/
│   ├── tmem168_preprint.tex               # Preprint LaTeX manuscript (pure black Arial typography)
│   ├── tmem168_preprint.pdf               # Compiled 12-page vector PDF
│   └── figures/                           # Native Fignimble (pachterlab/Fignimble) project
│       ├── style.py                       # Shared Nature styling, matte palette, and relative paths
│       ├── graphical_abstract.py          # Graphical Abstract
│       ├── fig1.py ... fig4.py            # Main Figures 1-4 (183 mm double-column layout)
│       ├── panels/                        # Modular Matplotlib + py2Dmol-style 3D vector cartoon panels
│       ├── rendered/                      # Exported vector PDFs
│       └── build_all.sh                   # One-command preflight check + export script
├── data/
│   ├── fig_datasets.json                  # Unified verified figure dataset regenerated by script 01
│   ├── tmem168_orthologs_mafft.afa        # 754-species IPR029713 MAFFT alignment
│   ├── tmem168_orthologs_meta.json        # Taxonomic lineages for all 754 orthologs
│   ├── tmem168_conservation_697.json      # Residue-level conservation, Z-profile, and pLDDT
│   ├── gnomad_v4_tmem168.json             # gnomAD v4 coding variants and gene constraint metrics
│   ├── clinvar_tmem168_summaries.json     # Raw ClinVar variant summaries for TMEM168
│   ├── clinvar_missense_mapped.json       # Mapped 88 ClinVar missense variants
│   ├── af3_24job_audit.json               # Quantitative audit of AF3 Jobs 01-24
│   ├── triple_check_audit.txt             # End-to-end verification log of all reported metrics
│   ├── structures/                        # AFDB/PDB models (human TMEM168, PIGK, 4AWB, 8 orthologs)
│   ├── af3_server_inputs/                 # Official AlphaFold Server JSON inputs for all 30 jobs
│   └── af3_models/                        # Summary confidences (all 30 jobs) + key model CIFs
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
│   └── 10_triple_check_audit.py           # Independent numerical and geometric triple-check
├── CITATION.cff
└── LICENSE
```

---

## Reproducing Figures and the Preprint

### 1. Regenerate the unified figure dataset from raw alignments and variant files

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
- Upstream public reference databases and tools: AlphaFold Protein Structure Database v6 (`CC-BY-4.0`), AlphaFold Server (AlphaFold 3), Foldseek, UniProtKB (`CC-BY-4.0`), InterPro, CATH-TED, gnomAD v4 (`CC0`), NCBI ClinVar, STRING v12, EBI IntAct, BioPlex 2.0/3.0, and Human Protein Atlas.
