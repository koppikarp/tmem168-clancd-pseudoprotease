#!/usr/bin/env python3
"""
Step 27d: Generate validated AlphaFold Server JSON inputs (dialect='alphafoldserver', version=1)
for the 24-job TMEM168 (Q9H0V1) deep-dive panel.
"""
import json
from pathlib import Path

DATA = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt/data/tmem168_deepdive")
OUT = DATA / "af3_server_inputs"
INDIV = OUT / "individual"
INDIV.mkdir(parents=True, exist_ok=True)

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def mutate(seq, pos_1based, wt, mut):
    actual = seq[pos_1based - 1]
    assert actual == wt, f"Expected {wt} at pos {pos_1based}, found {actual}"
    return seq[:pos_1based - 1] + mut + seq[pos_1based:]


def make_job(name, chains, seed=1):
    """
    Build a strict alphafoldserver dialect job dict.
    chains: list of (sequence, count)
    """
    seq_objs = []
    total_aa = 0
    for seq, count in chains:
        bad = set(seq) - VALID_AA
        assert not bad, f"Invalid residues {bad} in job {name}"
        seq_objs.append({
            "proteinChain": {
                "sequence": seq,
                "count": count,
                "useStructureTemplate": True,
            }
        })
        total_aa += len(seq) * count
    assert total_aa <= 5000, f"Job {name} exceeds 5000 tokens ({total_aa})"
    return {
        "name": name,
        "modelSeeds": [seed],
        "sequences": seq_objs,
        "dialect": "alphafoldserver",
        "version": 1,
    }, total_aa


def main():
    q9 = json.loads((DATA / "Q9H0V1_uniprot.json").read_text())
    wt = q9["sequence"]["value"]
    assert len(wt) == 697

    partners = json.loads((DATA / "partner_sequences.json").read_text())

    def pseq(key, start_1=1, end_1=None):
        s = partners[key]["sequence"]
        return s[start_1 - 1:end_1]

    # Mutants (verified WT residue before substitution)
    r539q = mutate(wt, 539, "R", "Q")
    g504r = mutate(wt, 504, "G", "R")
    h505n = mutate(wt, 505, "H", "N")
    e393k = mutate(wt, 393, "E", "K")
    dcclasp = wt[:679]

    batch1_specs = [
        ("01_TMEM168_homodimer", [(wt, 2)], "Test homodimerization via Clan CD or 12-TM bundle"),
        ("02_TMEM168_FAM174A_mature", [(wt, 1), (pseq("FAM174A", 30), 1)], "#1 BioPlex Co-IP partner (STRING exp=0.813, 3x IntAct); mature 30-190"),
        ("03_TMEM168_FAM174B_mature", [(wt, 1), (pseq("FAM174B", 27), 1)], "FAM174B paralog cross-validation (Golgi/ER single-pass TM); mature 27-159"),
        ("04_TMEM168_PIGP", [(wt, 1), (pseq("PIGP"), 1)], "IntAct Y2H GPI-anchor biosynthesis ER subunit (2-TM)"),
        ("05_TMEM168_NETO2_mature", [(wt, 1), (pseq("NETO2", 23), 1)], "IntAct BioPlex Co-IP ion-channel auxiliary subunit; mature 23-525"),
        ("06_TMEM168_TTMP", [(wt, 1), (pseq("TTMP"), 1)], "IntAct BioPlex Co-IP ER single-pass TM partner"),
        ("07_TMEM168_SARS2_ORF7a_mature", [(wt, 1), (pseq("SARS2_ORF7a", 16), 1)], "IntAct Co-IP viral Golgi/ER single-pass TM protein; mature 16-121"),
        ("08_TMEM168_ATP2B2", [(wt, 1), (pseq("ATP2B2"), 1)], "#2 BioPlex Co-IP (STRING exp=0.506, 2x IntAct); 10-TM PMCA2 Ca2+ ATPase"),
        ("09_TMEM168_SCN5A_full", [(wt, 1), (pseq("SCN5A"), 1)], "Full-length Brugada cardiac sodium channel Nav1.5 (2016 aa)"),
        ("10_TMEM168_WT_CRYAB", [(wt, 1), (pseq("CRYAB"), 1)], "WT TMEM168 + alphaB-crystallin (Brugada chaperone baseline)"),
        ("11_TMEM168_R539Q_CRYAB", [(r539q, 1), (pseq("CRYAB"), 1)], "Brugada mutant R539Q + alphaB-crystallin (aberrant recruitment test)"),
        ("12_TMEM168_SPP1_Osteopontin_mature", [(wt, 1), (pseq("SPP1_OSTEOPONTIN", 17), 1)], "Published Sci Rep 2017 lumenal/secreted partner; mature 17-314"),
    ]

    batch2_specs = [
        ("13_TMEM168_WT_monomer_AF3", [(wt, 1)], "AF3 WT monomer baseline for matched mutant comparison"),
        ("14_TMEM168_R539Q_monomer", [(r539q, 1)], "Brugada p.Arg539Gln monomer: test C-clasp / Clan CD destabilization"),
        ("15_TMEM168_G504R_monomer", [(g504r, 1)], "Zero-gnomAD ClinVar VUS p.Gly504Arg (co-submitted with R539Q, next to His505)"),
        ("16_TMEM168_H505N_monomer", [(h505n, 1)], "Zero-gnomAD ClinVar VUS p.His505Asn (pseudo-catalytic His505 itself)"),
        ("17_TMEM168_E393K_monomer", [(e393k, 1)], "Zero-gnomAD ClinVar VUS p.Glu393Lys (100%-invariant intramembrane triad)"),
        ("18_TMEM168_dCclasp_1_679", [(dcclasp, 1)], "C-clasp deletion (1-679): test requirement of lumenal clasp for Clan CD fold"),
        ("19_TMEM168_FAM174C_mature", [(wt, 1), (pseq("FAM174C", 27), 1)], "FAM174C third paralog specificity test; mature 27-132"),
        ("20_TMEM168_R539Q_FAM174A_mature", [(r539q, 1), (pseq("FAM174A", 30), 1)], "Does Brugada p.R539Q disrupt or alter FAM174A binding?"),
        ("21_TMEM168_TRIM67", [(wt, 1), (pseq("TRIM67"), 1)], "STRING exp=0.457 E3 ubiquitin ligase"),
        ("22_TMEM168_NEDD4L", [(wt, 1), (pseq("NEDD4L"), 1)], "Brugada Nedd4-2 E3 ubiquitin ligase"),
        ("23_TMEM168_CRKL", [(wt, 1), (pseq("CRKL"), 1)], "IntAct validated Y2H interactor"),
        ("24_TMEM168_PIGT_mature", [(wt, 1), (pseq("PIGT", 22), 1)], "GPI-T lumenal subunit PIGT cross-reactivity / negative control"),
    ]

    b1_jobs, b2_jobs = [], []
    md_lines = [
        "# TMEM168 (Q9H0V1) AlphaFold Server Input Bundle (24 Jobs)",
        "",
        "All files use the strict official **`alphafoldserver`** JSON dialect (`version: 1`) and are validated for standard amino acids and token counts (`<= 5,000` aa/job).",
        "",
        "## How to Upload to AlphaFold Server",
        "1. Open https://alphafoldserver.com",
        "2. Click **Upload JSON** and upload either:",
        "   - `all_24_jobs_combined.json` (all 24 jobs at once — fits inside 1 day's 30-job quota!), OR",
        "   - `batch1_core_12jobs.json` first, followed by `batch2_mutants_and_extended_12jobs.json`.",
        "3. Download the resulting `.zip` archives into `human_mechanism_hunt/data/tmem168_deepdive/af3_outputs/` and let me analyze the ipTM, PAE matrices, contact interfaces, and C-clasp / gating-loop shifts!",
        "",
        "## Batch 1 — Core Complex & Mechanism Screen (12 Jobs)",
        "| # | Job Name | Total aa | Hypothesis / Evidence |",
        "|---|---|---:|---|",
    ]

    for idx, (name, chains, desc) in enumerate(batch1_specs, 1):
        job, tot = make_job(name, chains, seed=1)
        b1_jobs.append(job)
        (INDIV / f"{name}.json").write_text(json.dumps([job], indent=2))
        md_lines.append(f"| {idx} | `{name}` | {tot} | {desc} |")
        print(f"  [B1] {name:38s} total={tot:4d} aa")

    md_lines.extend([
        "",
        "## Batch 2 — Matched Monomer Mutants & Extended Partners (12 Jobs)",
        "| # | Job Name | Total aa | Hypothesis / Evidence |",
        "|---|---|---:|---|",
    ])
    for idx, (name, chains, desc) in enumerate(batch2_specs, 13):
        job, tot = make_job(name, chains, seed=1)
        b2_jobs.append(job)
        (INDIV / f"{name}.json").write_text(json.dumps([job], indent=2))
        md_lines.append(f"| {idx} | `{name}` | {tot} | {desc} |")
        print(f"  [B2] {name:38s} total={tot:4d} aa")

    (OUT / "batch1_core_12jobs.json").write_text(json.dumps(b1_jobs, indent=2))
    (OUT / "batch2_mutants_and_extended_12jobs.json").write_text(json.dumps(b2_jobs, indent=2))
    (OUT / "all_24_jobs_combined.json").write_text(json.dumps(b1_jobs + b2_jobs, indent=2))
    (OUT / "README_RUN_GUIDE.md").write_text("\n".join(md_lines) + "\n")
    print(f"\nWrote 24 validated AlphaFold Server JSON jobs to: {OUT}")


if __name__ == "__main__":
    main()
