#!/usr/bin/env python3
"""
ENGINE 4 — Stage 3:
Run Foldseek 3D structural homology search (pdb100, afdb-swissprot) on the 14 genuinely
uncharacterized ZERO-PFAM, ZERO-PDB compact globular human domains cropped in Stage 2!
"""
import json, subprocess
from pathlib import Path

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
RES_DIR = BASE / "results" / "foldseek_engine4"
RES_DIR.mkdir(parents=True, exist_ok=True)
SKILL_SCRIPT = "/Users/pratik/.gemini/config/plugins/structural-biology/skills/foldseek_structural_search/scripts/search.py"

TARGETS = {
    "FAM169A", "IFI44L", "TMEM168", "KIAA0513", "FAM187B", "TTC38", "HEATR9",
    "OSGIN2", "OSGIN1", "PCED1A", "CFAP221", "SPATA22", "LRRC41", "C1GALT1C1"
}

gems = json.loads((BASE / "results" / "engine4_globular_dark_domains.json").read_text())
sel = [g for g in gems if g["gene"] in TARGETS]
print(f"Running Foldseek (pdb100, afdb-swissprot) on {len(sel)} ZERO-PFAM cropped human domains...\n", flush=True)

summary = []
for i, g in enumerate(sel, 1):
    gene, acc, pdb_path = g["gene"], g["acc"], Path(g["crop_pdb"])
    out_json = RES_DIR / f"{gene}_{acc}_fs.json"
    out_md = RES_DIR / f"{gene}_{acc}_fs.md"
    if not out_md.exists() or out_md.stat().st_size < 50:
        cmd = [
            "/opt/homebrew/bin/uv", "run", SKILL_SCRIPT,
            str(pdb_path), "-o", str(out_json),
            "--databases", "pdb100,afdb-swissprot",
        ]
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        if p.returncode == 0 and "| Target" in p.stdout:
            out_md.write_text(p.stdout)
        else:
            print(f"  [{i:2d}] {gene:10s} FAILED rc={p.returncode}: {p.stdout[:160]} {p.stderr[:160]}", flush=True)
            continue

    lines = [ln for ln in out_md.read_text().splitlines() if ln.startswith("|") and not ln.startswith("|---") and not ln.startswith("| Target")]
    nonself = []
    for ln in lines:
        cols = [c.strip() for c in ln.strip("|").split("|")]
        if len(cols) < 6: continue
        tl = cols[0].lower()
        if acc.lower() in tl or gene.lower() in tl or "uncharacterized" in tl or "upf0" in tl or "duf" in tl:
            continue
        nonself.append(cols)
    print(f"  [{i:2d}] {gene:10s} ({acc}, dom {g['dom_lo']}-{g['dom_hi']}={g['dom_len']}aa, pLDDT={g['mean_plddt']}, MIM={g['n_mim']}) -> {len(nonself)} non-self hits:", flush=True)
    for c in nonself[:5]:
        print(f"       {c[0][:68]:68s} | qcov={c[1]:6s} | prob={c[2]:5s} | eval={c[3]:9s} | seqid={c[4]:5s} | aln={c[5]}", flush=True)
    summary.append({**g, "top_nonself": nonself[:8]})

(BASE / "results" / "engine4_foldseek_summary.json").write_text(json.dumps(summary, indent=2))
print("\nDONE! Saved results/engine4_foldseek_summary.json", flush=True)
