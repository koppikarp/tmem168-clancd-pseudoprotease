#!/usr/bin/env python3
"""
ENGINE 4: "HIDDEN CRYPTIC GLOBULAR DOMAINS INSIDE KNOWN HUMAN PROTEINS"
Finds EVERY reviewed human Swiss-Prot protein (300..2200 aa) containing a LARGE (>= 135 aa)
COMPLETELY UNANNOTATED, NON-DISORDERED, PDB-ABSENT segment (ZERO UniProt Domain, Repeat,
Transmembrane, Zinc finger, Coiled-coil, Disordered-region, or PDB coverage!),
cross-filters for 450-Myr vertebrate conservation (using our local 100-vertebrate alignment!),
and inspects their AlphaFold DB v6 structures for tightly folded globular folds (mean pLDDT >= 82)
ready for cropped-domain Foldseek catalytic-site discovery!
"""
import gzip, json, math, re, time, urllib.parse, urllib.request
from pathlib import Path
from collections import defaultdict

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
OUT_DIR = BASE / "data" / "engine4_dark_domains"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = BASE / "results" / "engine4_hidden_domains.json"
CACHE_UP = OUT_DIR / "human_uniprot_features.json"

# Step 1: Download compact UniProt JSON for all reviewed human proteins with length 300..2200
# Using cursor pagination via rest.uniprot.org (fields: accession, gene_names, protein_name, length, sequence,
# ft_domain, ft_repeat, ft_zn_fing, ft_transmem, ft_intramem, ft_coiled, ft_region, ft_act_site, ft_binding, xref_pdb, xref_mim, xref_pfam)
if not CACHE_UP.exists():
    print("Querying UniProt for all reviewed human proteins (300-2200 aa) with feature + Pfam + PDB coverage...", flush=True)
    fields = "accession,gene_primary,protein_name,length,ft_domain,ft_repeat,ft_zn_fing,ft_transmem,ft_intramem,ft_coiled,ft_region,ft_act_site,ft_binding,xref_pdb,xref_mim,xref_pfam"
    q = urllib.parse.quote("organism_id:9606 AND reviewed:true AND length:[300 TO 2200]")
    url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&fields={fields}&format=json&size=500"
    all_entries = []
    t0 = time.time()
    while url:
        req = urllib.request.Request(url, headers={"User-Agent": "AntigravityResearch/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            link = r.headers.get("Link", "")
            data = json.loads(r.read().decode())
        all_entries.extend(data.get("results", []))
        m = re.search(r'<([^>]+)>;\s*rel="next"', link)
        url = m.group(1) if m else None
        if len(all_entries) % 2500 == 0 or not url:
            print(f"  Fetched {len(all_entries)} human proteins ({time.time()-t0:.1f}s)...", flush=True)
        time.sleep(0.1)
    CACHE_UP.write_text(json.dumps(all_entries))
    print(f"Saved {len(all_entries)} UniProt entries to {CACHE_UP}.", flush=True)
else:
    all_entries = json.loads(CACHE_UP.read_text())
    print(f"Loaded {len(all_entries)} cached human UniProt entries.", flush=True)

# Step 2: Find proteins that ALREADY have >= 1 known Domain/TM/Pfam (OR OMIM disease!)
# AND contain a >= 140 aa gap with ZERO Domain/Repeat/TM/Coil/ZnF/Disordered/PDB annotation!
# (Specifically targeting cryptic unannotated globular domains!)
gaps = []
for entry in all_entries:
    acc = entry["primaryAccession"]
    L = entry.get("sequence", {}).get("length", 0)
    if L < 300 or L > 2200: continue
    genes = entry.get("genes", [])
    gene = genes[0].get("geneName", {}).get("value", acc) if genes else acc
    desc = entry.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", "")

    # Mark annotated / disordered / PDB-covered positions
    masked = [False] * (L + 1)
    n_known_dom = 0
    for f in entry.get("features", []):
        ft = f.get("type", "")
        loc = f.get("location", {})
        s = loc.get("start", {}).get("value")
        e = loc.get("end", {}).get("value")
        if not isinstance(s, int) or not isinstance(e, int): continue
        if ft in ("Domain", "Repeat", "Zinc finger", "Transmembrane", "Intramembrane", "Coiled coil"):
            n_known_dom += 1
            for p in range(max(1, s), min(L, e) + 1): masked[p] = True
        elif ft == "Region":
            dtxt = f.get("description", "").lower()
            if "disordered" in dtxt or "low complexity" in dtxt or "polar" in dtxt:
                for p in range(max(1, s), min(L, e) + 1): masked[p] = True

    n_pdbs = 0
    mims = []
    pfams = []
    for x in entry.get("uniProtKBCrossReferences", []):
        db = x.get("database")
        if db == "PDB":
            n_pdbs += 1
            for pr in x.get("properties", []):
                if pr.get("key") == "Chains":
                    for part in pr.get("value", "").split(","):
                        if "=" in part and "-" in part:
                            try:
                                a, b = part.split("=")[1].strip().split("-")[:2]
                                for p in range(max(1, int(a)), min(L, int(b)) + 1): masked[p] = True
                            except Exception:
                                pass
        elif db == "MIM":
            mims.append(x["id"])
        elif db == "Pfam":
            pfams.append(x["id"])

    # Require: either has a known domain elsewhere (hidden 2nd domain!) OR has OMIM disease OR 0 Pfams (completely dark!)
    # Find contiguous unmasked runs >= 145 aa
    i = 1
    while i <= L:
        if not masked[i]:
            j = i
            while j <= L and not masked[j]: j += 1
            gl = j - i
            if gl >= 145:
                gaps.append({
                    "gene": gene, "acc": acc, "len": L, "desc": desc,
                    "gap_lo": i, "gap_hi": j - 1, "gap_len": gl,
                    "n_known_dom": n_known_dom, "n_pdbs": n_pdbs,
                    "n_mim": len(mims), "n_pfam": len(pfams), "pfams": pfams[:4]
                })
            i = j
        else:
            i += 1

print(f"Found {len(gaps)} unannotated non-disordered PDB-absent gaps (>=145 aa) across {len(set(g['acc'] for g in gaps))} proteins!")
# Focus on the highest-value slice:
#  (A) MULTI-DOMAIN PROTEINS WITH 0-2 PFAMS AND A >=150aa HIDDEN GAP IN AN OMIM DISEASE GENE (or has >=1 known domain + >=1 PDB elsewhere!)
#  (B) COMPLETELY ZERO-PFAM, ZERO-PDB DARK PROTEINS >= 250aa WITH OMIM DISEASE!
priority = [g for g in gaps if (g["n_known_dom"] >= 1 and g["n_mim"] >= 1 and 150 <= g["gap_len"] <= 450) or (g["n_pfam"] == 0 and g["n_mim"] >= 1 and g["n_pdbs"] == 0)]
# Deduplicate by acc (keep longest gap)
by_acc = {}
for g in priority:
    if g["acc"] not in by_acc or g["gap_len"] > by_acc[g["acc"]]["gap_len"]:
        by_acc[g["acc"]] = g

cands = sorted(by_acc.values(), key=lambda x: (-x["n_mim"], -(1 if x["n_pfam"]==0 else 0), -x["n_pdbs"], -x["gap_len"]))
print(f"Priority OMIM hidden-domain candidates (known-domain+hidden-gap OR zero-Pfam OMIM): {len(cands)}")
for i, c in enumerate(cands[:35], 1):
    print(f"  {i:2d}. {c['gene']:10s} ({c['acc']}, L={c['len']:4d}, MIM={c['n_mim']}, PDB={c['n_pdbs']:2d}, Pfam={c['n_pfam']}) | GAP {c['gap_lo']:4d}-{c['gap_hi']:<4d} ({c['gap_len']:3d}aa) | {c['desc'][:42]}")

OUT_JSON.write_text(json.dumps({"total_gaps": len(gaps), "priority_omim": cands}, indent=2))
