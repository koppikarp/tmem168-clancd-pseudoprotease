#!/usr/bin/env python3
"""
ENGINE 4 — Stage 2:
Fetches AFDB v6 PDBs for:
  (A) ALL 187 zero-Pfam, zero-PDB human Swiss-Prot proteins (300..2200 aa)
  (B) Top 113 multi-domain OMIM disease proteins (MIM >= 3, Pfam <= 3) with a >= 160 aa unannotated PDB-absent gap
And detects TIGHTLY FOLDED, COMPACT GLOBULAR UNANNOTATED DOMAINS:
  - Contiguous >= 95 aa segment inside the unannotated gap with mean pLDDT >= 80
  - High long-range C-alpha contact density (|i - j| >= 20, d_CA <= 9.0 A, mean >= 1.8 contacts/residue)
    -> IMMEDIATELY eliminates all coiled-coils, elongated collagen helices, and disordered stretches!
Crops each discovered dark globular domain into `data/engine4_dark_domains/cropped_pdbs/` for Foldseek!
"""
import json, math, socket, time, urllib.error, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
UP_CACHE = BASE / "data" / "engine4_dark_domains" / "human_uniprot_features.json"
CROP_DIR = BASE / "data" / "engine4_dark_domains" / "cropped_pdbs"
OUT_JSON = BASE / "results" / "engine4_globular_dark_domains.json"
CROP_DIR.mkdir(parents=True, exist_ok=True)

entries = json.loads(UP_CACHE.read_text())

# Build target list: (acc, gene, L, desc, n_mim, n_pfam, n_pdbs, category, gap_lo, gap_hi)
targets = {}
for e in entries:
    acc = e["primaryAccession"]
    L = e["sequence"]["length"]
    if L < 300 or L > 2200: continue
    gene = e["genes"][0]["geneName"]["value"] if e.get("genes") else acc
    desc = e.get("proteinDescription",{}).get("recommendedName",{}).get("fullName",{}).get("value","")
    xrefs = e.get("uniProtKBCrossReferences", [])
    pfams = [x["id"] for x in xrefs if x["database"]=="Pfam"]
    pdbs  = [x["id"] for x in xrefs if x["database"]=="PDB"]
    mims  = [x["id"] for x in xrefs if x["database"]=="MIM"]

    # Mask known domains/TMs/repeats/coils/PDBs
    masked = [False] * (L + 1)
    for f in e.get("features", []):
        ft = f.get("type", "")
        loc = f.get("location", {})
        s = loc.get("start", {}).get("value")
        en = loc.get("end", {}).get("value")
        if not isinstance(s, int) or not isinstance(en, int): continue
        if ft in ("Domain", "Repeat", "Zinc finger", "Transmembrane", "Intramembrane", "Coiled coil"):
            for p in range(max(1, s), min(L, en) + 1): masked[p] = True
    for x in xrefs:
        if x["database"] == "PDB":
            for pr in x.get("properties", []):
                if pr.get("key") == "Chains":
                    for part in pr.get("value", "").split(","):
                        if "=" in part and "-" in part:
                            try:
                                a, b = part.split("=")[1].strip().split("-")[:2]
                                for p in range(max(1, int(a)), min(L, int(b)) + 1): masked[p] = True
                            except Exception: pass

    # Find longest unannotated gap
    best_lo, best_hi = 0, -1
    i = 1
    while i <= L:
        if not masked[i]:
            j = i
            while j <= L and not masked[j]: j += 1
            if (j - i) > (best_hi - best_lo + 1):
                best_lo, best_hi = i, j - 1
            i = j
        else:
            i += 1
    gl = best_hi - best_lo + 1

    if len(pfams) == 0 and len(pdbs) == 0 and gl >= 120:
        targets[acc] = {
            "acc": acc, "gene": gene, "len": L, "desc": desc,
            "n_mim": len(mims), "n_pfam": 0, "n_pdbs": 0,
            "cat": "ZERO_PFAM", "gap_lo": best_lo, "gap_hi": best_hi
        }
    elif len(mims) >= 3 and len(pfams) <= 3 and 160 <= gl <= 460 and not gene.startswith(("COL", "MYH", "KRT")):
        targets[acc] = {
            "acc": acc, "gene": gene, "len": L, "desc": desc,
            "n_mim": len(mims), "n_pfam": len(pfams), "n_pdbs": len(pdbs),
            "cat": "OMIM_HIDDEN_GAP", "gap_lo": best_lo, "gap_hi": best_hi
        }

# Keep all ZERO_PFAM + top 120 OMIM_HIDDEN_GAP (by n_mim desc, n_pfam asc, n_pdbs desc)
zp = [t for t in targets.values() if t["cat"] == "ZERO_PFAM"]
og = sorted([t for t in targets.values() if t["cat"] == "OMIM_HIDDEN_GAP"], key=lambda x: (-x["n_mim"], x["n_pfam"], -x["n_pdbs"]))[:120]
scan_list = sorted(zp + og, key=lambda x: (-x["n_mim"], x["n_pfam"], x["gene"]))
print(f"Scanning {len(scan_list)} targets ({len(zp)} ZERO_PFAM + {len(og)} OMIM_HIDDEN_GAP) against AFDB v6...", flush=True)

# Quick connectivity check on first accession (fail fast if offline sandbox!)
test_req = urllib.request.Request(f"https://alphafold.ebi.ac.uk/files/AF-{scan_list[0]['acc']}-F1-model_v6.pdb", headers={"User-Agent": "AntigravityResearch/1.0"})
urllib.request.urlopen(test_req, timeout=10).read(100)

def fetch_pdb(acc):
    url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
    for attempt in range(4):
        try:
            time.sleep(0.18)
            req = urllib.request.Request(url, headers={"User-Agent": "AntigravityResearch/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                return acc, r.read().decode("utf-8", errors="ignore"), 200
        except urllib.error.HTTPError as he:
            if he.code == 404: return acc, None, 404
            time.sleep(1.5 * (2 ** attempt))
        except Exception:
            time.sleep(1.0 * (attempt + 1))
    return acc, None, 429

def analyze_gap(t, pdb_text):
    ca, plddt = {}, {}
    lines_by_res = {}
    for ln in pdb_text.splitlines():
        if not ln.startswith("ATOM  "): continue
        ri = int(ln[22:26])
        lines_by_res.setdefault(ri, []).append(ln)
        if ln[12:16].strip() == "CA":
            ca[ri] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
            plddt[ri] = float(ln[60:66])
    if not ca: return None
    L = max(ca)
    glo, ghi = t["gap_lo"], min(t["gap_hi"], L)
    if ghi - glo + 1 < 95: return None

    # Find longest contiguous high-pLDDT segment (rolling 9-aa mean >= 75) inside [glo..ghi]
    roll9 = {}
    for r in range(glo, ghi + 1):
        vals = [plddt[q] for q in range(max(glo, r-4), min(ghi, r+4)+1) if q in plddt]
        roll9[r] = sum(vals)/len(vals) if vals else 0.0

    best_seg = None
    i = glo
    while i <= ghi:
        if roll9[i] >= 75.0:
            j = i
            while j <= ghi and roll9[j] >= 75.0: j += 1
            slen = j - i
            if slen >= 95:
                m_pld = sum(plddt[r] for r in range(i, j) if r in plddt) / slen
                if m_pld >= 80.0:
                    # Compute long-range C-alpha contact density (|a - b| >= 20, d_CA <= 9.0 A) INSIDE [i..j-1]
                    # True globular folds have >= 1.8 LR contacts/res; coiled coils / single helices have ~0.0-0.6!
                    lr_contacts = 0
                    res_list = [r for r in range(i, j) if r in ca]
                    for idx_a in range(len(res_list)):
                        ra = res_list[idx_a]; xa, ya, za = ca[ra]
                        for idx_b in range(idx_a + 20, len(res_list)):
                            rb = res_list[idx_b]; xb, yb, zb = ca[rb]
                            if abs(xa-xb)<=9.0 and abs(ya-yb)<=9.0 and abs(za-zb)<=9.0:
                                if (xa-xb)**2 + (ya-yb)**2 + (za-zb)**2 <= 81.0:
                                    lr_contacts += 2
                    lr_dens = lr_contacts / max(1, len(res_list))
                    # Check compactness: Rg / N^(1/3)
                    cx = sum(ca[r][0] for r in res_list)/len(res_list)
                    cy = sum(ca[r][1] for r in res_list)/len(res_list)
                    cz = sum(ca[r][2] for r in res_list)/len(res_list)
                    rg = math.sqrt(sum((ca[r][0]-cx)**2+(ca[r][1]-cy)**2+(ca[r][2]-cz)**2 for r in res_list)/len(res_list))
                    compact = rg / (len(res_list) ** (1/3))  # globular ~2.2-3.6; elongated helix > 5.0!
                    if lr_dens >= 1.8 and compact <= 4.2:
                        if best_seg is None or (m_pld * lr_dens) > (best_seg["mean_plddt"] * best_seg["lr_dens"]):
                            best_seg = {
                                **t, "dom_lo": i, "dom_hi": j - 1, "dom_len": slen,
                                "mean_plddt": round(m_pld, 1), "lr_dens": round(lr_dens, 2),
                                "rg": round(rg, 1), "compact": round(compact, 2)
                            }
            i = j
        else:
            i += 1
    if best_seg:
        # Write cropped PDB!
        out_lines = []
        for r in range(best_seg["dom_lo"], best_seg["dom_hi"] + 1):
            out_lines.extend(lines_by_res.get(r, []))
        out_lines.append("END")
        crop_path = CROP_DIR / f"{t['gene']}_{t['acc']}_{best_seg['dom_lo']}_{best_seg['dom_hi']}.pdb"
        crop_path.write_text("\n".join(out_lines) + "\n")
        best_seg["crop_pdb"] = str(crop_path)
    return best_seg

t0 = time.time()
ok = n404 = err = 0
gems = []
with ThreadPoolExecutor(max_workers=2) as ex:
    futs = {ex.submit(fetch_pdb, t["acc"]): t for t in scan_list}
    for fut in as_completed(futs):
        t = futs[fut]
        acc, pdb_text, code = fut.result()
        if not pdb_text:
            if code == 404: n404 += 1
            else: err += 1
            continue
        ok += 1
        res = analyze_gap(t, pdb_text)
        if res:
            gems.append(res)
            print(f"  [DARK GLOBULAR DOMAIN!] {res['gene']:11s} ({res['acc']}, {res['cat']:15s}, MIM={res['n_mim']}, Pfam={res['n_pfam']}, PDB={res['n_pdbs']}) | dom {res['dom_lo']:4d}-{res['dom_hi']:<4d} ({res['dom_len']:3d}aa) | pLDDT={res['mean_plddt']} LR={res['lr_dens']} Cmp={res['compact']} | {res['desc'][:36]}", flush=True)
        if (ok + n404 + err) % 50 == 0 or (ok + n404 + err) == len(scan_list):
            print(f"  Progress {ok+n404+err}/{len(scan_list)} (ok={ok}, 404={n404}, err={err}, dark_doms={len(gems)}, {time.time()-t0:.1f}s)", flush=True)

gems.sort(key=lambda x: (-x["n_mim"], x["n_pfam"], -x["lr_dens"], -x["mean_plddt"]))
OUT_JSON.write_text(json.dumps(gems, indent=2))
print(f"\nDONE Engine 4 Stage 2! Found {len(gems)} TIGHTLY FOLDED COMPACT GLOBULAR UNANNOTATED HUMAN DOMAINS!")
