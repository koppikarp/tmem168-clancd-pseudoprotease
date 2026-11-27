#!/usr/bin/env python3
"""Track 3: Orthogonal Public API Validations (ESMFold, GTEx 54-tissue co-expression, OpenTargets, Ensembl VEP).
Tests:
1. ESMFold (single-sequence PLM, ZERO MSA, ZERO AlphaFold) on TMEM168 Clan CD+clasp (418-697) and 12-TM (1-400).
   Validates fold RMSD vs AFDB & experimental crystal legumain (4AWB) + R539-T497-T688 geometry!
2. GTEx v2 API 54-tissue median expression co-expression: TMEM168 vs FAM174A, FAM174B, FAM174C, SCN5A, CRYAB, etc.
3. Open Targets GraphQL API: genetic/disease/GWAS associations for TMEM168 and FAM174A.
4. Ensembl VEP REST API: CADD, REVEL, AlphaMissense, SIFT, PolyPhen for p.Arg539Gln, 6 ClinVar VUSs, and benign gnomAD controls.
"""
import json
import math
import ssl
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np

HUNT = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DATA = HUNT / "data/tmem168_deepdive"
DARK = HUNT / "data/engine4_dark_domains"
OUT = HUNT / "results/tmem168_orthogonal"
OUT.mkdir(parents=True, exist_ok=True)


def http_req(url, data=None, headers=None, timeout=60):
    hdrs = {"User-Agent": "tmem168-orthogonal-audit/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_pdb_atoms(pdb_text):
    res = {}
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        r = int(line[22:26])
        an = line[12:16].strip()
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        bfac = float(line[60:66])
        res.setdefault(r, {"atoms": {}, "plddt": bfac})["atoms"][an] = xyz
        if an == "CA":
            res[r]["ca"] = xyz
            res[r]["plddt"] = bfac
    return res


def kabsch_rmsd(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T
    P_al = Pc @ R.T
    return float(np.sqrt(np.mean(np.sum((P_al - Qc) ** 2, axis=1))))


def run_esmfold():
    print("\n=== 1. ESMFOLD (SINGLE-SEQUENCE PLM, ZERO MSA, ZERO ALPHAFOLD) ===")
    up = json.loads((DATA / "Q9H0V1_uniprot.json").read_text())
    seq = up["sequence"]["value"]
    assert len(seq) == 697

    af2 = parse_pdb_atoms((DARK / "TMEM168_Q9H0V1_full.pdb").read_text())
    leg = parse_pdb_atoms((DARK / "4AWB_legumain.pdb").read_text())

    out = {}
    for tag, s, e in [("clancd_clasp_418_697", 418, 697), ("tm12_1_400", 1, 400)]:
        subseq = seq[s - 1 : e]
        pdb_path = OUT / f"esmfold_{tag}.pdb"
        if not pdb_path.exists():
            try:
                pdb_txt = http_req(
                    "https://api.esmatlas.com/foldSequence/v1/pdb/",
                    data=subseq.encode("utf-8"),
                    headers={"Content-Type": "text/plain"},
                    timeout=90,
                )
                pdb_path.write_text(pdb_txt)
            except Exception as ex:
                print(f"  ESMFold {tag} failed: {ex}")
                out[tag] = {"error": str(ex)}
                continue
        else:
            pdb_txt = pdb_path.read_text()

        esm = parse_pdb_atoms(pdb_txt)
        # Offset residue numbering back to human 1-based (r_human = r_esm + s - 1)
        esm_h = {r + s - 1: v for r, v in esm.items()}
        plddts = [v["plddt"] for v in esm_h.values()]
        # ESMFold pLDDT is 0-1 or 0-100; normalize to 0-100
        scale = 100.0 if max(plddts) <= 1.05 else 1.0
        mean_plddt = float(np.mean(plddts) * scale)

        info = {"n_res": len(esm_h), "mean_plddt": round(mean_plddt, 2)}
        if tag == "clancd_clasp_418_697":
            # RMSD over Clan CD body (430-635) and beta3-beta4 core (498-505, 539-547)
            rs_cd = [r for r in range(430, 636) if r in esm_h and r in af2]
            rs_core = list(range(498, 506)) + list(range(539, 548))
            rs_clasp = list(range(430, 636)) + list(range(680, 696))
            info["rmsd_vs_af2_430_635"] = round(kabsch_rmsd(np.array([esm_h[r]["ca"] for r in rs_cd]), np.array([af2[r]["ca"] for r in rs_cd])), 2)
            info["rmsd_vs_af2_core17"] = round(kabsch_rmsd(np.array([esm_h[r]["ca"] for r in rs_core]), np.array([af2[r]["ca"] for r in rs_core])), 2)
            info["rmsd_vs_af2_cd_plus_clasp"] = round(kabsch_rmsd(np.array([esm_h[r]["ca"] for r in rs_clasp]), np.array([af2[r]["ca"] for r in rs_clasp])), 2)
            # RMSD of ESMFold core17 directly against EXPERIMENTAL crystal legumain 4AWB (ZERO AlphaFold!)
            l_core = list(range(141, 149)) + list(range(181, 190))
            info["rmsd_vs_4AWB_crystal_core17"] = round(kabsch_rmsd(np.array([esm_h[r]["ca"] for r in rs_core]), np.array([leg[r]["ca"] for r in l_core])), 2)
            # Check Arg539-Thr497 and Arg539-Thr688.O distances in ESMFold!
            a539 = esm_h[539]["atoms"]
            a497 = esm_h[497]["atoms"]
            a688 = esm_h[688]["atoms"]
            d_539_497 = float(np.linalg.norm(a539["NE"] - a497["OG1"]))
            d_539_688 = min(float(np.linalg.norm(a539[a] - a688["O"])) for a in ("NH1", "NH2", "NE") if a in a539)
            info["esm_R539_T497_OG1"] = round(d_539_497, 2)
            info["esm_R539_T688_O"] = round(d_539_688, 2)
            info["esm_clasp_plddt"] = round(float(np.mean([esm_h[r]["plddt"] for r in range(680, 697)]) * scale), 1)
            info["esm_cd_plddt"] = round(float(np.mean([esm_h[r]["plddt"] for r in range(430, 636)]) * scale), 1)
        else:
            rs_tm = [r for r in range(36, 401) if r in esm_h and r in af2]
            info["rmsd_vs_af2_12tm"] = round(kabsch_rmsd(np.array([esm_h[r]["ca"] for r in rs_tm]), np.array([af2[r]["ca"] for r in rs_tm])), 2)
            info["esm_tm4_plddt"] = round(float(np.mean([esm_h[r]["plddt"] for r in range(118, 142)]) * scale), 1)
            info["esm_tm5_plddt"] = round(float(np.mean([esm_h[r]["plddt"] for r in range(153, 173)]) * scale), 1)
            # Check H309-E393 and T367-E393 intramembrane triad distances in ESMFold
            e393 = esm_h[393]["atoms"]
            h309 = esm_h[309]["atoms"]
            t367 = esm_h[367]["atoms"]
            d_eh = min(float(np.linalg.norm(e393[a] - h309[b])) for a in ("OE1", "OE2") for b in ("ND1", "NE2") if a in e393 and b in h309)
            d_et = min(float(np.linalg.norm(e393[a] - t367["OG1"])) for a in ("OE1", "OE2") if a in e393 and "OG1" in t367)
            info["esm_E393_H309"] = round(d_eh, 2)
            info["esm_E393_T367"] = round(d_et, 2)

        print(f"  ESMFold {tag}: {json.dumps(info)}")
        out[tag] = info
    return out


def run_gtex():
    print("\n=== 2. GTEx 54-TISSUE CO-EXPRESSION (ZERO ALPHAFOLD) ===")
    genes = {
        "TMEM168": "ENSG00000146802",
        "FAM174A": "ENSG00000174132",
        "FAM174B": "ENSG00000185442",
        "FAM174C": "ENSG00000180902",
        "SCN5A": "ENSG00000183873",
        "CRYAB": "ENSG00000109846",
        "NEDD4L": "ENSG00000049759",
        "ATP2B2": "ENSG00000157087",
        "NETO2": "ENSG00000171208",
        "SPP1": "ENSG00000118785",
    }
    # First resolve exact versioned gencodeIds via GTEx reference/gene endpoint
    gids = {}
    for sym, ens in genes.items():
        try:
            txt = http_req(f"https://gtexportal.org/api/v2/reference/gene?geneId={ens}")
            d = json.loads(txt).get("data", [])
            if d:
                gids[sym] = d[0]["gencodeId"]
        except Exception as ex:
            print(f"  GTEx gene lookup {sym} failed: {ex}")
    print(f"  Resolved GTEx gencodeIds: {len(gids)}/{len(genes)}")
    if "TMEM168" not in gids:
        return {"error": "TMEM168 gencodeId not resolved"}

    params = "&".join(f"gencodeId={urllib.parse.quote(g)}" for g in gids.values())
    url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8&{params}&itemsPerPage=1000"
    d = json.loads(http_req(url)).get("data", [])
    by_gene = {}
    for row in d:
        sym = row["geneSymbol"]
        by_gene.setdefault(sym, {})[row["tissueSiteDetailId"]] = float(row["median"])

    tissues = sorted(by_gene.get("TMEM168", {}).keys())
    print(f"  Retrieved {len(tissues)} GTEx tissues for TMEM168.")
    t_vec = np.array([math.log2(1.0 + by_gene["TMEM168"][t]) for t in tissues])

    def spearman(a, b):
        ra = np.argsort(np.argsort(a)).astype(float)
        rb = np.argsort(np.argsort(b)).astype(float)
        return float(np.corrcoef(ra, rb)[0, 1])

    corrs = {}
    for sym in genes:
        if sym == "TMEM168" or sym not in by_gene:
            continue
        v = np.array([math.log2(1.0 + by_gene[sym].get(t, 0.0)) for t in tissues])
        rp = float(np.corrcoef(t_vec, v)[0, 1])
        rs = spearman(t_vec, v)
        # Also print heart left ventricle & atrial appendage TPMs
        hv = by_gene[sym].get("Heart_Left_Ventricle", 0.0)
        ha = by_gene[sym].get("Heart_Atrial_Appendage", 0.0)
        corrs[sym] = {"pearson_log2tpm": round(rp, 3), "spearman": round(rs, 3), "heart_lv_tpm": round(hv, 2), "heart_aa_tpm": round(ha, 2)}
        print(f"  TMEM168 vs {sym:8s}: Pearson r={rp:+.3f}, Spearman rho={rs:+.3f} | Heart LV={hv:.1f}, AA={ha:.1f} TPM")
    hv_t = by_gene["TMEM168"].get("Heart_Left_Ventricle", 0.0)
    ha_t = by_gene["TMEM168"].get("Heart_Atrial_Appendage", 0.0)
    print(f"  TMEM168 Heart LV={hv_t:.1f}, AA={ha_t:.1f} TPM; top 5 tissues:",
          sorted(by_gene["TMEM168"].items(), key=lambda kv: -kv[1])[:5])
    return {"n_tissues": len(tissues), "tmem168_heart_lv": hv_t, "tmem168_heart_aa": ha_t, "correlations": corrs}


def run_opentargets():
    print("\n=== 3. OPEN TARGETS GENETIC ASSOCIATIONS (TMEM168 & FAM174A) ===")
    query = """
    query($id: String!) {
      target(ensemblId: $id) {
        approvedSymbol
        associatedDiseases(page: {index: 0, size: 12}) {
          count
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out = {}
    for sym, eid in [("TMEM168", "ENSG00000146802"), ("FAM174A", "ENSG00000174132")]:
        try:
            body = json.dumps({"query": query, "variables": {"id": eid}}).encode("utf-8")
            txt = http_req(
                "https://api.platform.opentargets.org/api/v4/graphql",
                data=body,
                headers={"Content-Type": "application/json"},
                timeout=30,
            )
            d = json.loads(txt)["data"]["target"]
            rows = d["associatedDiseases"]["rows"]
            print(f"  {sym} ({eid}): {d['associatedDiseases']['count']} associated traits; top hits:")
            clean = []
            for r in rows[:10]:
                dts = {x["id"]: round(x["score"], 3) for x in r["datatypeScores"]}
                print(f"    {r['disease']['name']:45s} score={r['score']:.3f} {dts}")
                clean.append({"disease": r["disease"]["name"], "score": round(r["score"], 3), "datatypes": dts})
            out[sym] = clean
        except Exception as ex:
            print(f"  OpenTargets {sym} failed: {ex}")
            out[sym] = {"error": str(ex)}
    return out


def run_vep():
    print("\n=== 4. ENSEMBL VEP (CADD / REVEL / ALPHAMISSENSE / SIFT / POLYPHEN) ===")
    # Map our key variants from gnomad_v4 + clinvar (GRCh38 pos/ref/alt)
    # TMEM168 is on chr7 minus strand! Pull exact GRCh38 coords from gnomad_v4_tmem168.json and clinvar_tmem168_summaries.json
    gn = json.loads((DATA / "gnomad_v4_tmem168.json").read_text())["data"]["gene"]["variants"]
    cv = json.loads((DATA / "clinvar_tmem168_summaries.json").read_text())
    cv_mapped = json.loads((HUNT / "results/tmem168_deepdive/clinvar_missense_mapped.json").read_text())

    # Target HGVS protein changes
    target_groups = {
        "BrS_pathogenic": ["p.Arg539Gln"],
        "ClinVar_prioritized": ["p.Gly504Arg", "p.Glu393Lys", "p.Ser503Gly", "p.Asp576Val", "p.His628Tyr", "p.His505Asn"],
        "gnomAD_benign_ClanCD": ["p.Gly659Ser", "p.Pro582Leu", "p.Thr550Ile", "p.Ile577Thr", "p.Val615Glu", "p.Arg645His", "p.Thr497Met", "p.Asp587Glu", "p.Trp680Cys", "p.Arg621Trp"],
    }
    wanted = {p: grp for grp, ps in target_groups.items() for p in ps}

    # Build VEP HGVS list using RefSeq NM_022484.4 (canonical TMEM168 transcript) or genomic coords
    hgvs_inputs = []
    label_map = {}
    # Find from gnomAD first (gives exact genomic chr7 pos ref alt)
    found_p = set()
    for v in gn:
        hp = v.get("hgvsp") or ""
        for p in wanted:
            if hp.endswith(p) and p not in found_p:
                s = f"7 {v['pos']} . {v['ref']} {v['alt']} . . ."
                hgvs_inputs.append(s)
                label_map[f"7:{v['pos']}:{v['ref']}/{v['alt']}"] = (p, wanted[p])
                found_p.add(p)

    # For zero-gnomAD ClinVar variants, grab genomic GRCh38 coords from clinvar_tmem168_summaries.json!
    res_cv = cv.get("result", cv)
    for uid, rec in res_cv.items():
        if not isinstance(rec, dict):
            continue
        title = rec.get("title", "")
        for p in wanted:
            if p not in found_p and f"({p})" in title:
                # Extract GRCh38 SPDI / variation_set
                vset = rec.get("variation_set", [])
                if vset:
                    locs = vset[0].get("variation_loc", [])
                    for loc in locs:
                        if loc.get("assembly_name") == "GRCh38":
                            spdi = vset[0].get("canonical_spdi", "")
                            # canonical_spdi is NC_000007.14:pos0:ref:alt
                            parts = spdi.split(":")
                            if len(parts) == 4:
                                pos1 = int(parts[1]) + 1
                                ref, alt = parts[2], parts[3]
                                s = f"7 {pos1} . {ref} {alt} . . ."
                                hgvs_inputs.append(s)
                                label_map[f"7:{pos1}:{ref}/{alt}"] = (p, wanted[p])
                                found_p.add(p)
                            break

    print(f"  Resolved {len(hgvs_inputs)}/{len(wanted)} target variants to GRCh38 coordinates for VEP.")
    if not hgvs_inputs:
        return {"error": "No variants resolved"}

    payload = json.dumps({
        "variants": hgvs_inputs,
        "AlphaMissense": 1,
        "CADD": 1,
        "REVEL": 1,
        "canonical": 1,
    }).encode("utf-8")
    txt = http_req(
        "https://rest.ensembl.org/vep/human/region?AlphaMissense=1&CADD=1&REVEL=1&canonical=1",
        data=payload,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        timeout=90,
    )
    vep_rows = json.loads(txt)
    results = []
    print(f"  {'Group':20s} {'Variant':13s} {'AM_score':>9s} {'AM_class':>17s} {'CADD':>6s} {'REVEL':>7s} {'SIFT':>7s} {'PolyPhen':>8s}")
    for vr in vep_rows:
        inp = vr.get("input", "").split()
        key = f"{inp[0]}:{inp[1]}:{inp[3]}/{inp[4]}"
        p_lbl, grp = label_map.get(key, (key, "?"))
        # Pick canonical ENST00000275692 / TMEM168 transcript
        tc_list = vr.get("transcript_consequences", [])
        tc = next((t for t in tc_list if t.get("gene_symbol") == "TMEM168" and t.get("canonical") == 1), None)
        if not tc:
            tc = next((t for t in tc_list if t.get("gene_symbol") == "TMEM168"), {})
        am = tc.get("alphamissense") or {}
        row = {
            "group": grp, "variant": p_lbl, "coord": key,
            "am_score": am.get("am_pathogenicity"),
            "am_class": am.get("am_class"),
            "cadd_phred": tc.get("cadd_phred"),
            "revel": tc.get("revel"),
            "sift_score": tc.get("sift_score"),
            "polyphen_score": tc.get("polyphen_score"),
        }
        results.append(row)
        am_s = f"{row['am_score']:.3f}" if row["am_score"] is not None else "NA"
        cadd_s = f"{row['cadd_phred']:.1f}" if row["cadd_phred"] is not None else "NA"
        rev_s = f"{row['revel']:.3f}" if row["revel"] is not None else "NA"
        sift_s = f"{row['sift_score']:.3f}" if row["sift_score"] is not None else "NA"
        pp_s = f"{row['polyphen_score']:.3f}" if row["polyphen_score"] is not None else "NA"
        print(f"  {grp:20s} {p_lbl:13s} {am_s:>9s} {str(row['am_class']):>17s} {cadd_s:>6s} {rev_s:>7s} {sift_s:>7s} {pp_s:>8s}")
    return results


def main():
    summary = {}
    summary["esmfold"] = run_esmfold()
    summary["gtex"] = run_gtex()
    summary["opentargets"] = run_opentargets()
    summary["vep"] = run_vep()
    (OUT / "orthogonal_apis_report.json").write_text(json.dumps(summary, indent=2))
    print(f"\nSaved {OUT / 'orthogonal_apis_report.json'}")


if __name__ == "__main__":
    main()
