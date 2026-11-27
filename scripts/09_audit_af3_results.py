#!/usr/bin/env python3
"""
Step 28: Strict, hype-free quantitative audit of all 24 AlphaFold 3 predictions for TMEM168.
Parses summary_confidences_0..4.json, full_data_0.json (PAE/pLDDT), and model_0..4.cif.
"""
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
AF3_ROOT = BASE / "data/tmem168_deepdive/af3_outputs/folds_2026_11_27_10_10"
RES = BASE / "results/tmem168_deepdive"
CONS = json.loads((RES / "tmem168_conservation_697.json").read_text())


def parse_cif_atoms(cif_path):
    """Parse mmCIF _atom_site into dict: chain -> resi -> {resn, ca, plddt, atoms: {name: (x,y,z)}}"""
    chains = defaultdict(dict)
    cols = []
    in_atom = False
    with open(cif_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1])
                in_atom = True
                continue
            if in_atom and (s.startswith("ATOM ") or s.startswith("HETATM ")):
                parts = s.split()
                if len(parts) < len(cols):
                    continue
                if not cols:
                    continue
                # Cache indices on first atom line
                idx_chain = cols.index("auth_asym_id") if "auth_asym_id" in cols else cols.index("label_asym_id")
                idx_seq = cols.index("label_seq_id") if "label_seq_id" in cols else cols.index("auth_seq_id")
                idx_atom = cols.index("label_atom_id") if "label_atom_id" in cols else cols.index("auth_atom_id")
                idx_comp = cols.index("label_comp_id")
                idx_x, idx_y, idx_z = cols.index("Cartn_x"), cols.index("Cartn_y"), cols.index("Cartn_z")
                idx_b = cols.index("B_iso_or_equiv")
                ch = parts[idx_chain]
                seq_s = parts[idx_seq]
                if not seq_s.isdigit():
                    continue
                resi = int(seq_s)
                an = parts[idx_atom].strip('"')
                xyz = (float(parts[idx_x]), float(parts[idx_y]), float(parts[idx_z]))
                bf = float(parts[idx_b])
                rdict = chains[ch].setdefault(resi, {"resn": parts[idx_comp], "ca": None, "plddt": bf, "atoms": {}})
                rdict["atoms"][an] = xyz
                if an == "CA":
                    rdict["ca"] = xyz
                    rdict["plddt"] = bf
            elif in_atom and s.startswith("#"):
                in_atom = False
    return chains


def dist(a, b):
    return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)


def min_res_dist(r1, r2):
    # Fast CA prefilter
    if r1["ca"] and r2["ca"] and dist(r1["ca"], r2["ca"]) > 14.0:
        return 99.0
    md = 99.0
    for c1 in r1["atoms"].values():
        for c2 in r2["atoms"].values():
            d = dist(c1, c2)
            if d < md:
                md = d
    return md


def classify_tmem_region(r):
    if r <= 20: return "N-tail"
    if r <= 415: return "12-TM"
    if r <= 429: return "GateLoop"
    if r <= 635: return "ClanCD"
    if r <= 679: return "Anchor"
    return "C-clasp"


def get_contacts_ca_and_heavy(chains, chA="A", chB="B", heavy_cut=4.5):
    ca_contacts = []
    heavy_contacts = []
    resA = chains.get(chA, {})
    resB = chains.get(chB, {})
    for ra, da in resA.items():
        if not da["ca"]:
            continue
        for rb, db in resB.items():
            if not db["ca"]:
                continue
            dca = dist(da["ca"], db["ca"])
            if dca <= 10.0:
                ca_contacts.append((ra, rb, dca))
                dm = min_res_dist(da, db)
                if dm <= heavy_cut:
                    heavy_contacts.append((ra, rb, dm))
    return heavy_contacts, ca_contacts


def main():
    job_dirs = sorted([d for d in AF3_ROOT.iterdir() if d.is_dir()])
    print("=" * 115)
    print("PART 1: MASTER ALPHAFOLD 3 CONFIDENCE TABLE (ALL 24 JOBS, 5 MODELS EACH)")
    print("=" * 115)
    print(f"{'Job':38s} | {'nCh':3s} | {'Rank0':5s} | {'pTM0':5s} | {'ipTM0':5s} | {'ipTM_max':8s} | {'ipTM_avg':8s} | {'minPAE_AB':9s} | {'Clash':5s} | {'Disord':6s}")
    print("-" * 115)

    complex_jobs = []
    monomer_jobs = []
    summary_all = {}

    for jd in job_dirs:
        jname = jd.name
        sums = []
        for m in range(5):
            sf = jd / f"fold_{jname}_summary_confidences_{m}.json"
            if sf.exists():
                sums.append(json.loads(sf.read_text()))
        if not sums:
            continue
        s0 = sums[0]
        nch = len(s0.get("chain_ptm", []))
        rank0 = s0.get("ranking_score", 0.0)
        ptm0 = s0.get("ptm", 0.0)
        iptms = [s.get("iptm") for s in sums if s.get("iptm") is not None]
        iptm0 = iptms[0] if iptms else None
        iptm_max = max(iptms) if iptms else None
        iptm_avg = sum(iptms)/len(iptms) if iptms else None
        pae_mat = s0.get("chain_pair_pae_min") or []
        min_pae_ab = min(pae_mat[0][1], pae_mat[1][0]) if nch >= 2 and len(pae_mat) >= 2 and pae_mat[0][1] is not None else None
        clash = s0.get("has_clash", 0.0)
        disord = s0.get("fraction_disordered", 0.0)

        ip0_s = f"{iptm0:5.3f}" if iptm0 is not None else "  -  "
        ipm_s = f"{iptm_max:8.3f}" if iptm_max is not None else "    -   "
        ipa_s = f"{iptm_avg:8.3f}" if iptm_avg is not None else "    -   "
        pae_s = f"{min_pae_ab:8.2f}A" if min_pae_ab is not None else "    -    "
        print(f"{jname:38s} | {nch:3d} | {rank0:5.3f} | {ptm0:5.3f} | {ip0_s} | {ipm_s} | {ipa_s} | {pae_s} | {clash:5.1f} | {disord:6.3f}")

        rec = {
            "job": jname, "nch": nch, "rank0": rank0, "ptm0": ptm0,
            "iptm0": iptm0, "iptm_max": iptm_max, "iptm_avg": iptm_avg,
            "min_pae_ab": min_pae_ab, "has_clash": clash, "disord": disord,
            "all_iptms": iptms, "all_ptms": [s.get("ptm") for s in sums],
        }
        summary_all[jname] = rec
        if nch >= 2:
            complex_jobs.append((jd, rec))
        else:
            monomer_jobs.append((jd, rec))

    # PART 2: DEEP INTERFACE AUDIT FOR ALL 18 COMPLEXES (SORTED BY ipTM_max / minPAE)
    print("\n" + "=" * 115)
    print("PART 2: COMPLEX INTERFACE AUDIT (CONTACTS, INTERFACE PAE, CONSERVATION & 5-MODEL CONVERGENCE)")
    print("=" * 115)
    complex_jobs.sort(key=lambda x: (-(x[1]["iptm_max"] or 0.0), x[1]["min_pae_ab"] or 99.0))

    interface_reports = {}
    for jd, rec in complex_jobs:
        jname = jd.name
        cif0 = jd / f"fold_{jname}_model_0.cif"
        fd0_path = jd / f"fold_{jname}_full_data_0.json"
        chains0 = parse_cif_atoms(cif0)
        heavy0, ca0 = get_contacts_ca_and_heavy(chains0, "A", "B", heavy_cut=4.5)
        resA_set0 = sorted({ra for ra, rb, _ in heavy0})
        resB_set0 = sorted({rb for ra, rb, _ in heavy0})

        # Compute interface PAE from full_data_0.json
        iface_pae_mean = None
        iface_pae_min = None
        iface_plddt_A = None
        iface_plddt_B = None
        if fd0_path.exists() and heavy0:
            fd0 = json.loads(fd0_path.read_text())
            tok_ch = fd0["token_chain_ids"]
            tok_res = fd0["token_res_ids"]
            pae = fd0["pae"]
            # Map (chain, resi) -> first token index
            idx_map = {}
            for ti, (tc, tr) in enumerate(zip(tok_ch, tok_res)):
                if (tc, tr) not in idx_map:
                    idx_map[(tc, tr)] = ti
            pair_paes = []
            for ra, rb, _ in heavy0:
                ia = idx_map.get(("A", ra))
                ib = idx_map.get(("B", rb))
                if ia is not None and ib is not None:
                    pair_paes.append(0.5 * (pae[ia][ib] + pae[ib][ia]))
            if pair_paes:
                iface_pae_mean = sum(pair_paes) / len(pair_paes)
                iface_pae_min = min(pair_paes)
            iface_plddt_A = sum(chains0["A"][r]["plddt"] for r in resA_set0) / len(resA_set0)
            iface_plddt_B = sum(chains0["B"][r]["plddt"] for r in resB_set0) / len(resB_set0)

        # Check 5-model convergence (Jaccard of contacting TMEM168 residues vs model_0)
        jaccards = []
        if resA_set0:
            sA0 = set(resA_set0)
            for m in range(1, 5):
                cm = parse_cif_atoms(jd / f"fold_{jname}_model_{m}.cif")
                hm, _ = get_contacts_ca_and_heavy(cm, "A", "B", heavy_cut=4.5)
                sAm = {ra for ra, rb, _ in hm}
                union = len(sA0 | sAm)
                jaccards.append(len(sA0 & sAm) / union if union else 0.0)
        conv = sum(jaccards) / len(jaccards) if jaccards else 0.0

        # Region breakdown & conservation of TMEM168 interface residues
        reg_cnt = Counter(classify_tmem_region(r) for r in resA_set0)
        mean_cons = sum(CONS[str(r)]["clade_top_freq"] for r in resA_set0 if str(r) in CONS) / max(1, len(resA_set0))

        # Check if any contact is on ClanCD cleft / Patch 1 / GateLoop / C-clasp
        cleft_hits = [r for r in resA_set0 if r in set(range(416, 430)) | {464, 466, 468, 469, 470, 503, 504, 505, 539, 545, 546, 547, 576, 578, 589} | set(range(680, 698))]

        p_mean_s = f"{iface_pae_mean:5.2f}A" if iface_pae_mean is not None else "  N/A "
        p_min_s = f"{iface_pae_min:5.2f}A" if iface_pae_min is not None else "  N/A "
        plA_s = f"{iface_plddt_A:4.1f}" if iface_plddt_A is not None else " N/A"
        plB_s = f"{iface_plddt_B:4.1f}" if iface_plddt_B is not None else " N/A"
        print(f"\n[{jname}] ipTM0={rec['iptm0']:.3f} (max={rec['iptm_max']:.3f}, all={[round(x,2) for x in rec['all_iptms']]}) | minPAE_AB={rec['min_pae_ab']:.2f}A")
        print(f"   Heavy contacts(<=4.5A)={len(heavy0):3d} ({len(resA_set0)} A res x {len(resB_set0)} B res) | iPAE_mean={p_mean_s} iPAE_min={p_min_s} | pLDDT_iA={plA_s} pLDDT_iB={plB_s} | 5-model Jaccard={conv:.2f}")
        print(f"   TMEM168 regions={dict(reg_cnt)} | iface_650Myr_cons={mean_cons:.3f} | key_site_hits={cleft_hits}")
        if resA_set0 and (rec["iptm_max"] >= 0.45 or (iface_pae_mean is not None and iface_pae_mean <= 10.0)):
            # Print top tightest contacts
            heavy0.sort(key=lambda x: x[2])
            top_pairs = ", ".join(f"A:{ra}({chains0['A'][ra]['resn']})--B:{rb}({chains0['B'][rb]['resn']})={d:.2f}A" for ra, rb, d in heavy0[:12])
            print(f"   Tightest contacts: {top_pairs}")
            print(f"   Partner B contacting span: {min(resB_set0)}-{max(resB_set0)} (n={len(resB_set0)})")

        interface_reports[jname] = {
            "iptm0": rec["iptm0"], "iptm_max": rec["iptm_max"], "min_pae_ab": rec["min_pae_ab"],
            "n_heavy": len(heavy0), "n_resA": len(resA_set0), "n_resB": len(resB_set0),
            "iface_pae_mean": iface_pae_mean, "iface_pae_min": iface_pae_min,
            "iface_plddt_A": iface_plddt_A, "iface_plddt_B": iface_plddt_B,
            "jaccard_5model": conv, "regions": dict(reg_cnt), "mean_cons": mean_cons,
            "resA": resA_set0, "resB": resB_set0, "cleft_hits": cleft_hits,
        }

    # PART 3: MATCHED AF3 MONOMER MUTANT AUDIT (13_WT vs 14_R539Q, 15_G504R, 16_H505N, 17_E393K, 18_dCclasp)
    print("\n" + "=" * 115)
    print("PART 3: MATCHED AF3 MONOMER MUTANT AUDIT (AVERAGED ACROSS ALL 5 DIFFUSION MODELS)")
    print("=" * 115)

    def atom_dist(ch, r1, a1s, r2, a2s):
        if r1 not in ch or r2 not in ch:
            return None
        for a1 in a1s:
            if a1 in ch[r1]["atoms"]:
                for a2 in a2s:
                    if a2 in ch[r2]["atoms"]:
                        return dist(ch[r1]["atoms"][a1], ch[r2]["atoms"][a2])
        return None

    for jd, rec in sorted(monomer_jobs, key=lambda x: x[0].name):
        jname = jd.name
        reg_plddts = defaultdict(list)
        clasp_paes = []
        gate_paes = []
        dists = defaultdict(list)
        for m in range(5):
            cm = parse_cif_atoms(jd / f"fold_{jname}_model_{m}.cif")["A"]
            for reg_n, s, e in [("Full", 1, 697), ("12-TM", 21, 415), ("Gate", 416, 429), ("ClanCD", 430, 635), ("Anchor", 636, 679), ("C-clasp", 680, 697)]:
                vals = [cm[r]["plddt"] for r in range(s, e+1) if r in cm]
                if vals:
                    reg_plddts[reg_n].append(sum(vals)/len(vals))
            # Key H-bond distances
            d_539_688 = atom_dist(cm, 539, ["NH1", "NH2", "NE2", "OE1", "NE"], 688, ["O", "OG1"])
            d_539_497 = atom_dist(cm, 539, ["NH1", "NH2", "NE2", "OE1", "NE"], 497, ["OG1", "O"])
            d_539_690 = atom_dist(cm, 539, ["NH1", "NH2", "NE2", "OE1", "NE"], 690, ["OE1", "NE2", "O"])
            d_545_589 = atom_dist(cm, 545, ["OD1", "OD2"], 589, ["OG1"])
            d_423_505 = atom_dist(cm, 423, ["SG"], 505, ["NE2", "ND1", "OD1", "ND2"])
            d_393_309 = atom_dist(cm, 393, ["OE1", "OE2", "NZ"], 309, ["NE2", "ND1"])
            d_393_367 = atom_dist(cm, 393, ["OE1", "OE2", "NZ"], 367, ["OG1"])
            for k, v in [("539-688", d_539_688), ("539-497", d_539_497), ("539-690", d_539_690),
                         ("545-589", d_545_589), ("423-505", d_423_505), ("393-309", d_393_309), ("393-367", d_393_367)]:
                if v is not None:
                    dists[k].append(v)
            # PAE between ClanCD beta3/4 core (495-547) and C-clasp (682-694) + GateLoop (418-428)
            fdm = json.loads((jd / f"fold_{jname}_full_data_{m}.json").read_text())
            pae = fdm["pae"]
            n_tok = len(pae)
            if n_tok >= 694:
                cp = [0.5*(pae[i][j] + pae[j][i]) for i in range(494, 547) for j in range(681, 694)]
                clasp_paes.append(sum(cp)/len(cp))
            gp = [0.5*(pae[i][j] + pae[j][i]) for i in range(494, 547) for j in range(417, 428)]
            gate_paes.append(sum(gp)/len(gp))

        avg = lambda lst: sum(lst)/len(lst) if lst else float("nan")
        print(f"\n[{jname}] pTM={avg(rec['all_ptms']):.3f} (m0={rec['ptm0']:.3f})")
        print(f"   pLDDT (5-mod avg): Full={avg(reg_plddts['Full']):5.2f} | 12-TM={avg(reg_plddts['12-TM']):5.2f} | Gate={avg(reg_plddts['Gate']):5.2f} | ClanCD={avg(reg_plddts['ClanCD']):5.2f} | Anchor={avg(reg_plddts['Anchor']):5.2f} | C-clasp={avg(reg_plddts['C-clasp']):5.2f}")
        print(f"   PAE (5-mod avg):   Core<->C-clasp={avg(clasp_paes):5.2f}A | Core<->GateLoop={avg(gate_paes):5.2f}A")
        dstr = " | ".join(f"{k}={avg(dists[k]):.2f}A" for k in ["539-688", "539-497", "539-690", "545-589", "423-505", "393-309", "393-367"] if dists[k])
        print(f"   Key 3D distances:  {dstr}")

    (RES / "af3_24job_audit.json").write_text(json.dumps({"summary": summary_all, "interfaces": interface_reports}, indent=2))
    print(f"\nSaved JSON audit to {RES / 'af3_24job_audit.json'}")


if __name__ == "__main__":
    main()
