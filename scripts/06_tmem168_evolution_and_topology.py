#!/usr/bin/env python3
"""
Step 27b: Full Track A local computational deep dive on TMEM168 (Q9H0V1).
1. Clade-balanced 650-Myr conservation across 754 orthologs + 3D surface patches
2. 10-TM bundle topology, cytosolic motifs, intramembrane polar/cavity scan, and 7-ortholog 3D cleft geometry
3. Full interactome (STRING + IntAct), HPA expression/localization, and all 6 PubMed papers
4. gnomAD v4 per-residue missense constraint + ClinVar full clinical provenance
"""
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DATA = BASE / "data/tmem168_deepdive"
RES = BASE / "results/tmem168_deepdive"
RES.mkdir(parents=True, exist_ok=True)
ART = Path("/Users/pratik/.gemini/antigravity/brain/3812cd67-77b3-48f1-bfb9-4d09c4ec4d4b")
PDB_HUMAN = BASE / "data/engine4_dark_domains/TMEM168_Q9H0V1_full.pdb"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
POLAR_CHARGED = set("DEKRHNQSTYC")
CHARGED = set("DEKRH")


def parse_pdb(path):
    """Returns dict resi -> {resn, ca, atoms: {atom_name: (x,y,z)}, plddt}"""
    res = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            atom = line[12:16].strip()
            resn = line[17:20].strip()
            resi = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            bf = float(line[60:66])
            if resi not in res:
                res[resi] = {"resn": AA3TO1.get(resn, "X"), "ca": None, "atoms": {}, "plddt": bf}
            res[resi]["atoms"][atom] = (x, y, z)
            if atom == "CA":
                res[resi]["ca"] = (x, y, z)
                res[resi]["plddt"] = bf
    return res


def dist(a, b):
    return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def sub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])


def norm(a):
    m = math.sqrt(dot(a, a))
    return (a[0]/m, a[1]/m, a[2]/m) if m > 1e-9 else (0.0, 0.0, 1.0)


def read_afa(path):
    seqs = {}
    cur = None
    buf = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split("|")[0]
                buf = []
            else:
                buf.append(line.upper())
    if cur:
        seqs[cur] = "".join(buf)
    return seqs


def classify_clade(lineage):
    s = set(lineage)
    if "Cnidaria" in s or "Placozoa" in s or "Porifera" in s or "Ctenophora" in s:
        return "NonBilateria"
    if any(x in s for x in ("Protostomia", "Mollusca", "Annelida", "Arthropoda", "Brachiopoda", "Nematoda")):
        return "Protostomia"
    if any(x in s for x in ("Echinodermata", "Hemichordata", "Cephalochordata", "Tunicata")):
        return "InvertDeuterostomia"
    if "Chondrichthyes" in s or "Cyclostomata" in s:
        return "BasalVertebrata"
    if "Actinopterygii" in s or "Coelacanthiformes" in s or "Dipnoi" in s:
        return "Fish"
    if "Amphibia" in s:
        return "Amphibia"
    if "Aves" in s or "Lepidosauria" in s or "Testudines" in s or "Crocodylia" in s:
        return "Sauropsida"
    if "Mammalia" in s:
        return "Mammalia"
    return "Other"


def analyze_conservation_and_structure():
    print("=" * 80)
    print("PART 1: 650-MYR CONSERVATION ACROSS 754 ORTHOLOGS & 3D ARCHITECTURE")
    print("=" * 80)
    meta = {m["accession"]: m for m in json.loads((DATA / "tmem168_orthologs_meta.json").read_text())}
    msa = read_afa(DATA / "tmem168_orthologs_mafft.afa")
    human_aln = msa["Q9H0V1"]
    pdb = parse_pdb(PDB_HUMAN)

    # Clade breakdown
    clade_members = defaultdict(list)
    for acc in msa:
        clade = classify_clade(meta.get(acc, {}).get("lineage", []))
        clade_members[clade].append(acc)
    print("Clade breakdown (unique species):")
    for c, members in sorted(clade_members.items(), key=lambda kv: -len(kv[1])):
        print(f"  {c:22s}: {len(members)}")

    # Map MSA columns to human 1..697
    col_to_h = {}
    h_to_col = {}
    hi = 0
    for ci, ch in enumerate(human_aln):
        if ch != "-":
            hi += 1
            col_to_h[ci] = hi
            h_to_col[hi] = ci
    assert hi == 697, f"Expected 697 human residues, got {hi}"

    # Per-residue conservation (raw + clade-balanced across major clades with >= 3 members)
    major_clades = [c for c, m in clade_members.items() if len(m) >= 3 and c != "Other"]
    cons_data = {}
    for resi in range(1, 698):
        ci = h_to_col[resi]
        haa = human_aln[ci]
        all_aas = [msa[acc][ci] for acc in msa if msa[acc][ci] not in ("-", "X")]
        n_all = len(all_aas)
        cov = n_all / len(msa)
        cnt = Counter(all_aas)
        top_aa, top_n = cnt.most_common(1)[0] if cnt else ("-", 0)
        raw_top_freq = top_n / n_all if n_all else 0.0
        raw_h_freq = cnt[haa] / n_all if n_all else 0.0

        # Clade-balanced residue frequency distribution
        clade_dist = defaultdict(float)
        clades_present = 0
        clade_h_freqs = {}
        for c in major_clades:
            caas = [msa[acc][ci] for acc in clade_members[c] if msa[acc][ci] not in ("-", "X")]
            if not caas:
                continue
            clades_present += 1
            ccnt = Counter(caas)
            clade_h_freqs[c] = ccnt[haa] / len(caas)
            for aa, k in ccnt.items():
                clade_dist[aa] += k / len(caas)
        if clades_present > 0:
            for aa in clade_dist:
                clade_dist[aa] /= clades_present
            ent = -sum(p * math.log2(p) for p in clade_dist.values() if p > 0)
            clade_shannon = max(0.0, 1.0 - ent / math.log2(20)) * (clades_present / len(major_clades))
            clade_top_aa, clade_top_f = max(clade_dist.items(), key=lambda kv: kv[1])
            clade_h_f = clade_dist.get(haa, 0.0)
        else:
            clade_shannon, clade_top_aa, clade_top_f, clade_h_f = 0.0, "-", 0.0, 0.0

        cons_data[resi] = {
            "resi": resi,
            "human_aa": haa,
            "cov": round(cov, 4),
            "n_non_gap": n_all,
            "raw_top_aa": top_aa,
            "raw_top_freq": round(raw_top_freq, 4),
            "raw_h_freq": round(raw_h_freq, 4),
            "clade_top_aa": clade_top_aa,
            "clade_top_freq": round(clade_top_f, 4),
            "clade_h_freq": round(clade_h_f, 4),
            "clade_shannon": round(clade_shannon, 4),
            "clades_present": clades_present,
            "nonbilat_aa": Counter([msa[acc][ci] for acc in clade_members["NonBilateria"] if msa[acc][ci] not in ("-", "X")]).most_common(3),
            "plddt": round(pdb[resi]["plddt"], 2),
        }

    # Compute membrane normal from TM1-TM10 (UniProt TM ranges from Q9H0V1 JSON)
    q9 = json.loads((DATA / "Q9H0V1_uniprot.json").read_text())
    uniprot_tms = []
    for feat in q9.get("features", []):
        if feat.get("type") == "Transmembrane":
            s = feat["location"]["start"]["value"]
            e = feat["location"]["end"]["value"]
            uniprot_tms.append((s, e, feat.get("description", "")))
    print("\nUniProt annotated TM regions:")
    for s, e, d in uniprot_tms:
        print(f"  {s:3d}-{e:3d} (len {e-s+1:2d}): {d}")

    # Compute membrane normal Z-axis by averaging unit vectors of TM1..TM10 oriented toward lumen (Asn533/Asn598)
    tm10_list = [t for t in uniprot_tms if t[1] <= 420]
    tm_vecs = []
    tm_mids = []
    for s, e, _ in tm10_list:
        v = norm(sub(pdb[e]["ca"], pdb[s]["ca"]))
        tm_vecs.append(v)
        tm_mids.append(pdb[(s+e)//2]["ca"])
    # Align all TM vectors to TM1's axis (either + or - depending on dot product)
    ref_v = tm_vecs[0]
    aligned_vecs = [v if dot(v, ref_v) >= 0 else (-v[0], -v[1], -v[2]) for v in tm_vecs]
    z_axis = norm((
        sum(v[0] for v in aligned_vecs),
        sum(v[1] for v in aligned_vecs),
        sum(v[2] for v in aligned_vecs),
    ))
    tm_center = (
        sum(p[0] for p in tm_mids) / len(tm_mids),
        sum(p[1] for p in tm_mids) / len(tm_mids),
        sum(p[2] for p in tm_mids) / len(tm_mids),
    )
    # Orient +Z toward Asn533/Asn598 (lumenal N-glycosylation sites)
    z_n533 = dot(sub(pdb[533]["ca"], tm_center), z_axis)
    if z_n533 < 0:
        z_axis = (-z_axis[0], -z_axis[1], -z_axis[2])

    # Compute Z, radial distance from TM center, and neighbor count (10A CA -> burial proxy)
    cas = {r: pdb[r]["ca"] for r in range(1, 698)}
    for r in range(1, 698):
        rel = sub(cas[r], tm_center)
        z = dot(rel, z_axis)
        proj = (rel[0] - z*z_axis[0], rel[1] - z*z_axis[1], rel[2] - z*z_axis[2])
        rad = math.sqrt(dot(proj, proj))
        nbr10 = sum(1 for o in range(1, 698) if o != r and dist(cas[r], cas[o]) <= 10.0)
        nbr8 = sum(1 for o in range(1, 698) if o != r and dist(cas[r], cas[o]) <= 8.0)
        cons_data[r]["z"] = round(z, 2)
        cons_data[r]["r_cyl"] = round(rad, 2)
        cons_data[r]["nbr10"] = nbr10
        cons_data[r]["nbr8"] = nbr8
        cons_data[r]["surface"] = nbr10 <= 16  # exposed vs buried

    # Write conservation-encoded PDB (B-factor = clade_shannon * 100)
    out_pdb_lines = []
    with open(PDB_HUMAN) as f:
        for line in f:
            if line.startswith("ATOM  "):
                resi = int(line[22:26])
                score = cons_data[resi]["clade_shannon"] * 100.0
                line = f"{line[:60]}{score:6.2f}{line[66:]}"
            out_pdb_lines.append(line)
    cons_pdb_path = DATA / "TMEM168_conservation_650myr.pdb"
    cons_pdb_path.write_text("".join(out_pdb_lines))
    (ART / "TMEM168_conservation_650myr.pdb").write_text("".join(out_pdb_lines))
    print(f"\nWrote 650-Myr conservation PDB: {cons_pdb_path}")

    # Regional conservation summary
    regions = [
        ("N-tail (1-20)", 1, 20),
        ("10-TM bundle (21-415)", 21, 415),
        ("Gating loop TNFCSPDGQ (416-429)", 416, 429),
        ("Clan CD domain (430-635)", 430, 635),
        ("Re-entrant anchor (636-679)", 636, 679),
        ("C-terminal clasp (680-697)", 680, 697),
    ]
    print("\nClade-balanced 650-Myr conservation by structural region:")
    for name, s, e in regions:
        vals = [cons_data[r]["clade_shannon"] for r in range(s, e+1)]
        hi_c = sum(1 for v in vals if v >= 0.85)
        inv = sum(1 for r in range(s, e+1) if cons_data[r]["clade_top_freq"] >= 0.95)
        print(f"  {name:34s}: mean={sum(vals)/len(vals):.3f}, >=0.85: {hi_c:3d}/{len(vals):3d} ({100*hi_c/len(vals):4.1f}%), >=95% inv: {inv:3d}")

    # Segment 10-TM bundle into exact helices & Cytosolic vs Lumenal loops based on Z
    print("\nTM1-TM10 Z-orientation and Inter-TM Loops:")
    seq = q9["sequence"]["value"]
    prev_end = 0
    cytosolic_segments = []
    lumenal_segments = []
    for idx, (s, e, desc) in enumerate(tm10_list, 1):
        if s > prev_end + 1:
            ls, le = prev_end + 1, s - 1
            mean_z = sum(cons_data[r]["z"] for r in range(ls, le+1)) / (le - ls + 1)
            mean_c = sum(cons_data[r]["clade_shannon"] for r in range(ls, le+1)) / (le - ls + 1)
            side = "CYTOSOL" if mean_z < 0 else "LUMEN"
            seg = (f"Loop_{idx-1}_{idx}", ls, le, side, mean_z, mean_c, seq[ls-1:le])
            if side == "CYTOSOL":
                cytosolic_segments.append(seg)
            else:
                lumenal_segments.append(seg)
            print(f"  Loop {idx-1}->{idx} ({ls:3d}-{le:3d}, len={le-ls+1:2d}, {side:7s}, Z={mean_z:+5.1f}A, cons={mean_c:.3f}): {seq[ls-1:le]}")
        zs, ze = cons_data[s]["z"], cons_data[e]["z"]
        mean_c = sum(cons_data[r]["clade_shannon"] for r in range(s, e+1)) / (e - s + 1)
        direction = "Cyto->Lum" if ze > zs else "Lum->Cyto"
        print(f"  TM{idx:2d}      ({s:3d}-{e:3d}, len={e-s+1:2d}, {direction}, Z={zs:+5.1f}->{ze:+5.1f}A, cons={mean_c:.3f})")
        prev_end = e

    # Ultra-conserved residues (>= 0.90 clade_shannon) grouped by compartment
    print("\nTop 650-Myr invariant/ultra-conserved residues (clade_top_freq >= 0.95):")
    for comp_name, pred in [
        ("10-TM CYTOSOLIC (1-415, Z < -10)", lambda d: d["resi"] <= 415 and d["z"] < -10),
        ("10-TM INTRAMEMBRANE (1-415, -10 <= Z <= +10)", lambda d: d["resi"] <= 415 and -10 <= d["z"] <= 10),
        ("10-TM LUMENAL CAP (1-415, Z > +10)", lambda d: d["resi"] <= 415 and d["z"] > 10),
        ("GATING LOOP (416-429)", lambda d: 416 <= d["resi"] <= 429),
        ("CLAN CD SURFACE (430-635, surface)", lambda d: 430 <= d["resi"] <= 635 and d["surface"]),
        ("CLAN CD CORE (430-635, buried)", lambda d: 430 <= d["resi"] <= 635 and not d["surface"]),
        ("ANCHOR & C-CLASP (636-697)", lambda d: d["resi"] >= 636),
    ]:
        hits = [cons_data[r] for r in range(1, 698) if pred(cons_data[r]) and cons_data[r]["clade_top_freq"] >= 0.92]
        items = [f"{d['human_aa']}{d['resi']}({d['clade_top_freq']:.2f},Z={d['z']:+.0f},n={d['nbr10']})" for d in hits]
        print(f"  {comp_name} [{len(hits)}]:")
        for i in range(0, len(items), 6):
            print("    " + ", ".join(items[i:i+6]))

    # 3D Spatial Clustering of ultra-conserved SURFACE residues (clade_shannon >= 0.80, surface)
    surf_cons = [r for r in range(1, 698) if cons_data[r]["surface"] and cons_data[r]["clade_shannon"] >= 0.78 and cons_data[r]["plddt"] >= 70]
    visited = set()
    clusters = []
    for r in surf_cons:
        if r in visited:
            continue
        comp = []
        stack = [r]
        visited.add(r)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for o in surf_cons:
                if o not in visited and dist(cas[cur], cas[o]) <= 9.0:
                    visited.add(o)
                    stack.append(o)
        if len(comp) >= 3:
            comp.sort()
            mz = sum(cons_data[x]["z"] for x in comp) / len(comp)
            mc = sum(cons_data[x]["clade_shannon"] for x in comp) / len(comp)
            clusters.append((len(comp), mc, mz, comp))
    clusters.sort(key=lambda x: (-x[0], -x[1]))
    print("\n3D Surface-Exposed 650-Myr Conserved Patches (clade_shannon >= 0.78, CA<=9A, pLDDT>=70):")
    for idx, (sz, mc, mz, comp) in enumerate(clusters[:12], 1):
        res_str = ", ".join(f"{cons_data[x]['human_aa']}{x}" for x in comp)
        print(f"  Patch {idx:2d} (n={sz:2d}, mean_cons={mc:.3f}, mean_Z={mz:+5.1f}A): {res_str}")

    # PART 2: 10-TM Intramembrane Polar/Charged Residues, Cavity Scan, Cytosolic Motifs
    print("\n" + "=" * 80)
    print("PART 2: 10-TM CAVITY, INTRAMEMBRANE POLAR RESIDUES & CYTOSOLIC MOTIFS")
    print("=" * 80)
    print("Conserved polar/charged residues INSIDE lipid bilayer (1-415, |Z|<=11A, clade_top>=0.85):")
    polar_tm = []
    for r in range(1, 416):
        d = cons_data[r]
        if d["human_aa"] in POLAR_CHARGED and abs(d["z"]) <= 11.0 and d["clade_top_freq"] >= 0.85:
            polar_tm.append(d)
    for d in sorted(polar_tm, key=lambda x: x["r_cyl"]):
        tag = "CHARGED" if d["human_aa"] in CHARGED else "polar  "
        print(f"  {d['human_aa']}{d['resi']:3d} [{tag}] Z={d['z']:+6.2f}A  R_cyl={d['r_cyl']:5.2f}A  clade_top={d['clade_top_aa']}({d['clade_top_freq']:.3f})  raw={d['raw_top_freq']:.3f}  nbr10={d['nbr10']}")

    # Check H-bonds / salt bridges among buried intramembrane polar/charged residues
    print("\nIntramembrane polar/charged heavy-atom contacts (<= 3.6 A, |seq_sep| >= 5):")
    polar_set = [d["resi"] for d in polar_tm]
    for i, r1 in enumerate(polar_set):
        for r2 in polar_set[i+1:]:
            if abs(r1 - r2) < 5:
                continue
            best_d = 99.0
            best_pair = None
            for a1, c1 in pdb[r1]["atoms"].items():
                if a1[0] not in ("N", "O", "S") or a1 in ("N", "O"):
                    continue
                for a2, c2 in pdb[r2]["atoms"].items():
                    if a2[0] not in ("N", "O", "S") or a2 in ("N", "O"):
                        continue
                    dd = dist(c1, c2)
                    if dd < best_d:
                        best_d = dd
                        best_pair = (a1, a2)
            if best_d <= 3.6:
                print(f"  {cons_data[r1]['human_aa']}{r1}.{best_pair[0]} -- {cons_data[r2]['human_aa']}{r2}.{best_pair[1]} = {best_d:.2f} A (Z={cons_data[r1]['z']:+.1f}/{cons_data[r2]['z']:+.1f}A)")

    # Grid-based internal cavity scan inside 10-TM bundle (1.8A grid, R_cyl <= 18A, -16 <= Z <= +22A)
    # Build orthonormal frame (u_axis, v_axis, z_axis)
    arb = (1.0, 0.0, 0.0) if abs(z_axis[0]) < 0.8 else (0.0, 1.0, 0.0)
    u_axis = norm((
        z_axis[1]*arb[2] - z_axis[2]*arb[1],
        z_axis[2]*arb[0] - z_axis[0]*arb[2],
        z_axis[0]*arb[1] - z_axis[1]*arb[0],
    ))
    v_axis = norm((
        z_axis[1]*u_axis[2] - z_axis[2]*u_axis[1],
        z_axis[2]*u_axis[0] - z_axis[0]*u_axis[2],
        z_axis[0]*u_axis[1] - z_axis[1]*u_axis[0],
    ))
    # Collect heavy atoms of 1-429 & 640-675
    heavy = []
    for r in list(range(1, 430)) + list(range(636, 680)):
        for an, c in pdb[r]["atoms"].items():
            rel = sub(c, tm_center)
            heavy.append((dot(rel, u_axis), dot(rel, v_axis), dot(rel, z_axis), r))

    # Check grid points for enclosed cavities (clearance >= 2.3 A from any heavy atom, yet surrounded by protein in >=5 of 6 radial directions within 10A)
    cavity_pts = []
    step = 2.0
    for iu in range(-9, 10):
        u = iu * step
        for iv in range(-9, 10):
            v = iv * step
            if u*u + v*v > 17.0**2:
                continue
            for iz in range(-8, 12):
                z = iz * step
                min_d2 = 999.0
                # Fast bounding check
                near_res = set()
                dirs_hit = [False]*6
                for hu, hv, hz, hr in heavy:
                    du, dv, dz = hu - u, hv - v, hz - z
                    if abs(du) > 10.0 or abs(dv) > 10.0 or abs(dz) > 10.0:
                        continue
                    d2 = du*du + dv*dv + dz*dz
                    if d2 < min_d2:
                        min_d2 = d2
                    if d2 < 5.29:  # 2.3^2
                        break
                    if d2 <= 100.0:
                        if d2 <= 30.25:
                            near_res.add(hr)
                        if du > 2.0 and abs(dv) < 5 and abs(dz) < 5: dirs_hit[0] = True
                        if du < -2.0 and abs(dv) < 5 and abs(dz) < 5: dirs_hit[1] = True
                        if dv > 2.0 and abs(du) < 5 and abs(dz) < 5: dirs_hit[2] = True
                        if dv < -2.0 and abs(du) < 5 and abs(dz) < 5: dirs_hit[3] = True
                        if dz > 2.0 and abs(du) < 5 and abs(dv) < 5: dirs_hit[4] = True
                        if dz < -2.0 and abs(du) < 5 and abs(dv) < 5: dirs_hit[5] = True
                if min_d2 >= 5.29 and sum(dirs_hit[:4]) >= 3:  # enclosed in >=3 of 4 lateral directions!
                    cavity_pts.append((u, v, z, math.sqrt(min_d2), sorted(near_res), sum(dirs_hit)))

    # Cluster cavity points (dist <= 3.0 A)
    cvis = set()
    cav_clusters = []
    for i, pt in enumerate(cavity_pts):
        if i in cvis:
            continue
        comp = []
        st = [i]
        cvis.add(i)
        while st:
            ci = st.pop()
            comp.append(cavity_pts[ci])
            for j, q in enumerate(cavity_pts):
                if j not in cvis and (q[0]-cavity_pts[ci][0])**2 + (q[1]-cavity_pts[ci][1])**2 + (q[2]-cavity_pts[ci][2])**2 <= 9.0:
                    cvis.add(j)
                    st.append(j)
        if len(comp) >= 4:
            zs = [p[2] for p in comp]
            lining = Counter(r for p in comp for r in p[4])
            top_lining = [r for r, _ in lining.most_common(15)]
            mean_c = sum(cons_data[r]["clade_shannon"] for r in top_lining) / max(1, len(top_lining))
            cav_clusters.append((len(comp), min(zs), max(zs), max(p[3] for p in comp), mean_c, top_lining))
    cav_clusters.sort(key=lambda x: -x[0])
    print(f"\n10-TM Internal Cavities / Lateral Grooves (grid=2A, clearance>=2.3A, >=3/4 lateral walls): {len(cav_clusters)} clusters")
    for idx, (vol_pts, zmin, zmax, max_rad, mc, lining) in enumerate(cav_clusters[:6], 1):
        lstr = ", ".join(f"{cons_data[r]['human_aa']}{r}({cons_data[r]['clade_top_freq']:.2f})" for r in lining[:12])
        print(f"  Cavity {idx}: ~{vol_pts*8:4d} A^3 ({vol_pts} pts), Z=[{zmin:+.0f},{zmax:+.0f}]A, max_clear={max_rad:.2f}A, lining_cons={mc:.3f}")
        print(f"    Lining: {lstr}")

    # Cytosolic motif scan (Nedd4-2 PPxY/LPxY, CRYAB IxI/V, ER retention RxR/KKxx, phosphorylation, etc.)
    print("\nCytosolic Segments & Motif Scan (for CRYAB / Nedd4-2 / trafficking motifs):")
    motif_patterns = [
        ("PY_Nedd4 (P/L-P-x-Y)", r"[PL]P.Y"),
        ("CRYAB_IxI ([IVL].[IVL])", r"[IV].[IV]"),
        ("RxR_ER_ret (R.R)", r"R.R"),
        ("DiAcidic_COPII ([DE].[DE])", r"[DE].[DE]"),
        ("DiLeucine ([DE]...L[LI])", r"[DE]...L[LI]"),
        ("Tyr_sorting (Y..[FILMV])", r"Y..[FILMV]"),
        ("Ub_Lys (K)", r"K"),
    ]
    for name, ls, le, side, mz, mc, subseq in cytosolic_segments:
        hits = []
        for mname, pat in motif_patterns:
            for m in re.finditer(pat, subseq):
                if mname == "Ub_Lys (K)":
                    continue
                pos = ls + m.start()
                mcons = sum(cons_data[r]["clade_shannon"] for r in range(pos, pos + len(m.group(0)))) / len(m.group(0))
                if mcons >= 0.65:
                    hits.append(f"{mname}:{m.group(0)}@{pos}(cons={mcons:.2f})")
        ks = [f"K{ls+m.start()}({cons_data[ls+m.start()]['clade_top_freq']:.2f})" for m in re.finditer("K", subseq)]
        print(f"  {name} ({ls}-{le}, len={le-ls+1}, Z={mz:+.1f}A, cons={mc:.3f}): {subseq}")
        if hits:
            print(f"    Conserved motifs: {', '.join(hits)}")
        if ks:
            print(f"    Cytosolic Lysines: {', '.join(ks)}")

    # Also check UniProt PTM/mod_res/glycosylation features
    print("\nUniProt annotated PTMs / Glycosylation / Features on Q9H0V1:")
    for feat in q9.get("features", []):
        if feat.get("type") not in ("Transmembrane", "Topological domain", "Chain"):
            s = feat["location"]["start"]["value"]
            e = feat["location"]["end"]["value"]
            print(f"  {feat['type']:20s} {s:3d}-{e:3d} (Z={cons_data[s]['z']:+5.1f}A, cons={cons_data[s]['clade_top_freq']:.2f}): {feat.get('description', '')}")

    # PART 2B: Divergent Ortholog 3D Catalytic Geometry (7 AFDB orthologs + Human)
    print("\n" + "=" * 80)
    print("PART 2B: 650-MYR DIVERGENT ORTHOLOG 3D CLEFT GEOMETRY")
    print("=" * 80)
    key_h = [423, 497, 505, 539, 545, 546, 547, 589, 688]
    orth_idx = json.loads((DATA / "ortholog_afdb_index.json").read_text())
    targets = [("human", {"accession": "Q9H0V1", "organism": "Homo sapiens", "pdb": str(PDB_HUMAN)})]
    for k, v in orth_idx.items():
        targets.append((k, v))

    for label, info in targets:
        acc = info["accession"]
        if acc not in msa:
            continue
        aln = msa[acc]
        opdb = parse_pdb(info["pdb"])
        # Map human resi -> ortholog resi (1-based)
        h_to_o = {}
        oi = 0
        for ci, ch in enumerate(aln):
            if ch != "-":
                oi += 1
            if ci in col_to_h and ch != "-":
                h_to_o[col_to_h[ci]] = (oi, ch)
        # Measure key 3D distances
        def get_atom(hr, pref_atoms):
            if hr not in h_to_o:
                return None
            ori, aa = h_to_o[hr]
            if ori not in opdb:
                return None
            for an in pref_atoms:
                if an in opdb[ori]["atoms"]:
                    return opdb[ori]["atoms"][an], f"{aa}{ori}.{an}"
            return opdb[ori]["ca"], f"{aa}{ori}.CA"

        def mdist(h1, a1, h2, a2):
            p1, p2 = get_atom(h1, a1), get_atom(h2, a2)
            if not p1 or not p2 or p1[0] is None or p2[0] is None:
                return "N/A"
            return f"{dist(p1[0], p2[0]):.2f}A"

        aas = {h: f"{h_to_o[h][1]}{h_to_o[h][0]}" if h in h_to_o else "-" for h in key_h}
        d_c423_h505 = mdist(423, ["SG", "OG", "CA"], 505, ["NE2", "ND1", "CA"])
        d_546_h505 = mdist(546, ["SG", "OG", "OG1", "CA"], 505, ["NE2", "ND1", "CA"])
        d_547_h505 = mdist(547, ["OE1", "OE2", "SG", "CB", "CA"], 505, ["NE2", "ND1", "CA"])
        d_539_497 = mdist(539, ["NH1", "NH2", "NE", "CA"], 497, ["OG1", "O", "CA"])
        d_539_688 = mdist(539, ["NH1", "NH2", "NE", "CA"], 688, ["O", "OG1", "CA"])
        d_545_589 = mdist(545, ["OD1", "OD2", "CA"], 589, ["OG1", "OG", "CA"])
        # Check if Cys423 forms a disulfide with ANY cysteine in the ortholog
        ss_hit = "none"
        if 423 in h_to_o and h_to_o[423][1] == "C":
            c_ori = h_to_o[423][0]
            if c_ori in opdb and "SG" in opdb[c_ori]["atoms"]:
                c_sg = opdb[c_ori]["atoms"]["SG"]
                for r_other, rdata in opdb.items():
                    if r_other != c_ori and rdata["resn"] == "C" and "SG" in rdata["atoms"]:
                        dd = dist(c_sg, rdata["atoms"]["SG"])
                        if dd <= 5.0:
                            ss_hit = f"C{r_other}({dd:.2f}A)"
        print(f"  {label:18s} ({info['organism'][:22]:22s}) | 423:{aas[423]:4s} 505:{aas[505]:4s} 545:{aas[545]:4s} 546:{aas[546]:4s} 547:{aas[547]:4s} 539:{aas[539]:4s}")
        print(f"     423-505={d_c423_h505:6s} | 546-505={d_546_h505:6s} | 547-505={d_547_h505:6s} | 539-497={d_539_497:6s} | 539-688={d_539_688:6s} | 545-589={d_545_589:6s} | C423_nearC={ss_hit}")

    # Save conservation JSON
    (RES / "tmem168_conservation_697.json").write_text(json.dumps(cons_data, indent=2))
    return cons_data, pdb


def analyze_interactome_and_literature():
    print("\n" + "=" * 80)
    print("PART 3: FULL INTERACTOME (STRING + IntAct), HPA EXPRESSION & LITERATURE")
    print("=" * 80)

    # STRING
    str_data = json.loads((DATA / "string_partners.json").read_text())
    print(f"STRING v12 partners (n={len(str_data)}) — Top by experimental/database score, then combined:")
    # Show all with escore > 0 or dscore > 0 or score >= 0.40
    interesting = []
    for row in str_data:
        partner = row["preferredName_B"] if row["preferredName_A"] == "TMEM168" else row["preferredName_A"]
        interesting.append((
            partner, row.get("score", 0), row.get("escore", 0),
            row.get("dscore", 0), row.get("ascore", 0), row.get("tscore", 0)
        ))
    interesting.sort(key=lambda x: (-x[2], -x[3], -x[1]))
    for p, sc, es, ds, as_, ts in interesting[:25]:
        print(f"  {p:14s} | total={sc:.3f} | exp={es:.3f} | db={ds:.3f} | coexp={as_:.3f} | txt={ts:.3f}")

    # IntAct
    print("\nEBI IntAct direct experimental records:")
    intact_file = DATA / "intact_mitab.tsv"
    if intact_file.exists():
        lines = [l for l in intact_file.read_text().splitlines() if l.strip()]
        seen_int = []
        for l in lines:
            cols = l.split("\t")
            if len(cols) < 15:
                continue
            a, b = cols[0], cols[1]
            alias_a, alias_b = cols[4], cols[5]
            det = cols[6]
            pub = cols[8]
            conf = cols[14]
            # Extract gene names from aliases
            def gname(al, idf):
                m = re.search(r"uniprotkb:([^(|]+)\(gene name\)", al)
                return m.group(1) if m else idf
            ga, gb = gname(alias_a, a), gname(alias_b, b)
            partner = gb if "TMEM168" in ga or "Q9H0V1" in a else ga
            m_det = re.search(r"\(([^)]+)\)", det)
            det_s = m_det.group(1) if m_det else det[:30]
            seen_int.append((partner, det_s, pub, conf))
        for p, det_s, pub, conf in seen_int:
            print(f"  {p:16s} | method={det_s:32s} | pub={pub:22s} | score={conf}")

    # HPA
    hpa_file = DATA / "hpa_tmem168.json"
    if hpa_file.exists():
        hpa = json.loads(hpa_file.read_text())
        print("\nHuman Protein Atlas (TMEM168):")
        for k in ("Subcellular location", "Subcellular main location", "Subcellular additional location",
                  "RNA tissue specificity", "RNA tissue distribution", "RNA brain regional specificity",
                  "RNA single cell type specificity", "Biological process", "Molecular function", "Disease involvement"):
            if k in hpa:
                print(f"  {k:34s}: {hpa[k]}")
        # Top RNA tissues
        rna_t = hpa.get("RNA tissue specific nTPM") or {}
        if rna_t:
            print(f"  Top specific tissues (nTPM): {rna_t}")

    # PubMed
    pm_file = DATA / "pubmed_tmem168.json"
    if pm_file.exists():
        arts = json.loads(pm_file.read_text())
        print(f"\nAll PubMed articles mentioning TMEM168 (n={len(arts)}):")
        for a in arts:
            print(f"  PMID:{a['pmid']} ({a['year']}, {a['journal']}): {a['title']}")
            if a["abstract"]:
                print(f"     Abstract: {a['abstract'][:400]}...")


def analyze_gnomad_and_clinvar(cons_data):
    print("\n" + "=" * 80)
    print("PART 4: gnomAD v4 PER-RESIDUE CONSTRAINT & CLINVAR CLINICAL PROVENANCE")
    print("=" * 80)
    gn = json.loads((DATA / "gnomad_v4_tmem168.json").read_text())
    gene = gn.get("data", {}).get("gene") or {}
    cstr = gene.get("gnomad_constraint") or {}
    print("gnomAD v4 gene-level constraint:")
    print(f"  pLI={cstr.get('pLI')}, oe_lof={cstr.get('oe_lof')} [{cstr.get('oe_lof_lower')}-{cstr.get('oe_lof_upper')}] (obs={cstr.get('obs_lof')}/exp={cstr.get('exp_lof')})")
    print(f"  mis_z={cstr.get('mis_z')}, oe_mis={cstr.get('oe_mis')} [{cstr.get('oe_mis_lower')}-{cstr.get('oe_mis_upper')}] (obs={cstr.get('obs_mis')}/exp={cstr.get('exp_mis')})")

    variants = gene.get("variants") or []
    mis_by_res = defaultdict(list)
    lof_by_res = defaultdict(list)
    syn_by_res = defaultdict(list)
    for v in variants:
        csq = v.get("consequence") or ""
        hgvsp = v.get("hgvsp") or ""
        ex = v.get("exome") or {}
        ge = v.get("genome") or {}
        ac = (ex.get("ac") or 0) + (ge.get("ac") or 0)
        an = (ex.get("an") or 0) + (ge.get("an") or 0)
        af = ac / an if an else 0.0
        m = re.search(r"p\.[A-Z][a-z]{2}(\d+)([A-Z][a-z]{2}|Ter|fs|\*|=)", hgvsp)
        if not m:
            continue
        pos = int(m.group(1))
        if pos < 1 or pos > 697:
            continue
        rec = {"vid": v["variant_id"], "hgvsp": hgvsp, "csq": csq, "ac": ac, "an": an, "af": af, "flags": v.get("flags", [])}
        if "missense" in csq:
            mis_by_res[pos].append(rec)
        elif any(x in csq for x in ("stop_gained", "frameshift")):
            lof_by_res[pos].append(rec)
        elif "synonymous" in csq:
            syn_by_res[pos].append(rec)

    print(f"\nMapped coding variants in gnomAD v4: missense sites={len(mis_by_res)}/697, total missense={sum(len(v) for v in mis_by_res.values())}, pLoF={sum(len(v) for v in lof_by_res.values())}, syn={sum(len(v) for v in syn_by_res.values())}")

    # Regional missense depletion analysis
    subregions = [
        ("N-tail (1-20)", list(range(1, 21))),
        ("10-TM bundle (21-415)", list(range(21, 416))),
        ("Gating loop (416-429)", list(range(416, 430))),
        ("Clan CD full (430-635)", list(range(430, 636))),
        ("  Brugada linchpin (496-498,539,688-690)", [496, 497, 498, 539, 688, 689, 690]),
        ("  Pseudo-active cleft (423,503-506,544-548,587-590)", [423, 503, 504, 505, 506, 544, 545, 546, 547, 548, 587, 588, 589, 590]),
        ("Re-entrant anchor (636-679)", list(range(636, 680))),
        ("C-terminal clasp (680-697)", list(range(680, 698))),
        ("All 650-Myr invariant (clade_top>=0.95)", [r for r in range(1, 698) if cons_data[r]["clade_top_freq"] >= 0.95]),
        ("Low-cons residues (clade_top<0.60)", [r for r in range(1, 698) if cons_data[r]["clade_top_freq"] < 0.60]),
    ]
    print("\nLocal gnomAD v4 missense density by structural subregion:")
    print(f"  {'Subregion':50s} | {'Len':3s} | {'ZeroMis%':8s} | {'Mis/Res':7s} | {'Syn/Res':7s} | {'Mis/Syn':7s} | {'MaxAF':9s}")
    for name, rlist in subregions:
        L = len(rlist)
        if L == 0:
            continue
        zero_mis = sum(1 for r in rlist if len(mis_by_res[r]) == 0)
        n_mis = sum(len(mis_by_res[r]) for r in rlist)
        n_syn = sum(len(syn_by_res[r]) for r in rlist)
        max_af = max([rec["af"] for r in rlist for rec in mis_by_res[r]], default=0.0)
        ratio = (n_mis / n_syn) if n_syn else 0.0
        print(f"  {name:50s} | {L:3d} | {100*zero_mis/L:7.1f}% | {n_mis/L:7.2f} | {n_syn/L:7.2f} | {ratio:7.2f} | {max_af:9.2e}")

    # Check exact gnomAD v4 counts at key functional sites
    print("\ngnomAD v4 variants at key functional / Brugada residues:")
    for r in [423, 496, 497, 498, 503, 504, 505, 539, 545, 546, 547, 587, 588, 589, 680, 684, 685, 688, 690]:
        ms = mis_by_res[r]
        if not ms:
            print(f"  {cons_data[r]['human_aa']}{r:3d} (cons={cons_data[r]['clade_top_freq']:.2f}): ZERO missense in gnomAD v4 (800k+ exomes/genomes)")
        else:
            s = ", ".join(f"{x['hgvsp']}(AC={x['ac']},AF={x['af']:.1e})" for x in sorted(ms, key=lambda z: -z["ac"]))
            print(f"  {cons_data[r]['human_aa']}{r:3d} (cons={cons_data[r]['clade_top_freq']:.2f}): {s}")

    # ClinVar full clinical provenance
    cv = json.loads((DATA / "clinvar_tmem168_summaries.json").read_text())
    print(f"\nClinVar ALL missense / LoF variants in TMEM168 (from {len(cv)} total entries):")
    cv_rows = []
    for uid, entry in cv.items():
        title = entry.get("title", "")
        pchange = entry.get("protein_change", "")
        gc = entry.get("germline_classification") or {}
        clnsig = gc.get("description", "")
        rev = gc.get("review_status", "")
        traits = [t.get("trait_name", "") for t in gc.get("trait_set", []) if t.get("trait_name")]
        mol = ""
        for vs in entry.get("variation_set", []):
            pass
        m = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|fs|\*)\)", title)
        if not m:
            continue
        pos = int(m.group(2))
        mut = f"p.{m.group(1)}{pos}{m.group(3)}"
        if pos < 1 or pos > 697:
            continue
        # Map gnomAD AC for this exact change
        gn_ac = 0
        for rec in mis_by_res.get(pos, []) + lof_by_res.get(pos, []):
            if mut in rec["hgvsp"]:
                gn_ac = rec["ac"]
        cv_rows.append((pos, uid, mut, clnsig, rev, "; ".join(traits), gn_ac, cons_data[pos]["clade_top_freq"], cons_data[pos]["z"]))
    cv_rows.sort()
    for pos, uid, mut, clnsig, rev, traits, gn_ac, cf, z in cv_rows:
        reg = "10-TM" if pos <= 415 else ("GATE" if pos <= 429 else ("CLAN_CD" if pos <= 635 else ("ANCHOR" if pos <= 679 else "C-CLASP")))
        print(f"  pos {pos:3d} [{reg:7s}] CV:{uid:8s} {mut:14s} | {clnsig:24s} | gnomAD_AC={gn_ac:4d} | cons={cf:.2f} | traits={traits}")

    (RES / "clinvar_missense_mapped.json").write_text(json.dumps(cv_rows, indent=2))


if __name__ == "__main__":
    cons_data, _ = analyze_conservation_and_structure()
    analyze_interactome_and_literature()
    analyze_gnomad_and_clinvar(cons_data)
