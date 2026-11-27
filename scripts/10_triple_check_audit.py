#!/usr/bin/env python3
"""
Step 29: Ruthless, publication-grade TRIPLE-CHECK AUDIT of every TMEM168 number,
structural distance, RMSD, evolutionary count, topology test, gnomAD statistic,
and AF3 complex metric before designing the preprint and figures.
"""
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DATA = BASE / "data/tmem168_deepdive"
RES = BASE / "results/tmem168_deepdive"
AF3_1 = DATA / "af3_outputs/folds_2026_11_27_10_10"
AF3_2 = DATA / "af3_outputs/folds_2026_11_27_10_35"
PDB_AF2 = BASE / "data/engine4_dark_domains/TMEM168_Q9H0V1_full.pdb"
PDB_PIGK = BASE / "data/engine4_dark_domains/AF_PIGK_Q92643.pdb"
PDB_4AWB = BASE / "data/engine4_dark_domains/4AWB_legumain.pdb"


def parse_pdb(path, chain_filter=None):
    res = {}
    with open(path) as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            ch = line[21].strip() or "A"
            if chain_filter and ch != chain_filter:
                continue
            an = line[12:16].strip()
            resn = line[17:20].strip()
            resi = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            bf = float(line[60:66])
            rd = res.setdefault(resi, {"resn": resn, "ca": None, "plddt": bf, "atoms": {}})
            rd["atoms"][an] = xyz
            if an == "CA":
                rd["ca"] = xyz
                rd["plddt"] = bf
    return res


def parse_cif(path):
    chains, cols, in_atom = {}, [], False
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1]); in_atom = True; continue
            if in_atom and (s.startswith("ATOM ") or s.startswith("HETATM ")):
                p = s.split()
                ch, seq = p[cols.index("auth_asym_id")], p[cols.index("label_seq_id")]
                if not seq.isdigit(): continue
                r, an = int(seq), p[cols.index("label_atom_id")].strip('"')
                xyz = (float(p[cols.index("Cartn_x")]), float(p[cols.index("Cartn_y")]), float(p[cols.index("Cartn_z")]))
                bf = float(p[cols.index("B_iso_or_equiv")])
                rd = chains.setdefault(ch, {}).setdefault(r, {"resn": p[cols.index("label_comp_id")], "ca": None, "plddt": bf, "atoms": {}})
                rd["atoms"][an] = xyz
                if an == "CA": rd["ca"] = xyz; rd["plddt"] = bf
            elif in_atom and s.startswith("#"):
                in_atom = False
    return chains


def dist(a, b):
    return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)


def kabsch_rmsd(P, Q):
    """Pure-Python Horn quaternion superposition RMSD for paired 3D point lists P, Q."""
    n = len(P)
    assert n == len(Q) and n >= 3
    cp = [sum(p[k] for p in P)/n for k in range(3)]
    cq = [sum(q[k] for q in Q)/n for k in range(3)]
    Pc = [(p[0]-cp[0], p[1]-cp[1], p[2]-cp[2]) for p in P]
    Qc = [(q[0]-cq[0], q[1]-cq[1], q[2]-cq[2]) for q in Q]
    # Cross-covariance matrix S = sum Pc_i * Qc_i^T
    S = [[sum(Pc[i][a]*Qc[i][b] for i in range(n)) for b in range(3)] for a in range(3)]
    Sxx, Sxy, Sxz = S[0]
    Syx, Syy, Syz = S[1]
    Szx, Szy, Szz = S[2]
    # Horn 4x4 symmetric matrix N
    N = [
        [Sxx+Syy+Szz, Syz-Szy, Szx-Sxz, Sxy-Syx],
        [Syz-Szy, Sxx-Syy-Szz, Sxy+Syx, Szx+Sxz],
        [Szx-Sxz, Sxy+Syx, -Sxx+Syy-Szz, Syz+Szy],
        [Sxy-Syx, Szx+Sxz, Syz+Szy, -Sxx-Syy+Szz],
    ]
    # Jacobi eigenvalues for 4x4 symmetric matrix
    A = [row[:] for row in N]
    V = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _ in range(80):
        # Find largest off-diagonal
        p, q, mx = 0, 1, 0.0
        for i in range(4):
            for j in range(i+1, 4):
                if abs(A[i][j]) > mx:
                    mx, p, q = abs(A[i][j]), i, j
        if mx < 1e-12:
            break
        theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q])
        t = (1.0 if theta >= 0.0 else -1.0) / (abs(theta) + math.sqrt(1.0 + theta * theta))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        tau = s / (1 + c)
        h = t * A[p][q]
        A[p][p] -= h; A[q][q] += h; A[p][q] = A[q][p] = 0.0
        for r in range(4):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = arp - s*(arq + tau*arp)
                A[r][q] = A[q][r] = arq + s*(arp - tau*arq)
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = vrp - s*(vrq + tau*vrp)
            V[r][q] = vrq + s*(vrp - tau*vrq)
    # Max eigenvalue gives optimal rotation
    max_idx = max(range(4), key=lambda i: A[i][i])
    lam = A[max_idx][max_idx]
    qw, qx, qy, qz = V[0][max_idx], V[1][max_idx], V[2][max_idx], V[3][max_idx]
    R = [
        [1 - 2*(qy*qy + qz*qz), 2*(qx*qy - qz*qw), 2*(qx*qz + qy*qw)],
        [2*(qx*qy + qz*qw), 1 - 2*(qx*qx + qz*qz), 2*(qy*qz - qx*qw)],
        [2*(qx*qz - qy*qw), 2*(qy*qz + qx*qw), 1 - 2*(qx*qx + qy*qy)],
    ]
    def apply_R(pt):
        pc = (pt[0]-cp[0], pt[1]-cp[1], pt[2]-cp[2])
        return (
            R[0][0]*pc[0] + R[0][1]*pc[1] + R[0][2]*pc[2] + cq[0],
            R[1][0]*pc[0] + R[1][1]*pc[1] + R[1][2]*pc[2] + cq[1],
            R[2][0]*pc[0] + R[2][1]*pc[1] + R[2][2]*pc[2] + cq[2],
        )
    ssq = sum(dist(apply_R(P[i]), Q[i])**2 for i in range(n))
    return math.sqrt(ssq / n), apply_R


def read_afa(path):
    seqs, cur, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if cur: seqs[cur] = "".join(buf)
                cur = line[1:].split("|")[0]; buf = []
            else: buf.append(line.upper())
    if cur: seqs[cur] = "".join(buf)
    return seqs


def classify_clade(lineage):
    s = set(lineage)
    if any(x in s for x in ("Cnidaria", "Placozoa", "Porifera", "Ctenophora")): return "NonBilateria"
    if any(x in s for x in ("Protostomia", "Mollusca", "Annelida", "Arthropoda", "Brachiopoda", "Nematoda")): return "Protostomia"
    if any(x in s for x in ("Echinodermata", "Hemichordata", "Cephalochordata", "Tunicata")): return "InvertDeut"
    if any(x in s for x in ("Chondrichthyes", "Cyclostomata")): return "BasalVert"
    if any(x in s for x in ("Actinopterygii", "Coelacanthiformes", "Dipnoi")): return "Fish"
    if "Amphibia" in s: return "Amphibia"
    if any(x in s for x in ("Aves", "Lepidosauria", "Testudines", "Crocodylia")): return "Sauropsida"
    if "Mammalia" in s: return "Mammalia"
    return "Other"


def main():
    print("=" * 105)
    print("CHECK 1: UNIFIED 754-SPECIES MSA QC & EXACT RESIDUE COUNTS (RAW, FULL-LENGTH QC, & BY CLADE)")
    print("=" * 105)
    msa = read_afa(DATA / "tmem168_orthologs_mafft.afa")
    meta = {m["accession"]: m for m in json.loads((DATA / "tmem168_orthologs_meta.json").read_text())}
    haln = msa["Q9H0V1"]
    h_to_col = {}
    hi = 0
    for ci, ch in enumerate(haln):
        if ch != "-":
            hi += 1; h_to_col[hi] = ci

    # Check completeness of each sequence over human 36-400 (12-TM) and 430-694 (ClanCD+clasp)
    qc_accs = []
    for acc, aln in msa.items():
        cov_tm = sum(1 for r in range(36, 401) if aln[h_to_col[r]] != "-") / 365.0
        cov_cd = sum(1 for r in range(430, 695) if aln[h_to_col[r]] != "-") / 265.0
        if cov_tm >= 0.85 and cov_cd >= 0.85:
            qc_accs.append(acc)
    print(f"Total unique-species orthologs: {len(msa)} | Full-length QC (>=85% cov on BOTH 12-TM & ClanCD+clasp): {len(qc_accs)}")

    clade_qc = defaultdict(list)
    for acc in qc_accs:
        clade_qc[classify_clade(meta.get(acc, {}).get("lineage", []))].append(acc)
    print("QC clade counts:", {k: len(v) for k, v in sorted(clade_qc.items(), key=lambda kv: -len(kv[1]))})

    key_sites = [
        (93, "TM3 FAM174A"), (98, "TM3 FAM174A W98"), (101, "TM3 FAM174A"), (170, "TM5 FAM174A"),
        (274, "TM9 polar"), (305, "TM10 triad"), (309, "TM10 triad"), (367, "TM11 triad"), (393, "TM12 triad E393"),
        (419, "Gate anchor"), (423, "Gate Cys423"),
        (464, "Patch1 dimer"), (465, "Patch1 dimer"), (466, "Patch1 dimer D466"), (467, "Patch1 dimer Y467"),
        (468, "Patch1 dimer S468"), (469, "Patch1 dimer"), (470, "Patch1 dimer"), (480, "Patch1 dimer K480"),
        (496, "beta3 linchpin"), (497, "beta3 linchpin T497"), (498, "beta3 linchpin"),
        (503, "beta3 S503"), (504, "beta3 G504"), (505, "Pseudo-cat His505"),
        (539, "Brugada R539"), (545, "Pseudo-cat D545"), (546, "Pos546 (-1)"), (547, "Pos547 (cat Cys slot!)"),
        (576, "Surface D576"), (578, "Surface E578"), (589, "D545 partner T589"),
        (680, "C-clasp W680"), (683, "C-clasp P683"), (688, "C-clasp T688"), (690, "C-clasp Q690"),
    ]
    print(f"\n{'Site':8s} {'Role':22s} | {'All754 top':18s} | {'QC full top':18s} | {'C547/other detail (QC)'}")
    print("-" * 105)
    for r, role in key_sites:
        ci = h_to_col[r]
        haa = haln[ci]
        a_all = [msa[a][ci] for a in msa if msa[a][ci] not in ("-", "X")]
        a_qc = [msa[a][ci] for a in qc_accs if msa[a][ci] not in ("-", "X")]
        c_all = Counter(a_all)
        c_qc = Counter(a_qc)
        h_all_s = f"{haa}:{c_all[haa]}/{len(a_all)} ({100*c_all[haa]/len(a_all):5.1f}%)"
        h_qc_s = f"{haa}:{c_qc[haa]}/{len(a_qc)} ({100*c_qc[haa]/len(a_qc):5.1f}%)"
        top3 = ", ".join(f"{k}:{v}" for k, v in c_qc.most_common(4))
        extra = ""
        if r == 547:
            extra = f" | Cys count={c_qc['C']}/{len(a_qc)} (ALL754 Cys={c_all['C']})"
        elif r == 546:
            cst = c_qc["C"] + c_qc["S"] + c_qc["T"]
            extra = f" | {{C,S,T}}={cst}/{len(a_qc)} ({100*cst/len(a_qc):.1f}%)"
        print(f"{haa}{r:<7d} {role:22s} | {h_all_s:18s} | {h_qc_s:18s} | {top3}{extra}")

    # Clade breakdown for H505, S546, E547, C423, R539, E393, W98, D466
    print("\nClade-by-clade residue distributions (QC full-length orthologs):")
    for r in [98, 393, 423, 466, 505, 539, 545, 546, 547]:
        ci = h_to_col[r]
        parts = []
        for cl in ["NonBilateria", "Protostomia", "InvertDeut", "BasalVert", "Fish", "Amphibia", "Sauropsida", "Mammalia"]:
            vals = [msa[a][ci] for a in clade_qc[cl] if msa[a][ci] not in ("-", "X")]
            if vals:
                top2 = "/".join(f"{k}{v}" for k, v in Counter(vals).most_common(2))
                parts.append(f"{cl[:6]}:{top2}")
        print(f"  {haln[ci]}{r:3d}: " + " | ".join(parts))

    print("\n" + "=" * 105)
    print("CHECK 2: EXACT AF2-DB vs AF3-WT RMSD & EXACT ALL-ATOM H-BONDS AT Arg539 / Gln539")
    print("=" * 105)
    af2 = parse_pdb(PDB_AF2)
    af3_wt = [parse_cif(AF3_1 / f"13_tmem168_wt_monomer_af3/fold_13_tmem168_wt_monomer_af3_model_{m}.cif")["A"] for m in range(5)]
    af3_rq = [parse_cif(AF3_1 / f"14_tmem168_r539q_monomer/fold_14_tmem168_r539q_monomer_model_{m}.cif")["A"] for m in range(5)]
    af3_ek = [parse_cif(AF3_1 / f"17_tmem168_e393k_monomer/fold_17_tmem168_e393k_monomer_model_{m}.cif")["A"] for m in range(5)]

    for label, r1, r2 in [("Full (21-694)", 21, 694), ("12-TM (36-400)", 36, 400), ("ClanCD (430-635)", 430, 635), ("ClanCD+Cclasp (430-635,682-694)", 430, 694)]:
        if "Cclasp" in label:
            rs = list(range(430, 636)) + list(range(682, 695))
        else:
            rs = list(range(r1, r2+1))
        rmsd, _ = kabsch_rmsd([af2[r]["ca"] for r in rs], [af3_wt[0][r]["ca"] for r in rs])
        print(f"  AF2-DB vs AF3-WT(m0) C-alpha RMSD [{label:32s}]: {rmsd:.2f} A")

    def min_hb(ch, r1, a1s, r2, a2s):
        best = (99.0, "", "")
        for a1 in a1s:
            if a1 in ch[r1]["atoms"]:
                for a2 in a2s:
                    if a2 in ch[r2]["atoms"]:
                        d = dist(ch[r1]["atoms"][a1], ch[r2]["atoms"][a2])
                        if d < best[0]:
                            best = (d, a1, a2)
        return best

    print("\n  EXACT ALL-ATOM H-BOND NETWORK AROUND POS 539 (min over all polar side-chain atoms):")
    for tag, models, don539 in [
        ("AF2-DB WT", [af2], ["NE", "NH1", "NH2"]),
        ("AF3 WT (m0..4)", af3_wt, ["NE", "NH1", "NH2"]),
        ("AF3 R539Q (m0..4)", af3_rq, ["OE1", "NE2"]),
    ]:
        print(f"  -- {tag} --")
        for partner, patoms, plabel in [
            (496, ["O", "OD1", "OD2"], "Asp496 (beta3)"),
            (497, ["OG1", "O"], "Thr497 (beta3)"),
            (498, ["N", "O", "OH"], "Tyr498 (beta3)"),
            (688, ["O", "OG1"], "Thr688 (C-clasp)"),
            (690, ["OE1", "NE2", "O"], "Gln690 (C-clasp)"),
        ]:
            vals = [min_hb(m, 539, don539, partner, patoms) for m in models]
            ds = [v[0] for v in vals]
            atom_s = f"{vals[0][1]}-{vals[0][2]}"
            print(f"     539 -- {plabel:18s} ({atom_s:8s}): mean={sum(ds)/len(ds):.2f} A  range=[{min(ds):.2f}..{max(ds):.2f}] A")

    print("\n  EXACT ALL-ATOM H-BONDS AROUND INTRAMEMBRANE Glu393/Lys393:")
    for tag, models, don393 in [
        ("AF2-DB WT", [af2], ["OE1", "OE2"]),
        ("AF3 WT (m0..4)", af3_wt, ["OE1", "OE2"]),
        ("AF3 E393K (m0..4)", af3_ek, ["NZ"]),
    ]:
        d309 = [min_hb(m, 393, don393, 309, ["ND1", "NE2"])[0] for m in models]
        d367 = [min_hb(m, 393, don393, 367, ["OG1"])[0] for m in models]
        d397 = [min_hb(m, 393, don393, 397, ["ND1", "NE2"])[0] for m in models]
        print(f"     {tag:18s}: 393-H309={sum(d309)/len(d309):.2f}A | 393-T367={sum(d367)/len(d367):.2f}A | 393-H397={sum(d397)/len(d397):.2f}A")

    print("\n" + "=" * 105)
    print("CHECK 3: SUB-ANGSTROM CATALYTIC SUPERPOSITION (TMEM168 AF2 & AF3 vs PIGK & LEGUMAIN 4AWB)")
    print("=" * 105)
    pigk = parse_pdb(PDB_PIGK)
    leg = parse_pdb(PDB_4AWB, chain_filter="A")
    # Beta3-Beta4 catalytic core residue pairs:
    # TMEM168: b3 498-505 (YILYY SGH), b4 539-547 (RLIIVLDSE)
    # PIGK:    b3 157-164 (ILIYMTGH),  b4 198-206 (ELLFIIDTC)
    # 4AWB:    b3 141-148 (VFIYFTDH),  b4 181-189 (KMVFYIEAC)
    # Wait: check exact sequences in PDBs!
    tm_b34 = list(range(498, 506)) + list(range(539, 548))  # wait: 498-505 is 8 res, 539-547 is 9 res
    # Print actual sequences to guarantee 0 off-by-1 errors!
    AA31 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
    pseq = lambda d, a, b: "".join(AA31.get(d[r]["resn"], "?") for r in range(a, b+1) if r in d)
    print(f"  TMEM168 b3(497-505)={pseq(af2,497,505)} | b4(539-547)={pseq(af2,539,547)}")
    print(f"  PIGK    b3(156-164)={pseq(pigk,156,164)} | b4(198-206)={pseq(pigk,198,206)}")
    print(f"  4AWB_A  b3(140-148)={pseq(leg,140,148)} | b4(181-189)={pseq(leg,181,189)}")

    for mlabel, t_struct in [("TMEM168 AF2-DB", af2), ("TMEM168 AF3-WT(m0)", af3_wt[0])]:
        # Align on b3(498-505 -> 157-164 / 141-148) + b4(539-547 -> 198-206 / 181-189)
        for rlabel, ref, rb3, rb4 in [("Human PIGK (Q92643)", pigk, list(range(157, 165)), list(range(198, 207))),
                                      ("Human Legumain (4AWB_A)", leg, list(range(141, 149)), list(range(181, 190)))]:
            t_rs = list(range(498, 506)) + list(range(539, 548))
            r_rs = rb3 + rb4
            rmsd, apply_R = kabsch_rmsd([t_struct[r]["ca"] for r in t_rs], [ref[r]["ca"] for r in r_rs])
            d_his = dist(apply_R(t_struct[505]["ca"]), ref[rb3[-1]]["ca"])
            d_asp = dist(apply_R(t_struct[545]["ca"]), ref[rb4[-3]]["ca"])
            d_546 = dist(apply_R(t_struct[546]["ca"]), ref[rb4[-2]]["ca"])
            d_547 = dist(apply_R(t_struct[547]["ca"]), ref[rb4[-1]]["ca"])
            print(f"  {mlabel:18s} vs {rlabel:24s}: 17-res b3+b4 C-alpha RMSD={rmsd:.2f}A | H505={d_his:.2f}A, D545={d_asp:.2f}A, S546={d_546:.2f}A, E547={d_547:.2f}A")

    print("\n" + "=" * 105)
    print("CHECK 4: HUMAN (Job 28) vs XENOPUS (Job 29) TMEM168-FAM174A INTERFACE C-ALPHA RMSD")
    print("=" * 105)
    ch28 = parse_cif(AF3_2 / "28_tmem168_12tm_fam174a_tm_trimmed/fold_28_tmem168_12tm_fam174a_tm_trimmed_model_0.cif")
    ch29 = parse_cif(AF3_2 / "29_xenopus_tropicalis_tmem168_12tm_fam174a_tm/fold_29_xenopus_tropicalis_tmem168_12tm_fam174a_tm_model_0.cif")
    # Pair TMEM168 TM2/TM3/TM5 + FAM174A TM (46 aa: 1..46 in both trimmed chains!)
    # First check alignment of human 1-415 vs xenopus F7CUB1 1-417 in msa
    xaln = msa["F7CUB1"]
    hi, xi = 0, 0
    h2x = {}
    for ch, cx in zip(haln, xaln):
        if ch != "-": hi += 1
        if cx != "-": xi += 1
        if ch != "-" and cx != "-" and hi <= 415 and xi <= 417:
            h2x[hi] = xi
    # Full 12-TM RMSD
    tm_pairs = [(r, h2x[r]) for r in range(36, 401) if r in h2x and r in ch28["A"] and h2x[r] in ch29["A"]]
    rmsd_12tm, apply_12tm = kabsch_rmsd([ch28["A"][a]["ca"] for a, b in tm_pairs], [ch29["A"][b]["ca"] for a, b in tm_pairs])
    # After superposing ONLY on TMEM168 12-TM, measure FAM174A TM helix C-alpha RMSD (res 8..34 = TQRAL..TVR, 27 residues!)
    fam_tm_rmsd_given_12tm = math.sqrt(sum(dist(apply_12tm(ch28["B"][k]["ca"]), ch29["B"][k]["ca"])**2 for k in range(8, 35)) / 27.0)
    # Also joint interface RMSD (TM2/3/5 + FAM174A TM)
    iface_A = [r for r in list(range(60, 106)) + list(range(155, 175)) if r in h2x]
    P_joint = [ch28["A"][r]["ca"] for r in iface_A] + [ch28["B"][k]["ca"] for k in range(8, 35)]
    Q_joint = [ch29["A"][h2x[r]]["ca"] for r in iface_A] + [ch29["B"][k]["ca"] for k in range(8, 35)]
    rmsd_joint, _ = kabsch_rmsd(P_joint, Q_joint)
    print(f"  Human vs Xenopus 12-TM bundle C-alpha RMSD ({len(tm_pairs)} res):                {rmsd_12tm:.2f} A")
    print(f"  FAM174A TM ligand RMSD (27-res TM helix) AFTER superposing ONLY on 12-TM: {fam_tm_rmsd_given_12tm:.2f} A")
    print(f"  Joint TM2/TM3/TM5 + FAM174A-TM interface RMSD ({len(P_joint)} res):             {rmsd_joint:.2f} A")

    print("\n" + "=" * 105)
    print("CHECK 5: POSITIVE-INSIDE RULE ACROSS ALL 700+ METAZOAN ORTHOLOGS (NOT JUST HUMAN!)")
    print("=" * 105)
    CONS = json.loads((RES / "tmem168_conservation_697.json").read_text())
    neg_res = [r for r in range(1, 416) if CONS[str(r)]["z"] < -10.0]
    pos_res = [r for r in range(1, 416) if CONS[str(r)]["z"] > +10.0] + list(range(636, 680))
    pos_only_tm = [r for r in range(1, 416) if CONS[str(r)]["z"] > +10.0]
    neg_nets, pos_nets, pos_tm_nets = [], [], []
    n_pos_gt_neg = 0
    for acc in qc_accs:
        aln = msa[acc]
        nn = sum((1 if aln[h_to_col[r]] in "KR" else (-1 if aln[h_to_col[r]] in "DE" else 0)) for r in neg_res)
        pn = sum((1 if aln[h_to_col[r]] in "KR" else (-1 if aln[h_to_col[r]] in "DE" else 0)) for r in pos_res)
        ptn = sum((1 if aln[h_to_col[r]] in "KR" else (-1 if aln[h_to_col[r]] in "DE" else 0)) for r in pos_only_tm)
        neg_nets.append(nn); pos_nets.append(pn); pos_tm_nets.append(ptn)
        if pn > nn:
            n_pos_gt_neg += 1
    print(f"  Across {len(qc_accs)} full-length metazoan orthologs:")
    print(f"    -Z (lumenal) loops net charge (KR-DE):          mean = {sum(neg_nets)/len(neg_nets):+.2f} (median={sorted(neg_nets)[len(neg_nets)//2]:+d})")
    print(f"    +Z (cytosolic 12-TM loops only) net charge:     mean = {sum(pos_tm_nets)/len(pos_tm_nets):+.2f} (median={sorted(pos_tm_nets)[len(pos_tm_nets)//2]:+d})")
    print(f"    +Z (cytosolic 12-TM + anchor 636-679) net:      mean = {sum(pos_nets)/len(pos_nets):+.2f} (median={sorted(pos_nets)[len(pos_nets)//2]:+d})")
    print(f"    Orthologs with (+Z net > -Z net):               {n_pos_gt_neg}/{len(qc_accs)} ({100*n_pos_gt_neg/len(qc_accs):.1f}%)")

    print("\n" + "=" * 105)
    print("CHECK 6: gnomAD v4 STATISTICAL TESTS (FISHER'S EXACT ON Mis/Syn & ZERO-MIS RATES)")
    print("=" * 105)
    gn = json.loads((DATA / "gnomad_v4_tmem168.json").read_text())
    variants = gn["data"]["gene"]["variants"]
    import re
    mis_by_r, syn_by_r = defaultdict(list), defaultdict(list)
    for v in variants:
        csq, hp = v.get("consequence") or "", v.get("hgvsp") or ""
        m = re.search(r"p\.[A-Z][a-z]{2}(\d+)", hp)
        if not m: continue
        pos = int(m.group(1))
        if not (1 <= pos <= 697): continue
        ac = ((v.get("exome") or {}).get("ac") or 0) + ((v.get("genome") or {}).get("ac") or 0)
        if "missense" in csq: mis_by_r[pos].append(ac)
        elif "synonymous" in csq: syn_by_r[pos].append(ac)

    def fisher_2x2(a, b, c, d):
        # Exact two-sided Fisher test (hypergeometric sum of <= prob)
        n = a + b + c + d
        r1, c1 = a + b, a + c
        def lcomb(x, y): return math.lgamma(x+1) - math.lgamma(y+1) - math.lgamma(x-y+1)
        def prob(k): return math.exp(lcomb(r1, k) + lcomb(n - r1, c1 - k) - lcomb(n, c1))
        p0 = prob(a)
        lo, hi = max(0, c1 - (n - r1)), min(r1, c1)
        return sum(prob(k) for k in range(lo, hi+1) if prob(k) <= p0 * (1 + 1e-9))

    hi_cons = [r for r in range(1, 698) if CONS[str(r)]["clade_top_freq"] >= 0.95]
    lo_cons = [r for r in range(1, 698) if CONS[str(r)]["clade_top_freq"] < 0.60]
    a = sum(len(mis_by_r[r]) for r in hi_cons)
    b = sum(len(syn_by_r[r]) for r in hi_cons)
    c = sum(len(mis_by_r[r]) for r in lo_cons)
    d = sum(len(syn_by_r[r]) for r in lo_cons)
    p_ms = fisher_2x2(a, b, c, d)
    # Also test rare vs common missense (AC >= 10)
    hi_common = sum(1 for r in hi_cons for ac in mis_by_r[r] if ac >= 10)
    hi_rare = a - hi_common
    lo_common = sum(1 for r in lo_cons for ac in mis_by_r[r] if ac >= 10)
    lo_rare = c - lo_common
    p_af = fisher_2x2(hi_common, hi_rare, lo_common, lo_rare)
    print(f"  Mis vs Syn counts: Invariant(>=95%)={a} mis / {b} syn (ratio={a/b:.2f}) vs Low-cons(<60%)={c} mis / {d} syn (ratio={c/d:.2f}) -> Fisher two-sided p = {p_ms:.4g}")
    print(f"  Missense AC>=10:   Invariant(>=95%)={hi_common}/{a} ({100*hi_common/a:.1f}%) vs Low-cons(<60%)={lo_common}/{c} ({100*lo_common/c:.1f}%) -> Fisher two-sided p = {p_af:.4g}")

    print("\n" + "=" * 105)
    print("CHECK 7: FOLDSEEK EXACT NUMBERS FROM SAVED JSON (430-635 & 1-415)")
    print("=" * 105)
    fs = json.loads((BASE / "results/foldseek_tmem168/TMEM168_430_635_fs.json").read_text())
    for db_block in fs.get("results", []):
        db = db_block.get("db")
        alns = db_block.get("alignments", [[]])[0]
        print(f"  DB: {db} (top hits excluding TMEM168):")
        shown = 0
        for aln in alns:
            t = aln.get("target", "")
            if "168" in t or "Q9H0V1" in t: continue
            print(f"    {t[:68]:68s} | prob={aln.get('prob'):.3f} | E={aln.get('eval'):.2e} | seqid={aln.get('seqId'):.1f}% | alnlen={aln.get('alnLength')} | q={aln.get('qStartPos')}-{aln.get('qEndPos')}")
            shown += 1
            if shown >= 6: break


if __name__ == "__main__":
    main()
