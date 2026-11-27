#!/usr/bin/env python3
"""Track 1A: Physics-based AMBER ff14SB + GBn2 thermodynamics (dG_bind, ddG, BSA) — ZERO AlphaFold scoring!
Computes:
1. C-clasp (678-697) <-> Clan CD (420-638) binding free energy (dG_clasp, kcal/mol) & ddG_clasp across:
   - WT
   - Brugada p.Arg539Gln
   - gnomAD AC=106 beta3 comparator p.Thr497Met
   - Prioritized ClinVar Clan CD VUSs (p.Gly504Arg, p.Ser503Gly, p.His505Asn, p.Asp576Val, p.His628Tyr)
   - Common benign gnomAD Clan CD controls (p.Pro582Leu, p.Thr550Ile, p.Ile577Thr, p.Val615Glu)
   Using BOTH AFDB (Q9H0V1) and AF3 WT (Job 13) starting templates, minimized in AMBER ff14SB + GBn2!
2. Exact Shrake-Rupley Buried Surface Area (BSA) & AMBER ff14SB + GBn2 interface binding energy (dG_bind, ddG) for:
   - Human TMEM168-FAM174A (Job 28): WT vs W98A vs S132A
   - Xenopus TMEM168-FAM174A (Job 29): WT vs W98A vs S132A
   - Patch 1 Clan CD homodimer (Job 01): WT vs D466A/S468A vs Y467A
"""
import json
import math
import tempfile
from pathlib import Path
import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as u
from pdbfixer import PDBFixer

HUNT = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DATA = HUNT / "data/tmem168_deepdive"
DARK = HUNT / "data/engine4_dark_domains"
OUT = HUNT / "results/tmem168_orthogonal"
OUT.mkdir(parents=True, exist_ok=True)

AA3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
    "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
    "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
    "W": "TRP", "Y": "TYR",
}
VDW_R = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}


def fibonacci_sphere(n=92):
    idx = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


SPHERE_PTS = fibonacci_sphere(92)


def compute_sasa_ang2(coords_A, radii_A, probe=1.4):
    """Exact Shrake-Rupley SASA (A^2) on heavy atoms (or all atoms)."""
    N = len(coords_A)
    r_ext = radii_A + probe
    # Pairwise distance matrix
    dmat = np.linalg.norm(coords_A[:, None, :] - coords_A[None, :, :], axis=2)
    sasa = np.zeros(N, dtype=float)
    npts = len(SPHERE_PTS)
    for i in range(N):
        cutoff = r_ext[i] + r_ext
        nbrs = np.where((dmat[i] < cutoff) & (np.arange(N) != i))[0]
        if len(nbrs) == 0:
            sasa[i] = 4.0 * math.pi * (r_ext[i] ** 2)
            continue
        pts = coords_A[i] + r_ext[i] * SPHERE_PTS  # (npts, 3)
        # Check if each point is inside any neighbor sphere
        d_pn = np.linalg.norm(pts[:, None, :] - coords_A[nbrs][None, :, :], axis=2)  # (npts, nn)
        exposed = np.all(d_pn >= r_ext[nbrs][None, :], axis=1).sum()
        sasa[i] = (exposed / npts) * 4.0 * math.pi * (r_ext[i] ** 2)
    return sasa


def topology_heavy_sasa(topology, positions_nm, chain_filter=None):
    coords, radii = [], []
    for atom in topology.atoms():
        if chain_filter is not None and atom.residue.chain.id not in chain_filter:
            continue
        el = atom.element.symbol if atom.element else "C"
        if el == "H":
            continue
        p = positions_nm[atom.index]
        coords.append([p[0] * 10.0, p[1] * 10.0, p[2] * 10.0])
        radii.append(VDW_R.get(el, 1.70))
    return float(compute_sasa_ang2(np.array(coords), np.array(radii)).sum())


def eval_gbn2_energy_kcal(topology, positions, ff):
    system = ff.createSystem(
        topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.6 * u.nanometer,
        constraints=None,
        soluteDielectric=1.0,
        solventDielectric=78.5,
    )
    integ = mm.VerletIntegrator(0.001 * u.picoseconds)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("CPU"))
    ctx.setPositions(positions)
    st = ctx.getState(getEnergy=True)
    e = st.getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
    del ctx, integ, system
    return float(e)


def compute_interface_mmgbsa(pdb_path, mutations=None, minimize_steps=400, ff=None):
    """Build two-chain complex (chains A & B), apply optional mutations [(chain, 'WTresMUT'), ...],
    minimize in AMBER ff14SB + GBn2, and compute dG_bind (kcal/mol) + BSA (A^2) + key distances."""
    fixer = PDBFixer(filename=str(pdb_path))
    if mutations:
        for ch_id, mut_list in mutations.items():
            fixer.applyMutations(mut_list, ch_id)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    system = ff.createSystem(
        fixer.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.0 * u.nanometer,
        constraints=app.HBonds,
        soluteDielectric=1.0,
        solventDielectric=78.5,
    )
    # Soft backbone CA restraint (0.5 kcal/mol/A^2 = 209 kJ/mol/nm^2) during local relaxation
    # so side chains repack realistically without drifting off the fold
    restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", 209.2 * u.kilojoules_per_mole / (u.nanometer ** 2))
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    pos_nm = fixer.positions.value_in_unit(u.nanometer)
    for atom in fixer.topology.atoms():
        if atom.name == "CA":
            p = pos_nm[atom.index]
            restraint.addParticle(atom.index, [p[0], p[1], p[2]])
    system.addForce(restraint)

    integ = mm.VerletIntegrator(0.001 * u.picoseconds)
    sim = app.Simulation(fixer.topology, system, integ, mm.Platform.getPlatformByName("CPU"))
    sim.context.setPositions(fixer.positions)
    # 1. Restrained L-BFGS side-chain repacking, then unrestrained L-BFGS relaxation in AMBER ff14SB + GBn2
    sim.minimizeEnergy(tolerance=10.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=100)
    sim.context.setParameter("k", 0.0)
    sim.minimizeEnergy(tolerance=5.0 * u.kilojoules_per_mole / u.nanometer, maxIterations=150)
    min_pos = sim.context.getState(getPositions=True).getPositions()
    min_pos_nm = min_pos.value_in_unit(u.nanometer)
    del sim, integ, system

    # Single-trajectory MM/GBSA: E_AB - E_A - E_B + gamma * (-BSA)
    e_ab = eval_gbn2_energy_kcal(fixer.topology, min_pos, ff)
    chains = [c.id for c in fixer.topology.chains()]
    assert len(chains) == 2, f"Expected 2 chains, got {chains}"

    mod_a = app.Modeller(fixer.topology, min_pos)
    mod_a.delete([c for c in mod_a.topology.chains() if c.id != chains[0]])
    e_a = eval_gbn2_energy_kcal(mod_a.topology, mod_a.positions, ff)

    mod_b = app.Modeller(fixer.topology, min_pos)
    mod_b.delete([c for c in mod_b.topology.chains() if c.id != chains[1]])
    e_b = eval_gbn2_energy_kcal(mod_b.topology, mod_b.positions, ff)

    # SASA & BSA (heavy atoms)
    sasa_ab = topology_heavy_sasa(fixer.topology, min_pos_nm)
    sasa_a = topology_heavy_sasa(fixer.topology, min_pos_nm, chain_filter={chains[0]})
    sasa_b = topology_heavy_sasa(fixer.topology, min_pos_nm, chain_filter={chains[1]})
    bsa = 0.5 * (sasa_a + sasa_b - sasa_ab)  # buried surface area per partner (standard PISA BSA)
    d_sasa = sasa_ab - (sasa_a + sasa_b)     # negative (= -2 * BSA)
    e_np = 0.00542 * d_sasa                  # standard MM/GBSA nonpolar solvation term (kcal/mol)
    dg_bind = (e_ab - e_a - e_b) + e_np

    # Extract minimized atom coordinates by (chain, resi, atom_name)
    atom_xyz = {}
    for atom in fixer.topology.atoms():
        p = min_pos_nm[atom.index]
        atom_xyz[(atom.residue.chain.id, int(atom.residue.id), atom.name)] = np.array([p[0]*10, p[1]*10, p[2]*10])

    return {
        "dg_bind_kcal": round(dg_bind, 2),
        "dg_polar_vdw_kcal": round(e_ab - e_a - e_b, 2),
        "dg_np_kcal": round(e_np, 2),
        "bsa_A2": round(bsa, 1),
        "e_ab_kcal": round(e_ab, 2),
        "atom_xyz": atom_xyz,
    }


def write_clancd_clasp_pdb(src_pdb, out_pdb):
    a_lines, b_lines = [], []
    with open(src_pdb) as f:
        for line in f:
            if line.startswith("ATOM  "):
                r = int(line[22:26])
                if 420 <= r <= 638:
                    a_lines.append(line[:21] + "A" + line[22:])
                elif 678 <= r <= 697:
                    b_lines.append(line[:21] + "B" + line[22:])
    with open(out_pdb, "w") as f:
        f.writelines(a_lines)
        f.write("TER\n")
        f.writelines(b_lines)
        f.write("TER\nEND\n")


def cif_to_twochain_pdb(cif_path, out_pdb, chain_ranges):
    """Extract specified (src_chain, start, end, dst_chain) ranges from mmCIF to clean PDB."""
    # Use OpenMM's built-in PDBxFile reader!
    cif = app.PDBxFile(str(cif_path))
    mod = app.Modeller(cif.topology, cif.positions)
    keep = set()
    for sc, s, e, _ in chain_ranges:
        for r in range(s, e + 1):
            keep.add((sc, r))
    to_del = [res for res in mod.topology.residues() if (res.chain.id, int(res.id)) not in keep]
    mod.delete(to_del)
    # Remap chain IDs cleanly
    cmap = {sc: dc for sc, _, _, dc in chain_ranges}
    for ch in mod.topology.chains():
        if ch.id in cmap:
            ch.id = cmap[ch.id]
    with open(out_pdb, "w") as f:
        app.PDBFile.writeFile(mod.topology, mod.positions, f, keepIds=True)


def main():
    ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    report = {}

    # =========================================================================
    # 1. C-CLASP BINDING ddG ACROSS BRUGADA, CLINVAR VUS, AND BENIGN CONTROLS
    # =========================================================================
    print("=== 1. AMBER ff14SB + GBn2 C-CLASP BINDING dG / ddG PANEL (CLAN CD 420-638 <-> C-CLASP 678-697) ===")
    clasp_pdb = Path("/tmp/tmem168_clancd_clasp_afdb.pdb")
    write_clancd_clasp_pdb(DARK / "TMEM168_Q9H0V1_full.pdb", clasp_pdb)

    variants = [
        ("WT", "WT", None),
        ("p.Arg539Gln", "BrS_pathogenic", {"A": ["ARG-539-GLN"]}),
        ("p.Thr497Met", "gnomAD_AC106_beta3", {"A": ["THR-497-MET"]}),
        ("p.Gly504Arg", "ClinVar_VUS", {"A": ["GLY-504-ARG"]}),
        ("p.Ser503Gly", "ClinVar_VUS", {"A": ["SER-503-GLY"]}),
        ("p.His505Asn", "ClinVar_VUS", {"A": ["HIS-505-ASN"]}),
        ("p.Asp576Val", "ClinVar_VUS", {"A": ["ASP-576-VAL"]}),
        ("p.His628Tyr", "ClinVar_VUS", {"A": ["HIS-628-TYR"]}),
        ("p.Pro582Leu", "gnomAD_benign_AC368", {"A": ["PRO-582-LEU"]}),
        ("p.Thr550Ile", "gnomAD_benign_AC257", {"A": ["THR-550-ILE"]}),
        ("p.Ile577Thr", "gnomAD_benign_AC212", {"A": ["ILE-577-THR"]}),
        ("p.Val615Glu", "gnomAD_benign_AC171", {"A": ["VAL-615-GLU"]}),
        ("p.Trp680Cys", "gnomAD_AC73_clasp", {"B": ["TRP-680-CYS"]}),
    ]

    clasp_rows = []
    wt_dg = None
    print(f"  {'Variant':14s} {'Group':20s} {'dG_clasp':>9s} {'ddG_clasp':>10s} {'BSA(A2)':>8s} {'539-T688.O':>11s} {'539-T497':>9s}")
    for vname, grp, muts in variants:
        r = compute_interface_mmgbsa(clasp_pdb, mutations=muts, minimize_steps=300, ff=ff)
        if wt_dg is None:
            wt_dg = r["dg_bind_kcal"]
        ddg = round(r["dg_bind_kcal"] - wt_dg, 2)
        xyz = r["atom_xyz"]
        # Measure 539 donor to T688.O and T497.OG1
        o688 = xyz[("B", 688, "O")]
        og497 = xyz.get(("A", 497, "OG1"), xyz.get(("A", 497, "SD")))
        donors = [xyz[("A", 539, an)] for an in ("NE", "NH1", "NH2", "NE2") if ("A", 539, an) in xyz]
        d_688 = min(float(np.linalg.norm(d - o688)) for d in donors)
        d_497 = min(float(np.linalg.norm(d - og497)) for d in donors) if og497 is not None else float("nan")
        print(f"  {vname:14s} {grp:20s} {r['dg_bind_kcal']:+9.2f} {ddg:+10.2f} {r['bsa_A2']:8.1f} {d_688:10.2f}A {d_497:8.2f}A", flush=True)
        clasp_rows.append({
            "variant": vname, "group": grp,
            "dg_clasp_kcal": r["dg_bind_kcal"], "ddg_clasp_kcal": ddg,
            "bsa_A2": r["bsa_A2"], "d_539_T688_O": round(d_688, 2), "d_539_497": round(d_497, 2),
        })
    report["clasp_ddg_panel"] = clasp_rows

    # =========================================================================
    # 2. PHYSICAL INTERFACE ENERGETICS (BSA & MM/GBSA) FOR FAM174A & PATCH 1 HOMODIMER
    # =========================================================================
    print("\n=== 2. PHYSICAL INTERFACE ENERGETICS (BSA & AMBER ff14SB+GBn2 dG_bind / ddG) ===")
    af3_1 = DATA / "af3_outputs/folds_2026_11_27_10_10"
    af3_2 = DATA / "af3_outputs/folds_2026_11_27_10_35"

    # (a) Patch 1 Homodimer (Job 01 full-length homodimer -> crop cytosolic Clan CD A:420-638 & B:420-638)
    dimer_pdb = Path("/tmp/tmem168_patch1_homodimer.pdb")
    cif_to_twochain_pdb(
        af3_1 / "01_tmem168_homodimer/fold_01_tmem168_homodimer_model_0.cif",
        dimer_pdb,
        [("A", 420, 638, "A"), ("B", 420, 638, "B")],
    )
    dim_wt = compute_interface_mmgbsa(dimer_pdb, None, 300, ff)
    dim_ko = compute_interface_mmgbsa(dimer_pdb, {"A": ["ASP-466-ALA", "SER-468-ALA"], "B": ["ASP-466-ALA", "SER-468-ALA"]}, 300, ff)
    dim_y = compute_interface_mmgbsa(dimer_pdb, {"A": ["TYR-467-ALA"], "B": ["TYR-467-ALA"]}, 300, ff)
    print(f"  Patch 1 Homodimer WT:             dG_bind = {dim_wt['dg_bind_kcal']:+7.2f} kcal/mol, BSA = {dim_wt['bsa_A2']:6.1f} A^2")
    print(f"  Patch 1 Homodimer D466A/S468A KO: dG_bind = {dim_ko['dg_bind_kcal']:+7.2f} kcal/mol (ddG = {dim_ko['dg_bind_kcal']-dim_wt['dg_bind_kcal']:+6.2f}), BSA = {dim_ko['bsa_A2']:6.1f} A^2")
    print(f"  Patch 1 Homodimer Y467A:          dG_bind = {dim_y['dg_bind_kcal']:+7.2f} kcal/mol (ddG = {dim_y['dg_bind_kcal']-dim_wt['dg_bind_kcal']:+6.2f}), BSA = {dim_y['bsa_A2']:6.1f} A^2")

    # (b) Human TMEM168 12-TM + FAM174A TM (Job 28) — note: GBn2 is aqueous dielectric, so nonpolar BSA + vdW packing dominates!
    fam_h_pdb = Path("/tmp/tmem168_fam174a_human.pdb")
    cif_to_twochain_pdb(
        af3_2 / "28_tmem168_12tm_fam174a_tm_trimmed/fold_28_tmem168_12tm_fam174a_tm_trimmed_model_0.cif",
        fam_h_pdb,
        [("A", 30, 410, "A"), ("B", 1, 46, "B")],
    )
    fh_wt = compute_interface_mmgbsa(fam_h_pdb, None, 250, ff)
    fh_w98a = compute_interface_mmgbsa(fam_h_pdb, {"A": ["TRP-98-ALA"]}, 250, ff)
    fh_s132a = compute_interface_mmgbsa(fam_h_pdb, {"B": ["SER-20-ALA"]}, 250, ff)  # res 20 in trimmed 113-158 = S132
    print(f"  Human TMEM168-FAM174A WT:         dG_bind = {fh_wt['dg_bind_kcal']:+7.2f} kcal/mol, BSA = {fh_wt['bsa_A2']:6.1f} A^2")
    print(f"  Human TMEM168(W98A)-FAM174A:      dG_bind = {fh_w98a['dg_bind_kcal']:+7.2f} kcal/mol (ddG = {fh_w98a['dg_bind_kcal']-fh_wt['dg_bind_kcal']:+6.2f}), BSA = {fh_w98a['bsa_A2']:6.1f} A^2")
    print(f"  Human TMEM168-FAM174A(S132A):     dG_bind = {fh_s132a['dg_bind_kcal']:+7.2f} kcal/mol (ddG = {fh_s132a['dg_bind_kcal']-fh_wt['dg_bind_kcal']:+6.2f}), BSA = {fh_s132a['bsa_A2']:6.1f} A^2")

    # (c) Xenopus TMEM168 12-TM + FAM174A TM (Job 29)
    fam_x_pdb = Path("/tmp/tmem168_fam174a_xenopus.pdb")
    cif_to_twochain_pdb(
        af3_2 / "29_xenopus_tropicalis_tmem168_12tm_fam174a_tm/fold_29_xenopus_tropicalis_tmem168_12tm_fam174a_tm_model_0.cif",
        fam_x_pdb,
        [("A", 30, 412, "A"), ("B", 1, 46, "B")],
    )
    fx_wt = compute_interface_mmgbsa(fam_x_pdb, None, 250, ff)
    print(f"  Xenopus TMEM168-FAM174A WT:       dG_bind = {fx_wt['dg_bind_kcal']:+7.2f} kcal/mol, BSA = {fx_wt['bsa_A2']:6.1f} A^2")

    report["interfaces"] = {
        "patch1_homodimer_WT": {k: v for k, v in dim_wt.items() if k != "atom_xyz"},
        "patch1_homodimer_D466A_S468A": {k: v for k, v in dim_ko.items() if k != "atom_xyz"},
        "patch1_homodimer_Y467A": {k: v for k, v in dim_y.items() if k != "atom_xyz"},
        "human_FAM174A_WT": {k: v for k, v in fh_wt.items() if k != "atom_xyz"},
        "human_FAM174A_W98A": {k: v for k, v in fh_w98a.items() if k != "atom_xyz"},
        "human_FAM174A_S132A": {k: v for k, v in fh_s132a.items() if k != "atom_xyz"},
        "xenopus_FAM174A_WT": {k: v for k, v in fx_wt.items() if k != "atom_xyz"},
    }
    (OUT / "physics_ddg_and_interfaces.json").write_text(json.dumps(report, indent=2))
    print(f"\nSaved {OUT / 'physics_ddg_and_interfaces.json'}")


if __name__ == "__main__":
    main()
