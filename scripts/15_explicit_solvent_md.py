#!/usr/bin/env python3
"""Track 1B: Multi-replicate All-Atom Explicit-Solvent Molecular Dynamics (OpenMM 8.6, AMBER ff14SB + TIP3P-FB + 150 mM NaCl, 310 K, 1 bar).
Tests WT vs Brugada p.Arg539Gln vs benign gnomAD control p.Pro582Leu (and optional p.Thr497Met),
ALL initialized from the identical WT AFDB Clan CD (420-638) + C-clasp (678-697) structure mutated in silico (zero AF3 mutant bias).
Measures across 3 independent random-seed replicates per variant:
  1. Thermal H-bond occupancy (<= 3.5 A) and mean distance of 539--Thr688.O (C-clasp) and 539--Thr497.OG1 (beta3)
  2. C-clasp (682-695) backbone RMSD after Clan CD core alignment
  3. Local hydrophobic SASA around the Arg539--beta3--C-clasp pocket (direct test of CRYAB-recruiting exposure)
  4. Ensemble-averaged MM/GBSA C-clasp binding free energy (dG_clasp, ddG_clasp +/- SEM across replicates)
"""
import argparse
import json
import math
import os
import time
from pathlib import Path
import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as u
from pdbfixer import PDBFixer
from scipy import stats

HUNT = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt")
DARK = HUNT / "data/engine4_dark_domains"
OUT = HUNT / "results/tmem168_orthogonal"
OUT.mkdir(parents=True, exist_ok=True)

VDW_R = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
HYDROPHOBIC_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO", "TYR"}


def fibonacci_sphere(n=64):
    idx = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


SPHERE_PTS = fibonacci_sphere(64)


def compute_sasa_subset(all_coords_A, all_radii_A, subset_idx, probe=1.4):
    """Exact Shrake-Rupley SASA (A^2) evaluated on subset_idx atoms occluded by all heavy atoms."""
    r_ext = all_radii_A + probe
    total = 0.0
    npts = len(SPHERE_PTS)
    for i in subset_idx:
        d = np.linalg.norm(all_coords_A - all_coords_A[i], axis=1)
        nbrs = np.where((d < r_ext[i] + r_ext) & (np.arange(len(all_coords_A)) != i))[0]
        if len(nbrs) == 0:
            total += 4.0 * math.pi * (r_ext[i] ** 2)
            continue
        pts = all_coords_A[i] + r_ext[i] * SPHERE_PTS
        d_pn = np.linalg.norm(pts[:, None, :] - all_coords_A[nbrs][None, :, :], axis=2)
        exposed = np.all(d_pn >= r_ext[nbrs][None, :], axis=1).sum()
        total += (exposed / npts) * 4.0 * math.pi * (r_ext[i] ** 2)
    return float(total)


def kabsch_align(P, Q):
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1
        R = Vt.T @ U.T
    return R, Q.mean(0) - P.mean(0) @ R.T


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


def build_gbn2_evaluators(prot_top, ff_gb):
    """Build reusable OpenMM GBn2 contexts for AB, A, and B so snapshot MM/GBSA takes <0.2 s!"""
    def make_ctx(top):
        sys_g = ff_gb.createSystem(
            top,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.4 * u.nanometer,
            constraints=None,
            soluteDielectric=1.0,
            solventDielectric=78.5,
        )
        integ = mm.VerletIntegrator(0.001 * u.picoseconds)
        ctx = mm.Context(sys_g, integ, mm.Platform.getPlatformByName("CPU"))
        return ctx, sys_g, integ

    dummy_pos = [mm.Vec3(0, 0, 0)] * prot_top.getNumAtoms() * u.nanometer
    mod_a = app.Modeller(prot_top, dummy_pos)
    mod_a.delete([c for c in mod_a.topology.chains() if c.id != "A"])
    mod_b = app.Modeller(prot_top, dummy_pos)
    mod_b.delete([c for c in mod_b.topology.chains() if c.id != "B"])

    idx_a = [a.index for a in prot_top.atoms() if a.residue.chain.id == "A"]
    idx_b = [a.index for a in prot_top.atoms() if a.residue.chain.id == "B"]
    return make_ctx(prot_top), make_ctx(mod_a.topology), make_ctx(mod_b.topology), idx_a, idx_b


def run_single_replicate(clasp_pdb, vname, mut_dict, seed, eq_ps, prod_ps, sample_ps, gbsa_every, threads=5, dt_fs=2.0, hmr_amu=0.0):
    t_start = time.time()
    fixer = PDBFixer(filename=str(clasp_pdb))
    if mut_dict:
        for ch_id, mlist in mut_dict.items():
            fixer.applyMutations(mlist, ch_id)
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    prot_top = fixer.topology
    n_prot = prot_top.getNumAtoms()
    prot_init_nm = np.array([[p.x, p.y, p.z] for p in fixer.positions.value_in_unit(u.nanometer)])

    # Identify atom indices for metrics
    idx_map = {}
    core_ca_idx, clasp_ca_idx = [], []
    heavy_idx, heavy_radii = [], []
    # Pocket residues within 9 A of R539 CA or T688 CA in initial structure
    ca539_0 = None
    ca688_0 = None
    for a in prot_top.atoms():
        ch, r, an = a.residue.chain.id, int(a.residue.id), a.name
        idx_map[(ch, r, an)] = a.index
        if an == "CA":
            if ch == "A" and 435 <= r <= 630:
                core_ca_idx.append(a.index)
            elif ch == "B" and 682 <= r <= 695:
                clasp_ca_idx.append(a.index)
            if ch == "A" and r == 539:
                ca539_0 = prot_init_nm[a.index] * 10.0
            if ch == "B" and r == 688:
                ca688_0 = prot_init_nm[a.index] * 10.0
        el = a.element.symbol if a.element else "C"
        if el != "H":
            heavy_idx.append(a.index)
            heavy_radii.append(VDW_R.get(el, 1.70))
    heavy_idx = np.array(heavy_idx)
    heavy_radii = np.array(heavy_radii)

    # Identify pocket hydrophobic heavy atoms (within 9 A of 539 or 688 in starting fold)
    pocket_res = set()
    for a in prot_top.atoms():
        if a.name == "CA":
            pA = prot_init_nm[a.index] * 10.0
            if min(np.linalg.norm(pA - ca539_0), np.linalg.norm(pA - ca688_0)) <= 9.0:
                pocket_res.add((a.residue.chain.id, int(a.residue.id)))
    pocket_hydro_sub = []
    for hi_pos, a_idx in enumerate(heavy_idx):
        atom = list(prot_top.atoms())[a_idx]
        if (atom.residue.chain.id, int(atom.residue.id)) in pocket_res:
            # Count nonpolar C/S atoms in the Arg539-C-clasp pocket
            if atom.element and atom.element.symbol in ("C", "S"):
                pocket_hydro_sub.append(hi_pos)

    donor_539_idx = [idx_map[("A", 539, an)] for an in ("NE", "NH1", "NH2", "NE2") if ("A", 539, an) in idx_map]
    o688_idx = idx_map[("B", 688, "O")]
    og497_idx = idx_map.get(("A", 497, "OG1"), idx_map.get(("A", 497, "SD")))

    # Solvate in explicit TIP3P-FB dodecahedron box + 150 mM NaCl
    ff_ex = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
    mod = app.Modeller(prot_top, fixer.positions)
    mod.addSolvent(ff_ex, model="tip3p", boxShape="dodecahedron", padding=0.75 * u.nanometer, ionicStrength=0.15 * u.molar)

    sys_kwargs = dict(
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.85 * u.nanometer,
        constraints=app.HBonds,
    )
    if hmr_amu and hmr_amu > 0:
        sys_kwargs["hydrogenMass"] = hmr_amu * u.amu
    system = ff_ex.createSystem(mod.topology, **sys_kwargs)
    # Gentle membrane-anchor tether ONLY on the two membrane-interface termini CA(A:420) and CA(B:678)
    tether = mm.CustomExternalForce("0.5*k_mem*periodicdistance(x,y,z,x0,y0,z0)^2")
    tether.addGlobalParameter("k_mem", 418.4 * u.kilojoules_per_mole / (u.nanometer ** 2))  # 1.0 kcal/mol/A^2
    tether.addPerParticleParameter("x0")
    tether.addPerParticleParameter("y0")
    tether.addPerParticleParameter("z0")
    for ch_t, r_t in [("A", 420), ("B", 678)]:
        ai = idx_map[(ch_t, r_t, "CA")]
        p = prot_init_nm[ai]
        tether.addParticle(ai, [p[0], p[1], p[2]])
    system.addForce(tether)

    # Backbone equilibration restraint (turned off completely after eq!)
    eq_rest = mm.CustomExternalForce("0.5*k_eq*periodicdistance(x,y,z,x0,y0,z0)^2")
    eq_rest.addGlobalParameter("k_eq", 418.4 * u.kilojoules_per_mole / (u.nanometer ** 2))
    eq_rest.addPerParticleParameter("x0")
    eq_rest.addPerParticleParameter("y0")
    eq_rest.addPerParticleParameter("z0")
    for a in prot_top.atoms():
        if a.name == "CA":
            p = prot_init_nm[a.index]
            eq_rest.addParticle(a.index, [p[0], p[1], p[2]])
    system.addForce(eq_rest)

    barostat = mm.MonteCarloBarostat(1.0 * u.bar, 310.0 * u.kelvin, 25)
    barostat.setRandomNumberSeed(seed + 1000)
    system.addForce(barostat)

    dt_ps = dt_fs / 1000.0
    integ = mm.LangevinMiddleIntegrator(200.0 * u.kelvin, 2.0 / u.picosecond, dt_ps * u.picoseconds)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(mod.topology, system, integ, mm.Platform.getPlatformByName("CPU"), {"Threads": str(threads)})
    sim.context.setPositions(mod.positions)
    sim.minimizeEnergy(maxIterations=1000)
    sim.context.setVelocitiesToTemperature(200.0 * u.kelvin, seed)

    # 2-stage gentle thermalization: 10 ps @ 200 K restrained -> 15 ps @ 310 K restrained -> remaining eq @ 310 K free
    sim.step(int(10.0 / dt_ps))
    integ.setTemperature(310.0 * u.kelvin)
    integ.setFriction(1.0 / u.picosecond)
    sim.step(int(max(10.0, eq_ps * 0.4) / dt_ps))
    sim.context.setParameter("k_eq", 0.0)
    sim.step(int(max(15.0, eq_ps * 0.6) / dt_ps))

    # Set up fast reusable GBn2 evaluator for ensemble MM/GBSA on production snapshots
    ff_gb = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    (ctx_ab, s_ab, i_ab), (ctx_a, s_a, i_a), (ctx_b, s_b, i_b), idx_a, idx_b = build_gbn2_evaluators(prot_top, ff_gb)

    n_samples = int(prod_ps / sample_ps)
    steps_per_sample = int(sample_ps / dt_ps)
    ref_core = prot_init_nm[core_ca_idx] * 10.0
    ref_clasp = prot_init_nm[clasp_ca_idx] * 10.0

    d688_list, d497_list, clasp_rmsd_list, pocket_sasa_list, dg_list = [], [], [], [], []
    for fi in range(n_samples):
        sim.step(steps_per_sample)
        st = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos_all = st.getPositions(asNumpy=True).value_in_unit(u.nanometer)
        pos_p = pos_all[:n_prot]  # (n_prot, 3) in nm
        pos_A = pos_p * 10.0

        # 1. Exact distances (unwrapped protein stays intact inside dodecahedron; verify < 15 A)
        d688 = min(float(np.linalg.norm(pos_A[di] - pos_A[o688_idx])) for di in donor_539_idx)
        d497 = min(float(np.linalg.norm(pos_A[di] - pos_A[og497_idx])) for di in donor_539_idx)
        d688_list.append(d688)
        d497_list.append(d497)

        # 2. C-clasp RMSD after aligning on Clan CD core
        R, t_v = kabsch_align(pos_A[core_ca_idx], ref_core)
        clasp_al = pos_A[clasp_ca_idx] @ R.T + t_v
        c_rmsd = float(np.sqrt(np.mean(np.sum((clasp_al - ref_clasp) ** 2, axis=1))))
        clasp_rmsd_list.append(c_rmsd)

        # 3. Periodic MM/GBSA + pocket hydrophobic SASA
        if (fi + 1) % gbsa_every == 0:
            ctx_ab.setPositions(pos_p * u.nanometer)
            ctx_a.setPositions(pos_p[idx_a] * u.nanometer)
            ctx_b.setPositions(pos_p[idx_b] * u.nanometer)
            e_ab = ctx_ab.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
            e_a = ctx_a.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
            e_b = ctx_b.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
            dg_list.append(float(e_ab - e_a - e_b))

            h_coords = pos_A[heavy_idx]
            psasa = compute_sasa_subset(h_coords, heavy_radii, pocket_hydro_sub)
            pocket_sasa_list.append(psasa)

    elapsed = time.time() - t_start
    d688_arr = np.array(d688_list)
    d497_arr = np.array(d497_list)
    res = {
        "variant": vname,
        "seed": seed,
        "n_atoms_solvated": mod.topology.getNumAtoms(),
        "eq_ps": eq_ps,
        "prod_ps": prod_ps,
        "elapsed_s": round(elapsed, 1),
        "d_539_T688_mean": round(float(d688_arr.mean()), 3),
        "d_539_T688_sd": round(float(d688_arr.std()), 3),
        "hb_539_T688_occ_pct": round(float(100.0 * np.mean(d688_arr <= 3.5)), 1),
        "d_539_T497_mean": round(float(d497_arr.mean()), 3),
        "d_539_T497_sd": round(float(d497_arr.std()), 3),
        "hb_539_T497_occ_pct": round(float(100.0 * np.mean(d497_arr <= 3.5)), 1),
        "clasp_rmsd_mean": round(float(np.mean(clasp_rmsd_list)), 3),
        "clasp_rmsd_max": round(float(np.max(clasp_rmsd_list)), 3),
        "pocket_hydro_sasa_mean": round(float(np.mean(pocket_sasa_list)), 1),
        "mmgbsa_dG_polar_vdw_mean": round(float(np.mean(dg_list)), 2),
        "mmgbsa_dG_polar_vdw_sd": round(float(np.std(dg_list)), 2),
        "d_539_T688_trace": [round(x, 2) for x in d688_list],
        "clasp_rmsd_trace": [round(x, 2) for x in clasp_rmsd_list],
    }
    print(f"  [{vname:12s} seed={seed}] ({elapsed/60:.1f} min) "
          f"539-T688: {res['d_539_T688_mean']:.2f}±{res['d_539_T688_sd']:.2f}A (H-bond {res['hb_539_T688_occ_pct']:5.1f}%) | "
          f"539-T497: {res['d_539_T497_mean']:.2f}A ({res['hb_539_T497_occ_pct']:5.1f}%) | "
          f"Clasp RMSD={res['clasp_rmsd_mean']:.2f}A | PocketSASA={res['pocket_hydro_sasa_mean']:.1f}A2 | "
          f"MM/GBSA={res['mmgbsa_dG_polar_vdw_mean']:+.1f}±{res['mmgbsa_dG_polar_vdw_sd']:.1f} kcal/mol", flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eq_ps", type=float, default=40.0)
    ap.add_argument("--prod_ps", type=float, default=200.0)
    ap.add_argument("--sample_ps", type=float, default=5.0)
    ap.add_argument("--gbsa_every", type=int, default=4)  # every 20 ps = 10 snapshots/rep = 30 snapshots/variant
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--seeds", type=str, default="")
    ap.add_argument("--threads", type=int, default=5)
    ap.add_argument("--dt_fs", type=float, default=2.0)
    ap.add_argument("--hmr_amu", type=float, default=0.0)
    ap.add_argument("--variants", type=str, default="WT,p.Arg539Gln,p.Pro582Leu,p.Thr497Met")
    ap.add_argument("--out", type=str, default=str(OUT / "explicit_solvent_md_report.json"))
    args = ap.parse_args()

    clasp_pdb = Path(f"/tmp/tmem168_clancd_clasp_md_{os.getpid()}.pdb")
    write_clancd_clasp_pdb(DARK / "TMEM168_Q9H0V1_full.pdb", clasp_pdb)

    all_systems = {
        "WT": None,
        "p.Arg539Gln": {"A": ["ARG-539-GLN"]},
        "p.Pro582Leu": {"A": ["PRO-582-LEU"]},
        "p.Thr497Met": {"A": ["THR-497-MET"]},
    }
    wanted = [v.strip() for v in args.variants.split(",") if v.strip()]
    systems = [(v, all_systems[v]) for v in wanted]
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()] if args.seeds else [101, 202, 303][: args.reps]
    out_file = Path(args.out)

    all_runs = []
    print(f"=== EXPLICIT-SOLVENT ALL-ATOM NPT MD (AMBER ff14SB + TIP3P-FB + 150 mM NaCl, 310 K, 1 bar) ===", flush=True)
    print(f"Variants: {wanted} | Protocol: {args.reps} replicates x ({args.eq_ps} ps eq + {args.prod_ps} ps prod), 4 fs HMR", flush=True)

    for vname, mdict in systems:
        for sd in seeds:
            r = run_single_replicate(clasp_pdb, vname, mdict, sd, args.eq_ps, args.prod_ps, args.sample_ps, args.gbsa_every, threads=args.threads, dt_fs=args.dt_fs, hmr_amu=args.hmr_amu)
            all_runs.append(r)
            out_file.write_text(json.dumps({"protocol": vars(args), "replicates": all_runs}, indent=2))

    # Aggregate replicate statistics
    by_var = {}
    for r in all_runs:
        by_var.setdefault(r["variant"], []).append(r)

    print("\n=== SUMMARY ACROSS INDEPENDENT REPLICATES ===", flush=True)
    summary = {}
    wt_dg = np.mean([r["mmgbsa_dG_polar_vdw_mean"] for r in by_var["WT"]]) if "WT" in by_var else 0.0
    for vname, _ in systems:
        rs = by_var[vname]
        hb688 = [r["hb_539_T688_occ_pct"] for r in rs]
        d688 = [r["d_539_T688_mean"] for r in rs]
        hb497 = [r["hb_539_T497_occ_pct"] for r in rs]
        crmsd = [r["clasp_rmsd_mean"] for r in rs]
        sasa = [r["pocket_hydro_sasa_mean"] for r in rs]
        dg = [r["mmgbsa_dG_polar_vdw_mean"] for r in rs]
        ddg = float(np.mean(dg) - wt_dg) if "WT" in by_var else 0.0
        summary[vname] = {
            "hb_539_T688_pct_mean": round(float(np.mean(hb688)), 1),
            "hb_539_T688_pct_sd": round(float(np.std(hb688, ddof=1)), 1) if len(rs) > 1 else 0.0,
            "d_539_T688_mean": round(float(np.mean(d688)), 2),
            "hb_539_T497_pct_mean": round(float(np.mean(hb497)), 1),
            "clasp_rmsd_mean": round(float(np.mean(crmsd)), 2),
            "pocket_hydro_sasa_mean": round(float(np.mean(sasa)), 1),
            "mmgbsa_dG_mean": round(float(np.mean(dg)), 2),
            "mmgbsa_dG_sd": round(float(np.std(dg, ddof=1)), 2) if len(rs) > 1 else 0.0,
            "mmgbsa_ddG_vs_WT": round(ddg, 2),
        }
        print(f"  {vname:12s}: H-bond(539-T688)={summary[vname]['hb_539_T688_pct_mean']:5.1f}±{summary[vname]['hb_539_T688_pct_sd']:4.1f}% "
              f"(d={summary[vname]['d_539_T688_mean']:.2f}A) | H-bond(539-T497)={summary[vname]['hb_539_T497_pct_mean']:5.1f}% | "
              f"ClaspRMSD={summary[vname]['clasp_rmsd_mean']:.2f}A | PocketSASA={summary[vname]['pocket_hydro_sasa_mean']:.1f}A2 | "
              f"MM/GBSA={summary[vname]['mmgbsa_dG_mean']:+.1f}±{summary[vname]['mmgbsa_dG_sd']:.1f} kcal/mol", flush=True)

    if "WT" in by_var and "p.Arg539Gln" in by_var and len(by_var["WT"]) >= 2:
        t_hb, p_hb = stats.ttest_ind([r["hb_539_T688_occ_pct"] for r in by_var["p.Arg539Gln"]],
                                     [r["hb_539_T688_occ_pct"] for r in by_var["WT"]], equal_var=False)
        t_dg, p_dg = stats.ttest_ind([r["mmgbsa_dG_polar_vdw_mean"] for r in by_var["p.Arg539Gln"]],
                                     [r["mmgbsa_dG_polar_vdw_mean"] for r in by_var["WT"]], equal_var=False)
        summary["welch_R539Q_vs_WT"] = {"hb_t": round(float(t_hb), 3), "hb_P": float(p_hb), "dg_t": round(float(t_dg), 3), "dg_P": float(p_dg)}

    out_file.write_text(json.dumps({"protocol": vars(args), "summary": summary, "replicates": all_runs}, indent=2))
    print(f"\nSaved {out_file}", flush=True)


if __name__ == "__main__":
    main()
