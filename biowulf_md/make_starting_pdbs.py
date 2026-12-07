#!/usr/bin/env python3
"""Generate clean starting PDBs for Biowulf AMBER MD from the WT AFDB structure.

All four systems (WT, p.Arg539Gln, p.Pro582Leu, p.Thr497Met) are initialized from
the identical wild-type AFDB TMEM168 structure (TMEM168_Q9H0V1_full.pdb) with zero
AlphaFold 3 mutant coordinate bias.

Residue extraction:
  Chain A: human residues 420-638 (Clan CD domain)     -> AMBER residues 1-219
  Chain B: human residues 678-697 (returning C-clasp)  -> AMBER residues 220-239
  Key human -> AMBER 1-based sequential mapping:
    THR420 -> 1 (N-tether)     THR497 -> 78 (beta3)
    ARG539 -> 120 (linchpin)   PRO582 -> 163 (benign control)
    MET678 -> 220 (C-tether)   THR688 -> 230 (C-clasp O acceptor)
"""
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SRC_PDB = REPO_ROOT / "data" / "structures" / "TMEM168_Q9H0V1_full.pdb"
OUT_DIR = Path(__file__).resolve().parent / "structures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

BACKBONE_PLUS_CB = {"N", "CA", "C", "O", "CB"}

VARIANTS = {
    "WT": None,
    "R539Q": (539, "GLN"),
    "P582L": (582, "LEU"),
    "T497M": (497, "MET"),
}


def build_variant_pdb(src_lines, mut_spec):
    chain_a, chain_b = [], []
    for line in src_lines:
        if not line.startswith("ATOM  "):
            continue
        resnum = int(line[22:26])
        atom_name = line[12:16].strip()
        if not ((420 <= resnum <= 638) or (678 <= resnum <= 697)):
            continue

        out_line = line
        if mut_spec is not None and resnum == mut_spec[0]:
            # Strip side-chain atoms past CB so tleap rebuilds the mutant side chain cleanly
            if atom_name not in BACKBONE_PLUS_CB:
                continue
            out_line = line[:17] + f"{mut_spec[1]:>3s}" + line[20:]

        if 420 <= resnum <= 638:
            chain_a.append(out_line[:21] + "A" + out_line[22:])
        else:
            chain_b.append(out_line[:21] + "B" + out_line[22:])

    return "".join(chain_a) + "TER\n" + "".join(chain_b) + "TER\nEND\n"


def verify_pdb(path: Path, expected_mut):
    residues = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM  "):
            ch = line[21]
            r = int(line[22:26])
            rn = line[17:20].strip()
            an = line[12:16].strip()
            residues.setdefault((ch, r, rn), set()).add(an)
    assert len(residues) == 239, f"{path.name}: expected 239 residues, got {len(residues)}"
    for (ch, r, rn), atoms in residues.items():
        for req in ("N", "CA", "C", "O"):
            assert req in atoms, f"{path.name}: missing {req} at {ch}:{r}"
    if expected_mut is not None:
        r_mut, rn_mut = expected_mut
        found = [rn for (ch, r, rn) in residues if r == r_mut]
        assert found == [rn_mut], f"{path.name}: expected {rn_mut} at {r_mut}, got {found}"
    print(f"Verified {path.name}: 239 residues, mut={expected_mut}")


def main():
    src_lines = SRC_PDB.read_text().splitlines(keepends=True)
    for vname, mut_spec in VARIANTS.items():
        out_path = OUT_DIR / f"tmem168_{vname}.pdb"
        out_path.write_text(build_variant_pdb(src_lines, mut_spec))
        verify_pdb(out_path, mut_spec)


if __name__ == "__main__":
    main()
