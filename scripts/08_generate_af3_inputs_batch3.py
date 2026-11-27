#!/usr/bin/env python3
"""
Step 28d: Build validated 6-job AlphaFold Server verification JSON
(batch3_verification_6jobs.json) to decisively test:
  25. Human TMEM168 ClanCD (415-697) homodimer (hinge-free ipTM test)
  26. Cnidarian (Stylophora pistillata, 650 Myr) TMEM168 ClanCD homodimer
  27. Human TMEM168 ClanCD D466A/S468A interface-knockout homodimer (negative control)
  28. Human TMEM168 12-TM (1-415) + FAM174A_TM (113-158) (tail-trimmed ipTM test)
  29. Frog/Chicken (310-350 Myr) TMEM168 12-TM + FAM174A_TM ortholog pair
  30. 2:2 TMEM168_full x 2 + FAM174A_TM x 2 heterotetramer co-assembly
"""
import json
from pathlib import Path

DATA = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt/data/tmem168_deepdive")
OUT = DATA / "af3_server_inputs"
INDIV = OUT / "individual"
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_afa(path):
    seqs, cur, buf = {}, None, []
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


def map_human_span_to_ortholog(msa, orth_acc, h_start, h_end):
    haln = msa["Q9H0V1"]
    oaln = msa[orth_acc]
    hi, oi = 0, 0
    o_start, o_end = None, None
    for ch, co in zip(haln, oaln):
        if ch != "-":
            hi += 1
        if co != "-":
            oi += 1
        if hi >= h_start and o_start is None and co != "-":
            o_start = oi
        if hi <= h_end and co != "-":
            o_end = oi
    raw_seq = oaln.replace("-", "")
    return raw_seq[o_start - 1:o_end], o_start, o_end


def make_job(name, chains, seed=1):
    seq_objs = []
    tot = 0
    for seq, count in chains:
        bad = set(seq) - VALID_AA
        assert not bad, f"Invalid AA {bad} in {name}"
        seq_objs.append({
            "proteinChain": {
                "sequence": seq,
                "count": count,
                "useStructureTemplate": True,
            }
        })
        tot += len(seq) * count
    assert tot <= 5000, f"{name} exceeds 5000 tokens ({tot})"
    return {
        "name": name,
        "modelSeeds": [seed],
        "sequences": seq_objs,
        "dialect": "alphafoldserver",
        "version": 1,
    }, tot


def main():
    wt = json.loads((DATA / "Q9H0V1_uniprot.json").read_text())["sequence"]["value"]
    partners = json.loads((DATA / "partner_sequences.json").read_text())
    fam174a_full = partners["FAM174A"]["sequence"]
    msa = read_afa(DATA / "tmem168_orthologs_mafft.afa")
    meta = json.loads((DATA / "tmem168_orthologs_meta.json").read_text())
    fam_orths = json.loads((DATA / "fam174a_orthologs.json").read_text())

    # 1. Human ClanCD (415-697)
    h_cd = wt[414:]  # 1-based 415..697 (len 283)
    assert wt[465] == "D" and wt[467] == "S", f"Expected D466/S468, got {wt[465]}/{wt[467]}"
    wt_ko = wt[:465] + "A" + wt[466] + "A" + wt[468:]
    h_cd_ko = wt_ko[414:]

    # 2. Cnidarian (Stylophora pistillata, A0A2B4RFR8) ClanCD equivalent to human 415-697
    cnid_cd, cs, ce = map_human_span_to_ortholog(msa, "A0A2B4RFR8", 415, 697)
    print(f"Cnidaria A0A2B4RFR8 ClanCD: {cs}-{ce} (len={len(cnid_cd)})")

    # 3. Human 12-TM (1-415) + FAM174A_TM (113-158, includes TM 124-144 + flanking lumenal/polybasic RRRNRKTRR)
    h_tm = wt[:415]
    h_fam_tm = fam174a_full[112:158]  # 1-based 113..158 (len 46)
    print(f"Human FAM174A TM (113-158, len={len(h_fam_tm)}): {h_fam_tm}")

    # 4. Find Xenopus tropicalis (8364) or Gallus gallus (9031) TMEM168 in local orthologs
    xen_tmem = [m for m in meta if m["taxon_id"] == 8364]
    gal_tmem = [m for m in meta if m["taxon_id"] == 9031]
    if xen_tmem:
        orth_label = "Xenopus_tropicalis"
        tmem_acc = xen_tmem[0]["accession"]
        fam_entry = [e for e in fam_orths if e["primaryAccession"] == "A0JPB5"][0]
    else:
        orth_label = "Gallus_gallus"
        tmem_acc = gal_tmem[0]["accession"]
        fam_entry = [e for e in fam_orths if e["primaryAccession"] == "A0A8V0YEW3"][0]

    orth_tm, ots, ote = map_human_span_to_ortholog(msa, tmem_acc, 1, 415)
    fam_oseq = fam_entry["sequence"]["value"]
    # Locate conserved TQRAL motif in ortholog FAM174A to grab exact homologous 46-aa TM + polybasic span
    idx_motif = fam_oseq.find("TQRAL")
    assert idx_motif != -1, f"TQRAL not found in {fam_entry['primaryAccession']}"
    # In human 113-158, TQRAL starts at 121 (offset 8 from start 113 -> grab idx_motif-8 .. idx_motif+38)
    os_i = max(0, idx_motif - 8)
    oe_i = min(len(fam_oseq), idx_motif + 38)
    orth_fam_tm = fam_oseq[os_i:oe_i]
    print(f"{orth_label} TMEM168 ({tmem_acc}) 12-TM: {ots}-{ote} (len={len(orth_tm)})")
    print(f"{orth_label} FAM174A ({fam_entry['primaryAccession']}) TM ({os_i+1}-{oe_i}, len={len(orth_fam_tm)}): {orth_fam_tm}")

    specs = [
        ("25_TMEM168_ClanCD_415_697_homodimer", [(h_cd, 2)], "Human ClanCD (415-697) homodimer without flexing 12-TM hinges"),
        ("26_Cnidaria_TMEM168_ClanCD_homodimer", [(cnid_cd, 2)], "650-Myr Stylophora pistillata ClanCD homodimer evolutionary test"),
        ("27_TMEM168_ClanCD_D466A_S468A_homodimer", [(h_cd_ko, 2)], "Patch 1 D466A/S468A interface-knockout negative control"),
        ("28_TMEM168_12TM_FAM174A_TM_trimmed", [(h_tm, 1), (h_fam_tm, 1)], "Human 12-TM (1-415) + tail-trimmed FAM174A TM (113-158)"),
        (f"29_{orth_label}_TMEM168_12TM_FAM174A_TM", [(orth_tm, 1), (orth_fam_tm, 1)], f"350-Myr {orth_label} 12-TM + FAM174A TM ortholog validation"),
        ("30_TMEM168_2x_FAM174A_TM_2x_tetramer", [(wt, 2), (h_fam_tm, 2)], "2:2 TMEM168_full x 2 + FAM174A_TM x 2 heterotetramer co-assembly"),
    ]

    jobs = []
    for name, chains, desc in specs:
        job, tot = make_job(name, chains, seed=1)
        jobs.append(job)
        (INDIV / f"{name}.json").write_text(json.dumps([job], indent=2))
        print(f"  [B3] {name:44s} total={tot:4d} aa | {desc}")

    out_path = OUT / "batch3_verification_6jobs.json"
    out_path.write_text(json.dumps(jobs, indent=2))
    print(f"\nWrote 6-job verification batch to: {out_path}")


if __name__ == "__main__":
    main()
