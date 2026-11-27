#!/usr/bin/env python3
"""
Step 27a: Fetch all public datasets for TMEM168 (Q9H0V1) Track A deep dive:
1. UniProt full JSON for Q9H0V1 & IPR029713 metazoan orthologs (500-900 aa)
2. Divergent ortholog AFDB structures (Cnidaria, Echinoderm/Fish, Bird/Reptile Cys546, etc.)
3. Full interactome: STRING v12 (top 50), EBI IntAct PSICQUIC, Human Protein Atlas JSON
4. gnomAD v4 per-residue coding variants & regional constraint
5. ClinVar full summaries & condition/submitter details for all TMEM168 variants
6. PubMed abstracts mentioning TMEM168
"""
import json
import os
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path("/Users/pratik/Development/Sequencing/human_mechanism_hunt/data/tmem168_deepdive")
OUT_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Antigravity-TMEM168-DeepDive/1.0 (research)"}


def fetch_url(url, data=None, headers=None, timeout=45):
    hdrs = dict(HEADERS)
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=data, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace"), resp.headers


def fetch_json(url, post_obj=None, headers=None, timeout=45):
    hdrs = {"Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    data = None
    if post_obj is not None:
        data = json.dumps(post_obj).encode("utf-8")
        hdrs["Content-Type"] = "application/json"
    text, _ = fetch_url(url, data=data, headers=hdrs, timeout=timeout)
    return json.loads(text)


def main():
    # 1. Human TMEM168 UniProt JSON
    print("[1/6] Fetching human TMEM168 (Q9H0V1) UniProt entry...")
    q9_json = fetch_json("https://rest.uniprot.org/uniprotkb/Q9H0V1.json")
    (OUT_DIR / "Q9H0V1_uniprot.json").write_text(json.dumps(q9_json, indent=2))
    human_seq = q9_json["sequence"]["value"]
    ensg = None
    for xr in q9_json.get("uniProtKBCrossReferences", []):
        if xr.get("database") == "Ensembl":
            for p in xr.get("properties", []):
                if p.get("key") == "GeneId":
                    ensg = p["value"].split(".")[0]
                    break
    print(f"    Q9H0V1 len={len(human_seq)}, ENSG={ensg}")

    # 2. IPR029713 Orthologs (500-900 aa)
    print("[2/6] Fetching IPR029713 metazoan orthologs from UniProt...")
    q = urllib.parse.quote("(xref:interpro-IPR029713) AND (length:[500 TO 900])")
    fields = urllib.parse.quote("accession,id,reviewed,organism_name,organism_id,lineage,length,sequence")
    url = f"https://rest.uniprot.org/uniprotkb/search?query={q}&format=json&size=500&fields={fields}"
    all_entries = []
    while url and len(all_entries) < 1500:
        text, hdrs = fetch_url(url, headers={"Accept": "application/json"})
        page = json.loads(text)
        batch = page.get("results", [])
        all_entries.extend(batch)
        link = hdrs.get("Link") or hdrs.get("link") or ""
        next_url = None
        if 'rel="next"' in link:
            next_url = link.split("<")[1].split(">")[0]
        url = next_url
        time.sleep(0.2)
    print(f"    Retrieved {len(all_entries)} raw IPR029713 entries")

    # Deduplicate to 1 best sequence per organism_id (prefer reviewed, then closest length to 697)
    by_tax = {}
    for e in all_entries:
        tax = e.get("organism", {}).get("taxonId")
        if not tax:
            continue
        reviewed = 1 if e.get("entryType", "").startswith("UniProtKB reviewed") else 0
        seq = e.get("sequence", {}).get("value", "")
        if "X" in seq and seq.count("X") > 5:
            continue
        score = (reviewed, -abs(len(seq) - 697))
        if tax not in by_tax or score > by_tax[tax][0]:
            by_tax[tax] = (score, e)

    # Guarantee Q9H0V1 for Homo sapiens (9606)
    orthologs = []
    fasta_lines = []
    for tax, (_, e) in sorted(by_tax.items(), key=lambda kv: kv[0]):
        acc = e["primaryAccession"]
        org = e.get("organism", {}).get("scientificName", "")
        lineage = e.get("organism", {}).get("lineage", [])
        seq = e.get("sequence", {}).get("value", "")
        if tax == 9606:
            acc = "Q9H0V1"
            seq = human_seq
        orthologs.append({
            "accession": acc,
            "taxon_id": tax,
            "organism": org,
            "lineage": lineage,
            "length": len(seq),
            "reviewed": e.get("entryType", "").startswith("UniProtKB reviewed"),
        })
        fasta_lines.append(f">{acc}|{tax}|{org.replace(' ', '_')}\n{seq}\n")

    (OUT_DIR / "tmem168_orthologs_meta.json").write_text(json.dumps(orthologs, indent=2))
    (OUT_DIR / "tmem168_orthologs.fasta").write_text("".join(fasta_lines))
    print(f"    Saved {len(orthologs)} unique-species orthologs")

    # Fetch 5 divergent ortholog AFDB PDBs (Cnidaria, Echinodermata/Mollusca, Teleost/Amphibia, Aves/Reptilia, Chondrichthyes)
    print("[2b/6] Fetching divergent ortholog AlphaFold DB structures...")
    target_clades = [
        ("cnidaria", lambda lin: "Cnidaria" in lin),
        ("invertebrate_deut", lambda lin: any(x in lin for x in ("Echinodermata", "Hemichordata", "Cephalochordata"))),
        ("protostome", lambda lin: any(x in lin for x in ("Mollusca", "Annelida", "Arthropoda", "Brachiopoda"))),
        ("teleost", lambda lin: "Danio" in lin or "Actinopterygii" in lin),
        ("shark", lambda lin: "Chondrichthyes" in lin),
        ("bird", lambda lin: "Aves" in lin),
        ("amphibian", lambda lin: "Amphibia" in lin),
    ]
    af_dir = OUT_DIR / "ortholog_afdb"
    af_dir.mkdir(exist_ok=True)
    fetched_orth_af = {}
    for label, pred in target_clades:
        cands = [o for o in orthologs if pred(o["lineage"])]
        # Prefer length closest to 697
        cands.sort(key=lambda o: abs(o["length"] - 697))
        for cand in cands[:8]:
            acc = cand["accession"]
            try:
                api_res = fetch_json(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
                if isinstance(api_res, list) and api_res:
                    pdb_url = api_res[0].get("pdbUrl")
                    if pdb_url:
                        pdb_txt, _ = fetch_url(pdb_url)
                        out_pdb = af_dir / f"{label}_{acc}.pdb"
                        out_pdb.write_text(pdb_txt)
                        fetched_orth_af[label] = {
                            "accession": acc,
                            "organism": cand["organism"],
                            "lineage": cand["lineage"][:6],
                            "pdb": str(out_pdb),
                        }
                        print(f"    Fetched AFDB {label}: {acc} ({cand['organism']})")
                        break
            except Exception:
                pass
            time.sleep(0.25)
    (OUT_DIR / "ortholog_afdb_index.json").write_text(json.dumps(fetched_orth_af, indent=2))

    # 3. Full Interactome: STRING v12 + EBI IntAct + HPA
    print("[3/6] Fetching full interactome (STRING v12, EBI IntAct, Human Protein Atlas)...")
    try:
        str_url = "https://string-db.org/api/json/interaction_partners?identifiers=TMEM168&species=9606&limit=60&required_score=150"
        str_data = fetch_json(str_url)
        (OUT_DIR / "string_partners.json").write_text(json.dumps(str_data, indent=2))
        print(f"    STRING partners: {len(str_data)}")
    except Exception as ex:
        print(f"    STRING error: {ex}")

    try:
        intact_url = "https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/webservices/current/search/query/Q9H0V1?format=tab25"
        intact_txt, _ = fetch_url(intact_url)
        (OUT_DIR / "intact_mitab.tsv").write_text(intact_txt)
        print(f"    IntAct rows: {len([l for l in intact_txt.splitlines() if l.strip()])}")
    except Exception as ex:
        print(f"    IntAct error: {ex}")

    if ensg:
        try:
            hpa_data = fetch_json(f"https://www.proteinatlas.org/{ensg}.json")
            (OUT_DIR / "hpa_tmem168.json").write_text(json.dumps(hpa_data, indent=2))
            print(f"    HPA JSON saved for {ensg}")
        except Exception as ex:
            print(f"    HPA error: {ex}")

    # 4. gnomAD v4 per-residue coding variants & constraint
    print("[4/6] Fetching gnomAD v4 coding variants & constraint for TMEM168...")
    gql = """
    query TMEM168Variants {
      gene(gene_symbol: "TMEM168", reference_genome: GRCh38) {
        gene_id
        symbol
        canonical_transcript_id
        gnomad_constraint {
          exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pLI
          exp_mis obs_mis oe_mis oe_mis_lower oe_mis_upper mis_z
          exp_syn obs_syn oe_syn syn_z
        }
        variants(dataset: gnomad_r4) {
          variant_id
          pos
          ref
          alt
          consequence
          hgvsp
          hgvsc
          flags
          exome { ac an af }
          genome { ac an af }
        }
      }
    }
    """
    try:
        gnomad_res = fetch_json("https://gnomad.broadinstitute.org/api", post_obj={"query": gql}, timeout=60)
        (OUT_DIR / "gnomad_v4_tmem168.json").write_text(json.dumps(gnomad_res, indent=2))
        nvar = len(gnomad_res.get("data", {}).get("gene", {}).get("variants", []))
        print(f"    gnomAD v4 variants saved: {nvar}")
    except Exception as ex:
        print(f"    gnomAD v4 error: {ex}")

    # 5. ClinVar full summaries & condition provenance
    print("[5/6] Fetching ClinVar full summaries for TMEM168...")
    try:
        es = fetch_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=TMEM168[gene]&retmax=500&retmode=json")
        ids = es.get("esearchresult", {}).get("idlist", [])
        print(f"    ClinVar total IDs: {len(ids)}")
        summaries = {}
        for i in range(0, len(ids), 100):
            chunk = ",".join(ids[i:i + 100])
            sm = fetch_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={chunk}&retmode=json")
            res = sm.get("result", {})
            for uid in ids[i:i + 100]:
                if uid in res:
                    summaries[uid] = res[uid]
            time.sleep(0.35)
        (OUT_DIR / "clinvar_tmem168_summaries.json").write_text(json.dumps(summaries, indent=2))
        print(f"    Saved {len(summaries)} ClinVar summaries")
    except Exception as ex:
        print(f"    ClinVar error: {ex}")

    # 6. PubMed abstracts mentioning TMEM168
    print("[6/6] Fetching PubMed articles mentioning TMEM168...")
    try:
        ps = fetch_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=TMEM168&retmax=100&retmode=json")
        pmids = ps.get("esearchresult", {}).get("idlist", [])
        print(f"    PubMed IDs: {len(pmids)}")
        if pmids:
            xml_txt, _ = fetch_url(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(pmids)}&retmode=xml")
            root = ET.fromstring(xml_txt)
            articles = []
            for art in root.findall(".//PubmedArticle"):
                pmid = art.findtext(".//MedlineCitation/PMID", "")
                title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
                year = art.findtext(".//JournalIssue/PubDate/Year", "") or art.findtext(".//JournalIssue/PubDate/MedlineDate", "")
                journal = art.findtext(".//Journal/Title", "")
                abs_parts = ["".join(a.itertext()) for a in art.findall(".//Abstract/AbstractText")]
                articles.append({
                    "pmid": pmid, "year": year, "journal": journal,
                    "title": title, "abstract": " ".join(abs_parts)
                })
            (OUT_DIR / "pubmed_tmem168.json").write_text(json.dumps(articles, indent=2))
            print(f"    Saved {len(articles)} PubMed abstracts")
    except Exception as ex:
        print(f"    PubMed error: {ex}")

    print("DONE!")


if __name__ == "__main__":
    main()
