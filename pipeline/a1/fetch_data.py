import datetime
import json
import os
import time
import pandas as pd
import requests

STRING_BASE = "https://string-db.org/api/json"
UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb/search"
CALLER_ID = "utm_secb3103_a24cs0259"

TARGET_SPECIES = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
    "bovine": 9913,
    "chicken": 9031,
    "frog": 8364,
    "zebrafish": 7955,
    "fruitfly": 7227,
}


def retrieve_ppi_string(target_protein: str) -> pd.DataFrame:
    """Retrieve human STRING interaction partners with combined score >= 0.7, ranked highest first."""
    url = f"{STRING_BASE}/interaction_partners"
    params = {
        "identifiers": target_protein,
        "species": 9606,
        "required_score": 700,
        "limit": 200,
        "caller_identity": CALLER_ID,
    }
    resp = requests.get(url, params=params, timeout=20)
    resp.raise_for_status()
    time.sleep(1)  # Respect STRING API rate limit (1 second between requests)

    df = pd.DataFrame(resp.json())
    if df.empty:
        return df
    # Stable sort descending by combined score, preserving original STRING order on ties
    df = df.sort_values(by="score", ascending=False, kind="mergesort").reset_index(drop=True)
    return df


def fetch_uniprot_family(gene_name: str) -> dict:
    """Fetch reviewed UniProt sequences matching the exact gene name across the 8 target species."""
    tax_filter = " OR ".join(f"taxonomy_id:{tid}" for tid in TARGET_SPECIES.values())
    query = f"(gene_exact:{gene_name}) AND (reviewed:true) AND ({tax_filter})"
    params = {
        "query": query,
        "format": "json",
        "fields": "accession,id,gene_names,organism_id,sequence",
        "size": 50,
    }
    resp = requests.get(UNIPROT_BASE, params=params, timeout=20)
    resp.raise_for_status()
    time.sleep(0.5)

    family = {}
    for entry in resp.json().get("results", []):
        tax_id = entry.get("organism", {}).get("taxonId")
        genes = entry.get("genes", [])
        primary_gene = genes[0].get("geneName", {}).get("value", "") if genes else ""
        if primary_gene.upper() != gene_name.upper():
            continue
        if tax_id in TARGET_SPECIES.values() and tax_id not in family:
            family[tax_id] = {
                "accession": entry.get("primaryAccession", ""),
                "gene": primary_gene,
                "sequence": entry.get("sequence", {}).get("value", ""),
            }
    return family


def run_task1(seed_protein: str = "GSK3B"):
    out_dir = "data/a1"
    families_dir = os.path.join(out_dir, "families")
    os.makedirs(families_dir, exist_ok=True)
    retrieval_date = datetime.date.today().isoformat()

    print(f"1. Checking UniProt family for seed protein: {seed_protein}...")
    seed_family = fetch_uniprot_family(seed_protein)
    if 9606 not in seed_family or len(seed_family[9606]["sequence"]) > 1000:
        raise ValueError(f"Seed protein {seed_protein} does not meet the human sequence <= 1000 aa rule.")

    print(f"2. Retrieving STRING interaction partners for {seed_protein}...")
    partners_df = retrieve_ppi_string(seed_protein)
    partners_df.to_csv(os.path.join(out_dir, "partners_ppi.csv"), index=False)

    selected = [seed_protein]
    families = {seed_protein: seed_family}

    for _, row in partners_df.iterrows():
        if len(selected) == 21:
            break
        partner = (
            row["preferredName_B"]
            if row["preferredName_A"].upper() == seed_protein.upper()
            else row["preferredName_A"]
        )
        if partner in selected:
            continue

        fam = fetch_uniprot_family(partner)
        if 9606 in fam and len(fam[9606]["sequence"]) <= 1000 and len(fam) >= 3:
            selected.append(partner)
            families[partner] = fam
            print(
                f"   [{len(selected):02d}/21] Selected {partner:<10} | "
                f"Species: {len(fam)} | Human length: {len(fam[9606]['sequence'])} aa"
            )
        else:
            reason = (
                "no human sequence"
                if 9606 not in fam
                else (
                    f"length > 1000 ({len(fam[9606]['sequence'])} aa)"
                    if len(fam[9606]["sequence"]) > 1000
                    else f"species < 3 ({len(fam)} found)"
                )
            )
            print(f"   [Skipped] {partner:<10} ({reason})")

    print("3. Saving FASTA sequences for all 21 protein families...")
    for prot, fam in families.items():
        fasta_path = os.path.join(families_dir, f"{prot}.fasta")
        with open(fasta_path, "w", encoding="utf-8") as f:
            for tax_id, info in fam.items():
                f.write(f">{info['accession']}|{info['gene']}|taxid:{tax_id}|date:{retrieval_date}\n")
                f.write(f"{info['sequence']}\n")

    print("4. Retrieving internal STRING PPI network among the 21 proteins...")
    net_url = f"{STRING_BASE}/network"
    net_params = {
        "identifiers": "\r".join(selected),
        "species": 9606,
        "required_score": 700,
        "caller_identity": CALLER_ID,
    }
    net_resp = requests.get(net_url, params=net_params, timeout=20)
    net_resp.raise_for_status()
    net_df = pd.DataFrame(net_resp.json())
    net_df.to_csv(os.path.join(out_dir, "network_ppi.csv"), index=False)

    with open(os.path.join(out_dir, "metadata.json"), "w", encoding="utf-8") as f:
        json.dump(
            {
                "seed": seed_protein,
                "retrieval_date": retrieval_date,
                "proteins": selected,
                "edge_rows": len(net_df),
            },
            f,
            indent=2,
        )
    print(f"\nDone! Saved {len(selected)} protein families and {len(net_df)} interaction records (date: {retrieval_date}).")


if __name__ == "__main__":
    run_task1("GSK3B")