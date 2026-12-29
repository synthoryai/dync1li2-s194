"""Check the shared peptide against versioned RefSeq protein sequences."""

import time
import requests
from fetch import WORK, retry, digest

TARGETS = {
    "NP_006132.1": 194,
    "NP_001310884.1": 155,
    "NP_001273086.1": 117,
    "ENSP00000258198.2": 194,
}


def get(name):
    if name.startswith("NP_"):
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        r = requests.get(
            url,
            params={"db": "protein", "id": name, "rettype": "fasta", "retmode": "text"},
            timeout=70,
        )
        time.sleep(0.45)
    else:
        r = requests.get(
            "https://rest.ensembl.org/sequence/id/ENSP00000258198?type=protein;content-type=text/x-fasta",
            timeout=70,
        )
    r.raise_for_status()
    head, *blocks = r.text.splitlines()
    if head.split()[0] != ">" + name:
        raise ValueError("Sequence version mismatch")
    return "".join(blocks)


def verify():
    results = {}
    for name, pos in TARGETS.items():
        path = WORK / (name + ".seq")
        if not path.exists():
            path.write_bytes(retry(lambda: get(name), name).encode("ascii"))
        seq = path.read_text()
        peptide = "DFQDYMEPEEGCQGSPQR"
        assert (
            seq.count(peptide) == 1
            and seq.index(peptide) + 15 == pos
            and seq[pos - 1] == "S"
        )
        assert seq.startswith(peptide + "R", pos - 15)
        results[name] = dict(sha256=digest(path), length=len(seq), serine=pos)
    assert results["NP_006132.1"] == results["ENSP00000258198.2"]
    return results


if __name__ == "__main__":
    print(verify())
