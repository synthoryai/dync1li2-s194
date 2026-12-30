"""Retrieve the public PDC releases and metadata. Never log signed download URLs."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import time
import requests

BASE = Path(__file__).resolve().parent
WORK = BASE / "work"
INDEX = json.loads((BASE / "inputs.json").read_text())
FIELDS = "aliquot_id sample_id case_id aliquot_submitter_id sample_submitter_id case_submitter_id sample_type aliquot_status case_status"


def digest(path, name="sha256"):
    with path.open("rb") as f:
        return hashlib.file_digest(f, name).hexdigest()


def retry(f, label):
    for attempt in range(4):
        try:
            return f()
        except (
            requests.RequestException,
            KeyError,
            ValueError,
            OSError,
            TypeError,
        ) as error:
            reason = type(error).__name__
            if attempt == 3:
                raise RuntimeError(f"{label}: {reason} after four attempts") from None
            time.sleep(2 ** (attempt + 1))


def query(body):
    r = requests.get(
        "https://pdc.cancer.gov/graphql",
        params={"query": "{" + body + "}"},
        timeout=(25, 100),
    )
    r.raise_for_status()
    obj = r.json()
    if obj.get("errors"):
        raise ValueError("PDC query failed")
    return next(iter(obj["data"].values()))


def check(path, z):
    if path.stat().st_size != z["bytes"] or digest(path, "md5") != z["md5"]:
        raise ValueError("PDC file size or MD5 mismatch")
    if digest(path) != z["sha256"]:
        raise ValueError("Unexpected SHA-256")


def download(num, z):
    dest = WORK / z["name"]
    if dest.exists():
        check(dest, z)
        return

    def retrieve():
        files = query(
            f'filesPerStudy(pdc_study_id:"PDC000{num}" data_category:"{z["category"]}")'
            "{file_id file_name signedUrl{url}}"
        )
        (link,) = [
            v["signedUrl"]["url"]
            for v in files
            if v["file_id"] == z["id"] and v["file_name"] == z["name"]
        ]
        if not link.startswith("https://"):
            raise ValueError("HTTPS required")
        temp = dest.with_suffix(dest.suffix + ".part")
        with requests.get(link, stream=True, timeout=(30, 180)) as data:
            data.raise_for_status()
            with temp.open("wb") as out:
                for chunk in data.iter_content(1024 * 1024):
                    out.write(chunk)
        check(temp, z)
        temp.replace(dest)

    retry(retrieve, z["name"])


def save(path, values):
    path.write_bytes(
        (json.dumps(values, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    )


def metadata(num):
    if num in ("154", "155"):
        return
    jobs = {
        "bio": f'biospecimenPerStudy(pdc_study_id:"PDC000{num}")' + "{" + FIELDS + "}"
    }
    if num in ("153", "219", "489", "563"):
        jobs["dx"] = (
            f'clinicalMetadata(study_id:"{INDEX[num]["study_id"]}")'
            + "{aliquot_id primary_diagnosis}"
        )
    for group, body in jobs.items():
        dest = WORK / f"{group}{num}.json"
        if not dest.exists():
            data = retry(lambda: query(body), dest.name)
            save(dest, sorted(data, key=lambda z: json.dumps(z, sort_keys=True)))


def retrieve_study(num):
    metadata(num)
    for z in INDEX[num]["files"]:
        download(num, z)



def fetch(progress=None):
    WORK.mkdir(exist_ok=True)
    files = [f for row in INDEX.values() for f in row["files"]]
    cached = sum(f["bytes"] for f in files if (WORK / f["name"]).is_file())
    total = sum(f["bytes"] for f in files)
    verified = 0
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {pool.submit(retrieve_study, num): num for num in INDEX}
        for done in as_completed(jobs):
            done.result()
            verified += sum(f["bytes"] for f in INDEX[jobs[done]]["files"])
            if progress:
                progress.update(verified / total, f"{verified / 1e6:.1f} / {total / 1e6:.1f} MB")
    if progress:
        detail = []
        if total > cached:
            detail.append(f"{total - cached:,} bytes downloaded")
        if cached:
            detail.append(f"{cached:,} bytes cached")
        progress.advance(", ".join(detail))


if __name__ == "__main__":
    fetch()
