"""Download the public Global Spore Sampling Project archive and sample metadata into SPORA_ROOT/data/gssp."""
import os
import shutil
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
URL = "https://ipt.gbif.org/archive.do?r=tim-spores"
METADATA = "https://zenodo.org/api/records/11125610/files/metadata.csv/content"


def fetch(url, path):
    request = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(request, timeout=300) as response, open(path, "wb") as f:
        shutil.copyfileobj(response, f)


def main():
    folder = ROOT / "data/gssp"
    folder.mkdir(parents=True, exist_ok=True)
    if not (folder / "metadata.csv").exists():
        fetch(METADATA, folder / "metadata.csv.part")
        (folder / "metadata.csv.part").rename(folder / "metadata.csv")
    files = ("occurrence.txt", "dnaderiveddata.txt")
    if all((folder / f).exists() for f in files):
        print("GSSP already present:", folder)
        return
    archive = folder / "gssp.zip.part"
    fetch(URL, archive)
    with zipfile.ZipFile(archive) as z:
        for f in files:
            z.extract(f, folder)
    archive.unlink()
    print("GSSP ready:", folder)


if __name__ == "__main__":
    main()
