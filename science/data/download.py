"""Download the public Global Spore Sampling Project archive into SPORA_ROOT/data/gssp."""
import os
import shutil
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(os.environ.get("SPORA_ROOT", Path(__file__).resolve().parents[2]))
URL = "https://ipt.gbif.org/archive.do?r=tim-spores"


def main():
    folder = ROOT / "data/gssp"
    files = ("occurrence.txt", "dnaderiveddata.txt")
    if all((folder / f).exists() for f in files):
        print("GSSP already present:", folder)
        return
    folder.mkdir(parents=True, exist_ok=True)
    archive = folder / "gssp.zip.part"
    request = urllib.request.Request(URL, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(request, timeout=300) as response, open(archive, "wb") as f:
        shutil.copyfileobj(response, f)
    with zipfile.ZipFile(archive) as z:
        for f in files:
            z.extract(f, folder)
    archive.unlink()
    print("GSSP ready:", folder)


if __name__ == "__main__":
    main()
