"""Download the four public GEO inputs and verify the release used in the report."""
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile
import time
from urllib.error import URLError
from urllib.request import urlopen

DATA = Path(__file__).resolve().parents[1] / "data"
CACHE = DATA / "downloads"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(entry):
    destination = CACHE / entry["file"]
    if destination.exists() and sha256(destination) == entry["sha256"]:
        print(f"Verified {destination.name}", flush=True)
        return

    # A network failure must never leave a partial file at the final path.
    with tempfile.TemporaryDirectory(dir=CACHE) as directory:
        partial = Path(directory) / "download"
        for attempt in range(3):
            try:
                with urlopen(entry["url"], timeout=120) as response, partial.open("wb") as out:
                    shutil.copyfileobj(response, out)
                break
            except (URLError, TimeoutError, ConnectionError):
                if attempt == 2:
                    raise
                time.sleep(2 ** attempt)
        if sha256(partial) != entry["sha256"]:
            raise RuntimeError(f"Unexpected SHA-256 for {destination.name}. Check the GEO release and input manifest.")
        partial.replace(destination)
    print(f"Downloaded and verified {destination.name}", flush=True)


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    with (DATA / "sources.tsv").open(newline="") as manifest:
        for entry in csv.DictReader(manifest, delimiter="\t"):
            fetch(entry)
