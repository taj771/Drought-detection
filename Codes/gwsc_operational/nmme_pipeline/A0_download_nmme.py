# Databricks notebook source
"""
A0 -- fetch the most recent NMME monthly forecast from the OU archive.

Source: Kathy Pegion's NMME forecast archive at the University of Oklahoma,
https://kathypegion.com/data/nmme/forecasts_test/data/

The discovery and download logic follows Sarva's `nmme_download` notebook in
/Users/stpulla@ua.edu/00_Template_Dbx/ -- list the directory index, match the
six-digit YYYYMM directories, take the newest, download with retries. Runs as
its own task of the Databricks job, with COUNTRY from the job parameter. The
cluster needs internet access to kathypegion.com (BASE_URL below); if it has none, the first
request fails with a connection error.

Why this exists rather than reading the Databricks volume: the volume copy
(projects.00_nmme_processing.retrospectives_june2024) is a frozen June 2024
snapshot, and the operational arm needs the current forecast. The OU archive also
keeps only a rolling window -- five directories at the time of writing -- so there
is no stable URL to pin to and the newest must be discovered each run.

By default only the precipitation file is fetched, since Stage A computes SPI,
which is precipitation-only. Set ALL_VARIABLES = True to mirror Sarva's notebook
and take the whole tree (temperature, SST, 200hPa heights, seasonal, tercile
probabilities) if a later stage needs them.

Files are written to the country's Volume folder, nmme/<YYYYMM>/raw/. Each file
is downloaded to the cluster's local disk first and copied to the Volume only
once complete, so an interrupted run never leaves a truncated file on the
Volume that a later step would read. Files are fetched again on every run: the
precipitation file is small, and re-fetching means a file left half-copied by
an interrupted run is always replaced.
"""

import os
import re
import shutil
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urljoin

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

# -- Configuration -----------------------------------------------------------
# On Databricks this file runs as its own job task, and the job parameters
# arrive as notebook widgets, so every task in a run uses the same values.
# Run anywhere else (no dbutils), the defaults below are used.
def job_param(name, default):
    """Job parameter on Databricks (arrives as a notebook widget); default elsewhere."""
    try:
        return dbutils.widgets.get(name).strip() or default
    except Exception:
        return default

COUNTRY = job_param("COUNTRY", "Benin")
print(f"=== COUNTRY = {COUNTRY} ===")

# None takes the newest forecast in the archive. Set to "YYYYMM" to fetch a
# specific one (it must still be inside the archive's rolling window).
# Warning: A2-A6 and the R outlook template always read the newest
# nmme/<YYYYMM>/ folder on the Volume. Pin only to the newest issue, or a
# later step will read a different issue from the one A1 wrote.
PIN_DIRECTORY = None

# False fetches the precipitation file only. True fetches the whole tree.
ALL_VARIABLES = False

BASE_URL = "https://kathypegion.com/data/nmme/forecasts_test/data/"
NMME_ROOT = Path(
    f"/Volumes/projects/gwsc_drought/drought_outputs/operational/{COUNTRY}/nmme"
)

# Stage A computes SPI, which needs precipitation only. tref_2m would be required
# if SPEI is ever added to the operational arm.
DEFAULT_PATTERN = "anom.monthly.prec_sfc.emean.nc"

MAX_WORKERS = 8

_thread_local = threading.local()


def get_session():
    """One requests.Session per thread, with retry on transient failures."""
    if not hasattr(_thread_local, "session"):
        retry = Retry(
            total=4,
            backoff_factor=1,
            status_forcelist=(429, 500, 502, 503, 504),
            allowed_methods=("GET",),
        )
        session = requests.Session()
        session.mount("https://", HTTPAdapter(max_retries=retry))
        _thread_local.session = session
    return _thread_local.session


def get_links(url):
    response = get_session().get(url, timeout=(10, 60))
    response.raise_for_status()
    return re.findall(r'href="([^"]+)"', response.text)


def get_latest_directory():
    """Newest YYYYMM directory in the archive.

    The archive holds a rolling window, so the newest has to be discovered rather
    than hardcoded. Lexical max works because the names are zero-padded YYYYMM.
    """
    directories = [link for link in get_links(BASE_URL) if re.fullmatch(r"\d{6}/", link)]
    if not directories:
        raise RuntimeError(f"no YYYYMM forecast directories found at {BASE_URL}")
    return urljoin(BASE_URL, max(directories))


def get_files(url, relative_path=""):
    """Walk the directory tree, returning (source_url, relative_target) pairs."""
    files = []
    for link in get_links(url):
        if link.startswith(("?", "/", "../")):
            continue
        source = urljoin(url, link)
        target = os.path.join(relative_path, link.rstrip("/"))
        if link.endswith("/"):
            files.extend(get_files(source, target))
        else:
            files.append((source, target))
    return files


def download_file(source, target, scratch):
    """Stream one file to local scratch disk, then copy it to the Volume.

    The download lands on the cluster's local disk first, so a failed attempt
    never touches the Volume. The copy is checked against the local size.
    """
    target = Path(target)
    local = Path(scratch) / target.name

    for attempt in range(3):
        try:
            with get_session().get(source, stream=True, timeout=(10, 300)) as response:
                response.raise_for_status()
                with open(local, "wb") as output:
                    for chunk in response.iter_content(1024 * 1024):
                        output.write(chunk)
            break
        except (OSError, requests.RequestException) as exc:
            if local.exists():
                local.unlink()
            if attempt == 2:
                raise RuntimeError(f"failed after 3 attempts: {source}") from exc
            time.sleep(2 ** attempt)

    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(local, target)
    if target.stat().st_size != local.stat().st_size:
        raise RuntimeError(f"copy to {target} is incomplete")
    local.unlink()
    print(f"  got {target.name} ({target.stat().st_size / 1e6:.1f} MB)")


def main():
    if PIN_DIRECTORY:
        if not re.fullmatch(r"\d{6}", PIN_DIRECTORY):
            raise ValueError(f"PIN_DIRECTORY must be YYYYMM, got {PIN_DIRECTORY!r}")
        latest_url = urljoin(BASE_URL, f"{PIN_DIRECTORY}/")
    else:
        latest_url = get_latest_directory()

    forecast_id = latest_url.rstrip("/").rsplit("/", 1)[-1]
    print(f"forecast directory: {forecast_id}")
    print(f"source: {latest_url}")

    all_files = get_files(latest_url)
    if ALL_VARIABLES:
        wanted = all_files
    else:
        wanted = [(src, rel) for src, rel in all_files if rel.endswith(DEFAULT_PATTERN)]
        if not wanted:
            raise RuntimeError(
                f"no file matching {DEFAULT_PATTERN!r} in {forecast_id}; "
                f"archive layout may have changed. Found {len(all_files)} files."
            )

    out_dir = NMME_ROOT / forecast_id / "raw"
    print(f"downloading {len(wanted)} of {len(all_files)} files to {out_dir}")

    # One scratch folder per file, so two files with the same name in different
    # subfolders of the tree cannot overwrite each other on local disk.
    with tempfile.TemporaryDirectory() as scratch_root:
        downloads = [
            (src, out_dir / rel, tempfile.mkdtemp(dir=scratch_root)) for src, rel in wanted
        ]
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
            list(executor.map(lambda item: download_file(*item), downloads))

    print(f"done. forecast {forecast_id} in {out_dir}")


if __name__ == "__main__":
    main()
