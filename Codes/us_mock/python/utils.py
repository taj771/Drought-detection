"""Shared helpers for step 2 (drought indices from public ERA5).

Usage at the top of a script:
    from utils import read_config, data_path, tiles
    cfg = read_config()
"""
from __future__ import annotations

import math
import time
from pathlib import Path

import yaml

REPO_CONFIG = Path(__file__).resolve().parents[1] / "config.yaml"


def read_config(path: Path = REPO_CONFIG) -> dict:
    """Read config.yaml and expand the data root to a full path."""
    with open(path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    cfg["data_root"] = Path(cfg["data_root"]).expanduser()
    return cfg


def data_path(cfg: dict, *parts: str) -> Path:
    """Path inside the data root; creates the parent folder."""
    p = cfg["data_root"].joinpath(*parts)
    (p.parent if p.suffix else p).mkdir(parents=True, exist_ok=True)
    return p


def tiles(cfg: dict) -> list[dict]:
    """Split the bounding box into tiles of tile_size degrees.

    Tile edges sit on ERA5 cell edges, so each pixel belongs to exactly one tile.
    Returns a list of {"id", "lon_min", "lat_min", "lon_max", "lat_max"}.
    """
    lon_min, lat_min, lon_max, lat_max = cfg["bbox"]
    size = cfg["tile_size"]
    out = []
    n_lon = math.ceil((lon_max - lon_min) / size)
    n_lat = math.ceil((lat_max - lat_min) / size)
    for j in range(n_lat):
        for i in range(n_lon):
            out.append({
                "id": f"t{j:02d}_{i:02d}",
                "lon_min": lon_min + i * size,
                "lat_min": lat_min + j * size,
                "lon_max": min(lon_min + (i + 1) * size, lon_max),
                "lat_max": min(lat_min + (j + 1) * size, lat_max),
            })
    return out


def log(*msg) -> None:
    """Time-stamped message."""
    print(time.strftime("%H:%M:%S"), " ", *msg, flush=True)


def cds_client():
    """CDS API client. The key comes from CDS_API_KEY in the environment, or from
    the R environment file (Documents/.Renviron or ~/.Renviron) where the R
    downloads already keep it. The key is never printed or written anywhere."""
    import os
    import cdsapi

    key = os.environ.get("CDS_API_KEY", "")
    if not key:
        home = Path.home()
        for f in (home / "Documents" / ".Renviron", home / ".Renviron"):
            if f.exists():
                for line in f.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if line.strip().startswith("CDS_API_KEY="):
                        key = line.split("=", 1)[1].strip().strip('"').strip("'")
            if key:
                break
    if not key:
        raise RuntimeError("CDS_API_KEY not found in the environment or .Renviron")
    return cdsapi.Client(url="https://cds.climate.copernicus.eu/api", key=key,
                         quiet=True, progress=False)
