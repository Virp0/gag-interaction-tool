from __future__ import annotations

import json
import os
import re
import sys
import urllib.error
import urllib.request
from dataclasses import dataclass
from typing import Callable, Dict, Optional, Set, Tuple

CCD_URL_TEMPLATE = "https://data.rcsb.org/rest/v1/core/chemcomp/{code}"
DEFAULT_CACHE_PATH = os.path.join(os.path.expanduser("~"), ".gag_pipeline_ccd_cache.json")

SULFATION_KEYWORDS = ("SULFO", "SULFAT", "SULPHO", "SULPHAT")
# GAG backbones are built from uronic acids (GlcA, IdoA) and amino sugars (GlcN, GalN),
# so a saccharide with one of these in its CCD name is treated as GAG even if unsulfated.
URONIC_AMINO_KEYWORDS = (
    "URONIC", "GLUCOSAMINE", "GALACTOSAMINE", "IDOPYRANURONIC",
    "GLUCOPYRANURONIC", "IDURONIC", "SULFAMIDO",
)
SULFUR_TOKEN_RE = re.compile(r"^S\d*$")


@dataclass
class ChemCompInfo:
    code: str
    type_: str = ""
    name: str = ""
    formula: str = ""

    def __post_init__(self):
        self.type_ = self.type_ or ""
        self.name = self.name or ""
        self.formula = self.formula or ""


def _default_fetch(code: str, timeout: int = 10) -> Optional[ChemCompInfo]:
    url = CCD_URL_TEMPLATE.format(code=code.upper())
    req = urllib.request.Request(url, headers={"User-Agent": "gag-pipeline/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, ValueError) as e:
        print(f"WARNING: CCD lookup failed for {code.upper()}: {e}", file=sys.stderr)
        return None

    chem_comp = payload.get("chem_comp", {})
    if not chem_comp:
        return None
    return ChemCompInfo(
        code=code.upper(),
        type_=chem_comp.get("type", ""),
        name=chem_comp.get("name", ""),
        formula=chem_comp.get("formula", ""),
    )


def is_sulfated(info: ChemCompInfo) -> bool:
    if any(kw in info.name.upper() for kw in SULFATION_KEYWORDS):
        return True
    return any(SULFUR_TOKEN_RE.match(token) for token in info.formula.split())


def classify_chem_comp(info: ChemCompInfo) -> str:
    if "SACCHARIDE" not in info.type_.upper():
        return "not_gag"
    name = info.name.upper()
    if is_sulfated(info) or any(kw in name for kw in URONIC_AMINO_KEYWORDS):
        return "unambiguous"
    return "ambiguous"


def _load_cache(cache_path: str) -> Dict[str, dict]:
    if not cache_path or not os.path.exists(cache_path):
        return {}
    try:
        with open(cache_path, "r") as fh:
            return json.load(fh)
    except (ValueError, OSError) as e:
        print(f"WARNING: ignoring unreadable CCD cache {cache_path}: {e}", file=sys.stderr)
        return {}


def _save_cache(cache_path: str, cache: Dict[str, dict]) -> None:
    if not cache_path:
        return
    try:
        with open(cache_path, "w") as fh:
            json.dump(cache, fh, indent=2, sort_keys=True)
    except OSError as e:
        print(f"WARNING: could not write CCD cache {cache_path}: {e}", file=sys.stderr)


def classify_codes(
    codes: Set[str],
    fetch_fn: Optional[Callable[[str], Optional[ChemCompInfo]]] = None,
    cache_path: Optional[str] = DEFAULT_CACHE_PATH,
) -> Tuple[Set[str], Set[str], Dict[str, dict]]:
    fetch = fetch_fn or _default_fetch
    cache = _load_cache(cache_path) if cache_path else {}

    newly_unambiguous: Set[str] = set()
    newly_ambiguous: Set[str] = set()
    classification_log: Dict[str, dict] = {}
    cache_dirty = False

    for code in sorted(codes):
        code_upper = code.upper()

        if code_upper in cache:
            entry = cache[code_upper]
        else:
            info = fetch(code_upper)
            if info is None:
                # Not cached, so a run made offline does not block the lookup on later runs.
                entry = {"tier": "lookup_failed", "type": None, "name": None}
            else:
                entry = {"tier": classify_chem_comp(info), "type": info.type_, "name": info.name}
                cache[code_upper] = entry
                cache_dirty = True

        classification_log[code_upper] = entry
        if entry["tier"] == "unambiguous":
            newly_unambiguous.add(code_upper)
        elif entry["tier"] == "ambiguous":
            newly_ambiguous.add(code_upper)

    if cache_dirty and cache_path:
        _save_cache(cache_path, cache)

    return newly_unambiguous, newly_ambiguous, classification_log
