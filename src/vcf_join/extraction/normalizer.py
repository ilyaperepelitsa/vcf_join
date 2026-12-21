"""HGVS, amino-acid, exon/codon, and gene symbol normalization helpers."""

from __future__ import annotations

import re

AA3_TO_AA1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "TER": "*",
    "STOP": "*",
    "X": "*",
    "*": "*",
}

VALID_AA1 = frozenset("ACDEFGHIKLMNPQRSTVWY*")

_P3_RE = re.compile(
    r"^(?:p\.)?([A-Za-z]{3})(\d{1,5})([A-Za-z]{3}|\*|fs(?:Ter\d+|\*\d+)?|del|ins|dup)$",
    re.IGNORECASE,
)
_P1_RE = re.compile(
    r"^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})([ACDEFGHIKLMNPQRSTVWY\*]|fs(?:\*\d+)?|del|ins|dup)$"
)
_P1_CODON_RE = re.compile(r"^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})$")
_CDNA_RE = re.compile(
    r"^(c\.\d+(?:[+-]\d+)?(?:_\d+(?:[+-]\d+)?)?(?:[ACGT]>[ACGT]|del[ACGT]*|ins[ACGT]*|dup[ACGT]*))$",
    re.IGNORECASE,
)


def normalize_protein_change(raw: str) -> str | None:
    """Normalize HGVS protein change (3-letter or 1-letter) to compact 1-letter form like 'V600E'.

    Returns None if not a recognized protein change.
    """
    text = raw.strip()
    if not text:
        return None
    if ":" in text:
        text = text.rsplit(":", 1)[-1]
    text = text.strip("()[]")

    m3 = _P3_RE.match(text)
    if m3:
        ref3, pos, alt3 = m3.group(1).upper(), m3.group(2), m3.group(3)
        ref1 = AA3_TO_AA1.get(ref3)
        if not ref1:
            return None
        alt_up = alt3.upper()
        if alt_up in AA3_TO_AA1:
            return f"{ref1}{pos}{AA3_TO_AA1[alt_up]}"
        if alt3.lower().startswith("fs"):
            return f"{ref1}{pos}fs"
        if alt3.lower() in ("del", "ins", "dup"):
            return f"{ref1}{pos}{alt3.lower()}"
        return None

    m1 = _P1_RE.match(text)
    if m1:
        ref1, pos, alt = m1.group(1), m1.group(2), m1.group(3)
        if alt.lower().startswith("fs"):
            return f"{ref1}{pos}fs"
        if alt.lower() in ("del", "ins", "dup"):
            return f"{ref1}{pos}{alt.lower()}"
        return f"{ref1}{pos}{alt}"

    return None


def protein_to_codon(protein_change: str) -> str | None:
    """Extract codon key (e.g. 'V600' and 'CODON600') from normalized protein change 'V600E'."""
    m = re.match(r"^([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})", protein_change.strip())
    if not m:
        return None
    return f"{m.group(1)}{m.group(2)}"


def protein_to_codon_number(protein_change: str) -> str | None:
    """Extract numeric codon key like 'CODON600' from 'V600E'."""
    m = re.match(r"^[ACDEFGHIKLMNPQRSTVWY](\d{1,5})", protein_change.strip())
    if not m:
        return None
    return f"CODON{m.group(1)}"


def normalize_cdna_change(raw: str) -> str | None:
    """Normalize cDNA HGVS string like 'NM_004333.4:c.1799T>A' -> 'c.1799T>A'."""
    text = raw.strip()
    if ":" in text:
        text = text.rsplit(":", 1)[-1]
    m = _CDNA_RE.match(text)
    if not m:
        return None
    val = m.group(1)
    # Keep leading 'c.' lowercase and nucleotides uppercase, del/ins/dup lowercase
    body = val[2:]
    body = re.sub(r"(del|ins|dup)", lambda x: x.group(1).lower(), body, flags=re.IGNORECASE)
    body = re.sub(r"([acgt])>([acgt])", lambda x: f"{x.group(1).upper()}>{x.group(2).upper()}", body, flags=re.IGNORECASE)
    return f"c.{body}"


def expand_slash_genes(token: str) -> list[str]:
    """Expand clinical shorthand like 'BRCA1/2' -> ['BRCA1', 'BRCA2'], 'NTRK1/2/3' -> ['NTRK1', 'NTRK2', 'NTRK3']."""
    raw = token.strip()
    if "/" not in raw:
        return [raw]

    parts = [p.strip() for p in raw.split("/") if p.strip()]
    if len(parts) < 2:
        return [raw]

    # Case 1: prefix + trailing digit(s) like BRCA1/2 or FGFR1/2/3
    m = re.match(r"^([A-Za-z][A-Za-z0-9-]*?)(\d+)$", parts[0])
    if m and all(p.isdigit() for p in parts[1:]):
        prefix = m.group(1)
        return [f"{prefix}{m.group(2)}"] + [f"{prefix}{p}" for p in parts[1:]]

    # Case 2: two full symbols like KRAS/NRAS or BRAF/MEK
    if all(re.match(r"^[A-Za-z][A-Za-z0-9-]{1,10}$", p) for p in parts):
        return parts

    return [raw]
