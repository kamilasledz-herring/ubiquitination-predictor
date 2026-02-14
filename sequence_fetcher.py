"""
Fetch protein sequences from RCSB PDB and UniProt REST APIs.
"""

import re
from typing import Tuple

import requests

from constants import VALID_AA


class FetchError(Exception):
    """Raised when a sequence cannot be fetched or parsed."""


class SequenceFetcher:
    """Fetches protein sequences from PDB or UniProt."""

    PDB_URL = "https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/1"
    UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    TIMEOUT = 15  # seconds

    @staticmethod
    def fetch_from_pdb(pdb_id: str) -> Tuple[str, str]:
        """Return (protein_name, sequence) from RCSB PDB."""
        pdb_id = pdb_id.strip().upper()
        url = SequenceFetcher.PDB_URL.format(pdb_id=pdb_id)
        try:
            resp = requests.get(url, timeout=SequenceFetcher.TIMEOUT)
            resp.raise_for_status()
        except requests.ConnectionError:
            raise FetchError("No internet connection. Check your network.")
        except requests.Timeout:
            raise FetchError(f"PDB request timed out for '{pdb_id}'.")
        except requests.HTTPError as exc:
            if resp.status_code == 404:
                raise FetchError(f"PDB entry '{pdb_id}' not found.")
            raise FetchError(f"PDB HTTP error: {exc}")

        data = resp.json()
        try:
            seq = data["entity_poly"]["pdbx_seq_one_letter_code_can"]
        except (KeyError, TypeError):
            raise FetchError(
                f"No polymer sequence found for PDB '{pdb_id}' entity 1. "
                "The entry might be a ligand or nucleic acid."
            )

        name = "Unknown"
        try:
            name = data["rcsb_polymer_entity"]["pdbx_description"]
        except (KeyError, TypeError):
            pass

        seq = seq.replace("\n", "").replace(" ", "")
        return name, seq

    @staticmethod
    def fetch_from_uniprot(accession: str) -> Tuple[str, str]:
        """Return (protein_name, sequence) from UniProt FASTA."""
        accession = accession.strip()
        url = SequenceFetcher.UNIPROT_URL.format(accession=accession)
        try:
            resp = requests.get(url, timeout=SequenceFetcher.TIMEOUT,
                                headers={"Accept": "text/plain"})
            resp.raise_for_status()
        except requests.ConnectionError:
            raise FetchError("No internet connection. Check your network.")
        except requests.Timeout:
            raise FetchError(f"UniProt request timed out for '{accession}'.")
        except requests.HTTPError as exc:
            if resp.status_code == 404:
                raise FetchError(f"UniProt accession '{accession}' not found.")
            raise FetchError(f"UniProt HTTP error: {exc}")

        text = resp.text.strip()
        if not text.startswith(">"):
            raise FetchError(f"Unexpected UniProt response for '{accession}'.")

        lines = text.split("\n")
        header = lines[0]
        # Parse name from FASTA header:  >sp|P0CG48|UBC_HUMAN ...
        name = header.split("|")[-1].split(" ", 1)[-1] if "|" in header else header[1:]
        seq = "".join(lines[1:]).replace(" ", "")
        return name.strip(), seq

    @staticmethod
    def detect_source(code: str) -> str:
        """Guess whether *code* is a PDB ID, UniProt accession, or unknown."""
        code = code.strip()
        # PDB: 4 characters, first is digit  (e.g. 1UBQ, 7K3G)
        if re.fullmatch(r"\d[A-Za-z0-9]{3}", code):
            return "pdb"
        # UniProt: 6 or 10 chars  (e.g. P0CG48, A0A0K3AUY3)
        if re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]", code, re.IGNORECASE):
            return "uniprot"
        if re.fullmatch(r"[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]([A-Z][A-Z0-9]{2}[0-9])?",
                        code, re.IGNORECASE):
            return "uniprot"
        return "unknown"

    @staticmethod
    def validate_sequence(seq: str) -> str:
        """Clean and validate an amino acid sequence string."""
        # Strip FASTA header if present
        lines = seq.strip().split("\n")
        if lines and lines[0].startswith(">"):
            lines = lines[1:]
        cleaned = "".join(lines).replace(" ", "").replace("\r", "").upper()
        # Remove non-AA characters
        cleaned = "".join(ch for ch in cleaned if ch in VALID_AA)
        if not cleaned:
            raise ValueError("No valid amino acid residues found in the input.")
        return cleaned
