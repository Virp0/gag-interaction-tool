from __future__ import annotations

from typing import List, Set
import numpy as np

from .pdb_parser import Atom
from .gag_detector import GAGMolecule
from scipy.spatial import cKDTree


def select_relevant_chains(
    protein_atoms: List[Atom],
    gag_molecules: List[GAGMolecule],
    proximity_cutoff: float = 10.0,
) -> Set[str]:
    if not gag_molecules:
        return {a.chain_id for a in protein_atoms}

    gag_coords = np.array(
        [atom.coord for g in gag_molecules for atom in g.atoms],
        dtype=float,
    )
    if gag_coords.size == 0:
        return {a.chain_id for a in protein_atoms}

    if not protein_atoms:
        return set()

    protein_coords = np.array([a.coord for a in protein_atoms], dtype=float)

    dists, _ = cKDTree(gag_coords).query(protein_coords, k=1)
    return {atom.chain_id for atom, dist in zip(protein_atoms, dists) if dist <= proximity_cutoff}


def filter_atoms_to_chains(atoms: List[Atom], chain_ids: Set[str]) -> List[Atom]:
    return [a for a in atoms if a.chain_id in chain_ids]
