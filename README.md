# Structural bioinformatics utilities

**Carla Octaviano Azevedo**

Sanitized, AI-assisted adaptations of generic figure-formatting code from structural bioinformatics workflows, plus an independent synthetic example.

## Demonstration: N-terminal acetylation profiles

![Fictional NAT-compatible classes and motif distributions](synthetic_nat_classes.png)

This multipanel illustration recreates a scientific figure layout: a 100% stacked chart of NAT-compatible categories (A), and four coordinated panels of illustrative N-terminal motifs (B). Bar labels show fictional counts. Both panels are computed from a single toy CSV; percentages reconcile with the underlying counts.

- `synthetic_nat_motifs.csv` — entirely invented examples, unrelated to research.
- `example.py` — reproducible plotting script using the generic axis styling helper.
- Colors distinguish **illustrative** classes; these are not experimentally validated NAT-substrate assignments.

```sh
python -m pip install matplotlib
python example.py
```

Run from the repository root. The script writes the figure above.

## Data privacy

No sequences, structures, research data, results, assignments, original project documentation or project-specific settings are included.

## Demonstration: public protein structure with illustrative annotations

![Public calmodulin 3D backbone preview](public_structure_preview.png)

A public, calcium-free calmodulin structure from *Xenopus laevis*, [PDB 1CFD](https://www.rcsb.org/structure/1CFD), DOI: [10.2210/pdb1cfd/pdb](https://doi.org/10.2210/pdb1cfd/pdb). The two lobes and linker are colored in illustrative residue ranges; Ala1 and sites 35 and 110 are marked as hypothetical Nt-Ac and variant callouts. **No acetylation or substitution has been modeled or inferred.** The image is a Python Cα-trace preview; `demo_structure.pml` provides an independent PyMOL cartoon rendering workflow.

```sh
python structure_preview.py
pymol -cq demo_structure.pml
```

`1cfd.pdb` is the original publicly deposited coordinate file, not research data from this portfolio. The PyMOL workflow was executed locally; a licensed PyMOL installation or open-source distribution is needed to render its own unrestricted output.
