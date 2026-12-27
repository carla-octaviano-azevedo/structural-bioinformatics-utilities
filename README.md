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

## Demonstration: comparative structural visualization

![Eight-panel human GAPDH structure illustration](public_structure_8panels.png)

The same **public experimental human wild-type GAPDH** structure, [PDB 8G17](https://www.rcsb.org/structure/8G17), chain A, is used throughout this scientific figure layout: cartoon-like views (A–D) and approximate molecular-surface views (E–H). The two gray shades distinguish the NAD-binding (residues 1–150 and 317–335) and catalytic domains (151–316), following [White et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4340419/).

- **Yellow:** documented catalytic residues Cys152 and His179 ([UniProt P04406](https://www.uniprot.org/uniprotkb/P04406)).
- **Green:** a hypothetical Nt-Ac callout at Gly2, the first resolved residue in 8G17.
- **Magenta:** arbitrary hypothetical substitution-site callouts.

The examples do not model or infer acetylation, sequence substitutions or structural differences. Catalytic annotations and domain definitions are from public references; all other callouts are illustrative.

The preview is rendered in Python using public coordinates and a visual heavy-atom envelope approximation (not a calculated solvent-accessible surface). The separate PyMOL script renders eight analogous individual cartoon and surface views.

```sh
python -m pip install numpy scipy scikit-image matplotlib
python public_structure_panels.py
pymol -cq public_structure_panels.pml
```

Both workflows were executed locally. A properly licensed or open-source PyMOL installation is required for its output; the published composite is the independent Python rendering.

**Public structure reference:** Choi, W. et al. (2023). Efficient tagging of endogenous proteins in human cell lines for structural studies by single-particle cryo-EM. *PNAS*, 120, e2302471120. [Article DOI](https://doi.org/10.1073/pnas.2302471120) · [PDB 8G17 DOI](https://doi.org/10.2210/pdb8g17/pdb). The publicly deposited coordinate file, `8g17.pdb`, is included for reproducibility.

## Data privacy

No private sequences, structures, research data, results, assignments, original project documentation or project-specific settings are included. All coordinate files are from public PDB entries; the NAT example uses entirely fictional counts and class assignments.
