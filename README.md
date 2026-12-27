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

![Eight public-protein visualization panels](public_structure_8panels.png)

This visualization follows a consistent 2 × 4 scientific figure layout: cartoon-like views (A–D) and approximate molecular-surface views (E–H). Each column uses the **same public structure**, calcium-free calmodulin from *Xenopus laevis*, [PDB 1CFD](https://www.rcsb.org/structure/1CFD), with independent hypothetical annotations. The gray shades denote the N- and C-terminal residue-index halves for orientation, not predicted domains. Green indicates a hypothetical Nt-Ac callout at the resolved first residue (Ala1) and magenta denotes arbitrary hypothetical substitution sites. No acetylation, sequence substitution, model, or biological assignment was generated.

The preview is rendered in Python, using the public coordinates and a visual heavy-atom envelope approximation (not a computed solvent-accessible surface). The separate PyMOL script renders the corresponding eight cartoon and surface views individually.

```sh
python -m pip install numpy scipy scikit-image matplotlib
python public_structure_panels.py
pymol -cq public_structure_panels.pml
```

The two workflows were tested locally. PyMOL output requires a properly licensed or open-source installation. The published eight-panel figure is the independent Python rendering.

**Public reference:** Kuboniwa, H. et al. (1995). Solution structure of calcium-free calmodulin. *Nature Structural Biology*, 2, 768–776. [DOI: 10.1038/nsb0995-768](https://doi.org/10.1038/nsb0995-768). The original public coordinate file is included as `1cfd.pdb` ([PDB DOI](https://doi.org/10.2210/pdb1cfd/pdb)).

## Data privacy

No private sequences, structures, research data, results, assignments, original project documentation or project-specific settings are included. The only structural coordinates are from the publicly deposited 1CFD structure. The NAT example uses entirely fictional counts and class assignments.

