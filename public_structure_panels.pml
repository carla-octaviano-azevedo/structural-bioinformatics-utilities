# Public human GAPDH 8G17, chain A. Catalytic residues from UniProt P04406.
# Only Nt-Ac/variant annotations are hypothetical; no modifications modeled.
# Run with a legitimately licensed or open-source PyMOL.
reinitialize
load 8g17.pdb, public_template
remove not (polymer.protein and chain A)
remove hydro
hide everything
bg_color white
set orthoscopic, on
set_color nad_gray, [0.60,0.61,0.63]
set_color catalytic_gray, [0.80,0.81,0.82]
set_color hypothetical_ntac, [0.02,0.60,0.33]
set_color hypothetical_variant, [0.78,0.14,0.56]
set_color catalytic_yellow, [0.98,0.72,0.02]
orient public_template
zoom public_template
python
from pymol import cmd
markers = [(True,(27,101,262)), (False,(57,216)), (True,(68,240,305)), (False,(37,124,285))]
view = cmd.get_view()
for i, (show_nt, sites) in enumerate(markers, 1):
    cmd.hide("everything", "public_template")
    cmd.color("nad_gray", "public_template")
    cmd.color("catalytic_gray", "public_template and resi 151-316")
    cmd.show("cartoon", "public_template")
    for residue in sites:
        selection = f"public_template and resi {residue}"
        cmd.color("hypothetical_variant", selection)
        cmd.show("sticks", selection)
    if show_nt:
        cmd.color("hypothetical_ntac", "public_template and resi 2")
        cmd.show("sticks", "public_template and resi 2")
    catalytic = "public_template and resi 152+179"
    cmd.color("catalytic_yellow", catalytic)
    cmd.show("sticks", catalytic)
    cmd.set_view(view)
    cmd.png(f"pymol_cartoon_example_{i}.png", 1200, 800, ray=1)
    cmd.hide("everything", "public_template")
    cmd.show("surface", "public_template")
    cmd.set_view(view)
    cmd.png(f"pymol_surface_example_{i}.png", 1200, 800, ray=1)
python end
quit
