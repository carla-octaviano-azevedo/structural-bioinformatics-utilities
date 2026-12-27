# Optional PyMOL reproduction: public calcium-free calmodulin template.
# Only hypothetical Nt-Ac/variant-site callouts; no modifications modeled.
# Run from directory containing 1cfd.pdb with legitimately licensed PyMOL.
# Any application watermark is retained. Exports individual views.
reinitialize
load 1cfd.pdb, public_template
remove hydro
hide everything
bg_color white
set orthoscopic, on
set_color nt_gray, [0.60,0.61,0.63]
set_color ct_gray, [0.80,0.81,0.82]
set_color hypothetical_ntac, [0.02,0.60,0.33]
set_color hypothetical_variant, [0.78,0.14,0.56]
orient public_template
zoom public_template
python
from pymol import cmd
markers = [(True,(126,77,54)), (False,(148,58)), (True,(140,74,115)), (False,(99,4,53))]
view = cmd.get_view()
for i, (show_nt, sites) in enumerate(markers, 1):
    cmd.hide("everything", "public_template")
    cmd.color("ct_gray", "public_template")
    cmd.color("nt_gray", "public_template and chain A and resi 1-74")
    cmd.show("cartoon", "public_template")
    for residue in sites:
        selection = f"public_template and chain A and resi {residue}"
        cmd.color("hypothetical_variant", selection)
        cmd.show("sticks", selection)
    if show_nt:
        cmd.color("hypothetical_ntac", "public_template and chain A and resi 1")
        cmd.show("sticks", "public_template and chain A and resi 1")
    cmd.set_view(view)
    cmd.png(f"pymol_cartoon_example_{i}.png", 1200, 800, ray=1)
    cmd.hide("everything", "public_template")
    cmd.show("surface", "public_template")
    cmd.set_view(view)
    cmd.png(f"pymol_surface_example_{i}.png", 1200, 800, ray=1)
python end

quit
