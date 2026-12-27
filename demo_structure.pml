# Public structure from the RCSB PDB: 1CFD, calcium-free calmodulin.
# Annotations are purely illustrative; no modification or mutation is modeled.
load 1cfd.pdb, calmodulin
hide everything
show cartoon, calmodulin
bg_color white
set ray_opaque_background, on
set cartoon_fancy_helices, on
set_color lobe_teal, [0.157, 0.486, 0.557]
set_color lobe_orange, [0.843, 0.518, 0.208]
set_color linker_gray, [0.70, 0.73, 0.76]
set_color annotation_purple, [0.45, 0.28, 0.65]
set_color demo_variant, [0.77, 0.20, 0.45]
color linker_gray, calmodulin
color lobe_teal, calmodulin and chain A and resi 1-75
color lobe_orange, calmodulin and chain A and resi 82-148
select nt_example, calmodulin and chain A and resi 1 and name CA
select variant_examples, calmodulin and chain A and resi 35+110 and name CA
show spheres, nt_example or variant_examples
set sphere_scale, 0.48, nt_example or variant_examples
color annotation_purple, nt_example
color demo_variant, variant_examples
set label_font_id, 7
set label_color, black
set label_size, 18
set label_outline_color, white
label nt_example, "Nt-Ac illustration"
label variant_examples and resi 35, "Variant site 35 (demo)"
label variant_examples and resi 110, "Variant site 110 (demo)"
orient calmodulin
zoom calmodulin, 8
turn z, 15
set ray_shadows, off
set antialias, 2
ray 1600, 1100
png public_structure_demo.png, dpi=180
quit
