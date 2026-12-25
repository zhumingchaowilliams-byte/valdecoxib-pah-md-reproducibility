# ==============================================================================
# PyMOL Batch Rendering Script — Journal of Advanced Research (2026) Fig. 6 Style
# Renders white-background overview + zoomed binding-pocket PNGs (2000x1600, 600 DPI)
# for Val-CA12 (6QNL), Val-CA2 (2AW1), Val-CA4 (3FW3), and Val-PTGS2 (5IKQ).
#
# Usage (headless, e.g. on Linux server <SERVER_HOST> or local PyMOL):
#   pymol -cq render_jar_fig6.pml
# ==============================================================================

reinitialize
bg_color white
set ray_opaque_background, on
set antialias, 2
set ray_shadows, 0
set ray_trace_mode, 1
set ray_trace_gain, 0.08
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1
set cartoon_flat_sheets, 1
set cartoon_highlight_color, grey80
set stick_radius, 0.16
set sphere_scale, 0.42
set dash_color, tv_yellow
set dash_width, 2.5
set dash_gap, 0.25
set label_font_id, 7
set label_size, 18
set label_color, slate
set label_outline_color, white
set label_bg_color, -1
set depth_cue, 0
set fog, 0

python
import os
from pymol import cmd

base_dir = os.path.abspath(os.path.join(os.getcwd(), "..")) if os.path.basename(os.getcwd()) == "scripts" else os.getcwd()
pdb_dir = os.path.join(base_dir, "pdb")
out_dir = os.path.join(base_dir, "pymol_renders")
os.makedirs(out_dir, exist_ok=True)

systems = [
    ("val_ca12",  "val_ca12_r1.pdb",  True),
    ("val_ca2",   "val_ca2_r1.pdb",   True),
    ("val_ca4",   "val_ca4_r1.pdb",   True),
    ("val_ptgs2", "val_ptgs2_r1.pdb", False),
]

for tag, pdb_name, has_zn in systems:
    cmd.delete("all")
    pdb_path = os.path.join(pdb_dir, pdb_name)
    cmd.load(pdb_path, tag)

    cmd.hide("everything", "all")
    cmd.show("cartoon", f"{tag} and chain A")
    cmd.spectrum("count", "firebrick_white_slate", f"{tag} and chain A")
    cmd.set("cartoon_transparency", 0.12, f"{tag} and chain A")

    # Ligand (golden-yellow sticks, matching JAR Fig 6)
    cmd.select("lig", f"{tag} and resn VAL")
    cmd.show("sticks", "lig")
    cmd.color("tv_yellow", "lig and elem C")
    cmd.color("marine", "lig and elem N")
    cmd.color("firebrick", "lig and elem O")
    cmd.color("orange", "lig and elem S")
    cmd.hide("everything", "lig and elem H")

    # Pocket residues within 4.0 A (cyan sticks + slate labels, JAR Fig 6)
    cmd.select("pocket", f"byres ({tag} and chain A within 4.0 of lig)")
    cmd.show("sticks", "pocket and not name C+O+N")
    cmd.color("aquamarine", "pocket and elem C")
    cmd.color("marine", "pocket and elem N")
    cmd.color("firebrick", "pocket and elem O")
    cmd.color("orange", "pocket and elem S")
    cmd.hide("everything", "pocket and elem H")

    # Polar contacts (H-bonds <= 3.5 A)
    cmd.distance("hbonds", "lig", "pocket", cutoff=3.5, mode=2)
    cmd.hide("labels", "hbonds")

    # Catalytic Zn2+ coordination
    if has_zn:
        cmd.select("zn_ion", f"{tag} and resn ZN")
        cmd.show("spheres", "zn_ion")
        cmd.color("slate", "zn_ion")
        cmd.distance("zn_coord", "zn_ion", f"({tag} and (resn HIS or resn VAL) and elem N)", cutoff=2.5)
        cmd.set("dash_color", "firebrick", "zn_coord")
        cmd.hide("labels", "zn_coord")

    # 1. Overview render (JAR Fig 6 left)
    cmd.orient(f"{tag} and chain A")
    cmd.zoom(f"{tag} and chain A", buffer=2.5)
    cmd.ray(2000, 1600)
    cmd.png(os.path.join(out_dir, f"{tag}_overview.png"), dpi=600)

    # 2. Zoomed pocket render (JAR Fig 6 right dashed-box inset)
    cmd.set("cartoon_transparency", 0.72, f"{tag} and chain A")
    cmd.label("pocket and name CA", "'%s-%s' % (resn, resi)")
    cmd.orient("lig or pocket")
    cmd.zoom("lig or pocket", buffer=2.2)
    cmd.ray(2000, 1600)
    cmd.png(os.path.join(out_dir, f"{tag}_zoom.png"), dpi=600)
    print(f"[PyMOL] Rendered {tag}_overview.png and {tag}_zoom.png")

python end
quit
