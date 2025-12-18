# execute from PyMOL using: run show_shperes.py
from pymol import cmd

COLOR = None
colors = cmd.get_color_indices()
colors = [c[0] for c in colors if c[0] != "green" and c[0] != "black"]

selections = cmd.get_names("selections")
cmd.set("sphere_transparency", 0.1)

for i, s in enumerate(selections):
    if s.startswith("pocket"):
        obj = f"{s}_p2rank"
        cmd.create(obj, s, zoom=0)
        cmd.show("spheres", obj)
        # cmd.set("sphere_scale", 1.0, obj)  # geht hier nicht (kp wieso)
        cmd.alter(obj, "vdw=4.0")
        if COLOR:
            cmd.color(COLOR, obj)
        else:
            cmd.color(colors[i % len(colors)], obj)
cmd.rebuild()