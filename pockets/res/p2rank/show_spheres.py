# execute from PyMOL using: run show_shperes.py
from pymol import cmd

colors = cmd.get_color_indices()
colors = [c[0] for c in colors if c[0] != "green" and c[0] != "black"]

objs = cmd.get_names("selections")[1:]

print(objs)
for i, obj in enumerate(objs):
    if str(obj).startswith("pocket"):
        cmd.hide("everything", obj)
        cmd.show("spheres", obj)
        cmd.set("sphere_scale", 1.5, obj)
        cmd.color(colors[i % len(colors)], obj)