# execute from PyMOL using: run show_shperes.py
from pymol import cmd

colors = cmd.get_color_indices()
colors = [c[0] for c in colors if c[0] != "green" and c[0] != "black"]

objs = cmd.get_names("objects")[1:]

for i, obj_name in enumerate(objs):
    if str(obj_name).endswith("_atm"):
        cmd.hide("everything", obj_name)
        cmd.show("spheres", obj_name)
        cmd.set("sphere_scale", 1.0, obj_name)
        cmd.color(colors[i % len(colors)], obj_name)