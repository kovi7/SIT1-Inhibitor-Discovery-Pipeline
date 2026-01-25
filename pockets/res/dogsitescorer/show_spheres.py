# execute from PyMOL using: run show_shperes.py
from pymol import cmd
import re

cmd.set_color("mycolor1", [40/256, 54/256, 121/256])
COLOR = "mycolor1"
colors = cmd.get_color_indices()
colors = [c[0] for c in colors if c[0] != "green" and c[0] != "black"]
colors = colors[60:]  # other script starts with 0, this with 50 to avoid same colors

objs = cmd.get_names("objects")[1:]

for i, obj_name in enumerate(objs):
    if str(obj_name).endswith("_res"):
        cmd.hide("everything", obj_name)
        cmd.show("spheres", obj_name)
        cmd.set("sphere_scale", 1.0, obj_name)
        if COLOR:
            cmd.color(COLOR, obj_name)
        else:
            cmd.color(colors[i % len(colors)], obj_name)

        m = re.search(r"_P_(\d+)_res", obj_name)
        num = int(m.group(1)) if m else "INVALID"
        cmd.set_name(obj_name, f"pocket{num}_dogsite3")
