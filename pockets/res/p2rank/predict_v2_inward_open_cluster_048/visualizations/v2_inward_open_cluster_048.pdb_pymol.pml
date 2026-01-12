from pymol import cmd,stored

set depth_cue, 1
set fog_start, 0.4

set_color b_col, [36,36,85]
set_color t_col, [10,10,10]
set bg_rgb_bottom, b_col
set bg_rgb_top, t_col      
set bg_gradient

set  spec_power  =  200
set  spec_refl   =  0

load "data/v2_inward_open_cluster_048.pdb", protein
create ligands, protein and organic
select xlig, protein and organic
delete xlig

hide everything, all

color white, elem c
color bluewhite, protein
#show_as cartoon, protein
show surface, protein
#set transparency, 0.15

show sticks, ligands
set stick_color, magenta




# SAS points

load "data/v2_inward_open_cluster_048.pdb_points.pdb.gz", points
hide nonbonded, points
show nb_spheres, points
set sphere_scale, 0.2, points
cmd.spectrum("b", "green_red", selection="points", minimum=0, maximum=0.7)


stored.list=[]
cmd.iterate("(resn STP)","stored.list.append(resi)")    # read info about residues STP
lastSTP=stored.list[-1] # get the index of the last residue
hide lines, resn STP

cmd.select("rest", "resn STP and resi 0")

for my_index in range(1,int(lastSTP)+1): cmd.select("pocket"+str(my_index), "resn STP and resi "+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.show("spheres","pocket"+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.set("sphere_scale","0.4","pocket"+str(my_index))
for my_index in range(1,int(lastSTP)+1): cmd.set("sphere_transparency","0.1","pocket"+str(my_index))



set_color pcol1 = [0.361,0.576,0.902]
select surf_pocket1, protein and id [1189,1190,1170,308,1090,1148,1150,1151,1152,1154,327,1168,1169,1060,1062,1058,1089,1086,1087,1209,106,109,90,89,87,70,1104,1105,1107,1109,1103,1106,74,55,69,1144,1124,104,1084,288,289,1172,1191,1192,1057,1063,1064,1066] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.416,0.278,0.702]
select surf_pocket2, protein and id [267,1037,1211,1212,1214,1038,1057,1191,1192,1194,1195,1031,1032,1033,1035,1036,1052,1208,1210,1209,109,1190,127,128,129,130,153,172,150,152,1249,1228,1230,1231,1232,1234,1215,1229,1015,228,229,230,231,232,249,247,250,208,210,211,212,209,167] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.878]
select surf_pocket3, protein and id [542,544,546,548,549,563,531,533,1662,1665,729,751,728,603,725,726,727,598,600,1763,1764,1765,1766,1769,1747,1749,1750,566,568,1767,1682,1684,1685,1698,1699,1701,1704,593,1660,1678,1679,1681] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.278,0.380]
select surf_pocket4, protein and id [2054,2053,2051,2055,732,756,734,2040,731,730,1644,1645,1647,1648,2025,2465,2467,2471,736,766,768,772,2474,2505,2506,2508] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.902,0.620,0.361]
select surf_pocket5, protein and id [1064,1068,301,303,1069,1089,1077,1078,1094,427,304,356,1070,1071,443,425,423] 
set surface_color,  pcol5, surf_pocket5 
   

deselect

orient
