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

load "data/8I91_one_chain.pdb", protein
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

load "data/8I91_one_chain.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [3591,3593,3594,3595,3601,3602,3604,3605,3606,4171,4397,3630,3631,3632,4396,1869,4095,4120,4125,4092,4093,4094,4104,4123,4124,4126,4119,4102,4065,4066,4103,3662,4115,3555,3556,3583,3589,3592,208,248,282,1904,1905,1906,1867,1868,3586,207,4369,4366,4371,4372,4395,4127,4128,4129,4421,4199,4176,4183,4186,4194,4311,4312,4172,270,271,4200,4201,1870,1871,2894,3514,3558,3559,3560,3557,237,239,2885,2886,2889,4202,4198] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.349,0.702]
select surf_pocket2, protein and id [221,304,305,331,1781,1783,1785,2243,2244,2242,334,344,346,313,295,318,293,1770,1776,1773,254,291,1778] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.404,0.361,0.902]
select surf_pocket3, protein and id [1502,1528,1529,1477,3186,1479,39,3214,2045,38,109,110,132,135,131,130,3192,3168] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.416,0.278,0.702]
select surf_pocket4, protein and id [2894,3514,3560,4197,2886,2889,2896,4202,1225,4269,4205,4208,4198,1171,1173,1172,2931] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.663,0.361,0.902]
select surf_pocket5, protein and id [4052,4054,4047,361,353,4024,4025,4026,1886,1889,4081] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.616,0.278,0.702]
select surf_pocket6, protein and id [141,726,3172,3200,3201,3202,3174,134,762,763,156,157,155,1955,1960,1962,2002,167,1964,1966,1978,2000,140] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.878]
select surf_pocket7, protein and id [2408,2367,2368,2369,2370,2371,2372,1099,2380,2961,2339,2340,1102,1103,2349,2966,2987,2988,2995,2996] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.584]
select surf_pocket8, protein and id [1408,1409,1406,3144,1549,1521,1522,1441,1442,3162,3143,3163,3136,3110,3112,830] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.620]
select surf_pocket9, protein and id [3537,3540,3577,3579,4361,4362,4382,4390,716,718,3461,3462,3463,739,740,3443,3444,3539] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.380]
select surf_pocket10, protein and id [1960,1962,168,760,762,161,162,195,198,206,749] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.361,0.361]
select surf_pocket11, protein and id [3862,3863,3889,3831,3832,3833,438,440,2119,2115,2127,2128,468,471,491,490] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.380,0.278]
select surf_pocket12, protein and id [455,458,3701,477,2026,2028,2005,668,669,539,536,538,568,646] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.620,0.361]
select surf_pocket13, protein and id [3416,705,707,3415,3257,701,702,703,3227,675,3256,3255,3396,3391,3393] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.584,0.278]
select surf_pocket14, protein and id [3833,3807,3896,471,3979,3809,439,3980] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.902,0.878,0.361]
select surf_pocket15, protein and id [2034,3242,2043,2041,2066,2067] 
set surface_color,  pcol15, surf_pocket15 
   

deselect

orient


hide everything
show cartoon

python
import glob

for f in glob.glob("../../../fpocket/8I91_one_chain_out/pockets/*.pdb"):
    cmd.load(f)
    
for f in glob.glob("../../../dogsidescorer/dogsitescorer_8I91_one_chain/residues/*.pdb"):
    cmd.load(f)
python end

run ../../show_spheres.py
run ../../../fpocket/show_spheres.py
run ../../../dogsidescorer/show_spheres.py

deselect
orient