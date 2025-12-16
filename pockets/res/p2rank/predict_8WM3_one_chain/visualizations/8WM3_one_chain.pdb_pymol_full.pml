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

load "data/8WM3_one_chain.pdb", protein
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

load "data/8WM3_one_chain.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [3550,3552,3554,4260,3549,3551,3553,4297,4316,4318,3556,3557,3560,3577,3579,4345,4344,1815,1816,1817,1818,4043,4039,4041,1846,4012,4040,4042,4071,4061,4067,4068,4072,4073,4074,4075,4076,4077,4013,4014,4046,4049,4052,4063,3539,3540,3543,3503,3545,209,1853,3541,222,4124,4142,4131,4134,4121,4146,4145,210,211,4147,4109,4114,4117,2843,3506,3507,3508,3505,177,179,2837,2834,2833] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.380,0.702]
select surf_pocket2, protein and id [417,420,419,391,396,426,387,388,3838,3837,3809,3765,3766,3764,3811,3757,3763,3725,3762,3715,3717,3722,3723,3724,3780,3846,3852,3675,3922,3926,3934,3927,3892,3896,418,416,386,2067,2063,2050,2056,438,3808,3807,3818] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.361,0.408,0.902]
select surf_pocket3, protein and id [3121,3122,3118,3120,3140,3116,1961,107,96,74,86,91,95,116,117,1948,1950,1903,1926,1928,1960,1962,1963,1966,1967,1908,1910,118,1912,1916,1914,1920,3141,3142,3167,3149,3150,673,644] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.310,0.278,0.702]
select surf_pocket4, protein and id [505,425,517,518,545,3757,3758,426,3764,3676,3669,543,544,3706,3648,3763,3704,3705,3755,3675,455,423,1977] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.482,0.361,0.902]
select surf_pocket5, protein and id [2124,74,84,86,87,79,1990,1992,2093,2096,76,77,78,80,81,1961,1987,1988,1989,1920,376,377,414,413,2123,1960,1962,1963,1966,1967,1969] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.439,0.278,0.702]
select surf_pocket6, protein and id [403,505,425,517,518,3649,1933,3625,1938,1940,1937,3617,401,402,1935,365,616,3645,3646,594,1974,1976,1977,1952,1953,1968,617] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.651,0.361,0.902]
select surf_pocket7, protein and id [3485,3488,4310,4337,4336,4338,663,665,666,3559,3562,3566,3571,3573,638,4361,4334,3581,3586,687,3524,3525,3526,3527,660,661,662,664,3410,3411,3409,3388,3390,3392,667,668,698,3520,658] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.573,0.278,0.702]
select surf_pocket8, protein and id [1340,3371,3343,3370,1398,1341,3350,3325,3183,651,653,3372,3174,3156,680] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.820,0.361,0.902]
select surf_pocket9, protein and id [1842,1843,1845,3580,4010,4040,3602,3595,3599,3981,307,308,1864,4002,309,4003,3982,3976,339,340,342,3579,3978,3970,1871,1863,1896,1898,1887,1861] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.698]
select surf_pocket10, protein and id [4218,1119,1121,1109,1171,3472,4156,4160,2843,3506,3507,3508,3470,3462,2837,2834,4146,4145] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.361,0.812]
select surf_pocket11, protein and id [496,479,480,483,494,497,617,624,3197,3166,3188,3189,1955,1982,3192,3195,3196,3220] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.278,0.565]
select surf_pocket12, protein and id [2091,2093,2022,2024,2053,410,435,2068,414,413,1998] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.361,0.643]
select surf_pocket13, protein and id [30,32,34,35,56,57,1993,63,2094,2095,2086,2023,2051,2053,2014] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.278,0.435]
select surf_pocket14, protein and id [2315,2316,2319,2288,2914,2935,2936,2286,1649,1653,2290,2314,2317,1656,2318,2320,2294,2287,2943,2941] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.902,0.361,0.475]
select surf_pocket15, protein and id [1829,1830,1832,1834,1837,4000,4002,309,310,3974,1833,1835,4029,3995,4031] 
set surface_color,  pcol15, surf_pocket15 
set_color pcol16 = [0.702,0.278,0.302]
select surf_pocket16, protein and id [350,349,355,356,351,352,322,354,325,326,3889,2075,2076,3885,3886,3888,3887,3890,359,3915,2108,2074] 
set surface_color,  pcol16, surf_pocket16 
set_color pcol17 = [0.902,0.416,0.361]
select surf_pocket17, protein and id [1072,1042,1043,1046,1050,2297,2327,2328,1020,1035,4201,1070,2295,2815] 
set surface_color,  pcol17, surf_pocket17 
set_color pcol18 = [0.702,0.388,0.278]
select surf_pocket18, protein and id [3113,3114,3088,1449,3089,3090,72,1505,1506,1507,50,75,78,55,1475,1476,1470,74] 
set surface_color,  pcol18, surf_pocket18 
set_color pcol19 = [0.902,0.584,0.361]
select surf_pocket19, protein and id [3068,3100,1565,123,94,115,2177] 
set surface_color,  pcol19, surf_pocket19 
set_color pcol20 = [0.702,0.522,0.278]
select surf_pocket20, protein and id [3344,3204,649,652,653,654,655,3175,3173,623,3203,3343,630,631] 
set surface_color,  pcol20, surf_pocket20 
set_color pcol21 = [0.902,0.753,0.361]
select surf_pocket21, protein and id [3515,3485,3488,4310,3410,3525,3527] 
set surface_color,  pcol21, surf_pocket21 
set_color pcol22 = [0.702,0.651,0.278]
select surf_pocket22, protein and id [127,130,2860,3075,125,734,104,3076] 
set surface_color,  pcol22, surf_pocket22 
set_color pcol23 = [0.878,0.902,0.361]
select surf_pocket23, protein and id [1313,3379,1315,1350,3357,3358,1333] 
set surface_color,  pcol23, surf_pocket23 
   

deselect

orient



hide everything
show cartoon

python
import glob

for f in glob.glob("../../../fpocket/8WM3_one_chain_out/pockets/*.pdb"):
    cmd.load(f)
    
for f in glob.glob("../../../dogsidescorer/dogsitescorer_8WM3_one_chain/residues/*.pdb"):
    cmd.load(f)
python end

run ../../show_spheres.py
run ../../../fpocket/show_spheres.py
run ../../../dogsidescorer/show_spheres.py

deselect
orient