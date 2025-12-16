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

load "data/SIT1_Model_OO.pdb", protein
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

load "data/SIT1_Model_OO.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [2931,2948,2951,2961,2962,3166,3126,3128,2985,3016,1679,1680,1681,1682,3010,3042,1707,1738,3043,2933,852,215,216,858,3163,3167,3190,3159,1657,3191,1622,1634,824,825,217,218,205,257,258,206,2299,2326,208,2319,2296,1656,2298,255,260,261,185,1633,1635,226,2943,2947,2946,2942,2986,2988,2984,2987,2374,2351,2376,2378,1714,1716,2928,2929,2930,2939,2375] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.373,0.702]
select surf_pocket2, protein and id [478,479,4016,4019,2164,3991,3879,3842,3872,3907,3908,2165,472,486,487,4013,4014,4015,4017,4018,3845,3846,3847,3843,3844,3841,3812,3850,3763,3764,3769,3848,3849,3768,3813,3816,4025,3856,3858,3987,3857,3989,3986,4011,4012,3772,3773,2159,3902,3901,509,510,536,526,527] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.361,0.380,0.902]
select surf_pocket3, protein and id [3593,3596,3598,3599,4207,4213,4211,3595,4196,3623,3628,3630,3631,3632,3633,3634,3655,3658,3554,1264,3563,1210,4221,4184,4191,3662,3671,4133,4131,4154,4157,228,3625,239,267,269,270,3656,274,280,281,284,277,279,2918,2925,2932,2934,2922,2923,2927,1198,1212,275,307,1945,1936,1937,1939,1942,1943,1944,1961,1962,1907,1908,4153] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.337,0.278,0.702]
select surf_pocket4, protein and id [3573,3502,3571,3577,3578,3479,3501,3500,779,3481,3483,3603,3606,3640,3641,3642,756,757,4428,4426,1291,3607,4399,4400,4401,4378,4381,4421,4403,3512,3513,778,3612,3614] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.533,0.361,0.902]
select surf_pocket5, protein and id [424,433,4062,4064,4065,423,1920,1921,1922,1923,1924,1925,1927,1928,392,4046,4070,4071,4061,4067,4072,4092,4091,4094,3693,3714,3715,1986,4073,3746,3747,1955,1954,1919,399,401,432,3723,4103,4093,4088,4087,3692] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.490,0.278,0.702]
select surf_pocket6, protein and id [1519,2080,2105,70,1510,1501,1511,1513,1514,2104,2106,48,49,166,2083,3226,3230,3231,2082,2084,1539,1540,1541,3229,140,141,1537,1538,161,3253,2073,3273,3276,3279,3281,30,39,40,3274,3388,571,572,573,570,565,568,3301,3302,3303,3305,579,3309,3311,3310] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.725,0.361,0.902]
select surf_pocket7, protein and id [3265,3434,3432,3435,3441,3415,3263,3264,770,3463,742,3461,771,3217,3246,1432,3248,1488,3271,1485,3220] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.643,0.278,0.702]
select surf_pocket8, protein and id [501,502,2086,2089,505,117,118,2115,2155,2157,2183,2185,2149,2182,530,2145,2159,2060,146,147,2215,120,125] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.878]
select surf_pocket9, protein and id [1447,833,3183,1448,3200,3202,3151,1587,1589,864,865,1414,863,903,914,3173,3174,3175,3149,1596,1560,1558,1585,1561,1477,1480,1481,3203,3201,1455] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.608]
select surf_pocket10, protein and id [633,634,642,635,3760,3733,3730,3732,684,606,609,685,595,600,632,3800,3849,3802,3803,3766,596,515,516,549,608,496,2067,497,517,668,669] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.361,0.682]
select surf_pocket11, protein and id [608,496,2067,575,2044,2066,2043,2028,2029,2030,2061,2021,2057,707,708,607,576,3287] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.278,0.455]
select surf_pocket12, protein and id [875,877,879,876,878,1238,1240,845,846,850,851,1200,892,818,3506,1366,1369,3515,3517,1248,3547,1244,1370,1237,1340,3524] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.361,0.490]
select surf_pocket13, protein and id [348,350,2281,2283,1808,1809,1810,1813,1814,1815,1820,1821,1822,1823,1824,326,2305,2312] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.278,0.306]
select surf_pocket14, protein and id [722,3677,4448,4453,753,4425,4429,4436,4446,724,727,729,701,3676,702,3648,3650,3638,751,752] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.902,0.424,0.361]
select surf_pocket15, protein and id [879,882,1359,1389,1363,908,909,910,911,923,924,921,1383,913,912,914,1357,1360] 
set surface_color,  pcol15, surf_pocket15 
set_color pcol16 = [0.702,0.408,0.278]
select surf_pocket16, protein and id [373,375,384,2250,351,348,350,2283,2249,2276,2277,2280,2274,2247] 
set surface_color,  pcol16, surf_pocket16 
set_color pcol17 = [0.902,0.620,0.361]
select surf_pocket17, protein and id [714,3456,715,3264,3266,3296,3295,3433,3435,740,741,742,744] 
set surface_color,  pcol17, surf_pocket17 
set_color pcol18 = [0.702,0.557,0.278]
select surf_pocket18, protein and id [1872,307,308,310,312,1905,1942,1944,341,339,1907,1912,1915] 
set surface_color,  pcol18, surf_pocket18 
set_color pcol19 = [0.902,0.812,0.361]
select surf_pocket19, protein and id [2059,147,468,2214,2011] 
set surface_color,  pcol19, surf_pocket19 
set_color pcol20 = [0.690,0.702,0.278]
select surf_pocket20, protein and id [2028,2029,496,2024,3715,1990,3738,3739] 
set surface_color,  pcol20, surf_pocket20 
   

deselect

orient



hide everything
show cartoon

python
import glob

for f in glob.glob("../../../fpocket/SIT1_Model_OO_out/pockets/*.pdb"):
    cmd.load(f)
    
for f in glob.glob("../../../dogsidescorer/dogsitescorer_SIT1_Model_OO/residues/*.pdb"):
    cmd.load(f)
python end

run ../../show_spheres.py
run ../../../fpocket/show_spheres.py
run ../../../dogsidescorer/show_spheres.py

deselect
orient