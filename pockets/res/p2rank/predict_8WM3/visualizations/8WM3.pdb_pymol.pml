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

load "data/8WM3.pdb", protein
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

load "data/8WM3.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1854,3539,1846,3550,4043,3545,3549,3551,4042,3556,4039,4041,4071,4068,4072,4073,4074,4075,4076,4077,4063,4061,4067,4046,3540,3541,3503,4012,4014,4040,3560,3577,3579,4013,4049,4052,3557,4146,3543,4124,3552,4142,4145,4131,4134,4260,2842,3506,3507,3508,3505,3554,4109,4114,4117,4121,3553,2833,2834,4147,177,179,2837,211,1817,1818,4297,4316,4318,4345,4344,209,210,222,1815,1816] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.431,0.702]
select surf_pocket2, protein and id [7368,7370,7335,7337,7339,7671,7706,6737,7715,7716,7752,7717,7348,6718,7676,7673,7670,7675,6721,6765,7302,7307,7310,7311,6762,6805,6807,6849,7739] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.361,0.537,0.902]
select surf_pocket3, protein and id [18305,17307,17310,17326,17936,17937,17926,17928,17396,17463,18341,17464,18259,18295,18304,18306,17466,18328,18262,18265,18264,17353,17900,17896,17899,17352] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.278,0.404,0.702]
select surf_pocket4, protein and id [14351,14352,14354,14355,14398,14400,14363,14353,10976,10980,10985,14516,11015,14313,14314,14517,14264,11028,14397,11006,11007,10975,10977,12656,11008,11009,12639,14396,14406,14415,14426,12658,12662,14364,14435,14436,12652,12645,12650,14427] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.361,0.498,0.902]
select surf_pocket5, protein and id [12551,12565,11205,12541,12542,12563,12566,11076,11077,11206,12555,10991,10992,10994,12527,12529,12522,12526,12557,14234,14235,14237,14238,11106,11107,10954,11014,11094,14214,14206,10957] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.278,0.373,0.702]
select surf_pocket6, protein and id [396,3675,3922,3924,416,419,417,418,420,426,3762,3764,3757,3763,3765,3766,3715,3717,3722,3723,439,391,3927,387,388,3838,3934,3892,3896,386,2067,2056,2063,3725,3724,3780,3846,3852,3808,3809,3811,3837,2050,3807,3817] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.361,0.459,0.902]
select surf_pocket7, protein and id [3142,3149,3150,644,673,1948,1950,1928,3116,3118,3120,3140,3141,1961,1960,1962,3167,3121,3122,1908,1910,74,1920,1926,1963,1966,1967,95,96,116,118,107,86,91,117,1912,1916,1903,1914] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.278,0.341,0.702]
select surf_pocket8, protein and id [10673,10676,12712,12713,12683,12685,10675,12577,12579,12550,12576,10665,10666,10668,10670,10667,10669,12581,10663,10965,11002,11003,12552,12556,12558,10966,12509,12557] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.361,0.420,0.902]
select surf_pocket9, protein and id [425,426,3675,3676,3764,3755,3757,3758,3763,3704,3705,3706,423,518,3669,543,544,545,1977,455,505,517,3648] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.278,0.310,0.702]
select surf_pocket10, protein and id [3056,3060,3058,849,850,10414,819,10444,821,10443,10462,10471,1384,10441,3086,778,3082,1356,3109,3110,776,810,812,3084,1354,3111,1390,1389,1357,3089] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.361,0.380,0.902]
select surf_pocket11, protein and id [74,84,87,2124,76,77,78,1920,377,2094,2096,79,80,81,1987,1988,1989,1990,1992,376,1963,1966,1967,1969,413,414,86,1961,1960,1962,2123] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.278,0.278,0.702]
select surf_pocket12, protein and id [12435,14628,14629,14630,14631,14632,14665,14666,14932,14934,14634,14635,14660,14661,14663,14638,14596,14601,14199,14602,14603,14957,14698,12407,14652,14655,14657,14662,14664,14707,14708,14709,12398,12400,12406,12404,14128,14145,14149,14168,14933,14166,14164,14165,14170,14171,14175,14905,14713,14140,14134,14142,14143,12442,12443] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.380,0.361,0.902]
select surf_pocket13, protein and id [19407,19408,19439,17988,18205,17543,17990,19473,19474,18018,18013,18232,17510,18235,18222,18223,18225,18227,18228,18229,19368,19254] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.310,0.278,0.702]
select surf_pocket14, protein and id [11014,11015,14265,14237,14238,11106,11107,14353,11047,14344,14346,14347,11094,11132,11134,14293,14294,14303,14304,11133,14257,14259,14260,14264] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.420,0.361,0.902]
select surf_pocket15, protein and id [11242,11244,13952,13953,13793,13933,13761,13763,11240,13762,13764,11268,11269,13962,13939,13928,13932,13746,13914,13772,11930,11235,11238,11239,11241,11243] 
set surface_color,  pcol15, surf_pocket15 
set_color pcol16 = [0.341,0.278,0.702]
select surf_pocket16, protein and id [3617,3645,3646,517,3649,1968,1940,1952,1953,1974,1976,1977,505,518,616,617,594,1937,1938,402,403,365,401,425,1933,3625,1935] 
set surface_color,  pcol16, surf_pocket16 
set_color pcol17 = [0.459,0.361,0.902]
select surf_pocket17, protein and id [13732,13737,13738,13739,12549,12550,13733,10675,10696,11299,11300,10707,13705,13729,13730,10684,10685,10686,10680,13711,13707,13709,13710,12509,12515,12517,12557,12501,12503,12492,12537,12539,12499,12556] 
set surface_color,  pcol17, surf_pocket17 
set_color pcol18 = [0.373,0.278,0.702]
select surf_pocket18, protein and id [658,660,661,687,3526,662,663,665,4334,4336,4337,4338,4361,3524,3525,3527,664,666,3390,3392,4310,3409,3410,3388,3486,3488,3411,667,698,3520,3572,3559,3562,3566,3573,668,638,3581,3586] 
set surface_color,  pcol18, surf_pocket18 
set_color pcol19 = [0.498,0.361,0.902]
select surf_pocket19, protein and id [14735,14736,14739,14713,14720,14731,14127,14137,14140,14134,10799,10809,10811,10800,12442,12443,14128,12406,12404,12435,14632,13426,13431,14092,14094,14095,14096,14097,14129,14132,10777,10766,10768,13417,13418,13419,13420,13422,13423] 
set surface_color,  pcol19, surf_pocket19 
set_color pcol20 = [0.404,0.278,0.702]
select surf_pocket20, protein and id [10652,10646,12684,12581,12582,12610,12611,12612,12640,12643,12613,12681,12682,12683,12685,12680,12579,11003,12657,10619,10623,10624,12647,10621] 
set surface_color,  pcol20, surf_pocket20 
set_color pcol21 = [0.537,0.361,0.902]
select surf_pocket21, protein and id [21003,21032,21033,21051,21057,11438,11439,11399,11400,11401,13645,13672,13647,11408,11410,11365,11367,11911,21060,11946,13649] 
set surface_color,  pcol21, surf_pocket21 
set_color pcol22 = [0.431,0.278,0.702]
select surf_pocket22, protein and id [17996,17997,17999,18180,17995,18036,18119,18132,18133,17753,17756,17757,18037,17772,17776,17779,18061,18181,18182,18183,18184,18185,17967,17969,17998,18000,18194,17976,17978,17738,17742,17747] 
set surface_color,  pcol22, surf_pocket22 
set_color pcol23 = [0.576,0.361,0.902]
select surf_pocket23, protein and id [8321,8267,8268,9323,9300,8337,8340,9340,9342,9834,9837,9838,9844,9845,9324,8224,8346,8189,8191,8192,8193,8194,8195,8239,8354,8226] 
set surface_color,  pcol23, surf_pocket23 
set_color pcol24 = [0.463,0.278,0.702]
select surf_pocket24, protein and id [18926,18929,18935,20418,20423,20426,18910,18813,19912,19913,19929,19931,18815,20427,20433,20434,18856,18828,18857,19889,18780,18777,18778,18781,18782,18783,18946,18943,18944,18950] 
set surface_color,  pcol24, surf_pocket24 
set_color pcol25 = [0.616,0.361,0.902]
select surf_pocket25, protein and id [6153,6179,9039,9045,9044,8594,8951,8952] 
set surface_color,  pcol25, surf_pocket25 
set_color pcol26 = [0.494,0.278,0.702]
select surf_pocket26, protein and id [16255,16294,18821,16295,17133,17135,17136,17138,16252,17085,18846,18847,18848,18573,18893,17109,18988,18806,19017,18986,18987,18993,18995,18607,19014] 
set surface_color,  pcol26, surf_pocket26 
set_color pcol27 = [0.655,0.361,0.902]
select surf_pocket27, protein and id [19144,19146,19634,19183,16623,16742,16703,19540,19541,16704] 
set surface_color,  pcol27, surf_pocket27 
set_color pcol28 = [0.525,0.278,0.702]
select surf_pocket28, protein and id [5663,5666,5705,5706,8232,6496,8257,8258,8259,8304,6522,6546,6544,6520,8397,8399,8398,8406,8217,8018,8404,7982,7984,8425,8428] 
set surface_color,  pcol28, surf_pocket28 
set_color pcol29 = [0.694,0.361,0.902]
select surf_pocket29, protein and id [13779,12568,12570,12571,12592,13809,13753,13755,13777,13786,13784,11206,11213,11082,11083,11085,12544,12542,11072,11076,11069,11068,12533] 
set surface_color,  pcol29, surf_pocket29 
set_color pcol30 = [0.557,0.278,0.702]
select surf_pocket30, protein and id [1341,3350,1340,3371,680,3373,3174,3183,1398,3325,651,653,3343,3370,3157] 
set surface_color,  pcol30, surf_pocket30 
set_color pcol31 = [0.733,0.361,0.902]
select surf_pocket31, protein and id [309,4002,4003,340,3970,3976,3978,1863,1887,307,308,1861,1864,339,1896,1898,342,3982,3981,1842,1843,1845,3580,3602,4010,4040,3579,1870,3595,3599] 
set surface_color,  pcol31, surf_pocket31 
set_color pcol32 = [0.584,0.278,0.702]
select surf_pocket32, protein and id [1141,1142,1092,1138,1139,1140,890,884,887,888,10343,10348,10349,871,1094,830,832,856,857,859,10366,10371,10379,10383,10370,913,929,927,928,1083,1081] 
set surface_color,  pcol32, surf_pocket32 
set_color pcol33 = [0.773,0.361,0.902]
select surf_pocket33, protein and id [14154,14101,14148,14151,14155,14933,14156,14162,11227,14175,14926,14927,14923,14907,14951,11287,14161,11226,11249,11252,14107,14109] 
set surface_color,  pcol33, surf_pocket33 
set_color pcol34 = [0.616,0.278,0.702]
select surf_pocket34, protein and id [4904,4906,4602,4937,4938,5147,5156,7517,7518,7508,7510,7506,4666,4668,4670,4696,4697,4901,4903,7503,7512,7514] 
set surface_color,  pcol34, surf_pocket34 
set_color pcol35 = [0.812,0.361,0.902]
select surf_pocket35, protein and id [20384,20385,16266,18976,18974,20395,20412,20537,20542,20560,20568,20562,20563,20569,20381,20383,20410,16312,16268,16303,16309,16271,20574,16231,16233,20552,20555,20556,20557,16008,20547,18928,18949,16332] 
set surface_color,  pcol35, surf_pocket35 
set_color pcol36 = [0.647,0.278,0.702]
select surf_pocket36, protein and id [14807,14734,14742,14745,13426,13431,14095,14096,14097,13423,14059,14061,14735,14736,14731,11708,11710,11698,14050,14052] 
set surface_color,  pcol36, surf_pocket36 
set_color pcol37 = [0.851,0.361,0.902]
select surf_pocket37, protein and id [12420,12421,12422,12423,12424,12425,12426,14620,10899,14618,14589,14591,14584,10921,14562,14560,14563,14559,14592,10898,10890] 
set surface_color,  pcol37, surf_pocket37 
set_color pcol38 = [0.678,0.278,0.702]
select surf_pocket38, protein and id [1119,1121,3463,2842,3506,3507,3508,4146,4145,1109,2834,4218,2837,1171,3472,3470,4156,4160] 
set surface_color,  pcol38, surf_pocket38 
set_color pcol39 = [0.890,0.361,0.902]
select surf_pocket39, protein and id [9795,9792,9794,9811,9821,9823,9816,8339,9796,9826,5677,8335,9985,8357,8360,5723,5714,8387,5743,8385] 
set surface_color,  pcol39, surf_pocket39 
set_color pcol40 = [0.702,0.278,0.694]
select surf_pocket40, protein and id [7872,7873,7874,7875,6715,7839,7838,6714,6711,8746,7844,7848,7876,7676,7673,7675,6721,6722,7347,6718,6719,7690,7689] 
set surface_color,  pcol40, surf_pocket40 
set_color pcol41 = [0.902,0.361,0.871]
select surf_pocket41, protein and id [7543,7544,7187,7183,7448,7190,7407,7409,7411,7602,7605,7158,7164,7166,7167,7168,7406,7162,7591,7592,7593,7594,7595,7596,7530,7447] 
set surface_color,  pcol41, surf_pocket41 
set_color pcol42 = [0.702,0.278,0.663]
select surf_pocket42, protein and id [11518,11729,11730,11731,11447,11476,11477,11681,11683,11419,11421,11460,11479,11473,11502,11726,11727,20932,20938,11444] 
set surface_color,  pcol42, surf_pocket42 
set_color pcol43 = [0.902,0.361,0.831]
select surf_pocket43, protein and id [20722,20758,10169,9576,9577,9578,20200,20166,20165,20167,10133,9611] 
set surface_color,  pcol43, surf_pocket43 
set_color pcol44 = [0.702,0.278,0.631]
select surf_pocket44, protein and id [617,496,479,480,483,497,3166,3188,3190,1955,1982,3220,494,624,3192,3195,3196,3197] 
set surface_color,  pcol44, surf_pocket44 
set_color pcol45 = [0.902,0.361,0.792]
select surf_pocket45, protein and id [2022,2023,1998,2068,410,435,2094,413,414,2091,2054] 
set surface_color,  pcol45, surf_pocket45 
set_color pcol46 = [0.702,0.278,0.600]
select surf_pocket46, protein and id [64,2093,2095,2051,2054,34,2086,30,32,35,2014,2024,56,57,1993] 
set surface_color,  pcol46, surf_pocket46 
set_color pcol47 = [0.902,0.361,0.753]
select surf_pocket47, protein and id [10005,10007,10004,9328,9329,9365,9356,9362,8334,8325,6432,6434,5594,5596,5598,6429,9989,5606,9982,5635,8326] 
set surface_color,  pcol47, surf_pocket47 
set_color pcol48 = [0.702,0.278,0.569]
select surf_pocket48, protein and id [4669,4670,7194,4667,7189,7190,7200,7232,7234,7509,7510,4640,7531,7533,7534,7535,7477,7470,7468,7478,7530,7503,7203,4641,4643] 
set surface_color,  pcol48, surf_pocket48 
set_color pcol49 = [0.902,0.361,0.714]
select surf_pocket49, protein and id [11608,11609,11645,11646,13525,11636,11639,11640,11641,12886,11610,12906,12908,12909,13503,12916,11620,12946,11575,11577,11496,11506,11510,11574,11576,11578,11573] 
set surface_color,  pcol49, surf_pocket49 
set_color pcol50 = [0.702,0.278,0.541]
select surf_pocket50, protein and id [8259,8304,8305,8293,6522,6546,6558,6560,7951,6520,6591,6594] 
set surface_color,  pcol50, surf_pocket50 
set_color pcol51 = [0.902,0.361,0.675]
select surf_pocket51, protein and id [10683,12131,12767,12154,13657,10712,10713,12120] 
set surface_color,  pcol51, surf_pocket51 
set_color pcol52 = [0.702,0.278,0.510]
select surf_pocket52, protein and id [2314,2316,1653,1655,2287,2288,2944,2286,1649,2941,2914,2935,2936,2315,2317,2290,2294,2318,2320,2319] 
set surface_color,  pcol52, surf_pocket52 
set_color pcol53 = [0.902,0.361,0.635]
select surf_pocket53, protein and id [309,4000,4002,3974,3995,1829,1830,1832,1833,1834,4029,4031,1835,1837,310] 
set surface_color,  pcol53, surf_pocket53 
set_color pcol54 = [0.702,0.278,0.478]
select surf_pocket54, protein and id [12875,12876,12877,12903,12904,12905,12906,12907,12908,12909,13503,13524,13525,12886,12883,12879,12916,13530,13533,12238,12242] 
set surface_color,  pcol54, surf_pocket54 
set_color pcol55 = [0.902,0.361,0.596]
select surf_pocket55, protein and id [349,355,351,352,322,326,354,2108,325,3885,3886,3887,3888,3889,3890,350,356,359,3915,2075,2077,2074] 
set surface_color,  pcol55, surf_pocket55 
set_color pcol56 = [0.702,0.278,0.447]
select surf_pocket56, protein and id [18923,16183,16185,16187,17021,17023,19917,19918,19925,18914,20594,20571,20578,20589,20593,20596,16224] 
set surface_color,  pcol56, surf_pocket56 
set_color pcol57 = [0.902,0.361,0.557]
select surf_pocket57, protein and id [18848,18882,18893,17109,17110,18894,17180,18540,17149,17147,17135,17085] 
set surface_color,  pcol57, surf_pocket57 
set_color pcol58 = [0.702,0.278,0.416]
select surf_pocket58, protein and id [12432,14629,14631,12429,12434,14591,14599,14601,14603,12459,14189,14191,14169,14168] 
set surface_color,  pcol58, surf_pocket58 
set_color pcol59 = [0.902,0.361,0.518]
select surf_pocket59, protein and id [10940,10941,10943,12697,12666,14504,10911,10915,14479,14477,14478,10938,10939,10944,10945,14511,14513] 
set surface_color,  pcol59, surf_pocket59 
set_color pcol60 = [0.702,0.278,0.388]
select surf_pocket60, protein and id [12450,12453,12486,12488,14189,14190,12476,10898,10928,14592,14571,10929,14560,14558,14559,12429,12434,14591] 
set surface_color,  pcol60, surf_pocket60 
set_color pcol61 = [0.902,0.361,0.478]
select surf_pocket61, protein and id [15257,15492,15495,15526,15527,18092,18097,18106,15255,18099,15745,15736,18101] 
set surface_color,  pcol61, surf_pocket61 
set_color pcol62 = [0.702,0.278,0.357]
select surf_pocket62, protein and id [8875,8972,9004,8628,8656,8657,8658,8629,8630,8632,8849,8633,8635,8981] 
set surface_color,  pcol62, surf_pocket62 
set_color pcol63 = [0.902,0.361,0.439]
select surf_pocket63, protein and id [6921,7645,6942,7399,7401,6954,6955,7424,8884,7429,7433,7616,8850,8818,8819,8821,8822,8779] 
set surface_color,  pcol63, surf_pocket63 
set_color pcol64 = [0.702,0.278,0.325]
select surf_pocket64, protein and id [10691,10721,10723,11322,11324,11298,11300,11295,11296,11297,11323,11321,10695,10692,12499,14123,10733,10735] 
set surface_color,  pcol64, surf_pocket64 
set_color pcol65 = [0.902,0.361,0.400]
select surf_pocket65, protein and id [19224,19222,19568,19570,19560,19563,19564,19464,19466,18175] 
set surface_color,  pcol65, surf_pocket65 
set_color pcol66 = [0.702,0.278,0.294]
select surf_pocket66, protein and id [18547,19163,18529,18518,18217,18218,18219,19164,19192,17158,17171,17169,18521,19155,19120,19122,18193,19124] 
set surface_color,  pcol66, surf_pocket66 
set_color pcol67 = [0.902,0.361,0.361]
select surf_pocket67, protein and id [18463,18465,17307,17310,17936,17937,18499,18501,18490,18262,18265,18264,17903,17907,17899,17900] 
set surface_color,  pcol67, surf_pocket67 
set_color pcol68 = [0.702,0.294,0.278]
select surf_pocket68, protein and id [2327,2328,2295,2297,1050,2815,1035,4201,1020,1042,1043,1046,1070,1073] 
set surface_color,  pcol68, surf_pocket68 
set_color pcol69 = [0.902,0.400,0.361]
select surf_pocket69, protein and id [6041,5143,6053,8934,8938,6017,6019,6024,6021,8917,7553,8916,8914,8915,7526,8912,8927,5148,5113,5117,5114] 
set surface_color,  pcol69, surf_pocket69 
set_color pcol70 = [0.702,0.325,0.278]
select surf_pocket70, protein and id [1470,1475,1476,1506,50,72,75,74,55,78,1450,3089,3090,1505,1507,3113,3114,3088] 
set surface_color,  pcol70, surf_pocket70 
set_color pcol71 = [0.902,0.439,0.361]
select surf_pocket71, protein and id [13404,14790,14796,14797,14798,13377,13374,13397,13402,11624,11631,11635,11662,11659,12913,12914,12915,12916,12917,11639] 
set surface_color,  pcol71, surf_pocket71 
set_color pcol72 = [0.702,0.357,0.278]
select surf_pocket72, protein and id [123,3068,94,115,3100,1565,2178] 
set surface_color,  pcol72, surf_pocket72 
set_color pcol73 = [0.902,0.478,0.361]
select surf_pocket73, protein and id [16088,16114,16115,16113,16080,16116,17123,17144,17121,17122,17156,17158,17170,19016,19022,19035,19037,15954] 
set surface_color,  pcol73, surf_pocket73 
set_color pcol74 = [0.702,0.388,0.278]
select surf_pocket74, protein and id [652,653,654,655,3343,3344,3203,3204,649,3175,630,631,623,3173] 
set surface_color,  pcol74, surf_pocket74 
set_color pcol75 = [0.902,0.518,0.361]
select surf_pocket75, protein and id [1259,1290,1293,1291,1299,1294,1268,785,10387,10390,10400,10423,10421] 
set surface_color,  pcol75, surf_pocket75 
set_color pcol76 = [0.702,0.416,0.278]
select surf_pocket76, protein and id [19218,19247,19219,19221,19223,19438,19432,19433,19593,19425,19217,19252,19245,19246,19249,19254] 
set surface_color,  pcol76, surf_pocket76 
set_color pcol77 = [0.902,0.557,0.361]
select surf_pocket77, protein and id [20691,20723,20223,20224,20258,20701,20254,20255,20693,20694,20724,20725,20727,9487,20298,9488,9490] 
set surface_color,  pcol77, surf_pocket77 
set_color pcol78 = [0.702,0.447,0.278]
select surf_pocket78, protein and id [20144,18946,20145,20441,18949,18947,18948,20121,20187,20400,20415,20147,20186,20420] 
set surface_color,  pcol78, surf_pocket78 
set_color pcol79 = [0.902,0.596,0.361]
select surf_pocket79, protein and id [4310,3410,3486,3488,3515,3525,3527] 
set surface_color,  pcol79, surf_pocket79 
set_color pcol80 = [0.702,0.478,0.278]
select surf_pocket80, protein and id [18763,16424,18677,18702,18766,16453,16456,18717,18729,18730,18733,18737,16431] 
set surface_color,  pcol80, surf_pocket80 
set_color pcol81 = [0.902,0.635,0.361]
select surf_pocket81, protein and id [11938,11939,11921,11904,11902,11922,13967,13968,13936,13937,13943,13944,13947,13938] 
set surface_color,  pcol81, surf_pocket81 
set_color pcol82 = [0.702,0.510,0.278]
select surf_pocket82, protein and id [5985,5987,5170,5934,5909,5933,5171,5174,6017,5980,6015,6045,5143] 
set surface_color,  pcol82, surf_pocket82 
set_color pcol83 = [0.902,0.675,0.361]
select surf_pocket83, protein and id [6567,8433,8446,8448,8434,8436,8427,5491,5364,5365,6555] 
set surface_color,  pcol83, surf_pocket83 
set_color pcol84 = [0.702,0.541,0.278]
select surf_pocket84, protein and id [12790,12759,12758,12760,12788,12792,12130,12163] 
set surface_color,  pcol84, surf_pocket84 
set_color pcol85 = [0.902,0.714,0.361]
select surf_pocket85, protein and id [15257,15490,15492,15493,15495,15255,15285,15286,15464] 
set surface_color,  pcol85, surf_pocket85 
set_color pcol86 = [0.702,0.569,0.278]
select surf_pocket86, protein and id [6936,6935,8793,7731,7732,6873,6902,6903,6906,6877,7740,7729,7730,7733,8785,7709] 
set surface_color,  pcol86, surf_pocket86 
set_color pcol87 = [0.902,0.753,0.361]
select surf_pocket87, protein and id [14898,14104,14114] 
set surface_color,  pcol87, surf_pocket87 
set_color pcol88 = [0.702,0.600,0.278]
select surf_pocket88, protein and id [5842,5867,5834,5835,8177,8088,8112,8113,8128,8145] 
set surface_color,  pcol88, surf_pocket88 
set_color pcol89 = [0.902,0.792,0.361]
select surf_pocket89, protein and id [6219,7963,6247,6246,6248,7965] 
set surface_color,  pcol89, surf_pocket89 
set_color pcol90 = [0.702,0.631,0.278]
select surf_pocket90, protein and id [734,104,3076,125,127,130,3075,2860] 
set surface_color,  pcol90, surf_pocket90 
set_color pcol91 = [0.902,0.831,0.361]
select surf_pocket91, protein and id [19462,19490,19516,19562,18143,19497] 
set surface_color,  pcol91, surf_pocket91 
set_color pcol92 = [0.702,0.663,0.278]
select surf_pocket92, protein and id [1350,3379,3357,3358,1315,1313,1333] 
set surface_color,  pcol92, surf_pocket92 
set_color pcol93 = [0.902,0.871,0.361]
select surf_pocket93, protein and id [17466,18329,18320,18318,18319,17491,17492,17462,17525,18296,18298,19360,19373,17524,19374,18321] 
set surface_color,  pcol93, surf_pocket93 
set_color pcol94 = [0.702,0.694,0.278]
select surf_pocket94, protein and id [16845,16883,19867,19862,19866,19868,19869,19870,19871,19859,19856,18863] 
set surface_color,  pcol94, surf_pocket94 
set_color pcol95 = [0.890,0.902,0.361]
select surf_pocket95, protein and id [18066,18122,18123,18124,18064,18067,17789,17790,15232,17792,17801,17802] 
set surface_color,  pcol95, surf_pocket95 
set_color pcol96 = [0.678,0.702,0.278]
select surf_pocket96, protein and id [19737,19738,19779,19768,19770,18480] 
set surface_color,  pcol96, surf_pocket96 
set_color pcol97 = [0.851,0.902,0.361]
select surf_pocket97, protein and id [7629,8604,7660,7938,7940,8615,8613,7911,9114] 
set surface_color,  pcol97, surf_pocket97 
set_color pcol98 = [0.647,0.702,0.278]
select surf_pocket98, protein and id [17849,17641,17643,17715,15360,15324,17672,17673] 
set surface_color,  pcol98, surf_pocket98 
set_color pcol99 = [0.812,0.902,0.361]
select surf_pocket99, protein and id [7554,8873,8901,8908,8927,8973] 
set surface_color,  pcol99, surf_pocket99 
   

deselect

orient
