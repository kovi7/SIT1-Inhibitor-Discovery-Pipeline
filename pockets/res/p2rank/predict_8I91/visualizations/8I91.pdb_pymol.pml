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

load "data/8I91.pdb", protein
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

load "data/8I91.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [6379,8009,8010,8011,9699,7974,10199,10200,7972,7973,10197,10198,10220,6304,9660,9661,9688,9692,9694,9696,9697,9698,9700,6305,9706,9707,9709,9711,9710,10474,10471,10276,10230,10232,10229,10231,10233,10234,10224,10225,10207,10209,10228,10476,10477,6345,10299,10304,10288,10291,10277,10281,9620,9664,9662,9663,9665,10303,10416,10417,6367,10305,10306,10307,6368,7975,7976,8994,9000,8990,6334,6336,8991,9735,9736,9737,10502,10170,10171,10208,10500,10501,10525,9767] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.424,0.702]
select surf_pocket2, protein and id [18660,20311,20338,20344,20347,20348,20349,20350,20356,20357,20359,20346,20360,20361,20926,21124,20385,20386,20387,21121,21126,21127,21150,21152,16954,16955,16995,18661,18659,18623,20848,20850,20874,20875,20878,20882,20884,20879,20880,20881,20883,20870,18622,20847,20849,20857,20859,20858,20956,20957,20949,20953,20941,20931,20938,20954,20955,21066,21067,16984,16986,17017,17018,17029,18624,18625,18626,20927,21151,20820,20821,20417,21175,20342,20310,20312,19650,19640,19641,19644,20270,20313,20314,20315] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.361,0.514,0.902]
select surf_pocket3, protein and id [19867,19898,19899,16628,18163,18164,18277,18161,18196,18197,18304,18276,19824,17617,19865,17619,19863,19891,16601,17583,17585,17628,17657,17618,16620,16572,16602,17656,19917,19918] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.278,0.376,0.702]
select surf_pocket4, protein and id [7654,9248,9249,9268,7626,7627,5978,7511,7513,7514,9267,7546,7547,9174,9213,9215,9217,5922,6967,6968,6969,6978,5951,5952,6933,6935,9241,7007,7006,5970] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.361,0.455,0.902]
select surf_pocket5, protein and id [13505,13470,13471,14032,12866,12869,12873,12876,12877,12878,12879,12880,13998,14058,14059,14070,13814,14034,14036,13833,13834,13836,13841,13848,13999,13847,13964,13965,13808,13810,13812,13816,13817,14031,14033,14035,13997,14030,13996,14002,14006,14069,14068,14900,14908,14911,14912,13968,14904,13476,14061,13472,13473,14060] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.278,0.329,0.702]
select surf_pocket6, protein and id [3380,3382,3384,2227,2229,2821,3381,3383,3385,3386,3183,3186,3197,3198,4254,4250,4258,4261,4262,2219,2223,2226,3409,3346,3347,3348,3349,3352,3356,2228,2230,3314,3315,3318,2216,3420,3418,3419,3160,3158,3162,3164,3166,3167,3184,3191,3410,3411,3408,2822,2823,2855,2820,2826] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.361,0.392,0.902]
select surf_pocket7, protein and id [7606,7633,7634,6207,8150,6135,6136,7582,6227,9273,6228,6206,6229,6232,9291,9297,7585,9319] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.278,0.282,0.702]
select surf_pocket8, protein and id [18256,18283,18284,16877,16878,16856,16857,19923,19941,19969,18800,19947,16786,16785,18232,18235,16879,16882] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.388,0.361,0.902]
select surf_pocket9, protein and id [14346,14347,14349,14350,14351,14341,14382,14479,14424,14425,14426,15482,14524,14527,15996,16002,16003,15458,14397,15451,14501,14504,14512,14495,14498,15498,15500,15992,15995] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.325,0.278,0.702]
select surf_pocket10, protein and id [3732,3829,3774,3775,3776,3747,3845,3848,4848,4850,4801,4832,5342,5345,5346,5352,5353,4808,3696,3697,3699,3700,3701,3691,3862,3851,3854,3874,3877] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.447,0.361,0.902]
select surf_pocket11, protein and id [5304,5300,5301,5302,5303,3893,3895,3867,5314,5456,5466,5331,5324,5329,3847,5334,1230,1190,1222,1184,1221,1251,5471,5488,5491,5492,1182] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.373,0.278,0.702]
select surf_pocket12, protein and id [8994,9001,9000,8991,10306,7330,9620,9665,10302,10303,7277,7276,7278,10374,10313,10310,9036] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.510,0.361,0.902]
select surf_pocket13, protein and id [15950,15951,15952,15953,15954,15964,16116,15981,16106,14497,14517,14545,14543,15974,15979,15984,11834,11840,11832,16141,16142,16138,11901,11871,11872,11880,16121] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.420,0.278,0.702]
select surf_pocket14, protein and id [19650,19651,19641,19644,20270,20315,17927,17928,21024,17926,20963,17980,20952,20960,19686,20956,20953] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.569,0.361,0.902]
select surf_pocket15, protein and id [14372,14375,14562,14389,14416,14417,11863,11864,14555,14556,14557,11821,11824,12654,12707,14142,14583,14586,12704,14140,12702] 
set surface_color,  pcol15, surf_pocket15 
set_color pcol16 = [0.467,0.278,0.702]
select surf_pocket16, protein and id [3722,3725,3912,1213,1214,3905,3906,3907,1171,1174,3739,2004,3766,3767,2052,2054,3490,3492,2057,3933,3936] 
set surface_color,  pcol16, surf_pocket16 
set_color pcol17 = [0.631,0.361,0.902]
select surf_pocket17, protein and id [16165,15520,15484,15486,15512,15514,12587,15487,12581,14483,16146,16162,16163,16140,16147,16148,12592,11754,11756,12590,11793,16145] 
set surface_color,  pcol17, surf_pocket17 
set_color pcol18 = [0.514,0.278,0.702]
select surf_pocket18, protein and id [5515,3833,4834,4836,4837,4864,1937,1931,5490,5496,5497,5512,5513,4862,4870,1143,1104,1106,1940,1942,5495,5498] 
set surface_color,  pcol18, surf_pocket18 
set_color pcol19 = [0.690,0.361,0.902]
select surf_pocket19, protein and id [13702,13701,13703,13345,13348,13749,13605,13750,13751,13752,13753,13754,13567,13569,13760,13606,13341,13763,13325,13688] 
set surface_color,  pcol19, surf_pocket19 
set_color pcol20 = [0.561,0.278,0.702]
select surf_pocket20, protein and id [2955,3051,3052,3104,2956,2691,2695,2698,3053,3038,2917,2919,3113,3100,3101,3102,3103,3099,3110,2675] 
set surface_color,  pcol20, surf_pocket20 
set_color pcol21 = [0.753,0.361,0.902]
select surf_pocket21, protein and id [895,913,975,1231,1226,897,898,11563,11598,11599,11625,1227,1228,1229,948,949,11547,11876,11545,11881,11548,11877,11878,11879] 
set surface_color,  pcol21, surf_pocket21 
set_color pcol22 = [0.608,0.278,0.702]
select surf_pocket22, protein and id [6458,6466,10129,10130,10131,10157,10159,10152,7994,7992,10186] 
set surface_color,  pcol22, surf_pocket22 
set_color pcol23 = [0.812,0.361,0.902]
select surf_pocket23, protein and id [18642,18644,20809,20836,17116,20780,20779,20781,20807,20802,17108] 
set surface_color,  pcol23, surf_pocket23 
set_color pcol24 = [0.655,0.278,0.702]
select surf_pocket24, protein and id [6867,6868,9305,9306,9307,8065,8067,8107,6831,8060,9277,6238,8105,6237,8083,6252,6253,6254,9279,6264,8071,8069,6231] 
set surface_color,  pcol24, surf_pocket24 
set_color pcol25 = [0.875,0.361,0.902]
select surf_pocket25, protein and id [16914,17481,17517,17518,19929,18710,18715,18717,16902,16903,16904,16881,18721,16887,16888,18733,19955,19956,19957,18755,18757,18719,19927] 
set surface_color,  pcol25, surf_pocket25 
set_color pcol26 = [0.702,0.278,0.698]
select surf_pocket26, protein and id [8472,8473,8475,8477,8476,8474,8445,8444,9066,9100,9101,9092,9093,7204,7207,7208,8484,8454,9071,8514] 
set surface_color,  pcol26, surf_pocket26 
set_color pcol27 = [0.902,0.361,0.867]
select surf_pocket27, protein and id [19164,19124,19126,17854,19123,19125,19122,19127,19134,19094,19095,19750,19751,19716,19742,19743,17857,19721,17858,19104] 
set surface_color,  pcol27, surf_pocket27 
set_color pcol28 = [0.702,0.278,0.651]
select surf_pocket28, protein and id [3466,3437,4038,4082,4074,4111,2076,2088,2090,3138,3136,3137,3465,3440,3448,4039,4041,2077] 
set surface_color,  pcol28, surf_pocket28 
set_color pcol29 = [0.902,0.361,0.804]
select surf_pocket29, protein and id [12726,14689,14691,14115,12740,14116,12738,14087,14090,14732,14761,13788,14098,14688,14724,13786,13787] 
set surface_color,  pcol29, surf_pocket29 
set_color pcol30 = [0.702,0.278,0.604]
select surf_pocket30, protein and id [9566,9567,9568,9644,9643,9682,9684,9645,10466,10467,9549,6844,6845,9548,6821,6823,10487,10495] 
set surface_color,  pcol30, surf_pocket30 
set_color pcol31 = [0.902,0.361,0.745]
select surf_pocket31, protein and id [20332,20334,21116,21117,17471,17473,21145,20293,20294,20295,21137,20198,20199,17494,17495,20216,20217,20218] 
set surface_color,  pcol31, surf_pocket31 
set_color pcol32 = [0.702,0.278,0.557]
select surf_pocket32, protein and id [14518,14533,14534,14515,14516,14517,15987,15713,15714,15716,16011,15755,15984,15988,15990,15989,15687,15688,15689,15691,15948,15947,15723,15756,5166,5273] 
set surface_color,  pcol32, surf_pocket32 
set_color pcol33 = [0.902,0.361,0.682]
select surf_pocket33, protein and id [5063,5064,5066,5338,5340,5339,5361,5037,5038,5039,5041,5297,5105,5106,5073,15816,3865,3866,3868,3884,3883,3867,5298,15923,5334,5337] 
set surface_color,  pcol33, surf_pocket33 
set_color pcol34 = [0.702,0.278,0.510]
select surf_pocket34, protein and id [16296,4995,5058,15823,15824,15827,15867,16292,15792,15793,16266,16269,16270,16260,16262,16293,16294,5697,4998,16287] 
set surface_color,  pcol34, surf_pocket34 
set_color pcol35 = [0.902,0.361,0.624]
select surf_pocket35, protein and id [15645,5173,5174,5177,5217,5646,15708,5616,5619,5620,5610,5612,5643,5644,5142,5143,5642,15648,5637] 
set surface_color,  pcol35, surf_pocket35 
set_color pcol36 = [0.702,0.278,0.463]
select surf_pocket36, protein and id [13344,13347,13348,13358,13361,10827,10825,13664,13666,10798,13691,13693,10801,13636] 
set surface_color,  pcol36, surf_pocket36 
set_color pcol37 = [0.902,0.361,0.561]
select surf_pocket37, protein and id [2694,2708,2711,148,175,177,3014,3016,3041,3043,151,2697,2698,2986] 
set surface_color,  pcol37, surf_pocket37 
set_color pcol38 = [0.702,0.278,0.416]
select surf_pocket38, protein and id [16908,16909,16943,16945,16953,17504,16915,17515,17517,18715,18717] 
set surface_color,  pcol38, surf_pocket38 
set_color pcol39 = [0.902,0.361,0.502]
select surf_pocket39, protein and id [6295,6854,6258,6259,6265,6293,6303,6865,6867,8065,8067] 
set surface_color,  pcol39, surf_pocket39 
set_color pcol40 = [0.702,0.278,0.365]
select surf_pocket40, protein and id [20618,18882,17193,17195,18870,18874,20617,17226,17223,18884,17246,20586,20587,20588,20644,17245] 
set surface_color,  pcol40, surf_pocket40 
set_color pcol41 = [0.902,0.361,0.439]
select surf_pocket41, protein and id [9967,9994,9936,9938,6595,6596,9937,8220,8224,6573,6576,6543,6545,8234,9968,8232] 
set surface_color,  pcol41, surf_pocket41 
set_color pcol42 = [0.702,0.278,0.318]
select surf_pocket42, protein and id [1525,1527,651,1549,625,4422,4423,4425,4420,621,656,3061,1529,1532,4435] 
set surface_color,  pcol42, surf_pocket42 
set_color pcol43 = [0.902,0.361,0.380]
select surf_pocket43, protein and id [11271,11301,12175,11306,12177,12179,12182,12199,13711,15075,15072,15073,11275,15070,15085] 
set surface_color,  pcol43, surf_pocket43 
set_color pcol44 = [0.702,0.286,0.278]
select surf_pocket44, protein and id [16327,15769,5085,5086,5677,5119,15735,15736] 
set surface_color,  pcol44, surf_pocket44 
set_color pcol45 = [0.902,0.400,0.361]
select surf_pocket45, protein and id [176,414,445,3017,3018,3053,177,178,3016,411,3038,3011,446] 
set surface_color,  pcol45, surf_pocket45 
set_color pcol46 = [0.702,0.333,0.278]
select surf_pocket46, protein and id [11095,11064,13667,13668,10827,10828,13666,10826,11061,11096,13703,13661,13688] 
set surface_color,  pcol46, surf_pocket46 
set_color pcol47 = [0.902,0.463,0.361]
select surf_pocket47, protein and id [16655,20158,20159,20162,20163,20164,18177,18179,18181,20134,20136,20156,18121,20185,18140,18157,20154] 
set surface_color,  pcol47, surf_pocket47 
set_color pcol48 = [0.702,0.384,0.278]
select surf_pocket48, protein and id [7507,9513,9514,7490,9535,9506,9504,9508,9509,9512,9484,9486,7527,7529,7531,6005,7471] 
set surface_color,  pcol48, surf_pocket48 
set_color pcol49 = [0.902,0.522,0.361]
select surf_pocket49, protein and id [6560,6563,6751,9806,6671,6641,6644,6773,6774,8110,8133,6643,8131,6582] 
set surface_color,  pcol49, surf_pocket49 
set_color pcol50 = [0.702,0.431,0.278]
select surf_pocket50, protein and id [17232,20456,17321,17401,17213,17423,17210,18760,18781,18783,17294,17424,17291,17293] 
set surface_color,  pcol50, surf_pocket50 
set_color pcol51 = [0.902,0.584,0.361]
select surf_pocket51, protein and id [15995,16068,16069,16070,15506,15496,15498,15500,16002,16003,15482] 
set surface_color,  pcol51, surf_pocket51 
set_color pcol52 = [0.702,0.478,0.278]
select surf_pocket52, protein and id [5345,5419,5420,5352,5353,5418,4856,4848,4850,4846,4832] 
set surface_color,  pcol52, surf_pocket52 
set_color pcol53 = [0.902,0.643,0.361]
select surf_pocket53, protein and id [1392,1505,1503,1493,1495,3982,1367,3986,1471] 
set surface_color,  pcol53, surf_pocket53 
set_color pcol54 = [0.702,0.525,0.278]
select surf_pocket54, protein and id [12017,12042,12121,12143,12145,12155,14632,14636,12153] 
set surface_color,  pcol54, surf_pocket54 
set_color pcol55 = [0.902,0.706,0.361]
select surf_pocket55, protein and id [17460,17462,20148,20170,20171,20146,17458,19982,20151,20010,20011,20012,17456,17457,17430] 
set surface_color,  pcol55, surf_pocket55 
set_color pcol56 = [0.702,0.573,0.278]
select surf_pocket56, protein and id [6806,6807,6808,6810,6780,9496,9501,9332,9521,6812,9520,9498,9361,9360,9362] 
set surface_color,  pcol56, surf_pocket56 
set_color pcol57 = [0.902,0.765,0.361]
select surf_pocket57, protein and id [3682,3636,3620,3621,3613,3648,3649,3652,3653,3654,3685,1342,3596,1375,1350] 
set surface_color,  pcol57, surf_pocket57 
set_color pcol58 = [0.702,0.620,0.278]
select surf_pocket58, protein and id [14286,14271,14263,14270,14298,14299,14302,14303,14304,14332,12025,14246,11992,12000,14335] 
set surface_color,  pcol58, surf_pocket58 
set_color pcol59 = [0.902,0.827,0.361]
select surf_pocket59, protein and id [9912,9914,9938,10001,6544,10084,10085,6576] 
set surface_color,  pcol59, surf_pocket59 
set_color pcol60 = [0.702,0.667,0.278]
select surf_pocket60, protein and id [1133,1077,2032,2127,2115,1087,1918,1919,2152] 
set surface_color,  pcol60, surf_pocket60 
set_color pcol61 = [0.902,0.886,0.361]
select surf_pocket61, protein and id [11783,12682,12568,12569,11737,12802,12777,12765,11727] 
set surface_color,  pcol61, surf_pocket61 
set_color pcol62 = [0.686,0.702,0.278]
select surf_pocket62, protein and id [20651,20562,20734,20735,17226,17194,20564,20588] 
set surface_color,  pcol62, surf_pocket62 
set_color pcol63 = [0.851,0.902,0.361]
select surf_pocket63, protein and id [9346,8139,8171,8172,8146,8148] 
set surface_color,  pcol63, surf_pocket63 
set_color pcol64 = [0.639,0.702,0.278]
select surf_pocket64, protein and id [18821,18796,18798,19996,18822,18789] 
set surface_color,  pcol64, surf_pocket64 
   

deselect

orient
