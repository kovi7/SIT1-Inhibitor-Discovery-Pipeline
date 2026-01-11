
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
        
        load "data/cluster_010.pdb", protein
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
 
        load "data/cluster_010.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1249,1240,1242,1243,1244,1246,105,104,1266,1268,1269,1267,2012,2015,2016,2018,2013,2001,2002,1998,1999,2000,1257,1984,1986,1234,123,110,116,117,120,1227,1228,1229,1230,1232,1237,1248,289,308,1271,309,1272,1286,1291,1287,1289,89,69,90,85,87,68,70,71,72,1239,1374,286,1371,288,109,1391,1350,1352,1353,1349,1376,1357,1351,1332,55,74,1306,1326,1354,1330,1333,1334,1336,327,125,126,127,129,303,2310,477,479,480,457,459,460,461,2290,476,478,496,498,499,513,458] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.341,0.702]
select surf_pocket2, protein and id [296,297,299,300,301,303,304,315,318,316,312,319,332,370,337,283,284,279,298,313,425,356,427,354,357,2330,1251,1252,1253,2325,443,369,371,372,373,390,2331,2343,2344,2345,2346,2360,2362,2363,2365,388,2508,2407,2409,2410,2368,2367,2385,2392,2394,2370,2491,424,375,410,1271,1259,1260,1273,1276,1246,1250,1248] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.424,0.361,0.902]
select surf_pocket3, protein and id [152,150,153,157,158,172,1446,1445,1448,1447,167,208,210,228,230,229,231,212,214,1412,1414,1416,1417,1431,209,196,194,198,1115,1449,1451,1111,1112,1114,1110,1108,1109,174,175,177,1410,1411,1390,1392,1393,1394,1396,1397,1219,247,249,128,127,129,130,1213,1214,1215,1200,1216,1217,1234,1220,1236,1237,1239,267,268,269,1374,1377,288,1391,1376] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.435,0.278,0.702]
select surf_pocket4, protein and id [943,941,942,922,923,924,925,926,99,1993,958,977,944,956,957,959,1266,1267,1281,1280,1282,1283,2012,928,104,2026,2028,2029,2043,2045,2048,903,904,905,909,2023,907,910,2006,2007,2008,2009,2011,2010,1988,1990,1991,945,946,37,39,929,1301,82,84,70,63,65,66,67,85,87,960,962,1286,1284,1287,887,889] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.698,0.361,0.902]
select surf_pocket5, protein and id [1444,1446,1440,1443,1442,1859,1861,1862,1447,1461,1875,1878,1047,1877,1879,1881,1896,1876,1033,1050,1441,1032,1926,1927,1944,1946,1924,136,138,137,1030,1011,1013,1014,1015,1940,1941,1943,1947,1948,1012,1842,1839,1841,1837] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.651,0.278,0.702]
select surf_pocket6, protein and id [1931,546,549,563,565,568,562,564,566,1951,603,1866,1864,1867,1883,1884,593,1911,1842,1847,1863,548,1844,1846,728,729,726,595,598,725,1929,1912,1932,1948,1881] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.824]
select surf_pocket7, protein and id [1961,1963,1964,1981,997,1966,1947,1012,119,114,115,978,1406,996,998,999,1000,983,1387,1002,95,1385,980,93,94,136,138,1426,132,137,1032,1944,1946,1424,1404,1407,1017,1011,1013,1014,1015,1427,1441] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.533]
select surf_pocket8, protein and id [1464,1466,1789,1791,1794,1465,1467,1485,1793,1480,174,175,177,178,1449,1451,1111,1112,1114,1093,191,193,194,1110,1091,1108,1109,1089,1092,1090,1446,1445,1448,1447,156,157,158,172,1804,1856,1857,1810,1808,1806,1814,1836] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.545]
select surf_pocket9, protein and id [1204,264,2542,263,265,2527,283,2296,2311,2312,2313,2315,2330,2541,2544,2545,2547,2528,2332,2333,2329,2331,2350,2564,2316,1221,1203,1205,1206,1207,1202,1219,242,1222,1224,1248,2562,244] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.318]
select surf_pocket10, protein and id [872,874,2155,2157,870,889,890,892,2038,2152,2153,2172,2151,2154,2139,483,484,503,869,2174,2175,2021,2024,909,2023,2004,2005] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.451,0.361]
select surf_pocket11, protein and id [1828,1839,1840,1841,1844,1846,1842,548,529,1825,1827,1951,514,527,530,531,533,513,142,124,137,1964,1967,1966,1947,1949,123,1861] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.459,0.278]
select surf_pocket12, protein and id [293,313,2427,2429,2444,2430,2449,2459,2466,2468,294,311,314,2410,1333,1336,327,1327,1338,1341] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.729,0.361]
select surf_pocket13, protein and id [731,508,732,750,751,752,754,756,834,2207,2209,1846,528,1827,507,509,511,525,526] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.675,0.278]
select surf_pocket14, protein and id [706,699,701,703,618,697,604,1869,609,1871] 
set surface_color,  pcol14, surf_pocket14 
   
        
        deselect
        
        orient
        