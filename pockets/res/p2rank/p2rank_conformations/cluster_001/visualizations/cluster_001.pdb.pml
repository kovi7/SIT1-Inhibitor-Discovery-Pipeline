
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
        
        load "data/cluster_001.pdb", protein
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
 
        load "data/cluster_001.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [316,318,319,332,337,2350,296,298,2362,2363,2365,2385,2409,2330,2325,2326,2328,2345,425,426,427,357,370,424,2343,2346,2360,375,369,371,372,373,388,390,410,2331,284,286,297,300,303,299,301,315,313,283,281,1259,443,1260,356,1276,354,1248,1251,1246,1250,1271,1240,1244] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.349,0.702]
select surf_pocket2, protein and id [1371,87,89,1354,1350,1352,1353,1287,1288,1289,1306,68,70,71,72,67,69,1351,1330,1326,54,55,1373,1374,1376,1370,1372,1391,1271,1267,1269,1272,83,85,90,104,1266,2012,1286,1237,1239,1240,1242,103,105,106,109,286,287,288,289,303,308,1291,1333,1334,1336,327] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.404,0.361,0.902]
select surf_pocket3, protein and id [1286,2025,2026,2045,2046,1282,1283,1284,2028,2048,2063,29,2010,943,910,922,923,924,925,926,928,929,944,945,946,1267,83,84,85,104,82,99,962,1266,2012,2011,1995,2007,2009,1287,70,67,63,64,65,39,1301,30,2049,2042,2043,2044,909] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.416,0.278,0.702]
select surf_pocket4, protein and id [1373,1374,1375,1376,1377,1370,1372,1391,1394,1396,1390,1392,1393,1215,1216,1220,1234,1217,1219,127,129,130,132,109,110,112,1237,1239,267,288,230,249,228,229,231,234,1411,1397,1410,1412,1413,1414,1416,1431,1195,1214,167,128,150,152,153,1193,1196,1197,1200,1199,212,208,210,215,209,169,170,172,1180] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.663,0.361,0.902]
select surf_pocket5, protein and id [1225,1230,1240,1242,1243,1235,103,105,106,110,116,117,1257,1266,2013,2015,2016,2012,1998,2000,1999,2001,104,1226,1227,1229,2310,1249,1252,1253,1254,1255,476,478,479,461,2018,498,1986,2002,2271,458,457,459,460,2289,2290,2291,2292] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.616,0.278,0.702]
select surf_pocket6, protein and id [600,563,564,566,595,546,549,562,565,593,1929,1932,1931,1912,1842,1844,1846,548,1948,545,529,1951,727,751,1847,712,731,603,602,1860,1862,1863,1864,1865,1866,1867,1880,1881,1883,1884,1886,725,728,726,729,1946] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.878]
select surf_pocket7, protein and id [886,887,888,889,890,891,892,909,2021,2038,2041,2043,2023,2136,2138,464,481,483,2019,2005,1986,2004,518,2152,2151,2153,2154,2155,2157,2158,2139,2134,872,874,484,2172,503,868,870,867,869,500,501,1985,1988,1990] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.584]
select surf_pocket8, protein and id [121,132,137,1015,1017,1944,1945,1946,1011,1014,119,123,1962,1964,1967,1981,1960,1963,115,996,997,999,1947,1961,998,1012,114,978,1000,1406,983,138,1427,136,1426,142,1424,1441,1839,1840,1842,1841,533,1966,1949,531,1861] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.361,0.620]
select surf_pocket9, protein and id [1221,1222,1224,1248,1249,267,262,263,264,265,266,269,283,2312,2313,2315,2545,2547,2311,2330,2331,2527,2350,1218,1220,1219,1190,1202,1203,1204,1207,1209,1205,2543,2562,2544,2541,2542,2296] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.278,0.380]
select surf_pocket10, protein and id [1093,1464,1465,1466,1467,178,175,177,1445,1447,1448,1449,1451,1460,1463,156,158,1095,1791,1485,1793,1794,1109,1110,1446,157,159,1813,1836,1837,1804,1856,1857,1814,1806,1810] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.361,0.361]
select surf_pocket11, protein and id [1443,1444,1446,1440,1442,1030,1032,1047,1896,1926,1033,1441,1461,1050,1015,1924,1925,1927,1943,1944,1946,1011,1013,1014,1941,1947,1961,1012,1842,1876,1860,1862,1881,1859,1861] 
set surface_color,  pcol11, surf_pocket11 
set_color pcol12 = [0.702,0.380,0.278]
select surf_pocket12, protein and id [211,195,196,197,198,214,1115,1432,1112,1114,172,174,158,1445,1447,1448,1449,1451,175,177,1466,153,157,1446,1414,1416,1417,1431,1433] 
set surface_color,  pcol12, surf_pocket12 
set_color pcol13 = [0.902,0.620,0.361]
select surf_pocket13, protein and id [2464,2466,2468,2427,2429,2430,2459,2410,2487,2489,2490,2488,2508,296,298,2412,2408,2411,2491,2409,293,294,1338,1341,311,313,1333,1336,2458,1327,327,2444,2449,314,279,276] 
set surface_color,  pcol13, surf_pocket13 
set_color pcol14 = [0.702,0.584,0.278]
select surf_pocket14, protein and id [904,941,944,956,957,959,905,943,2011,1991,1993,1995,2006,2007,2009,1989,1990,99,962,977,958,960,84,82,887,889] 
set surface_color,  pcol14, surf_pocket14 
set_color pcol15 = [0.902,0.878,0.361]
select surf_pocket15, protein and id [105,110,116,117,118,120,123,1984,1230,1985,1999,2001,126,125,498,499,513,1986] 
set surface_color,  pcol15, surf_pocket15 
   
        
        deselect
        
        orient
        