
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
        
        load "data/cluster_019.pdb", protein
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
 
        load "data/cluster_019.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1266,2015,2016,2013,2014,1286,90,104,2012,103,85,1984,1998,1999,2000,2001,1227,1228,1229,1230,1232,1234,1237,1239,1240,105,109,110,117,118,120,116,123,125,126,1371,87,89,68,70,71,72,1350,1352,1351,55,1287,1326,69,52,1370,1373,1374,1376,1357,1372,1391,1254,1255,1257,1268,1265,1267,2310,1249,1242,1244,1269,1271,1272,1291,1288,1289,288,286,1354,289,308,309,1306,327,1334,1336,475,476,478,2018,479,498,499,2002,2004,1986,2266,2271,459,457,460,461,2285,2289,2290,2292,2293,2295,2291] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.310,0.702]
select surf_pocket2, protein and id [299,316,318,314,319,332,298,2359,2362,2363,2365,2385,2409,425,423,426,427,357,370,2330,2325,2326,2328,2345,2343,2346,2360,369,372,371,373,390,424,375,2331,284,300,301,303,320,283,282,313,1253,1259,1260,443,356,1276,354,1248,1251,1246,1250] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.498,0.361,0.902]
select surf_pocket3, protein and id [2026,2029,29,922,923,925,926,928,941,943,944,945,946,924,929,904,909,910,99,82,84,85,962,1993,1995,1991,2006,2007,2008,2009,977,958,960,957,959,1990,1266,1286,2025,2028,1284,104,2011,2012,2010,63,64,65,1287,67,39,1301,30,37,70,1281,2045,2048,2042,2046,1267,1280,1282,1283,2043,887,889] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.525,0.278,0.702]
select surf_pocket4, protein and id [1215,1234,1236,1237,1239,109,127,128,130,1370,1373,1374,1376,1377,1357,1372,1391,1396,1390,1392,1393,1394,1371,267,268,269,1219,288,249,1216,1217,1220,228,229,230,231,232,215,1411,1412,1397,1410,1413,1416,1414,1197,1200,1214,167,150,152,153,1431,211,212,214,208,210,209,172] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.851,0.361,0.902]
select surf_pocket5, protein and id [2024,2038,2152,2172,2023,2151,2153,2154,2155,2043,2136,2138,2139,889,890,892,870,871,874,2157,498,484,500,503,2004,2005,483,481,868,2171,2174,2175,2006,2007,909] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.702,0.278,0.600]
select surf_pocket6, protein and id [603,1866,1881,1948,1929,1932,545,546,548,549,1951,563,566,1931,593,564,1911,1912,569,1842,1844,1846,1847,528,529,725,727,598,600,726,595,728,729,731,751,1886,1864,1867,1883,1884,1863] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.596]
select surf_pocket7, protein and id [1463,1464,1465,1466,1467,1468,1451,1447,1448,1449,1093,158,175,177,178,193,1095,1111,1112,1114,1794,1791,1793,1109,1110,1485,156,157,159,1446,143,1445,1836,1856,1810,1811,1813,1804,1789,1480] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.278,0.325]
select surf_pocket8, protein and id [134,137,119,121,131,132,1407,118,1981,113,114,115,996,997,998,1012,1014,1015,1017,999,1960,1961,1962,1963,1964,1944,1947,978,1000,1002,1385,1386,1387,1404,1406,94,983,1424,1426,1441,1966] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.478,0.361]
select surf_pocket9, protein and id [2545,2547,2313,2315,2311,2312,2330,2329,2316,2332,2333,2331,2527,2528,2526,2350,1221,1222,1205,1224,1248,267,1219,262,263,264,265,266,283,2562,2542,1203,1204,1206,1207] 
set surface_color,  pcol9, surf_pocket9 
set_color pcol10 = [0.702,0.510,0.278]
select surf_pocket10, protein and id [1030,1032,1033,1440,1441,1442,1443,1444,1896,1047,1961,1944,1946,1947,1943,1011,1012,1013,1015,1924,1926,1927,137,1881,1948,1839,1841,1842,1861,1862] 
set surface_color,  pcol10, surf_pocket10 
set_color pcol11 = [0.902,0.831,0.361]
select surf_pocket11, protein and id [229,215,1411,1397,1413,1416,1414,1417,1431,211,212,196,214,198,1115,1117,1119,208,210,1112,1114,158,172,174] 
set surface_color,  pcol11, surf_pocket11 
   
        
        deselect
        
        orient
        