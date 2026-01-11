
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
        
        load "data/cluster_020.pdb", protein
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
 
        load "data/cluster_020.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [150,152,1229,1230,1212,1214,1215,1231,1232,1234,1210,1211,229,230,247,249,127,128,132,1050,1052,1054,1057,1192,1195,1209,1194,267,268,110,208,210,212,211,172,1249,214,153,167,1013,1032,169,1011,1015,1017,1018,995,997,209,149,1030,1047,1031,1033,1049,126,1034,1035,1037,1038] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.278,0.278,0.702]
select surf_pocket2, protein and id [1172,1174,1168,1169,1170,1171,1145,1152,1154,1144,1130,288,289,308,309,311,1109,327,69,1105,1124,1110,1089,1086,1087,1090,1104,1103,1106,1107,1058,87,89,90,1189,72,75,74,1191,109,1055,1057] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.576,0.361,0.902]
select surf_pocket3, protein and id [505,484,503,1823,1839,1841,1861,1954,1956,469,482,483,485,486,1842,1856,506,508,1989,1991,1993,1990,1992,1969,1971,1972,1973,1976,1970,1957,2009,2010,1996,2008,854,853,855,1995,872,874,1975,856,888,889,890,891,892,909,502,1822] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.616,0.278,0.702]
select surf_pocket4, protein and id [598,603,600,605,546,549,563,562,564,595,548,1664,729,725,728,712,726,1660,1662,1665,1681,1682,1684,1685,1764,1766,1769,1699,1730,1747,1749,593,1701,1702,1704,1750,566,751,727] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.902,0.361,0.792]
select surf_pocket5, protein and id [296,292,293,2306,1157,1159,2245,2247,2267,2248,2262,313,2277,2283,2284,2286,2228,2230,2305,2307,2308,2309,1145,1154,1135,1156,309,311,327,294] 
set surface_color,  pcol5, surf_pocket5 
set_color pcol6 = [0.702,0.278,0.447]
select surf_pocket6, protein and id [2359,2360,2362,264,2346,2345,2343,1023,1037,283,1003,1020,1022,244,2361,2131,2133,2363,2365,2148,2380,258,260,262,265,242] 
set surface_color,  pcol6, surf_pocket6 
set_color pcol7 = [0.902,0.361,0.361]
select surf_pocket7, protein and id [2169,2185,2186,2188,2182,2184,2210,2212,2324,2326,2328,2329,2331,2166,2168,2183,318,277,296,298,279,299,2213,2227,2229,2312,2307,2309,281] 
set surface_color,  pcol7, surf_pocket7 
set_color pcol8 = [0.702,0.447,0.278]
select surf_pocket8, protein and id [264,2346,2345,2166,2168,2324,2327,2344,283,1066,1042,2148,2149,2165,298,281,284,262,265] 
set surface_color,  pcol8, surf_pocket8 
set_color pcol9 = [0.902,0.792,0.361]
select surf_pocket9, protein and id [2183,2203,316,318,370,337,303,301,373,369,371,372,390,304,300] 
set surface_color,  pcol9, surf_pocket9 
   
        
        deselect
        
        orient
        