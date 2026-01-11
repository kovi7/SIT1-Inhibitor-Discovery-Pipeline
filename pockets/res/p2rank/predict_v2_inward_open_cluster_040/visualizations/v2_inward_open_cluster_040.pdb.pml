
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
        
        load "data/cluster_040.pdb", protein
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
 
        load "data/cluster_040.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1052,105,109,1208,1209,1211,1212,1033,1031,1048,1084,102,103,104,1058,1087,1104,89,90,70,55,1103,1105,1106,69,1060,1229,1215,1232,1234,1032,153,167,152,166,169,172,1191,1192,1195,1214,1194,267,1035,1037,1038,268,228,229,230,231,232,247,249,1168,1170,1189,1171,1172,1057,269,288,286,289,1089,1090,1107,1109,308,309,1152,1169,1154,327,1124,1130,1144,210,196,208,209,215,211,212,214,195,1018,1015,1017,1815,1817,1818,1833,1836] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.416,0.278,0.702]
select surf_pocket2, protein and id [281,283,2163,298,2164,2180,2183,296,299,2177,2179,2181,315,316,318,388,390,313,332,2228,2182,2185,2186,2188,2184,2203,2210,2225,2227,2326,1070,356,1064,1069,1068,355,357,370,371,372,1094,1089,300,301,303,337,1066,284,1077,1078,2161,411,423,424,426,427,375,373,410,2146,2148,425,2144,2178,1071,429] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.878]
select surf_pocket3, protein and id [311,313,2228,2247,2245,2246,2248,2267,2262,279,292,293,295,294,1156,1157,1159,296,2284,2286,2277,2306,1151,1154,1145,327,1135,314] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.278,0.380]
select surf_pocket4, protein and id [1057,269,285,288,1066,286,289,1089,303,1064,1068,1058] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.902,0.620,0.361]
select surf_pocket5, protein and id [137,1781,1782,1785,1799,121,123,142,1264,138,1244,1245,1657,1659,1784,1656,1653,1654] 
set surface_color,  pcol5, surf_pocket5 
   
        
        deselect
        
        orient
        