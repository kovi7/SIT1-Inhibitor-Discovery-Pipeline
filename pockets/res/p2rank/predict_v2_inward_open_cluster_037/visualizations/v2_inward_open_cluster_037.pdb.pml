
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
        
        load "data/cluster_037.pdb", protein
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
 
        load "data/cluster_037.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [83,85,86,87,68,70,1102,1104,65,67,69,72,63,66,71,1105,1119,39,90,89,1189,55,1106,1103,1107,1109,1124,52,54,1083,1085,1086,1087,1089,1090,1101,104,109,1058,308,1152,1154,1169,309,1150,1144,327,1175,1168,1171,1172,289,303,1057,286,288,1191,1192,1194,1063,1064,1062,1084,84,1831,1826,1827,1828,1830,1846,1832,1833,1845,1848] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.490,0.278,0.702]
select surf_pocket2, protein and id [1154,313,1156,1159,311,2267,2248,2262,293,295,296,292,294,312,314,2286,2226,2228,2245,2247,2284,2277,2282,2283,2227,2306,2288] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.682]
select surf_pocket3, protein and id [130,132,152,1229,1208,1209,1210,1212,110,249,1192,1195,1214,150,1032,153,1052,1031,1033,1035,229,1037] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.408,0.278]
select surf_pocket4, protein and id [247,249,1191,1192,1194,1195,1057,267,268,269,288,1175,1058,1189,1209,1038,1052,1035,1037] 
set surface_color,  pcol4, surf_pocket4 
   
        
        deselect
        
        orient
        