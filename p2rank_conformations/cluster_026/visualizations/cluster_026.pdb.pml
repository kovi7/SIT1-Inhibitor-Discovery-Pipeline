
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
        
        load "data/cluster_026.pdb", protein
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
 
        load "data/cluster_026.pdb_points.pdb.gz", points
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
select surf_pocket1, protein and id [1172,308,1154,1170,1171,1152,1168,1148,1150,1169,1107,1124,1144,1188,1191,1192,1189,1175,289,309,1109,1057,286,288,109,90,87,89,72,74,1105,67,68,69,70,71,52,1058,1087,1089,1090,1104,104] 
set surface_color,  pcol1, surf_pocket1 
set_color pcol2 = [0.416,0.278,0.702]
select surf_pocket2, protein and id [484,481,483,1990,1969,1972,1856,1970,489,500,502,503,505,506,855,872,874,1957,1973,1975,1956,504,854,853,856,1820,1823,1839,1841,1842,1859,1861,498,1822,889,909,469,508,1995,1996,2008,2009,2010,2011,1991,1993,840,2012] 
set surface_color,  pcol2, surf_pocket2 
set_color pcol3 = [0.902,0.361,0.878]
select surf_pocket3, protein and id [152,1229,1052,110,128,132,150,153,1249,172,1215,1230,1232,1234,1208,1210,1211,1212,1209,1235,228,229,230,231,232,234,215,1214,249,1195,212,214,1013,1032,167,1031,1033,1034,1015,1018,1035,1037,208,210,209] 
set surface_color,  pcol3, surf_pocket3 
set_color pcol4 = [0.702,0.278,0.380]
select surf_pocket4, protein and id [1011,1012,1013,1032,167,187,998,208,210,209,1014,1015,1017,153,172,152,229,212] 
set surface_color,  pcol4, surf_pocket4 
set_color pcol5 = [0.902,0.620,0.361]
select surf_pocket5, protein and id [1057,247,268,269,249,1194,1195,1214,1052,1208,1211,1212,1209,1035,1037,1038] 
set surface_color,  pcol5, surf_pocket5 
   
        
        deselect
        
        orient
        