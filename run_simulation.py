#!/usr/bin/env python

from Bio import PDB
import os
import sys 


class runner:
    # Class to run the docking campaign
    def __init__(self,param,run):
        self.param = param
        self.run = run
        
    def run_docking(self):
    # Create the config file for each fragment
        os.chdir(self.run.docking_results)
        for fragment in self.param.aa_pdbqt_list:
            os.makedirs("{}".format(fragment.split(".")[0]),exist_ok=True)
            os.chdir("{}".format(fragment.split(".")[0]))
            config_file = open("config.txt", "w")
            config_file.write("receptor = "+ self.param.start_path + "/{}\n".format(self.param.i))
            if self.param.enrich == "no":
                config_file.write("ligand = " + os.path.dirname(__file__) + "/aa_library/{}\n".format(fragment))
            if self.param.enrich == "all":
                config_file.write("ligand = " + os.path.dirname(__file__) + "/aa_library_all/{}\n".format(fragment)) 
            if self.param.enrich == "plant":
                config_file.write("ligand = " + os.path.dirname(__file__) + "/aa_library_plants/{}\n".format(fragment))
            if self.param.enrich == "fluo":
                config_file.write("ligand = " + os.path.dirname(__file__) + "/aa_library_fluo_oh/{}\n".format(fragment))
            config_file.write("\n")
            config_file.write("center_x = {}\n".format(str(self.param.xc)))
            config_file.write("center_y = {}\n".format(str(self.param.yc)))
            config_file.write("center_z = {}\n".format(str(self.param.zc)))
            config_file.write("\n")
            config_file.write("size_x = {}\n".format(str(self.param.xs)))
            config_file.write("size_y = {}\n".format(str(self.param.ys)))
            config_file.write("size_z = {}".format(str(self.param.zs)))
            config_file.close()
            os.chdir(self.run.docking_results)
    # Run docking
        for fragment in self.param.aa_pdbqt_list:
            os.chdir(fragment.split(".")[0])
            print("starting with {}".format(fragment.split(".")[0]))
            for dock in range(1,self.param.nb+1):
                print("docking {}".format(dock))
                os.makedirs("docking_{}".format(dock),exist_ok=True)
                os.chdir("docking_{}".format(dock))
                os.system("vina --config ../config.txt --out ./{}".format(fragment))
                os.chdir(self.run.docking_results)
                os.chdir(fragment.split(".")[0])
            os.chdir(self.run.docking_results)








