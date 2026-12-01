#!/usr/bin/env python

import sys
import os 
import math
import pandas as pd
import numpy as np
import csv
from informations import aa_dict,atom_mass
from clustering import *

class run:
    def __init__(self,param,run_index,run_dir):
        self.param = param # Parameters object that contains all the differents inputs.
        self.run_index = run_index   # ID of the run...
        self.run_dir = run_dir # directory of the run
        os.makedirs("docking_results",exist_ok=True)
        self.docking_results = self.run_dir + "/docking_results" # Directory of the results of the run

    def compute_raw_data_vina(self):
        # Compute raw data after the docking process
        # Return a Dataframe composed as every docking poses as rows
        # Column detailed the docked amino acid, vina score, alpha carbon coordinates and side chain's center of mass coordinates
        os.chdir(self.run_dir)
        if self.param.nogly == True:
            try:
                self.param.aa_pdbqt_list.remove("gly.pdbqt")
            except:
                pass
        else:
            pass
        print("Performing Run {}...".format(str(self.run_index)))
        print("Found {} elements in library".format(len(self.param.aa_pdbqt_list)))
        os.chdir(self.docking_results)
        list_ca_fragments = [["fragment_docking_state","aa","score","x_ca","y_ca","z_ca","x_sc","y_sc","z_sc"]]
        for fragment in self.param.aa_pdbqt_list:
            fragment_name = fragment.split(".")[0]
            os.chdir(fragment_name)
            for docking in range(1,self.param.nb+1):
                scores = []
                x_ca = []
                y_ca = []
                z_ca = []
                x_sc = []
                y_sc = []
                z_sc = []
                os.chdir("docking_{}".format(docking))
                fichier = open("{}.pdbqt".format(fragment_name),"r")
                liste_ligne = fichier.readlines()
                for ligne in liste_ligne:
                    if "CA " in ligne:
                        x_ca.append(float(ligne[31:39]))
                        y_ca.append(float(ligne[39:47]))
                        z_ca.append(float(ligne[47:55]))
                    if "VINA RESULT" in ligne:
                        scores.append(ligne[25]+ligne[26]+ligne[27]+ligne[28])
                fichier.close()
                fichier = open("{}.pdbqt".format(fragment_name),"r")
                aa = fragment_name + ".pdbqt"
                sc_atoms = []
                pdbqt = open(aa,"r")
                lines = pdbqt.readlines() 
                try:
                    aa_dict[aa.split(".")[0]]
                    new_aa = False
                except:
                    new_aa = True
                for line in lines:
                    if new_aa == False:
                        for sc_atom in aa_dict[aa.split(".")[0]]:
                            if sc_atom in line:
                                sc_atoms.append([line[12:16],float(line[31:39]),float(line[39:47]),float(line[47:55])])
                            if "CA" in line and aa.split(".")[0] == "gly":
                                CA = [line[12:16],float(line[31:39]),float(line[39:47]),float(line[47:55])]
                    else:
                        if "ATOM" in line or "HETATM" in line:
                            if line.split()[2] != "N" and line.split()[2] != "C" and line.split()[2] != "CA"and line.split()[2] != "H" and line.split()[2] != "O" and line.split()[2] != "OXT" and line.split()[2] != "HXT":
                                sc_atoms.append([line[12:16],float(line[31:39]),float(line[39:47]),float(line[47:55])])
                    if "ENDMDL" in line:        
                        xcom = 0
                        ycom = 0
                        zcom = 0
                        mtotale = 0
                        for coord in sc_atoms:
                            if "C" in coord[0]:
                                m = 12
                            if "O" in coord[0]:
                                m = 16
                            if "S" in coord[0]:
                                m = 32
                            if "N" in coord[0]:
                                m = 14
                            if "H" in coord[0] and not "C" in coord[0] and not "N" in coord[0] and not "O" in coord[0] and not "S" in coord[0]:
                                m = 1
                            mtotale = mtotale + m
                            xcom = xcom + m*coord[1]
                            ycom = ycom + m*coord[2]
                            zcom = zcom + m*coord[3]
                        xcom = xcom / mtotale
                        ycom = ycom / mtotale
                        zcom = zcom / mtotale
                        if aa.split(".")[0] == "gly":
                            mid_NC_x = (sc_atoms[0][1] + sc_atoms[1][1])/2
                            mid_NC_y = (sc_atoms[0][2] + sc_atoms[1][2])/2
                            mid_NC_z = (sc_atoms[0][3] + sc_atoms[1][3])/2
                            vec_ca_x = CA[1] - mid_NC_x
                            vec_ca_y = CA[2] - mid_NC_y
                            vec_ca_z = CA[3] - mid_NC_z
                            l = math.sqrt((CA[1]-mid_NC_x)**2+(CA[2]-mid_NC_y)**2+(CA[3]-mid_NC_z)**2)
                            colinear = (l+1.5)/l
                            vec_com_x = colinear*vec_ca_x
                            vec_com_y = colinear*vec_ca_y
                            vec_com_z = colinear*vec_ca_z
                            xcom = vec_com_x + xcom
                            ycom = vec_com_y + ycom
                            zcom = vec_com_z + zcom
                        x_sc.append(xcom)
                        y_sc.append(ycom)
                        z_sc.append(zcom)
                        sc_atoms = []
    
                for state in range(1,len(x_ca)+1):
                    list_temporaire_aa_ca = [fragment_name + "_" + str(docking) + "_" + str(state), fragment_name]
                    list_temporaire_aa_ca.append(scores[state-1])
                    list_temporaire_aa_ca.append(x_ca[state-1])
                    list_temporaire_aa_ca.append(y_ca[state-1])
                    list_temporaire_aa_ca.append(z_ca[state-1])
                    list_temporaire_aa_ca.append(x_sc[state-1])
                    list_temporaire_aa_ca.append(y_sc[state-1])
                    list_temporaire_aa_ca.append(z_sc[state-1])
                    list_ca_fragments.append(list_temporaire_aa_ca)
    
                os.chdir(self.docking_results + "/" + fragment_name)
            os.chdir(self.docking_results)
        
        with open('fragment_ca.csv', 'w') as comfile:
            writer = csv.writer(comfile)
            [writer.writerow(r) for r in list_ca_fragments]
        poses_df = pd.read_csv("fragment_ca.csv")
        poses_df = poses_df.set_index("fragment_docking_state")
        self.raw_data = poses_df

    def get_cb_clusters(self):
        list_clusters = []
        self.raw_data = compute_cb_clusters(df=self.raw_data, csv_output="fragment_ca_cluster",criterion_value=self.param.rclust)
        nb_clusters = list(set(list(self.raw_data["cluster"])))
        for cluster_id in nb_clusters:
            if len(self.raw_data[self.raw_data['cluster'] == cluster_id]) / len(self.raw_data['cluster']) > self.param.pclust:
                list_clusters.append(cb_cluster_one_run(number= cluster_id,raw_data= self.raw_data[self.raw_data['cluster'] == cluster_id]))
            else:
                pass
        self.list_clusters = list_clusters
        del self.raw_data

    def get_ca_sub_clust(self):
        for one_cluster in self.list_clusters:
            one_cluster.get_sub_cluster()
        

