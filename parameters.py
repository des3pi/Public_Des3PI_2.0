#!/usr/bin/env python

import os

class parameters:
    # This class stores all the different parameters used all other des3pi's docking and analysis part
    # A parameters object owns intern variables but also the user's input parameters
    def __init__(self, i, nb=50,xc=0,yc=0,zc=0,xs=0,ys=0,zs=0,analysis_only=False,sc=False,rclust=3.5,pclust=0.005,enrich=False,start_path="",nb_run=20,remcom="",nogly=False,min_hs=4):
        self.i = i # input pdbqt
        self.nb = nb # Number of docking for each run
        self.xc, self.yc, self.zc = xc, yc, zc # coordinates of the center of the box
        self.xs, self.ys, self.zs = xs, ys, zs # size on the box on the 3 axis
        self.analysis_only = analysis_only # Use to know if des3PI is performed with or without docking
        self.sc = sc # Side chains
        self.rclust = rclust # Mid radius of the cluster of each run
        self.pclust = pclust # Percentage of a run's population whether a cluster is considered or not
        self.enrich = enrich # Enrichment : default/"no", only the 20 canonical amino acids, "plants" : canonical + amino acids from plants, "fluo": canonical + fluorinated/polyhydrox, "all": all the libraries
        self.start_path = start_path # root of the directory in which you're using des3PI
        self.nb_run = nb_run
        self.remcom = remcom
        self.nogly = nogly
        self.min_hs = min_hs
        if enrich == "no":
            self.aa_pdbqt_list = os.listdir(os.path.dirname(__file__) + "/aa_library") #  Path to the library of amino acids
        if enrich == "plant":
            self.aa_pdbqt_list = os.listdir(os.path.dirname(__file__) + "/aa_library_plants")
        if enrich == "fluo":
            self.aa_pdbqt_list = os.listdir(os.path.dirname(__file__) + "/aa_library_fluo_oh") 
        if enrich == "all":
            self.aa_pdbqt_list = os.listdir(os.path.dirname(__file__) + "/aa_library_all") 
          
