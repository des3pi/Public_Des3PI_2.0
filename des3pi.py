#!/usr/bin/env python3

import os
import argparse
from parameters import parameters
from des3pi_one_run import run
from run_simulation import runner
from clustering import cluster
from analysis_tools import *

def run_one_run(nb_dir):
    # Run each of the N runs
    #Create the working environment
    if nb_dir <10:
        name_dir = "0{}".format(str(nb_dir))
        os.makedirs(str(name_dir),exist_ok=True)
    else:
        name_dir = "{}".format(str(nb_dir))
        os.makedirs(str(name_dir),exist_ok=True)
    os.system("cp ../{} {}".format(param.i,str(name_dir)))
    os.chdir(start_path + "/des3pi_calculations/{}".format(str(name_dir)))
    # get the run_directory
    run_dir=start_path+"/des3pi_calculations/{}".format(name_dir)
    #define the run object
    one_run = run(param=param,run_index=nb_dir,run_dir=run_dir)
    # Run the docking process if required
    if param.analysis_only == False:
        docking_run = runner(param,one_run)
        docking_run.run_docking()
    else:
        pass
    one_run.compute_raw_data_vina()
    one_run.get_cb_clusters()
    one_run.get_ca_sub_clust()
    os.chdir(start_path + "/des3pi_calculations")
    return one_run

def final_analysis(param,runs):
    # Perform the analysis after all runs has been completed
    all_data = des3pi_data(param,runs)
    all_data.get_hotspots()
    for one_hotspot in all_data.hotspots:
        one_hotspot.get_hotspot_pop()
        one_hotspot.get_regrouped_ca()
    if param.remcom != "":
        all_data.new_analysis()
    all_data.get_classes()
    all_data.get_pep_sequences()
    all_data.write_des3pi_output()


file_path = os.path.realpath(__file__)
des3pi_path = os.path.dirname(file_path)
start_path = os.getcwd()
runs = []
os.chdir(start_path)

parser = argparse.ArgumentParser()
parser.add_argument("-i", help="Input pdbqt file of the targeted protein",
                    type=str, required=True)
parser.add_argument("-nb", help="Number of docking per fragment",
                    type=int, default=50)
parser.add_argument("-xs", help="x size of the box",
                    type=float, default=0)
parser.add_argument("-ys", help="y size of the box",
                    type=float, default=0)
parser.add_argument("-zs", help="z size of the box",
                    type=float, default=0)
parser.add_argument("-xc", help="x center of the box",
                    type=float, default=0)
parser.add_argument("-yc", help="y center of the box",
                    type=float, default=0)
parser.add_argument("-zc", help="z center of the box",
                    type=float, default=0)
parser.add_argument("-analysis_only", help="Analyze without docking",
                    action='store_const', const=True, default=False)
parser.add_argument("-sc", help="Clustering side chain's center of mass",
                    action='store_const', const=True, default=True)
parser.add_argument("-rclust", help="radius of the cluster (default 3.5 A)",
                    type=float, default=4)
parser.add_argument("-pclust", help="minimum population's percentage for a cluster to be selected",
                    type=float, default=0.005)
parser.add_argument("-enriched",
                    help=("Select the amino acid library to use: "
                          "'no' (default): canonical amino acids only; "
                          "'plant': canonical amino acids + plant-derived amino acids; "
                          "'fluo': canonical amino acids + fluorescent and polyhydroxylated amino acids; "
                          "'all': all available amino acid libraries."),
                   type=str, default="no", choices=["no", "plant", "fluo", "all"])
parser.add_argument("-r", help="number of runs",
                    type=int, default=20)
parser.add_argument("-remcom", help="remove com", nargs="+",
                    type=str, default="")
parser.add_argument("-nogly", help="Don't take gly into account",
                    action='store_const', const=True, default=False)
parser.add_argument("-min_hs", help="minimum of hotspots to form a peptide",
                    type=int, default=4)
args = parser.parse_args()

# Define the parameter object
param = parameters(i=args.i,nb=args.nb,xc=args.xc,yc=args.yc,zc=args.zc,xs=args.xs,ys=args.ys,zs=args.zs,analysis_only=args.analysis_only,sc=args.sc,rclust=args.rclust,pclust=args.pclust,enrich=args.enriched,start_path=start_path,nb_run=args.r,remcom=args.remcom,nogly=args.nogly,min_hs=args.min_hs)

os.makedirs("des3pi_calculations",exist_ok=True)
os.chdir(start_path + "/des3pi_calculations")

for nb_dir in range(1,param.nb_run+1):
    runs.append(run_one_run(nb_dir))

final_analysis(param,runs)

