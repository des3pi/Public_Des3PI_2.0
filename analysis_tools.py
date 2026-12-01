#!/usr/bin/env python

import itertools
from clustering import *
from sequences import *
import os
import time
import sys

#### MATHS TOOLS

def compute_distance_cluster(x1,y1,z1,x2,y2,z2):
    distance = math.sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2))
    return distance

def compute_angle_bac(dist_bc,dist_ab,dist_ac):
    angle = math.acos((dist_bc*dist_bc-dist_ac*dist_ac-dist_ab*dist_ab)/(-2*dist_ab*dist_ac))*180/math.pi
    return angle

def check_missing_cluster(hotspots):
    index_to_del = []
    for i,one_hotspot in enumerate(hotspots):
        if len(one_hotspot.list_clusters) !=1:
            one_hotspot.compute_mean_sc_coord()
            continue
        else:
            for other_hotspot in hotspots:
                if other_hotspot == one_hotspot:
                    continue
                else:
                    one_hotspot.compute_mean_sc_coord()
                    other_hotspot.compute_mean_sc_coord()
                    distance = compute_distance_cluster(one_hotspot.x_mean,
                                                        one_hotspot.y_mean,
                                                        one_hotspot.z_mean,
                                                        other_hotspot.x_mean,
                                                        other_hotspot.y_mean,
                                                        other_hotspot.z_mean)
                    if distance < 1.5:
                        other_hotspot.list_clusters.append(one_hotspot.list_clusters[0])
                        other_hotspot.compute_mean_sc_coord()
                        index_to_del.append(i)
    index_to_del.sort(reverse=True)
    for index in index_to_del:
        del hotspots[index]
    return hotspots
            
#### END MATHS TOOLS
class pep_class:
    def __init__(self,list_hotspots):
        self.list_hotspots = list_hotspots

    def get_all_hotspot_sequences(self):
        list_possible_ca = []
        for one_hotspot in self.list_hotspots:
            num_ca_hotspot = len(one_hotspot.ca_hotspots)
            order = ''
            for i in range(1,num_ca_hotspot+1):
                order = order + str(i)
            list_possible_ca.append('{}'.format(order))

        possible_hs_sequences = list(itertools.product(*list_possible_ca))
        self.possible_hs_sequences = possible_hs_sequences
    def filter_hotspot_sequences(self):
        self.filtered_hs_sequences = []
        for hs_sequence in self.possible_hs_sequences:
            to_write = 1
            object_sequence = []
            for one_hotspot_index, one_ca_hotspot_index in enumerate(list(hs_sequence)):
                x_ref = self.list_hotspots[one_hotspot_index].ca_hotspots[int(one_ca_hotspot_index)-1].x_mean
                y_ref = self.list_hotspots[one_hotspot_index].ca_hotspots[int(one_ca_hotspot_index)-1].y_mean
                z_ref = self.list_hotspots[one_hotspot_index].ca_hotspots[int(one_ca_hotspot_index)-1].z_mean
                n=0
                for other_ca_hotspot_index in list(hs_sequence)[one_hotspot_index+1:]:
                    n=n+1
                    x = self.list_hotspots[one_hotspot_index+n].ca_hotspots[int(other_ca_hotspot_index)-1].x_mean
                    y = self.list_hotspots[one_hotspot_index+n].ca_hotspots[int(other_ca_hotspot_index)-1].y_mean
                    z = self.list_hotspots[one_hotspot_index+n].ca_hotspots[int(other_ca_hotspot_index)-1].z_mean
                    distance = compute_distance_cluster(x_ref,y_ref,z_ref,x,y,z)
                    if distance < 3.5:
                        to_write = 0
                        break
            if to_write == 1:
                for one_hotspot_index, one_ca_hotspot_index in enumerate(list(hs_sequence)):
                    list_sc_ca = [self.list_hotspots[one_hotspot_index],
                                      self.list_hotspots[one_hotspot_index].ca_hotspots[int(one_ca_hotspot_index)-1]]
                    object_sequence.append(list_sc_ca)
                self.filtered_hs_sequences.append(object_sequence)
            else:
                continue

    def get_ordered_list_sequences(self):
        list_sequences = []
        for one_hs_sequence in self.filtered_hs_sequences:
                one_class_sequence = peptide_sequence(one_hs_sequence,self.list_hotspots)
                one_class_sequence.reorder_sequence()
                one_class_sequence.get_full_scored_sequence()
                list_sequences.append(one_class_sequence)
        self.list_sequences = list_sequences
        self.list_sequences.sort(key=lambda sequence: sequence.score,reverse=True)
        self.best_sequences = []
        seq_value = []
        for element in self.list_sequences:
            if element.sequence not in seq_value:
                self.best_sequences.append(element)
                seq_value.append(element.sequence)
            if len(self.best_sequences) == 20: # Stop with the 20th sequence
                break
            
        


class des3pi_data:
    def __init__(self,param,runs):
        self.param = param
        self.runs = runs
    
    def get_hotspots(self):
        self.hotspots = []
        # REGROUPING IDENTICAL CLUSTERS 
        for i,one_run in enumerate(self.runs):
            for one_cluster in one_run.list_clusters:
                self.hotspots.append(hotspot(one_cluster))
                #one_run.list_clusters.remove(one_cluster)
                hotspot_id = len(self.hotspots)-1
                for other_run in self.runs[i+1:]:
                    for other_cluster in other_run.list_clusters:
                        distance = compute_distance_cluster(one_cluster.x_mean,
                                                            one_cluster.y_mean,
                                                            one_cluster.z_mean,
                                                            other_cluster.x_mean,
                                                            other_cluster.y_mean,
                                                            other_cluster.z_mean)
                        if distance < 1.5:
                            self.hotspots[hotspot_id].list_clusters.append(other_cluster)
                            other_run.list_clusters.remove(other_cluster)
                            break
        # Check that hotspot with one run_cluster are above 1.5 angström from the others...
        while True:
            hotspots = check_missing_cluster(self.hotspots)
            if len(self.hotspots) == len(hotspots):
                self.hotspots = hotspots
                break
            else:
                self.hotspots = hotspots
            
    def get_classes(self):
        self.pep_classes = []
        hotspot_df = pd.DataFrame()
        x_mean_list = []
        y_mean_list = []
        z_mean_list = []
        for one_hotspot in self.hotspots:
            x_mean_list.append(one_hotspot.x_mean)
            y_mean_list.append(one_hotspot.y_mean)
            z_mean_list.append(one_hotspot.z_mean)
        hotspot_df["x_sc"] = x_mean_list
        hotspot_df["y_sc"] = y_mean_list
        hotspot_df["z_sc"] = z_mean_list
        try:
            Z = linkage(hotspot_df,method= "centroid",metric= "euclidean")
        except:
            sys.exit("There is only {} hotspots. Please enhance it by lowering the pclust value".format(len(self.hotspots)))
        classes_df = list(fcluster(Z,t=17.5,criterion='distance'))
        for i in list(set(classes_df)):
            self.pep_classes.append(pep_class([]))
        for i, one_hotspot in enumerate(self.hotspots):
            self.pep_classes[classes_df[i]-1].list_hotspots.append(one_hotspot)
        # remove classes with less than X hotspots
        to_remove = []
        for i,one_class in enumerate(self.pep_classes):
            if len(one_class.list_hotspots) < self.param.min_hs:
                to_remove.append(i)
            else:
                pass
        to_remove.sort(reverse=True)
        for remove in to_remove:
            del self.pep_classes[remove]
    def get_pep_sequences(self):
        for one_class in self.pep_classes:
            one_class.get_all_hotspot_sequences()
            one_class.filter_hotspot_sequences()
            one_class.get_ordered_list_sequences()

    def write_des3pi_output(self):
        for i,one_class in enumerate(self.pep_classes):
            if self.param.remcom == "":
                path_to_class = self.param.start_path + "/des3pi_calculations/class{}".format(str(i+1))
            else:
                path_to_class = self.param.start_path + "/des3pi_calculations/new_class{}".format(str(i+1))
            os.system("mkdir {}".format(path_to_class))
            os.chdir(path_to_class)
            #### WRITE BEST SEQUENCES AND SCORES
            with open("best_sequences.txt","w") as best:
                for rank, one_sequence in enumerate(one_class.best_sequences):
                    best.write("{}\n".format(str(rank+1)))
                    best.write("{} = {}\n".format(one_sequence.sequence,str(one_sequence.score)))
            ### WRITE COM CLUSTERS
            os.system("mkdir all_coord")
            os.chdir("all_coord")
            try:
                for j,one_com_clust in enumerate(one_class.best_sequences[0].com_clust):
                    one_com_clust.write_cluster(j+1)
            except:
                if len(one_class.list_hotspots) < self.param.min_hs:
                    print("Class {}: {} hotspots, 0 sequences : Not enough hotspots.".format(str(i+1),len(one_class.list_hotspots)))
                    with open(self.param.start_path+"/des3pi_calculations/class{}/report.txt".format(str(i+1)),'w') as report:
                        report.write("pclust : {}\n".format(self.param.pclust))
                        report.write("nb_hs : {}\n".format(len(one_class.list_hotspots)))
                        report.write("nb_seq : 0")
                else:
                    print("Class {}: {} hotspots, 0 sequences : The alpha carbons of the hotspots are too close to get peptide sequences.".format(str(i+1),len(one_class.list_hotspots)))
                    with open(self.param.start_path+"/des3pi_calculations/class{}/report.txt".format(str(i+1)),'w') as report:
                        report.write("pclust : {}\n".format(self.param.pclust))
                        report.write("nb_hs : {}\n".format(len(one_class.list_hotspots)))
                        report.write("nb_seq : 0")
                continue
            os.chdir(path_to_class)
        ### WRITING EACH CONFORMATION
            for rank,one_sequence in enumerate(one_class.best_sequences):
                if rank+1 <= 9:
                    path_to_seq = path_to_class + "/0{}_{}".format(str(rank+1),one_sequence.sequence)
                else:
                    path_to_seq = path_to_class + "/{}_{}".format(str(rank+1),one_sequence.sequence)
                os.system("mkdir {}".format(path_to_seq))
                os.chdir(path_to_seq)
                for j,one_ca_clust in enumerate(one_sequence.ca_clust):
                    one_ca_clust.write_cluster(j+1)
                for k,one_com_clust in enumerate(one_sequence.com_clust):
                    one_com_clust.write_cluster(k+1)
                os.chdir(path_to_class)
            nb_seq = len(one_class.filtered_hs_sequences)
            if nb_seq >= 20:
                str_seq = 20
            else:
                str_seq = nb_seq
            print("Class {}: {} hotspots, {} sequences.".format(str(i+1),len(one_class.list_hotspots),str(str_seq)))
            with open(self.param.start_path+"/des3pi_calculations/class{}/report.txt".format(str(i+1)),'w') as report:
                report.write("pclust : {}\n".format(self.param.pclust))
                report.write("nb_hs : {}\n".format(len(one_class.list_hotspots)))
                report.write("nb_seq : {}".format(str(str_seq)))
                
    # debuging purpose only
    def new_analysis_bck(self):
        clust_to_remove = self.param.remcom
        for one_remove in clust_to_remove:
            file_path = self.param.start_path + "/des3pi_calculations/class1" + "/all_coord/com_cluster_{}.xyz".format(str(int(one_remove)))
            with open(file_path,"r") as clust_to_rem:
                lines = clust_to_rem.readlines()
                coord = lines[2].split(" ")
                x = float(coord[1])
                coord2 = coord[2].split("\xa0")
                y = float(coord2[0])
                z = float(coord2[1])
            to_remove = []
            for i,one_hotspot in enumerate(self.hotspots):
                if math.isclose(x,one_hotspot.x_mean,abs_tol=1) and math.isclose(y,one_hotspot.y_mean,abs_tol=1) and math.isclose(z,one_hotspot.z_mean,abs_tol=1):
                    to_remove.append(i)
            to_remove.sort(reverse = True)
            for remove in to_remove:
                del self.hotspots[remove]
    # End debuging
    def new_analysis(self):
    #reperform analysis after having removing some clusters selected by the user
        clust_to_remove = self.param.remcom
        to_remove = []
        for one_remove in clust_to_remove:
            file_path = self.param.start_path + "/des3pi_calculations/class1" + "/all_coord/com_cluster_{}.xyz".format(str(int(one_remove)))
            with open(file_path,"r") as clust_to_rem:
                lines = clust_to_rem.readlines()
                coord = lines[2].split(" ")
                x = float(coord[1])
                coord2 = coord[2].split("\xa0")
                y = float(coord2[0])
                z = float(coord2[1])
            for i,one_hotspot in enumerate(self.hotspots):
                if math.isclose(x,one_hotspot.x_mean,abs_tol=1) and math.isclose(y,one_hotspot.y_mean,abs_tol=1) and math.isclose(z,one_hotspot.z_mean,abs_tol=1):
                    to_remove.append(one_hotspot)
        self.hotspots = to_remove
                    
            
            
