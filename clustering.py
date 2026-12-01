#!/usr/bin/env python

import sys
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.cluster.hierarchy import dendrogram, linkage, fcluster
import math
import time
from collections import Counter


def compute_distance_cluster(x1,y1,z1,x2,y2,z2):
    distance = math.sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2))
    return distance

def compute_angle_bac(dist_bc,dist_ab,dist_ac):
    angle = math.acos((dist_bc*dist_bc-dist_ac*dist_ac-dist_ab*dist_ab)/(-2*dist_ab*dist_ac))*180/math.pi
    return angle

def check_missing_ca_cluster(ca_hotspots):
    index_to_del = []
    if len(ca_hotspots) <=1:
        return ca_hotspots
    else:
        pass
    for i,one_ca_clust in enumerate(ca_hotspots):       
        one_ca_clust.get_coordinates()
        for other_ca_clust in ca_hotspots:
            if other_ca_clust == one_ca_clust:
                continue
            else:
                one_ca_clust.get_coordinates()
                other_ca_clust.get_coordinates()
                distance = compute_distance_cluster(one_ca_clust.x_mean,
                                                    one_ca_clust.y_mean,
                                                    one_ca_clust.z_mean,
                                                    other_ca_clust.x_mean,
                                                    other_ca_clust.y_mean,
                                                    other_ca_clust.z_mean)
                if distance < 1.5:
                    other_ca_clust.raw_data = pd.concat([other_ca_clust.raw_data,one_ca_clust.raw_data],ignore_index=True)
                    other_ca_clust.get_coordinates()
                    other_ca_clust.get_pop()
                    other_ca_clust.get_sc_aa()
                    if i not in index_to_del:
                        index_to_del.append(i)
    index_to_del.sort(reverse=True)
    for index in index_to_del:
        del ca_hotspots[index]
    return ca_hotspots

class cluster:
    # Define basic cluster object
    def __init__(self,number,raw_data=pd.DataFrame()):
        self.raw_data = raw_data
        self.number = number
    def compute_characteristics(self):
        self.number_of_poses = len(list(self.raw_data['aa']))
        #self.aa = max(set(list(self.raw_data["aa"])), key= list(self.raw_data["aa"]).count)
        counts = Counter(self.raw_data["aa"])
        max_count = max(counts.values())
        most_frequent_values = [key for key, count in counts.items() if count == max_count]
        self.aa = sorted(most_frequent_values)[0]

        

class ca_cluster_one_run(cluster):
    # Define alpha carbon cluster of a des3pi run
    def __init__(self,number,raw_data):
        cluster.__init__(self,number,raw_data)
        self.x_mean = self.raw_data["x_ca"].mean()
        self.y_mean = self.raw_data["y_ca"].mean()
        self.z_mean = self.raw_data["z_ca"].mean()

class cb_cluster_one_run(cluster):
    # Define side chain center of mass cluster of a des3pi run
    def __init__(self,number,raw_data):
        cluster.__init__(self,number,raw_data)
        self.x_mean = self.raw_data["x_sc"].mean()
        self.y_mean = self.raw_data["y_sc"].mean()
        self.z_mean = self.raw_data["z_sc"].mean()
        
    def get_sub_cluster(self):
    # get the alpha carbon cluster of a SC com cluster
        self.sub_clusters = []
        self.raw_data = compute_ca_clusters(self.raw_data)
        num_sub_clust = self.raw_data["sub_cluster"].max()
        for i in range(1,num_sub_clust+1):
            raw_sub_clust = self.raw_data[self.raw_data['sub_cluster'] == i]
            self.sub_clusters.append(ca_cluster_one_run(i,raw_sub_clust))

class ca_hotspot(cluster):
    # Define alpha carbon cluster AFTER the general merge
    def __init__(self,number,raw_data):
        cluster.__init__(self,number,raw_data)
    def get_coordinates(self):
        self.x_mean = self.raw_data["x_ca"].mean()
        self.y_mean = self.raw_data["y_ca"].mean()
        self.z_mean = self.raw_data["z_ca"].mean()
    def get_pop(self):
        self.pop = len(list(self.raw_data["aa"]))

    def get_sc_aa(self):
        self.compute_characteristics()
        df_aa = self.raw_data[self.raw_data['aa'] == self.aa]
        self.xcom_best_aa = df_aa["x_sc"].mean()
        self.ycom_best_aa = df_aa["y_sc"].mean()
        self.zcom_best_aa = df_aa["z_sc"].mean()
    
    def write_cluster(self,rank):
        with open("ca_cluster_{}.xyz".format(str(rank)),"w") as xyz:
            xyz.write('1\n')
            xyz.write('1\n')
            xyz.write('C {} {} {}\n'.format(str(self.x_mean),str(self.y_mean),str(self.z_mean)))
        with open("com_aa_{}.xyz".format(str(rank)),"w") as xyz:
            xyz.write('1\n')
            xyz.write('1\n')
            xyz.write('C {} {} {}\n'.format(str(self.xcom_best_aa),str(self.ycom_best_aa),str(self.zcom_best_aa)))
            
class hotspot:
    # Define hotspot AFTER the general merge
    def __init__(self,cluster):
        self.list_clusters = [cluster]

    def get_all_data(self):
        all_data = pd.DataFrame()
        for cluster in self.list_clusters:
            all_data = pd.concat([all_data,cluster.raw_data],ignore_index=True)
        return all_data
    
    def compute_mean_sc_coord(self):
        all_data = self.get_all_data()
        self.x_mean = all_data["x_sc"].mean()
        self.y_mean = all_data["y_sc"].mean()
        self.z_mean = all_data["z_sc"].mean()
        self.pop = len(list(all_data["x_sc"]))
    def get_regrouped_ca(self):
        self.ca_hotspots = []
        list_ref_sub_clusters = []
        ref_cluster = self.list_clusters[0]
        for i,ref_ca_cluster in enumerate(ref_cluster.sub_clusters):
            self.ca_hotspots.append(ca_hotspot(i+1,ref_ca_cluster.raw_data))
            list_ref_sub_clusters.append(ref_ca_cluster)
        for one_cluster in self.list_clusters[1:]:
            for one_ca_cluster in one_cluster.sub_clusters:
                identical = 0
                for i,ref_ca_cluster in enumerate(list_ref_sub_clusters):
                    x_ref = ref_ca_cluster.x_mean
                    y_ref = ref_ca_cluster.y_mean
                    z_ref = ref_ca_cluster.z_mean
                    distance = compute_distance_cluster(x_ref,y_ref,z_ref,one_ca_cluster.x_mean,one_ca_cluster.y_mean,one_ca_cluster.z_mean)
                    if distance <= 1.5:
                        self.ca_hotspots[i].raw_data = pd.concat([self.ca_hotspots[i].raw_data,one_ca_cluster.raw_data],ignore_index=True)
                        identical = 1
                        break
                    else:
                        pass
                if identical == 0:
                    self.ca_hotspots.append(ca_hotspot(len(self.ca_hotspots)+1,one_ca_cluster.raw_data))
                    list_ref_sub_clusters.append(one_ca_cluster)
                else:
                    pass
        ca_hotspots = self.ca_hotspots
        while True:
            new_ca_hotspots = check_missing_ca_cluster(ca_hotspots)
            if len(ca_hotspots) == len(new_ca_hotspots):
                self.ca_hotspots = new_ca_hotspots
                break
            else:
                ca_hotspots = new_ca_hotspots
        for i,one_ca_hotspot in enumerate(self.ca_hotspots):
            one_ca_hotspot.compute_characteristics()
            one_ca_hotspot.get_coordinates()
            one_ca_hotspot.get_pop()
            one_ca_hotspot.get_sc_aa()
            one_ca_hotspot.number = str(i+1)

    def get_hotspot_pop(self):
        pop = 0
        for one_cluster in self.list_clusters:
            pop = pop + len(one_cluster.raw_data['aa'])
        self.pop = pop

    def write_cluster(self,rank):
        with open("com_cluster_{}.xyz".format(str(rank)),"w") as xyz:
            xyz.write('1\n')
            xyz.write('1\n')
            xyz.write('C {} {} {}\n'.format(str(self.x_mean),str(self.y_mean),str(self.z_mean)))
        for i, ca_clust in enumerate(self.ca_hotspots):
            freq = ca_clust.pop / self.pop
            with open("{}_ca_cluster_{}_{}_{}.xyz".format(str(rank),str(i+1),str(freq),ca_clust.aa),"w") as caxyz:
                caxyz.write("1\n")
                caxyz.write("1\n")
                caxyz.write('C {} {} {}'.format(str(ca_clust.x_mean),str(ca_clust.y_mean),str(ca_clust.z_mean)))

# FUNCTIONS
def compute_cb_clusters(df, csv_output, method='centroid', metric='euclidean', criterion_value=3.5):
    # Compute the SC com clusters of a run
    clusters = []
    sc_df = pd.DataFrame()
    sc_df["x_sc"] = df["x_sc"]
    sc_df["y_sc"] = df["y_sc"]
    sc_df["z_sc"] = df["z_sc"]
    Z = linkage(sc_df,method= method,metric= metric)
    clusters_sc = fcluster(Z,t=criterion_value,criterion='distance')
    clusters = clusters + list(clusters_sc)
    #Adding clusters number to every pose
    df['cluster'] = clusters
    # Create a csv file with the computed clusters
    df.to_csv(csv_output)

    return df

def compute_ca_clusters(df, method='centroid', metric='euclidean', criterion_value=3.5):
    # Compute the alpha carbon cluster of a run
    clusters = []
    ca_df = pd.DataFrame()
    ca_df["x_ca"] = df["x_ca"]
    ca_df["y_ca"] = df["y_ca"]
    ca_df["z_ca"] = df["z_ca"]
    try:
        Z = linkage(ca_df,method= method,metric= metric)
    except:
        sys.exit("There is cluster(s) containing only one docking pose which is not possible. Please enhance the pclust value.")
    clusters_ca = fcluster(Z,t=criterion_value,criterion='distance')
    clusters = clusters + list(clusters_ca)
    #Adding clusters number to every pose
    df['sub_cluster'] = clusters
    # Create a csv file with the computed clusters

    return df
