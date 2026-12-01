#!/usr/bin/env python

import pandas as pd
from sklearn.decomposition import PCA
import math
from operator import itemgetter
from informations import *
from analysis_tools import compute_distance_cluster


# FONCTION TO ORDER SEQUENCEs

def compute_mean_system(df_clusters_group):
    list_sous_clusters = df_clusters_group["sous_cluster"]
    df_clusters_group_processed = df_clusters_group.drop(['sous_cluster'], axis=1)
    df_2D = pd.DataFrame()
    cluster =[]
    x_ca =[]
    y_ca =[]
    acp = PCA(svd_solver='full')
    
    coord = acp.fit_transform(df_clusters_group_processed)

    for i in range(0,len(list(df_clusters_group.index))):
        cluster.append(df_clusters_group.index[i]+1)
        x_ca.append(coord[i,0])
        y_ca.append(coord[i,1])
        
    df_2D["cluster"] = cluster
    df_2D["sous_cluster"] = list_sous_clusters
    df_2D["x_ca"] = x_ca
    df_2D["y_ca"] = y_ca 
    return df_2D

def get_optimal_order_cluster(df_to_order):
    # get mean plan and origin
    df_mean_plan = compute_mean_system(df_to_order)
    # compute first point as the closest to the origin
    list_dist_ori = []
    for i,coord_x in enumerate(list(df_mean_plan["x_ca"])):
        dist_origin = math.sqrt(coord_x**2+list(df_mean_plan["y_ca"])[i]**2)
        list_dist_ori.append([i+1,dist_origin,list(df_mean_plan["sous_cluster"])[i],coord_x,list(df_mean_plan["y_ca"])[i]])
        #
    first_cluster = sorted(list_dist_ori, key=itemgetter(1), reverse = False)[0]
    first_to_write = [first_cluster[0],first_cluster[1],0,first_cluster[2]]
    sequence_order = [first_to_write]
    # COMPUTE ROTATION FOR THE FIRST POINT
    x_first = first_cluster[3]
    y_first = first_cluster[4]
    dist_o_point = math.sqrt(x_first**2+y_first**2)
    if x_first > 0 and y_first > 0: # FOR ANGLE BETWEEN 0 and PI/2
        angle_rota_repere = math.asin(abs(y_first)/dist_o_point)
    if x_first < 0 and y_first > 0: # FOR ANGLE BETWEEN PI/2 and PI
        angle_rota_repere = math.atan(abs(x_first)/abs(y_first))+math.pi/2
    if x_first < 0 and y_first < 0: #FOR ANGLE BETWEEN PI AND 3PI/2
        angle_rota_repere = math.pi - math.atan(abs(y_first)/abs(x_first))
    if x_first > 0 and y_first < 0: #FOR ANGLE BETWEEN 3PI/2 AND 2PI
        angle_rota_repere = math.pi/2 - math.asin(abs(x_first)/dist_o_point)
    else:
        pass

    # adjust the orientation of the angle 
    if y_first >=0:
        angle_rota_repere = angle_rota_repere
    else:
        angle_rota_repere = -angle_rota_repere
    angle_rota=-angle_rota_repere
    first_x_new = round(x_first*math.cos(angle_rota)-y_first*math.sin(angle_rota),3)
    first_y_new = round(x_first*math.sin(angle_rota)+y_first*math.cos(angle_rota),3)
    # add this rotation to the other points to get the new coordinates of each cluster
    new_coord_to_order = []
    for i,coord_x in enumerate(list(df_mean_plan["x_ca"])):
        if coord_x == x_first and list(df_mean_plan["y_ca"])[i] == y_first: # exclude first point as it as been already done before
            continue
        else:
            coord_y = list(df_mean_plan["y_ca"])[i]
        x_p = round(coord_x*math.cos(angle_rota)-coord_y*math.sin(angle_rota),3)
        y_p= round(coord_x*math.sin(angle_rota)+coord_y*math.cos(angle_rota),3)
        new_coord_to_order.append([i+1, x_p,y_p, list(df_mean_plan["sous_cluster"])[i]])
    # Compute polar coordinates...
    polar_to_order = []
    for cluster in new_coord_to_order:
        first_to_clust = math.sqrt((cluster[1]-first_x_new)**2+(cluster[2]-first_y_new)**2)
        dist_cluster = math.sqrt(cluster[1]**2+cluster[2]**2)
        if cluster[2] >= 0:
            al_kash = (dist_o_point**2+dist_cluster**2-first_to_clust**2)/(2*dist_o_point*dist_cluster)
            if int(al_kash) == -1 or int(al_kash) == 1:
                al_kash = int(al_kash)
            theta = math.acos(al_kash)
        if cluster[2] < 0:
            al_kash = (dist_o_point**2+dist_cluster**2-first_to_clust**2)/(2*dist_o_point*dist_cluster)
            if int(al_kash) == -1 or int(al_kash) == 1:
                al_kash = int(al_kash)
            theta = 2*math.pi - math.acos(al_kash)
        polar_to_order.append([cluster[0],dist_cluster,theta,cluster[3]])
    polar_ordered = sorted(polar_to_order, key=itemgetter(2), reverse = False)
    # Split in two list to separate case with theta < pi/2 and the others
    polar_under_pi2 = []
    polar_over_pi2 = []
    for polar_coord in polar_ordered:
        if polar_coord[2] < math.pi-0.20:
            polar_under_pi2.append(polar_coord)
        else:
            polar_over_pi2.append(polar_coord)
    #math.isclose(current_theta,next_theta,abs_tol=0.17)
    # Order cluster with a theta < pi/2
    polar_under_pi2_aligned = []
    next_align = False
    for i,coord in enumerate(polar_under_pi2):
        if coord == polar_under_pi2[-1]:
            if coord == sequence_order[-1]:
                continue
            else:
                if next_align == True:
                    polar_under_pi2_aligned.append(coord)
                    tempo = sorted(polar_under_pi2_aligned, key=itemgetter(1), reverse = False)
                    for align in tempo:
                        sequence_order.append(align)
                    next_align = False
                    polar_under_pi2_aligned = []
                else:
                    sequence_order.append(coord)
                continue
        else:
            pass
        if math.isclose(coord[2],polar_under_pi2[i+1][2],abs_tol=0.17) == True:
            polar_under_pi2_aligned.append(coord)
            next_align = True
        else:
            if next_align == True:
                polar_under_pi2_aligned.append(coord)
            else:
                sequence_order.append(coord)
                polar_under_pi2_aligned = []
                next_align = False
                continue
            tempo = sorted(polar_under_pi2_aligned, key=itemgetter(1), reverse = False)
            for align in tempo:
                sequence_order.append(align)
            polar_under_pi2_aligned = []
            next_align = False

    polar_over_pi2_aligned = []
    next_align = False
    for i,coord in enumerate(polar_over_pi2):
        if coord == polar_over_pi2[-1]:
            if coord == sequence_order[-1]:
                continue
            else:
                if next_align == True:
                    polar_over_pi2_aligned.append(coord)
                    tempo = sorted(polar_over_pi2_aligned, key=itemgetter(1), reverse = True)
                    for align in tempo:
                        sequence_order.append(align)
                    next_align = False
                    polar_over_pi2_aligned = []
                else:
                    sequence_order.append(coord)
                continue
        else:
            pass
        if math.isclose(coord[2],polar_over_pi2[i+1][2],abs_tol=0.17) == True:
            polar_over_pi2_aligned.append(coord)
            next_align = True
        else:
            if next_align == True:
                polar_over_pi2_aligned.append(coord)
            else:
                sequence_order.append(coord)
                polar_over_pi2_aligned = []
                next_align = False
                continue
            tempo = sorted(polar_over_pi2_aligned, key=itemgetter(1), reverse = True)
            for align in tempo:
                sequence_order.append(align)
            polar_over_pi2_aligned = []
            next_align = False
    tuple_order = []
    for hs in sequence_order:
        tuple_order.append([hs[0],str(hs[3])])
    tuple_order = tuple(tuple_order)
    tuple_order = list(tuple_order)
    return tuple_order

class peptide_sequence:
    # Sequence object containing the ID, the order and the coordinates of the amino acids of the sequence
    def __init__(self,unordered_hs_sequence,list_hotspots):
        self.unordered_hs_sequence = unordered_hs_sequence
        self.list_hotspots = list_hotspots
    def reorder_sequence(self):
        df_to_order = pd.DataFrame()
        x_ca = []
        y_ca = []
        z_ca = []
        sub_clust = []
        for one_hotspot in self.unordered_hs_sequence:
            x_ca.append(one_hotspot[1].x_mean)
            y_ca.append(one_hotspot[1].y_mean)
            z_ca.append(one_hotspot[1].z_mean)
            sub_clust.append(int(one_hotspot[1].number))
        df_to_order["x_ca"] = x_ca
        df_to_order["y_ca"] = y_ca
        df_to_order["z_ca"] = z_ca
        df_to_order["sous_cluster"] = sub_clust
        mean_plan = compute_mean_system(df_to_order)
        self.order = get_optimal_order_cluster(mean_plan)
    def get_full_scored_sequence(self):
        hotspots_sequence = ""
        sequence = ""
        score = 0
        com_clust = []
        ca_clust = []
        for i,one_hotspot in enumerate(self.order):
            nature_hs = self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1].aa
            if nature_hs not in aa_library.keys():
                hotspots_sequence = hotspots_sequence + "-" + nature_hs + "-"
            else:
                hotspots_sequence = hotspots_sequence + aa_library[nature_hs]
            pop = self.list_hotspots[int(one_hotspot[0])-1].pop
            ca_pop = self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1].pop
            x_ca = self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1].x_mean
            y_ca = self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1].y_mean
            z_ca = self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1].z_mean
            ca_clust.append(self.list_hotspots[int(one_hotspot[0])-1].ca_hotspots[int(one_hotspot[1])-1])
            com_clust.append(self.list_hotspots[int(one_hotspot[0])-1])
            score = score + (ca_pop/pop)
            if i == 0:
                if nature_hs not in aa_library.keys():
                    sequence = sequence + nature_hs + "-"
                else:
                    sequence = sequence + aa_library[nature_hs]
                continue
            else:
                if self.order[i] == self.order[-1]:
                    x1 = self.list_hotspots[int(self.order[0][0])-1].ca_hotspots[int(self.order[0][1])-1].x_mean
                    y1 = self.list_hotspots[int(self.order[0][0])-1].ca_hotspots[int(self.order[0][1])-1].y_mean
                    z1 = self.list_hotspots[int(self.order[0][0])-1].ca_hotspots[int(self.order[0][1])-1].z_mean
                    x2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].x_mean
                    y2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].y_mean
                    z2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].z_mean
                    distance_nter = compute_distance_cluster(x_ca,y_ca,z_ca,x1,y1,z1)
                    str_link_nter = math.ceil(distance_nter/4.5 -1)*'g'
                    distance = compute_distance_cluster(x_ca,y_ca,z_ca,x2,y2,z2)
                    str_link = math.ceil(distance/4.5 -1)*'g'
                    if nature_hs not in aa_library.keys():
                        sequence = sequence + str_link + "-" + nature_hs + "-" + str_link_nter
                    else:
                        sequence = sequence + str_link + aa_library[nature_hs] + str_link_nter
                else:
                    x2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].x_mean
                    y2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].y_mean
                    z2 = self.list_hotspots[int(self.order[i-1][0])-1].ca_hotspots[int(self.order[i-1][1])-1].z_mean
                    distance = compute_distance_cluster(x_ca,y_ca,z_ca,x2,y2,z2)
                    str_link = math.ceil(distance/4.5 -1)*'g'
                    if nature_hs not in aa_library.keys():
                        sequence = sequence + str_link + "-" + nature_hs + "-"
                    else:
                        sequence = sequence + str_link + aa_library[nature_hs]
        self.com_clust = com_clust
        self.ca_clust = ca_clust
        self.hotspots_sequence = hotspots_sequence
        self.sequence = sequence
        self.score = score
