#!/usr/bin/env python3

import os
import argparse
import math

def get_ca_coord(cluster):
    with open("ca_cluster_{}.xyz".format(cluster),"r") as xyz_file:
        lines = xyz_file.readlines()
        first_list = lines[2].split(" ")
        x = float(first_list[1])
        second_list = first_list[2].split("\xa0")
        y = float(second_list[0])
        z = float(second_list[1].split("\n")[0])
        return [x,y,z]

def compute_distance(x1,y1,z1,x2,y2,z2):
    distance = math.sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2)+(z1-z2)*(z1-z2))
    return distance
    
def compute_new_glycine(no,seq_hotspot,list_coord):
    # Re-compute the glycine linkers required after reordering
    new_seq = ""
    for i,coord in enumerate(list_coord):
        if i == 0 :
            new_seq = new_seq + seq_hotspot[int(no[i])-1]
            continue
        else:
            distance = compute_distance(coord[0],coord[1],coord[2],list_coord[i-1][0],list_coord[i-1][1],list_coord[i-1][2])
            str_link = math.ceil(distance/4.5 -1)*'g'
            new_seq = new_seq + str_link + seq_hotspot[int(no[i])-1]
        if coord == list_coord[-1]:
            distance = compute_distance(coord[0],coord[1],coord[2],list_coord[0][0],list_coord[0][1],list_coord[0][2])
            nter_cter_link = math.ceil(distance/4.5 -1)*'g'
            new_seq = new_seq + nter_cter_link
    return new_seq

def write_new_best_sequences(rank,seq):
    if "0" in rank and rank != "20" and rank != "10":
        int_rank = int(rank[1])
    else:
        int_rank = int(rank)
    with open("best_sequences.txt","r") as old_best:
        lines = old_best.readlines()
    with open("new_best_sequences.txt","w") as new_best:
        index_to_stop = None
        for i,line in enumerate(lines):
            if line == "{}\n".format(str(int_rank)):
                index_to_stop = i + 1
                print(index_to_stop,i)
            else:
                pass
            if i == index_to_stop:
                print("hey")
                line_to_write = "{}".format(seq)
                for element in line.split()[1:]:
                    line_to_write = line_to_write + " {}".format(element)
                line_to_write = line_to_write + "\n"
                new_best.write(line_to_write)
                index_to_stop = None
            else:
                new_best.write(line)
    os.system("mv new_best_sequences.txt best_sequences.txt")

def reorder_one_seq(start_path,i,no):
    # reorder a single sequence
    if len(i) == 1:
        print("{} is not a correct syntax. use 0{} instead".format(str(i),str(i)))
        return None
    else:
        pass
    for one_dir in os.listdir():
        if i in one_dir:
            good_dir = one_dir
            break
    try:
        os.chdir(start_path + "/" + good_dir)
    except:
        print("Cannot find your sequence. Wrong syntax.")
        return None
    if len(no) == 0:
        print("No inputed new order. Please fill -no argument or use a .txt file as input.")
        return None
    else:
        pass

    seq = one_dir.split("_")[1]
    seq_hotspot = ""
    for aa in seq:
        if aa.isupper():
            seq_hotspot = seq_hotspot + aa

    if len(no) != len(seq_hotspot):
        print("Number of -no argument does not match with number of hotspot.")
        return None
    else:
        pass
    list_coord = []
    # Write the outputs
    for index,cluster in enumerate(no):
        no_coord = get_ca_coord(cluster)
        new_order = index+1
        list_coord.append(no_coord)
        os.system("cp ca_cluster_{}.xyz tempo_ca_cluster_{}.xyz".format(cluster,str(new_order)))
        os.system("cp com_cluster_{}.xyz tempo_com_cluster_{}.xyz".format(cluster,str(new_order)))
        os.system("cp com_aa_{}.xyz tempo_com_aa_{}.xyz".format(cluster,str(new_order)))
    for order in range(1,new_order+1): 
        os.system("mv tempo_ca_cluster_{}.xyz ca_cluster_{}.xyz".format(str(order),str(order)))
        os.system("mv tempo_com_cluster_{}.xyz com_cluster_{}.xyz".format(str(order),str(order)))
        os.system("mv tempo_com_aa_{}.xyz com_aa_{}.xyz".format(str(order),str(order)))
    new_seq = compute_new_glycine(no,seq_hotspot,list_coord)
    os.chdir(start_path)
    write_new_best_sequences(i,new_seq)
    new_directory_name = "{}_{}".format(i,new_seq)
    os.system("mv {} {}".format(good_dir,new_directory_name))
    

def reorder_multiple_seq(i,start_path):
    # get reordering requirements for multiple sequences
    with open("{}".format(i),"r") as reorder:
        list_reorder = []
        lines = reorder.readlines()
        for line in lines:
            list_reorder.append(line.split("\n")[0])
    for seq_to_reorder in list_reorder:
        seq_input = seq_to_reorder.split(" ")[0]
        to_split = seq_to_reorder.split()
        no = [i for i in to_split if i != seq_input]
        reorder_one_seq(start_path,seq_input,no)


if __name__ == '__main__':
    # REORDER AND RECOMPUTE SEQUENCES AS REQUIRED BY THE USER
    # Please check the tutorial for more informations
    file_path = os.path.realpath(__file__)
    des3pi_path = os.path.dirname(file_path)
    start_path = os.getcwd()
    os.chdir(start_path)
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", help="Input the sequence number you want to change OR the .txt file with all sequences to change (See tutorial)",
                        type=str, required=True)
    parser.add_argument("-no", help="new hotspot order you want to compute. ONLY IF ONE SEQUENCE IS GIVEN FOR -i ARGUMENT.", nargs="+",
                        type=str, default="")
    args = parser.parse_args()
    
    i=args.i
    no=args.no
    if ".txt" in i:
        reorder_multiple_seq(i,start_path)
    else:
        reorder_one_seq(start_path,i,no)



