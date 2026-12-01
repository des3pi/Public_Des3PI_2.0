#!/usr/bin/env python

#informations about SC of aa/one-letter code and atomic masses
aa_dict = {"ala":["CB"],
                   "arg":["CG","CB","CD","NE","HE","CZ","NH1","HH11","HH12","NH2","HH21","HH22"],
                   "asn":["CB","NE2","HD21","HD22","CG","OD1"],
                   "asp":["CB","OD2","CG","OD1"],
                   "cys":["CB","SG","HG"],
                   "gln":["CB","CG","NE1","HE21","HE22","CD","OE1"],
                   "glu":["CB","CG","CD","OE2","OE1"],
                   "gly":["2  N","5  C"],
                   "his":["CB","CD2","NE2","CE1","ND1","HE2","CG"],
                   "ile":["CB","CG1","CG2","CD1"],
                   "leu":["CB","CD2","CG","CD1"],
                   "lys":["CB","CG","CD","CE","NZ","HZ1","HZ2","HZ3"],
                   "met":["CB","CG"," SD ","CE"],
                   "phe":["CB","CG","CD2","CE2","CZ","CE1","CD2"],
                   "pro":["CD","CG","CB"],
                   "ser":["9  C","10  O","11  H"],
                   "thr":["CG2","CB","OG1","HG1"],
                   "trp":["CG","CD1","NE1","CE2","CZ2","CH2","CZ3","CE3","HE1","CD2"],
                   "tyr":["CB","CG","CD2","CE2","CZ","CE1","CD1","OH","HH"],
                   "val":["CG2","CB","CG1"]
                   }
atom_mass = {"C":12,
             "N":14,
             "O":16,
             "S":32,
             "H":1
            }

aa_library = {"ala":"A","asn":"N","gln":"Q","ile":"I","lys":"K","phe":"F","thr":"T","arg":"R","cys":"C","gly":"G","leu":"L","met":"M","ser":"S","pro":"P","asp":"D","glu":"E","his":"H","val":"V","tyr":"Y","trp":"W"}
