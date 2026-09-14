#!/usr/bin/env python3

#################################################################################################################################
#################################################################################################################################
#####                                                                                                                       #####
#####    This file is part of Demographic Inferences with Linked Selection : DILS.                                          #####
#####                                                                                                                       #####   
#####    DILS is free software: you can redistribute it and/or modify                                                       #####
#####    it under the terms of the GNU General Public License as published by                                               #####
#####    the Free Software Foundation, either version 3 of the License, or                                                  #####
#####    (at your option) any later version.                                                                                #####
#####                                                                                                                       #####    
#####    DILS is distributed in the hope that it will be useful,                                                            #####
#####    but WITHOUT ANY WARRANTY; without even the implied warranty of                                                     #####
#####    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                                                      #####
#####    GNU General Public License for more details.                                                                       #####
#####                                                                                                                       #####    
#####    You should have received a copy of the GNU General Public License                                                  #####
#####    along with DILS.  If not, see <https://www.gnu.org/licenses/>.                                                     #####
#####                                                                                                                       #####    
#####    Please send bugreports with examples or suggestions to                                                             #####
#####    camille.roux@univ-lille.fr                                                                                         #####
#####                                                                                                                       #####    
#####    Or write a post on https://groups.google.com/forum/#!forum/dils---demographic-inferences-with-linked-selection     #####
#####                                                                                                                       #####
#################################################################################################################################
#################################################################################################################################
import sys
import os
import time

if len(sys.argv) != 24:
    print("\n\t03_submit_simulations_4pop.py [outgroup] [nmultilocus] [iteration] [model: SI_x AM_x IM_x SC_x ] [topology: 1 or 2 or 3] [bottleneck: Y or N]  [sub_dir_sim] [sub_dir_model] [genomicNe: 1N or 2N] [migType: 1M or 2M] [migAB] [migBA] [migAC] [migCA] [migBC] [migCB] [migAD] [migDA] [migBD] [migDB] [migCD] [migDC] [binpath]")
    print("\n\tex: submit_simulations_3pop.py 1 1000 2 IM topo1 Y 00_modelComp topo1_bott_IM_2N_2M 2N 2M 1 1 0 0 1 1 1 1 0 0 1 1 /home/quentin/.soft/bin/  \n\tto simulate 1000 multilocus simulations at the second iteration, in the folder sim_SI_1N, with outgroup") 
    sys.exit(0)

outgroup = int(sys.argv[1])
nmultilocus = int(sys.argv[2]) # 10000
iteration = int(sys.argv[3]) # 2
model = sys.argv[4]
topology = sys.argv[5]
bottleneck=sys.argv[6]
sub_dir_sim = sys.argv[7]   #either 00_ModelComp or 01_paramEstim name of the subdir where the simulations will be run
sub_dir_model = sys.argv[8] #topo1_bott_SC_1N_2M /topo2_constant_SI_2N_1M/ topo3_constant_IM_1N_1M ....
genomicNe = sys.argv[9]
MigType = sys.argv[10]
migAB= sys.argv[11]
migBA= sys.argv[12]
migAC= sys.argv[13]
migCA= sys.argv[14]
migBC= sys.argv[15]
migCB= sys.argv[16]
migAD= sys.argv[17]
migDA= sys.argv[18]
migBD= sys.argv[19]
migDB= sys.argv[20]
migCD= sys.argv[21]
migDC= sys.argv[22]
binpath=sys.argv[23] #binpath = '/home/quentin/.software/bin/' 

timeStamp='01_results/' 
path = os.getcwd() + '/{0}'.format(timeStamp)
sub_path= os.getcwd() + '/01_results/' + '{0}'.format(sub_dir_sim)

test_bpfile = os.path.isfile('{0}/bpfile'.format(path))
if test_bpfile == False:
    sys.exit('\n\tERROR in submit_simulations_2pop.py : the file {0}/bpfile is not found\n'.format(path))
else:
    infile = open('{0}/bpfile'.format(path), 'r')
    tmp = infile.readline()
    tmp = infile.readline().strip().split('\t')
    nlocus = len(tmp)
    infile.close()

test_yaml = os.path.isfile('{0}/config4pop.yaml'.format(path))
if test_yaml == False:
    sys.exit('\n\tERROR in submit_simulations_4pop.py : the file {0}/config4pop.yaml is not found\n'.format(path))

datapath = sub_path + '/{0}/{1}_{2}'.format(sub_dir_model, sub_dir_model, iteration ) 

create = "mkdir -p {0};".format(datapath)
create += "cp {0}/bpfile {1}; ".format(path, datapath)
create += "cp {0}/config4pop.yaml {1}; ".format(path, datapath)
os.system(create)

#datapath=" "
priorcommand=" "
priorcommand=" datapath={0}".format(path)
priorcommand+=" simulationpath={0}".format(datapath)
priorcommand+=" model={0} ".format(model)
priorcommand+=" topology={0} ".format(topology)
#priorcommand+=" mutation={0} ".format(mutation)
priorcommand+=" nMultilocus={0} ".format(nmultilocus)
priorcommand+=" bottleneck={0} ".format(bottleneck)
priorcommand+=" AB={0}".format(migAB) 
priorcommand+=" BA={0}".format(migBA) 
priorcommand+=" BC={0}".format(migBC) 
priorcommand+=" CB={0}".format(migCB) 
priorcommand+=" AC={0}".format(migAC) 
priorcommand+=" CA={0}".format(migCA) 
priorcommand+=" AD={0}".format(migAD) 
priorcommand+=" DA={0}".format(migDA) 
priorcommand+=" BD={0}".format(migBD) 
priorcommand+=" DB={0}".format(migDB) 
priorcommand+=" CD={0}".format(migCD) 
priorcommand+=" DC={0}".format(migDC) 
priorcommand+=" Ne={0}".format(genomicNe) 
priorcommand+=" MigType={0}".format(MigType) 

mscommand = ""
if "AM" in model:
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
            mscommand="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs  -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs  -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

if "SI" in model:
    print("si")
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs  -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

if "SC" in model:
    print("sc")
    if topology == "topo1" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"

    if topology == "topo2" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"

    if topology == "topo3" and bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs  -en tbs 4 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

if "IM" in model:
    print("IM")
    if topology == "topo1" and bottleneck == "N":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs  -m 4 3 tbs -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs"
    if topology == "topo1" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs  -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN  tbs tbs"
    if topology == "topo2" and bottleneck == "N":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo2" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs  -en tbs 4 tbs -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "N":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"
    if topology == "topo3" and bottleneck == "Y":
        mscommand ="-t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -en tbs 1 tbs -en tbs 2 tbs -en tbs 3 tbs -en tbs 4 tbs -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs"

if mscommand == "":
    print("You specified a wrong model: SI_x, AM_x, AM_x or SC_x\n")
    sys.exit()

tmp = "cd {0}; ".format(datapath)
#tmp += "python3 {0}priorgen4pop.py {1} | {0}msnsam tbs {2} {3} |pypy {0}mscalc_4pop.py {4}".format(binpath, priorcommand , nmultilocus*nlocus, mscommand, outgroup )
tmp += "python3 {0}priorgen4pop.py {1} > {2}/priors.ms ;".format(binpath, priorcommand, datapath)
tmp += "cat priors.ms | {0}msnsam tbs {1} {2} > {3}/ms.out ;".format(binpath, nmultilocus*nlocus, mscommand, datapath )
tmp += "cat {0}/ms.out |pypy {1}mscalc_4pop.py {2}".format(datapath, binpath,  outgroup )


#print(tmp)
os.system(tmp) # to submit the job using slurm

