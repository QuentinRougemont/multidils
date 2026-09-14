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

#seq 1 10 |parallel -j 2 ./05_submit_simulations_4popGof_monolocus.py 1 1000 {} SC topo1 N 04_locusComp/ topo1_contant_SC_2N_1M 2N 1M 1 1 1 1 1 1 $(pwd)/posterior_nnet.txt migration / isolation binpath
#seq 1 10 |parallel -j 2 ./05_submit_simulations_4popGof_monolocus.py 1 1000 {} SC topo1 N 04_locusComp/ $best_model 2N 1M 1 1 1 1 1 1 $(pwd)/posterior_nnet.txt gof disjoint

if len(sys.argv) != 26:
    print("\n\t05_submit_simulations_4popGof_monolocus.py [outgroup] [nmultilocus] [iteration] [model: SI_x AM_x IM_x SC_x ] [topology: 1 or 2 or 3 ] [bottleneck: Y or N][sub_dir_sim] [sud_dir_model] [genomicNe] [migType] [migAB] [migBA] [migAC] [migCA] [migBC] [migCB] [migAD] [migDA] [migBD] [migDB] [migCD] [migDC] [posteriorFile] [locusType: migration or isolation] [/bin/path]  ")
    sys.exit(0)
    
outgroup = int(sys.argv[1])
nmultilocus = int(sys.argv[2]) # 10000
iteration = int(sys.argv[3]) # 2
model = sys.argv[4]
topology = sys.argv[5]
bottleneck=sys.argv[6]
sub_dir_sim = sys.argv[7] # 04_locusComp
sub_dir_model = sys.argv[8] #sys.argv[8] # name of the sub_sub_dir containing ABCstat.txt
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
posteriorFile= sys.argv[23] #name of the posteriorFile (posterior_nnet.txt)
locusType=sys.argv[24]         #opti1/opti2/opti3/opti4/opti5/gof 
binpath=sys.argv[25] #binpath = "/home/quentin/.software/bin/" #to be pass in configfile.yaml

timeStamp='01_results/' 
path = os.getcwd() + '/{0}'.format(timeStamp)
sub_path= os.getcwd() + '/01_results/' + '/{0}'.format(sub_dir_sim)
sub_path = sub_path + '/{0}'.format(locusType)

test_bpfile = os.path.isfile('{0}/bpfile'.format(path))
if test_bpfile == False:
    sys.exit('\n\tERROR in 05_submit_simulations_3popGof_monolocus.py : the file {0}/bpfile is not found\n'.format(path))
else:
    infile = open('{0}/bpfile'.format(path), 'r')
    tmp = infile.readline()
    tmp = infile.readline().strip().split('\t')
    nlocus = len(tmp)
    infile.close()

test_yaml = os.path.isfile('{0}/config3pop.yaml'.format(path))
if test_yaml == False:
    sys.exit('\n\tERROR in 05_submit_simulations_3popGof_monolocus.py : the file {0}/config3pop.yaml is not found\n'.format(path))

datapath = sub_path + '/{0}_{1}'.format(locusType, iteration ) 

create = "mkdir -p {0};".format(datapath)
create += "cp {0}/bpfile {1}; ".format(path, datapath)
create += "cp {0}/config3pop.yaml {1}; ".format(path, datapath)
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
priorcommand+=" Ne={0}".format(genomicNe) 
priorcommand+=" MigType={0}".format(MigType) 
priorcommand+=" posteriorFile={0}".format(posteriorFile)
priorcommand+=" locusType={0}".format(locusType)

mscommand = ""

if "SC" in model:
   print("SC")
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
else:
    if locusType == "migration":
        #migration
        #sub_dir_model='migration'
        tmp_migration = "cp {0}/bpfile  {1}/; ".format(path, datapath)
        tmp_migration += "cd {0}/; ".format(datapath)
        tmp_migration += "python3 {0}/priorgen4pop_monolocus.py {1} | {0}/msnsam tbs {2} {3} >tmp.ms ;".format(binpath, priorcommand, nmultilocus*nlocus, mscommand, outgroup)
        tmp_migration += "cat tmp.ms | pypy {0}/mscalc_4pop.py {1}; ".format(binpath, outgroup)
        print(tmp_migration)
        os.system(tmp_migration)
    else:
        # isolation 
        sub_dir_model='isolation'
        tmp_isolation = "cp {0}/bpfile {0}/04_locus_modelComp/{1}/; ".format(path, sub_dir_model)
        tmp_isolation += "cd {0}/04_locus_modelComp/{1}/; ".format(path, sub_dir_model)
        tmp_isolation += "python3 {0}/priorgen4pop_monolocus.py {1} | {0}/msnsam tbs {2} {3} >tmp.ms ;".format(binpath, model, nmultilocus*nlocus, mscommand, outgroup)
        tmp_isolation += "cat tmp.ms | pypy {0}/mscalc_3pop.py {1}; ".format(binpath, outgroup)
        #print(tmp_isolation)
        os.system(tmp_isolation)

