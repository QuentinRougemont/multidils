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
'''
submit priorgen, pipe to ms models and compute summary statistics on the fly
'''

import sys
import os

if len(sys.argv) != 16:
    print("\n\t04_submit_simulations_2popGof.py [outgroup] [nmultilocus] [iteration] [model: SI_x AM_x IM_x SC_x ] [bottleneck: Y or N][sub_dir_sim] [sud_dir_model] [genomicNe] [migType] [migAB] [migBA] [posteriorFile] [target: gof] [modePrior: disjoint/joint] [binpath] ")
    sys.exit(1)

outgroup = int(sys.argv[1])
nmultilocus = int(sys.argv[2]) # 10000
iteration = int(sys.argv[3]) # 2
model = sys.argv[4]
bottleneck=sys.argv[5]
sub_dir_sim = sys.argv[6] # name of the subdir where the simulations will be run
sub_dir_model = sys.argv[7] #sys.argv[8] # name of the sub_sub_dir containing ABCstat.txt
genomicNe = sys.argv[8]
MigType = sys.argv[9]
migAB= sys.argv[10]
migBA= sys.argv[11]
posteriorFile= sys.argv[12] #name of the posteriorFile (posterior_nnet.txt)
target=sys.argv[13]         #opti1/opti2/opti3/opti4/opti5/gof
modePrior=sys.argv[14]      #joint of disjoint
binpath=sys.argv[25] #binpath = "/home/quentin/.software/bin/" #to be pass in configfile.yaml

timeStamp='/01_results/'
path = os.getcwd() + timeStamp
sub_path= os.getcwd() + timeStamp + sub_dir_sim
test_bpfile = os.path.isfile( path + '/bpfile')

if test_bpfile is False:
    print(f'\n\tERROR in 04_submit_simulations_2popGof.py : the file {path}/bpfile is not found\n')
    sys.exit(1)
else:
    with open( path + '/bpfile', 'r', encoding='utf-8') as infile:
        tmp = infile.readline()
        tmp = infile.readline().strip().split('\t')
        nlocus = len(tmp)
        infile.close()

test_yaml = os.path.isfile(path + '/config2pop.yaml')
if test_yaml is False:
    print(f'\n\tERROR in 04_submit_simulations_2popGof.py : the file {path}/config2pop.yaml is not found\n')
    sys.exit(1)

datapath = sub_path + '/' + sub_dir_model + '/' + sub_dir_model + '_' + str(iteration)

create = 'mkdir -p ' + datapath + '; '
create += 'cp ' + path + '/bpfile  ' + datapath + '; '
create += 'cp ' + path + '/config2pop.yaml  ' + datapath + '; ' #  {1}; ".format(path, datapath)
os.system(create)

#datapath=" "
priorcommand=" "
priorcommand=" datapath=" + path
priorcommand+=" simulationpath=" + datapath
priorcommand+=" model=" + model
priorcommand+=" nMultilocus=" + str(nmultilocus)
priorcommand+=" bottleneck=" + bottleneck
priorcommand+=" AB=" + migAB
priorcommand+=" BA=" + migBA
priorcommand+=" Ne=" + genomicNe
priorcommand+=" MigType=" + MigType
priorcommand+=" posteriorFile=" + posteriorFile
priorcommand+=" target=" + target
priorcommand+=" modePrior=" + modePrior

mscommand = ""
if "SI" in model:
    if bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -ej tbs 2 1 -eN tbs tbs"
    if bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -en tbs 1 tbs -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs"
if "AM" in model:
    if bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -ej tbs 2 1 -eN tbs tbs"
    if bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -en tbs 1 tbs -en tbs 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -ej tbs 2 1 -eN tbs tbs"

if "SC" in model:
    if bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -eM tbs 0 -ej tbs 2 1 -eN tbs tbs"
    if bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -en tbs 1 tbs -en tbs 2 tbs -eM tbs 0 -ej tbs 2 1 -eN tbs tbs"
if "IM" in model:
    if bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -ej tbs 2 1 -eN tbs tbs"
    if bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs -en tbs 1 tbs -en tbs 2 tbs -m 1 2 tbs -m 2 1 tbs -ej tbs 2 1 -eN tbs tbs"

if "PAN" in model:
    if bottleneck == "N":
        mscommand = "-t tbs -r tbs tbs -eN 0 tbs"
    if bottleneck == "Y":
        mscommand = "-t tbs -r tbs tbs -eN 0 tbs -eN tbs tbs" #TO DO: test command

if mscommand == "":
    print("You specified a wrong model: SI_x, AM_x, AM_x or SC_x\n")
    sys.exit(1)

tmp = "cd " +datapath+" ; "
tmp += 'python3 '+binpath+'/priorgen2pop.py '+priorcommand+' |'+\
        binpath+'/msnsam tbs '+str(nmultilocus*nlocus)+' '+mscommand+'| '+\
        binpath+'/pypy3.12-v8.1.1-linux64/bin/pypy '+\
        binpath+'/mscalc_2pop.py '+str(outgroup)
os.system(tmp) # to submit the job using slurm
