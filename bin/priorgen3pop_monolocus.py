#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generating prior for MS
"""

import sys
from random import shuffle
from random import randint
from numpy.random import uniform
#from numpy.random import binomial
from numpy.random import beta
from numpy import median
from random import choice

#from numpy.random import seed
import gzip 
def produceBarriers(nLoc, nBarriers):
    """produces a vector of 0 (non barrier) or 1 (barrier), of size equal to the number of loci"""
    barriers = [0]*nBarriers + [1]*(nLoc-nBarriers)
    shuffle(barriers)
    return barriers

def randomBeta(posterior, nMultilocus):
    estimate = median(posterior)
    a = 50.0
    b = 50.0
    scalar_tmp = beta(a=a, b=b, size=nMultilocus)
    scalar = [ i/(a/(a+b)) for i in scalar_tmp ]
    res = [ estimate * i for i in scalar ]
    return(res)

#these parameters will be read from config file instead of used as commandline arguments
list_topo = ['topo1', 'topo2','topo3']
list_model = ['SI','IM','AM','SC']
list_migration = ['1M','2M']
list_Ne = ['1N', '2N' ]
list_migdir = ['AB', 'AC', 'BC', 'BA', 'CA', 'CB']
list_mutation = ['mu', 'nSNPs']
list_bottleneck = ['Y', 'N' ]

HELP = "\t\033[1;31;40mTakes the following arguments:\n\
\tone topology specifier,\n\
\ta model name,\n\
\ta size change indicator\n\
\ta number of multilocus simulations and \n\
\t3 pairs of indicators of migration (where each direction is simulated independently) \n\
 \033[0m\n\t"
HELP += "Accepted models specifiers (topology=):\n\t\t"
HELP += f"\t\t{list_model}"
HELP += "\n\n\t"
HELP += "Accepted topology specifiers (topology=):\n\t\t"
HELP += f"\t{list_topo}"
HELP += "\n\n"
HELP += "\tAccepted indicators of variation in migration along the genome (MigType=) :\n\t\t"
HELP += f"\t{list_migration}"
HELP += "\n\tAccepted indicators of variation in Ne along the genome (Ne=):\n\t\t"
HELP += f"\t{list_migration}"
HELP += "\n\n"
HELP += "\tAccepted mode of population size change through time '(bott=) \n"
HELP += "\t\tY = instantateneous bottleneck, N = constant size':\n\t\t"
HELP += f"\t{list_mutation}"
HELP += "\n\n"
HELP += "\tAccepted mode of mutations (mutation=), can be setted to 'mu' or 'nSNPs':\n\t\t"
HELP += f"\t{list_mutation}"
HELP += "\n\n"
HELP += "\t\033[1;32;40m#topo1 ((A; B); C)\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs\
 -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs\
 -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs\
 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 \
 -em tbs 1 2 0 -em tbs 2 1 0\
 -ej tbs 2 1 -en tbs 1 tbs \
 -ej tbs 1 3 -eN tbs tbs\033[0m\n\n" # topo1 : checked and valid !
HELP += "\t\033[1;32;40m#topo2 (A; (B; C))\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs \
 -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs \
 -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs \
 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0\
 -em tbs 1 3 0 -em tbs 2 1 0 -em tbs 1 2 0\
 -ej tbs 2 3 -en tbs 1 tbs\
 -ej tbs 3 1 -eN tbs tbs\033[0m\n\n" # topo2 : checked and valid !
HELP += "\t\033[1;32;40m#topo3 ((A; C)); B)\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs \
 -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs \
 -m 1 3 tbs -m 3 1 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs \
 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0\
 -em tbs 1 3 0 -em tbs 2 1 0 -em tbs 1 2 0\
 -ej tbs 3 1 -en tbs 1 tbs\
 -ej tbs 1 3 -eN tbs tbs\033[0m\n\n" # topo2 : checked and valid !

HELP += "\t\033[1;32;40m#AB=1\033[0m\t\t\
        gene flow between pop_A and pop_B, unidirectional A ->B\033[0m\n"
HELP += "\t\033[1;32;40m#AB=0\033[0m\t\t No gene flow between pop_A and pop_B,  A | B\033[0m\n"
HELP += "\t\033[1;32;40m#BA=1\033[0m\t\t\
        gene flow between pop_A and pop_B, unidirectional A <- B\033[0m\n"
HELP += "\t\033[1;32;40m#AC=1\033[0m\t\t\
        gene flow between pop_A and pop_C unidirectional A ->C\033[0m\n"
HELP += "\t\033[1;32;40m#AC=0\033[0m\t\t\
        No gene flow between pop_A and pop_C  A |C \033[0m\n"

HELP += "\t\033[1;32;40m# and so on for each pairs:\
        AB= BA= AC= CA= BC= CB=  AC=1\033033[0m\n"

HELP += f"\t\033[1;32;40m#Thus, for all pairs {list_migdir}, set to 0 if you want isolation,\
 or set to 1 if you want migration\033[0m\n\n"
HELP += "\t\033[1;32;40mExample:\n\t./priorgen_3pop.py datapath=/home/project \
 simulationpath=/home/project/topo1_iteration123\
 model=SC topology=topo1\
 nMultilocus=1000\
 bottleneck=N\
 AB=0 BA=0 AC=0 CA=0 BC=1 CB=1 \
 Ne=homo MigType=homo\033[0m\n"
HELP += "\t\033[1;32;40mIsolation between A<->B, A<->C,\
        migration between B->C and C-> B \033[0m\n\n"
HELP += "\t\033[1;32;40mBe sure that the pathway to simulationpath\
  (where the simulations will be written) already exists\033[0m\n\n"
HELP += "\t\033[1;32;40mThe arguments 'target' and 'posteriorFile' are optional.\n\
 'target' can take as values :\
  ['modelComp', 'posterior', 'opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']\
 to define the purpose of the simulations.\n\n\
 'posteriorFile' is important only if 'target' defines one \
        the five cycles of optimization.\033[0m\n"

#datapath=None
model=None
nMultilocus=None
mutation=None
modeBarrier=None #defaults to beta
modePrior=None
AB=None
BA=None
AC=None
CA=None
BC=None
CB=None
target=None
posteriorFile=None
shape_bound = []
MigType=None
Ne=None
Na=None
Na_12=None
Na_23=None
N1_bott=None
N2_bott=None
N3_bott=None
Tsplit=None
Tsplit_12=None
Tsplit_13=None
Tsplit_23=None
Tbott=None
Tsc_12=None
Tsc_13=None
Tsc_23=None
simulationpath=None
bott=None
shape_N_a=None
shape_N_b=None
shape_M12_a=None
shape_M12_b=None
shape_M21_a=None
shape_M21_b=None
shape_M13_a=None
shape_M13_b=None
shape_M31_a=None
shape_M31_b=None
shape_M23_a=None
shape_M23_b=None
shape_M32_a=None
shape_M32_b=None

for tmp in sys.argv:
    arg=tmp.split('=')
    if arg[0]=='datapath':
        datapath=arg[1]
    if arg[0]=='simulationpath':
        simulationpath=arg[1]
    if arg[0]=='mutation': # theta or nSNPs
        mutation=arg[1]
    if arg[0]=='bottleneck': # Y or N
        bott=arg[1]
    if arg[0]=='topology':
        topology=arg[1]
        if topology not in list_topo:
            print(f"{topology} is not an autorized topology ({list_topo})")
            sys.exit()
    if arg[0]=='model':
        model=arg[1]
        if model not in list_model:
            print(f"{model} is not an autorized model {list_model}")
            sys.exit()
    if arg[0]=='Ne':
        Ne=arg[1]
        if Ne not in list_Ne:
            print(f"{Ne} is not an autorized Ne {list_Ne}")
            sys.exit()
    if arg[0]=='MigType':
        MigType=arg[1]
        if MigType not in list_migration:
            print(f"{MigType} is not an autorized Migration type {list_migration}")
            sys.exit()
    if arg[0]=='nMultilocus':
        nMultilocus = int(arg[1])
    if arg[0]=='AB':
        AB = arg[1]
    if arg[0]=='BA':
        BA = arg[1]
    if arg[0]=='AC':
        AC = arg[1]
    if arg[0]=='CA':
        CA = arg[1]
    if arg[0]=='BC':
        BC = arg[1]
    if arg[0]=='CB':
        CB = arg[1]
    if arg[0]=='N':
        N_bound.append(float(arg[1]))
    if arg[0]=='locusType': # a locus can be "migration" (unlinked to barrier, with M>0) or "isolation" (linked to a barrier, with M=0)
        locus_category = 0
    else:
        locus_category = 1


shape_bound = [0.01, 5]
N_bound = [0.001, 20] # number of diploid individuals in the population
T_bound = [0.001, 20] # number of generations
M_bound = [0.001, 20] # 4.N.m , so the number of diploid migrant copies is 2.N.m

with open("config3pop.yaml", 'r', encoding='utf-8' ) as config_yaml:
    for i in config_yaml:
        i = i.strip().split(':')
        if i[0] == 'N_min':
            N_bound[0] = float(i[1])
        if i[0] == 'N_max':
            N_bound[1] = float(i[1])
        if i[0] == 'Tsplit_min':
            T_bound[0] = float(i[1])
        if i[0] == 'Tsplit_max':
            T_bound[1] = float(i[1])
        if i[0] == 'M_min':
            M_bound[0] = float(i[1])
        if i[0] == 'M_max':
            M_bound[1] = float(i[1])
        if i[0] == 'mutations':  #mu or SNPs
            mutation = i[1].replace(" ", "")
        if i[0] == 'modeBarrier': # is equal to "beta" or "bimodal"
            modeBarrier = i[1].replace(" ", "")
    config_yaml.close()

# convert parameter values in coalescent units
#Nref = (0+N_bound[1])/2.0
Nref = (0+N_bound[1])/10
N_bound[0] /= Nref
N_bound[1] /= Nref
T_bound[0] /= (4*Nref)
T_bound[1] /= (4*Nref)

min_Tsc = T_bound[0]
max_Tsc = (0+T_bound[1])/2.0

for tmp in sys.argv:
    arg=tmp.split('=')
    if arg[0]=='target':
        target=arg[1]
    if arg[0]=='modePrior':
        modePrior=arg[1]
    if arg[0]=='posteriorFile':
        posteriorFile=arg[1]

# get the posterior of a previous estimate to optimize, just in case
infile = open(posteriorFile, 'r')
posterior = {}
params_posterior = []
header = infile.readline().strip().split('\t')
for i in header:
    params_posterior.append(i)
    if i not in posterior:
        posterior[i] = []
nLines = 0
for line in infile:
    nLines += 1
    line = line.strip().split('\t')
    cnt=0
    for i in line:
        cnt += 1
        posterior_value = float(i)
        if(posterior_value)<0.004:
            posterior_value = 0.01
        posterior[ params_posterior[cnt-1] ].append(posterior_value)
infile.close()

# time_space
time_space = 1

# read bpfile
with open("bpfile", "r", encoding='utf-8') as infile:
    tmp = infile.readline()
    if mutation=='mu':
        L = [ float(i) for i in infile.readline().strip().split("\t") ]
    else:
        nSNPs = [ float(i) for i in infile.readline().strip().split("\t") ]
        L = [ int(i)+1 for i in infile.readline().strip().split("\t") ]
    nsamA = [ int(i) for i in infile.readline().strip().split("\t") ]
    nsamB = [ int(i) for i in infile.readline().strip().split("\t") ]
    nsamC = [ int(i) for i in infile.readline().strip().split("\t") ]
    theta = [ float(i) for i in infile.readline().strip().split("\t") ]
    rho = [ float(i) for i in infile.readline().strip().split("\t") ]
infile.close()

# number of loci
nLoci = len(L)

# sum of nsamA + nsamB
nsam_tot = [ nsamA[i] + nsamB[i] + nsamC[i]  for i in range(nLoci) ]

# SHARED PARAMETERS:
# param multilocus: values that will be printed in priorfile.txt.gz
## N = N_pop_i / Nref
used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
N1 = [ posterior['N1'][i] for i in used_posterior ]
N2 = [ posterior['N2'][i] for i in used_posterior ]
N3 = [ posterior['N3'][i] for i in used_posterior ]
Na = [ posterior['Na'][i] for i in used_posterior ]
if bott == 'Y':
    N1_bott = [ posterior['N1_bott'][i] for i in used_posterior ]
    N2_bott = [ posterior['N2_bott'][i] for i in used_posterior ]
    N3_bott = [ posterior['N3_bott'][i] for i in used_posterior ]

if  topology == 'topo1':
    Na_12 = [ posterior['Na_12'][i] for i in used_posterior ]
if  topology == 'topo2':
    Na_23 = [ posterior['Na_23'][i] for i in used_posterior ]
if  topology == 'topo3':
    Na_13 = [ posterior['Na_13'][i] for i in used_posterior ]

## factor of local reduction in Ne. Model of "background selection"
if Ne == '2N':
    shape_N_a = [ posterior['shape_N_a'][i] for i in used_posterior ]
    shape_N_b = [ posterior['shape_N_b'][i] for i in used_posterior ]

## Migration rates
if AB == '1':
    M12 = [ posterior['M12'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta':
            shape_M12_a = [ posterior['shape_M12_a'][i] for i in used_posterior ]
            shape_M12_b = [ posterior['shape_M12_b'][i] for i in used_posterior ]
        else:
            nBarriersM12 = [ int(posterior['nBarriersM12'][i]) for i in used_posterior ]
            nBarriersM12 = [ i if i <= nLoci else nLoci for i in nBarriersM12 ]
else:
    M12 = [0]*nMultilocus
    shape_M12_a = [0]*nMultilocus
    shape_M12_b = [0]*nMultilocus
if BA == '1':
    M21 = [ posterior['M21'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta':
            shape_M21_a = [ posterior['shape_M21_a'][i] for i in used_posterior ]
            shape_M21_b = [ posterior['shape_M21_b'][i] for i in used_posterior ]
        else:
            nBarriersM21 = [ int(posterior['nBarriersM21'][i]) for i in used_posterior ]
            nBarriersM21 = [ i if i <= nLoci else nLoci for i in nBarriersM21 ]
else:
    M21 = [0]*nMultilocus
    shape_M21_a = [0]*nMultilocus
    shape_M21_b = [0]*nMultilocus
if AC == '1':
    M13 = [ posterior['M13'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta':
            shape_M13_a = [ posterior['shape_M13_a'][i] for i in used_posterior ]
            shape_M13_b = [ posterior['shape_M13_b'][i] for i in used_posterior ]
        else:
            nBarriersM13 = [ int(posterior['nBarriersM13'][i]) for i in used_posterior ]
            nBarriersM13 = [ i if i <= nLoci else nLoci for i in nBarriersM13 ]
else:
    M13 = [0]*nMultilocus
    shape_M13_a = [0]*nMultilocus
    shape_M13_b = [0]*nMultilocus
if CA == '1':
    M31 = [ posterior['M31'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta':
            shape_M31_a = [ posterior['shape_M31_a'][i] for i in used_posterior ]
            shape_M31_b = [ posterior['shape_M31_b'][i] for i in used_posterior ]
        else:
            nBarriersM31 = [ int(posterior['nBarriersM31'][i]) for i in used_posterior ]
            nBarriersM31 = [ i if i <= nLoci else nLoci for i in nBarriersM31 ]
else:
    M31 = [0]*nMultilocus
    shape_M31_a = [0]*nMultilocus
    shape_M31_b = [0]*nMultilocus
if BC == '1':
    M23 = [ posterior['M23'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta': 
            shape_M23_a = [ posterior['shape_M23_a'][i] for i in used_posterior ]
            shape_M23_b = [ posterior['shape_M23_b'][i] for i in used_posterior ]
        else:
            nBarriersM23 = [ int(posterior['nBarriersM23'][i]) for i in used_posterior ]
            nBarriersM23 = [ i if i <= nLoci else nLoci for i in nBarriersM23 ]
else:
    M23 = [0]*nMultilocus
    shape_M23_a = [0]*nMultilocus
    shape_M23_b = [0]*nMultilocus
if CB == '1':
    M32 = [ posterior['M32'][i]*locus_category for i in used_posterior ]
    if MigType == '2M':
        if modeBarrier == 'beta': 
            shape_M32_a = [ posterior['shape_M32_a'][i] for i in used_posterior ]
            shape_M32_b = [ posterior['shape_M32_b'][i] for i in used_posterior ]
        else:
            nBarriersM32 = [ int(posterior['nBarriersM32'][i]) for i in used_posterior ]
            nBarriersM32 = [ i if i <= nLoci else nLoci for i in nBarriersM32 ]
else:
    M32 = [0]*nMultilocus
    shape_M32_a = [0]*nMultilocus
    shape_M32_b = [0]*nMultilocus

## times
## directly implementing shared and model specific parameters
epsilon = 0.001

Tsplit = [ posterior['Tsplit'][i] for i in used_posterior ]

if  topology == 'topo1':
    Tsplit_12 = [ posterior['Tsplit_12'][i]  for i in used_posterior ]
    Tsplit_12 = [ Tsplit_12[i] if Tsplit_12[i]<Tsplit[i]
             else Tsplit[i]-epsilon for i in range(nMultilocus) ]
    if bott == 'Y':
        Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
        Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit_12[i]/2.0
                   else Tsplit[i]/2.0 for i in range(nMultilocus) ]
        Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
        Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_12[i]/2.0
                   else Tsplit_12[i]/2.0 for i in range(nMultilocus) ]
        Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
        Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit[i]/2.0
                   else Tsplit[i]/2.0 for i in range(nMultilocus) ]

    if (AB == '1' or BA == '1' ) and model == 'SC':
        Tsc_12 = [ posterior['Tsc_12'][i]  for i in used_posterior ]
        Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_12[i]
                  else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_12 = [0] * nMultilocus
    if (AC == '1' or CA == '1') and model == 'SC':
        Tsc_13 = [ posterior['Tsc_13'][i]  for i in used_posterior ]
        Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_12[i]
                  else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_13 = [0] * nMultilocus
    if (BC == '1' or CB == '1') and model == 'SC':
        Tsc_23 = [ posterior['Tsc_23'] [i] for i in used_posterior ]
        Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_12[i]
            else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_23 = [0] * nMultilocus

if topology == 'topo2':
    Tsplit_23 = [ posterior['Tsplit_23'][i]  for i in used_posterior ]
    Tsplit_23 = [ Tsplit_23[i] if Tsplit_23[i]<Tsplit[i] else
                 Tsplit[i]-epsilon for i in range(nMultilocus) ]
    if bott == 'Y':
        Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
        Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
        Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_23[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
        Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_23[i]
            else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]

    if ( AB == '1' or BA == '1') and model == 'SC':
        Tsc_12 = [ posterior['Tsc_12'][i] for i in used_posterior ]
        Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        #to think: should we constrain by Tsplit_23 or Tsplit in the Tsc12 case ???
    else:
        Tsc_12 = [0] * nMultilocus
    if (AC == '1' or CA == '1') and model == 'SC':
        Tsc_13 = [ posterior['Tsc_13'][i] for i in used_posterior ]
        Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_13 = [0] * nMultilocus
    if (BC == '1' or CB == '1') and model == 'SC':
        Tsc_23 = [ posterior['Tsc_23'][i] for i in used_posterior ]
        Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_23[i]
            else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_23 = [0] * nMultilocus

if topology == 'topo3':
    Tsplit_13 = [ posterior['Tsplit_13'][i]  for i in used_posterior ]
    Tsplit_13 = [ Tsplit_13[i] if Tsplit_13[i]<Tsplit[i] else
                 Tsplit[i]-epsilon for i in range(nMultilocus) ]
    if bott == 'Y':
        Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
        Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]

        Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
        Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit_13[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
        Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_13[i]
            else Tsplit_13[i]-epsilon for i in range(nMultilocus) ]

    if ( AB == '1' or BA == '1') and model == 'SC':
        Tsc_12 = [ posterior['Tsc_12'][i] for i in used_posterior ]
        Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_12 = [0] * nMultilocus
    if (AC == '1' or CA == '1') and model == 'SC':
        Tsc_13 = [ posterior['Tsc_13'][i] for i in used_posterior ]
        Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit[i]
            else Tsplit[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_13 = [0] * nMultilocus
    if (BC == '1' or CB == '1') and model == 'SC':
        Tsc_23 = [ posterior['Tsc_23'][i] for i in used_posterior ]
        Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_23[i]
            else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
    else:
        Tsc_23 = [0] * nMultilocus

## Exporting priorfile -
if  topology == "topo1":
    if bott == 'N' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tshape_N_a\tshape_N_b\t\
              Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
              M12\tshape_M12_a\tshape_M12_b\t\
              M21\tshape_M21_a\tshape_M21_b\t\
              M13\tshape_M13_a\tshape_M13_b\t\
              M31\tshape_M31_a\tshape_M31_b\t\
              M23\tshape_M23_a\tshape_M23_b\t\
              M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile +=f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                        {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
              {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
              {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
              {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
              {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
              {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
              {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
              {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
              {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                             {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                             {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                             {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                             {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                             {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                             {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                             {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                             {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                             {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                             {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                             {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tshape_N_a\tshape_N_b\t\
        Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
        M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
    {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M13[sim]:.5f}\t\
    {M31[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                         {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                         {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                         {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                         {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                         {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                         {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                         {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                         {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                         {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                         {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tTsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
                    M12\tshape_M12_a\tshape_M12_b\t\
                    M21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\t\
                    M31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\t\
                    M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                        {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                        {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                        {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                        {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                        {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                        {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                        {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tTsplit_12\tTsplit\t\
                    Tsc_12\tTsc_13\tTsc_23\tM12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


# IM
#   hetero hetero
    if bott == 'N' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tshape_N_a\tshape_N_b\t\
                    Tsplit_12\tTsplit\t\
                    M12\tshape_M12_a\tshape_M12_b\t\
                    M21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\t\
                    M31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\t\
                    M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tTsplit_12\tTsplit\t\
                    M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}"\
                            .replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tTsplit_12\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}\
                            ".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}\
                            ".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

## then repeat with bottleneck == Y:
    if bott == 'Y' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\t\
                N1_bott\tN2_Tbott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\tshape_N_a\tshape_N_b\t\
                    Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\t\
                    Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tshape_M12_a\tshape_M12_b\t\
                    M21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\t\
                    M31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\t\
                    M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':

            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\t\
                    Tsplit_12\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

# IM
#   hetero hetero
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\t\
                N1_bott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_12\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci
                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\tshape_N_a\tshape_N_b\t\
                    Tsplit_12\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\t\
                Tsplit_12\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_12\tNa\tN1_bott\tN2_Tbott\tN3_bott\t\
                    Tsplit_12\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_12[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                    {Tsplit_12[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


#### topology N°2 ######
if  topology == "topo2":
    if bott == 'N' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                    {Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tshape_N_a\tshape_N_b\t\
                    Tsplit_23\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tTsplit_23\t\
                Tsplit\tTsc_12\tTsc_13\tTsc_23\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tTsplit_23\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

# IM
#   hetero hetero
    if bott == 'N' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit\t\
                    M12\tshape_M12_a\tshape_M12_b\t\
                    M21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\t\
                    M31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\t\
                    M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}")
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tTsplit_23\tTsplit\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tTsplit_23\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

## then repeat with bottleneck == Y:
    if bott == 'Y' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_23\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                    {Tsc_23[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci
                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\t\
                shape_N_a\tshape_N_b\tTsplit_23\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\tTsplit_23\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu

                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\tTsplit_23\tTsplit\t\
                    Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

# IM
#   hetero hetero
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_23\tTsplit\tTbott_1\tTbott_2\tTbott_3\tM12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\tM13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\tM23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_23\tTsplit\tTbott_1\tTbott_2\tTbott_3\tM12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\t\
                    Tsplit_23\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                        {Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                        {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                        {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                        {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                        {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                        {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                        {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci
                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci
                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_23\tNa\tN1_bott\tN2_bott\tN3_bott\t\
                    Tsplit_23\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_23[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}{Tbott_3[sim]:.5f}\t\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#### topology N°3 ######
if  topology == "topo3":
    if bott == 'N' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tshape_N_a\tshape_N_b\tTsplit_13\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                    {Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tshape_N_a\tshape_N_b\t\
                    Tsplit_13\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tTsplit_13\t\
                Tsplit\tTsc_12\tTsc_13\tTsc_23\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci

                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tTsplit_13\tTsplit\tTsc_12\tTsc_13\tTsc_23\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

# IM
#   hetero hetero
    if bott == 'N' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tshape_N_a\tshape_N_b\tTsplit_13\tTsplit\t\
                    M12\tshape_M12_a\tshape_M12_b\t\
                    M21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\t\
                    M31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\t\
                    M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}")
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tshape_N_a\tshape_N_b\tTsplit_13\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tTsplit_13\tTsplit\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tTsplit_13\tTsplit\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

## then repeat with bottleneck == Y:
    if bott == 'Y' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_13\tTsplit\tTsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                    {Tsc_23[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci
                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci

                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\t\
                shape_N_a\tshape_N_b\tTsplit_13\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na_vec[locus]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\tTsplit_13\tTsplit\t\
                Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci

                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu

                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\tTsplit_13\tTsplit\t\
                    Tsc_12\tTsc_13\tTsc_23\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                            {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                            {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

# IM
#   hetero hetero
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_13\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\
                M13\tshape_M13_a\tshape_M13_b\t\
                M31\tshape_M31_a\tshape_M31_b\t\
                M23\tshape_M23_a\tshape_M23_b\t\
                M32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                    {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                    {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci

                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci

                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   hetero homoM
        if Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\tshape_N_a\tshape_N_b\t\
                Tsplit_13\tTsplit\tTbott_1\tTbott_2\tTbott_3\tM12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_13_vec = [ Na_13[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}\
                            ".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN heteroM
        if Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\t\
                    Tsplit_13\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
                    M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\t\
                    M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                        {Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                        {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                        {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                        {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t\
                        {M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                        {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t\
                        {M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                if AB == '1':
                    if modeBarrier == "beta":
                        scalar_M12 = beta(shape_M12_a[sim], shape_M12_b[sim], size = nLoci)
                        median_beta =  shape_M12_a[sim] / (shape_M12_a[sim] + shape_M12_b[sim])
                        M12_vec = [ M12[sim] * i/median_beta for i in scalar_M12 ]
                    else:
                        M12_vec =[ M12[sim]*i for i in produceBarriers(nLoci, nBarriersM12[sim]) ]
                else:
                    M12_vec = [0]*nLoci
                if BA == '1':
                    if modeBarrier == "beta":
                        scalar_M21 = beta(shape_M21_a[sim], shape_M21_b[sim], size = nLoci)
                        median_beta =  shape_M21_a[sim] / (shape_M21_a[sim] + shape_M21_b[sim])
                        M21_vec = [ M21[sim] * i/median_beta for i in scalar_M21 ]
                    else:
                        M21_vec =[ M21[sim]*i for i in produceBarriers(nLoci, nBarriersM21[sim]) ]
                else:
                    M21_vec = [0]*nLoci
                if AC == '1':
                    if modeBarrier == "beta":
                        scalar_M13 = beta(shape_M13_a[sim], shape_M13_b[sim], size = nLoci)
                        median_beta =  shape_M13_a[sim] / (shape_M13_a[sim] + shape_M13_b[sim])
                        M13_vec = [ M13[sim] * i/median_beta for i in scalar_M13 ]
                    else:
                        M13_vec =[ M13[sim]*i for i in produceBarriers(nLoci, nBarriersM13[sim]) ]
                else:
                    M13_vec = [0]*nLoci
                if CA == '1':
                    if modeBarrier == "beta":
                        scalar_M31 = beta(shape_M31_a[sim], shape_M31_b[sim], size = nLoci)
                        median_beta =  shape_M31_a[sim] / (shape_M31_a[sim] + shape_M31_b[sim])
                        M31_vec = [ M31[sim] * i/median_beta for i in scalar_M31 ]
                    else:
                        M31_vec =[ M31[sim]*i for i in produceBarriers(nLoci, nBarriersM31[sim]) ]
                else:
                    M31_vec = [0]*nLoci
                if BC == '1':
                    if modeBarrier == "beta":
                        scalar_M23 = beta(shape_M23_a[sim], shape_M23_b[sim], size = nLoci)
                        median_beta =  shape_M23_a[sim] / (shape_M23_a[sim] + shape_M23_b[sim])
                        M23_vec = [ M23[sim] * i/median_beta for i in scalar_M23 ]
                    else:
                        M23_vec =[ M23[sim]*i for i in produceBarriers(nLoci, nBarriersM23[sim]) ]
                else:
                    M23_vec = [0]*nLoci
                if CB == '1':
                    if modeBarrier == "beta":
                        scalar_M32 = beta(shape_M32_a[sim], shape_M32_b[sim], size = nLoci)
                        median_beta =  shape_M32_a[sim] / (shape_M32_a[sim] + shape_M32_b[sim])
                        M32_vec = [ M32[sim] * i/median_beta for i in scalar_M32 ]
                    else:
                        M32_vec =[ M32[sim]*i for i in produceBarriers(nLoci, nBarriersM32[sim]) ]
                else:
                    M32_vec = [0]*nLoci
                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#   homoN homoM
        if Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tNa_13\tNa\tN1_Tbott\tN2_bott\tN3_bott\t\
                    Tsplit_13\tTsplit\tTbott_1\tTbott_2\tTbott_3\t\
                    M12\tM21\tM13\tM31\tM23\tM32\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                    {Na_13[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                    {Tsplit_13[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\n"
                priorfile = priorfile.replace("  ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tsplit_13[sim]:.5f}\t{Tsplit_13[sim]:.5f}\t{Na_13[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()
