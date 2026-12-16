#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Generating prior for MS
"""

import sys
import gzip
from random import shuffle
from random import randint
from numpy import median
from numpy.random import uniform
from numpy.random import beta

def produceBarriers(nLoc, nBarriers):
    """produces a vector of 0 (non barrier) or 1 (barrier), of size equal to the number of loci"""
    barriers = [0]*nBarriers + [1]*(nLoc-nBarriers)
    shuffle(barriers)
    return barriers

def randomBeta(posterior, nMultilocus):
    """generates random noise around the median estimated values of the posterior parameter"""
    estimate = median(posterior)
    a = 50.0
    b = 50.0
    scalar_tmp = beta(a=a, b=b, size=nMultilocus)
    scalar = [ i/(a/(a+b)) for i in scalar_tmp ]
    res = [ estimate * i for i in scalar ]
    return res

#these parameters will be read from config file instead of used as commandline arguments
list_model = ['SI','IM','AM','SC']
list_migration = ['1M','2M']
list_Ne = ['1N', '2N' ]
list_migdir = ['AB', 'AC', 'BC', 'BA', 'CA', 'CB']
list_mutation = ['mu', 'nSNPs']
list_bottleneck = ['Y', 'N' ]

HELP = "\t\033[1;31;40mTakes the following arguments:\n\
\ta model name,\n\
\ta size change indicator\n\
\ta number of multilocus simulations and \n\
\t3 pairs of indicators of migration (where each direction is simulated independently) \n\
 \033[0m\n\t"
HELP += "Accepted models specifiers (topology=):\n"
HELP += f"\t\t{list_model}"
HELP += "\n\n"
HELP += "\tAccepted indicators of variation in migration along the genome (MigType=) :\n"
HELP += f"\t{list_migration}"
HELP += "\n\tAccepted indicators of variation in Ne along the genome (Ne=):\n"
HELP += f"\t{list_migration}"
HELP += "\n\n"
HELP += "\tAccepted mode of population size change through time '(bott=) \n"
HELP += "\t\tY = instantateneous bottleneck, N = constant size':\n"
HELP += f"\t{list_mutation}"
HELP += "\n\n"
HELP += "\tAccepted mode of mutations (mutation=), can be setted to 'mu' or 'nSNPs':\n"
HELP += f"\t{list_mutation}"
HELP += "\n\n"
HELP += "\t\033[1;32;40m#topo1 ((A; B); C)\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs\
 -I 2 tbs tbs 0 -n 1 tbs -n 2 tbs -m 1 2 tbs -m 2 1 tbs\
 -em tbs 1 2 0 -em tbs 2 1 0\
 -ej tbs 2 1 -eN tbs tbs\033[0m\n\n" # topo1 : checked and valid !
HELP += "\t\033[1;32;40m#AB=1\033[0m\t\t\
        gene flow between pop_A and pop_B, unidirectional A ->B\033[0m\n"
HELP += "\t\033[1;32;40m#AB=0\033[0m\t\t No gene flow between pop_A and pop_B,  A | B\033[0m\n"
HELP += "\t\033[1;32;40m#BA=1\033[0m\t\t\
        gene flow between pop_A and pop_B, unidirectional A <- B\033[0m\n"
HELP += f"\t\033[1;32;40m#Thus, for all pairs {list_migdir}, set to 0 if you want isolation,\
 or set to 1 if you want migration\033[0m\n\n"
HELP += "\t\033[1;32;40mExample:\n\t./priorgen_3pop.py datapath=/home/project \
 simulationpath=/home/project/topo1_iteration123\
 model=SC\
 nMultilocus=1000\
 bottleneck=N\
 AB=0 BA=0\
 Ne=homo MigType=homo\033[0m\n"
HELP += "\t\033[1;32;40mBe sure that the pathway to simulationpath\
  (where the simulations will be written) already exists\033[0m\n\n"
HELP += "\t\033[1;32;40mThe arguments 'target' and 'posteriorFile' are optional.\n\
 'target' can take as values :\
  ['modelComp', 'posterior', 'opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']\
 to define the purpose of the simulations.\n\n\
 'posteriorFile' is important only if 'target' defines one \
        the five cycles of optimization.\033[0m\n"

model=None
nMultilocus=None
mutation=None
modeBarrier=None #defaults to beta
modePrior=None
AB=None
BA=None
target=None
posteriorFile=None
N_bound = []
T_bound = []
M_bound = []
shape_bound = []
MigType=None
Ne=None
Na=None
N1_bott=None
N2_bott=None
Tsplit=None
Tbott=None
Tsc=None
simulationpath=None
bott=None
shape_N_a=None
shape_N_b=None
shape_M12_a=None
shape_M12_b=None
shape_M21_a=None
shape_M21_b=None

for tmp in sys.argv:
    arg=tmp.split('=')
    if arg[0]=='datapath':
        datapath=arg[1]
    if arg[0]=='simulationpath':
        simulationpath=arg[1]
    #if arg[0]=='mutation': # theta or nSNPs
    #    mutation=arg[1]
    if arg[0]=='bottleneck': # Y or N
        bott=arg[1]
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
        CB = arg[1]
    if arg[0]=='N':
        N_bound.append(float(arg[1]))

shape_bound = [0.01, 5]
N_bound = [0.001, 20] # number of diploid individuals in the population
T_bound = [0.001, 20] # number of generations
M_bound = [0.001, 20] # 4.N.m , so the number of diploid migrant copies is 2.N.m

with open("config2pop.yaml", 'r', encoding='utf-8' ) as config_yaml:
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
Nref = (0+N_bound[1])/10
N_bound[0] /= Nref
N_bound[1] /= Nref
T_bound[0] /= (4*Nref)
T_bound[1] /= (4*Nref)

min_Tsc = T_bound[0]
max_Tsc = (0+T_bound[1])/2.0
min_Tam = 0.5

for tmp in sys.argv:
    arg=tmp.split('=')
    if arg[0]=='target':
        target=arg[1]
    if arg[0]=='modePrior':
        modePrior=arg[1]
    if arg[0]=='posteriorFile':
        posteriorFile=arg[1]

# get the posterior of a previous estimate to optimize, just in case
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    with open(posteriorFile, 'r', encoding = 'utf-8') as infile:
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

    if target == 'opti1':
        shapeOpti = 10
#    if target == 'opti2':
#        shapeOpti = 20
#    if target == 'opti3':
#        shapeOpti = 50
#    if target == 'opti4':
#        shapeOpti = 100
#    if target == 'opti5':
#        shapeOpti = 500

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
    theta = [ float(i) for i in infile.readline().strip().split("\t") ]
    rho = [ float(i) for i in infile.readline().strip().split("\t") ]
infile.close()

# number of loci
nLoci = len(L)

# sum of nsamA + nsamB
nsam_tot = [ nsamA[i] + nsamB[i]  for i in range(nLoci) ]

# SHARED PARAMETERS:
# param multilocus: values that will be printed in priorfile.txt.gz
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == "joint":
            used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            N1 = [ posterior['N1'][i] for i in used_posterior ]
            N2 = [ posterior['N2'][i] for i in used_posterior ]
            Na = [ posterior['Na'][i] for i in used_posterior ]
            if bott == 'Y':
                N1_bott = [ posterior['N1_bott'][i] for i in used_posterior ]
                N2_bott = [ posterior['N2_bott'][i] for i in used_posterior ]
            ## factor of local reduction in Ne. Model of "background selection"
            if Ne == '2N':
                shape_N_a = [ posterior['shape_N_a'][i] for i in used_posterior ]
                shape_N_b = [ posterior['shape_N_b'][i] for i in used_posterior ]
        if modePrior == "disjoint":
            used_posteriorN1 = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            used_posteriorN2 = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            used_posteriorNa = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            used_posteriorN1_bott = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            used_posteriorN2_bott = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            N1 = [ posterior['N1'][i] for i in used_posteriorN1 ]
            N2 = [ posterior['N2'][i] for i in used_posteriorN2 ]
            Na = [ posterior['Na'][i] for i in used_posteriorNa ]
            if bott == 'Y':
                N1_bott = [ posterior['N1_bott'][i] for i in used_posteriorN1_bott ]
                N2_bott = [ posterior['N2_bott'][i] for i in used_posteriorN2_bott ]
            ## factor of local reduction in Ne. Model of "background selection"
            if Ne == '2N':
                used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
                shape_N_a = [ posterior['shape_N_a'][i] for i in used_posterior ]
                shape_N_b = [ posterior['shape_N_b'][i] for i in used_posterior ]
        if modePrior == 'randomBeta':
            N1 = randomBeta(posterior['N1'], nMultilocus)
            N2 = randomBeta(posterior['N2'], nMultilocus)
            Na = randomBeta(posterior['Na'], nMultilocus)
            if bott == 'Y':
                N1_bott = randomBeta(posterior['N1_bott'], nMultilocus)
                N2_bott = randomBeta(posterior['N2_bott'], nMultilocus)
            ## factor of local reduction in Ne. Model of "background selection"
            if Ne == '2N':
                shape_N_a = randomBeta(posterior['shape_N_a'], nMultilocus)
                shape_N_b = randomBeta(posterior['shape_N_b'], nMultilocus)
    else:
        N1 = [ posterior['N1'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        N2 = [ posterior['N2'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        Na = [ posterior['Na'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        if bott == 'Y':
            N1_bott = [ posterior['N1_bott'] * i/0.5
                for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            N2_bott = [ posterior['N2_bott'] * i/0.5
                for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        ## factor of local reduction in Ne. Model of "background selection"
        if Ne == '2N':
            shape_N_a = [ posterior['shape_N_a'] * i/0.5
                    for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            shape_N_b = [ posterior['shape_N_b'] * i/0.5
                    for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
else:
    N1 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    N2 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    Na = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) #
    if bott == 'Y':
        N1_bott = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
        N2_bott = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    ## factor of local reduction in Ne. Model of "background selection"
    if Ne == '2N':
        shape_N_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
        shape_N_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)

## Migration rates
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == 'joint':
            if AB == '1':
                M12 = [ posterior['M12'][i] for i in used_posterior ]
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
                M21 = [ posterior['M21'][i] for i in used_posterior ]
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

        #disjoint is not used actually
        if modePrior == 'disjoint':
            if AB == '1':
                used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
                M12 = [ posterior['M12'][i] for i in used_posterior ]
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
                used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
                M21 = [ posterior['M21'][i] for i in used_posterior ]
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
        if modePrior == 'randomBeta':
            if AB == '1':
                M12 = randomBeta(posterior['M12'], nMultilocus)
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M12_a = randomBeta(posterior['shape_M12_a'], nMultilocus)
                        shape_M12_b = randomBeta(posterior['shape_M12_b'], nMultilocus)
                    else:
                        for post in range(nLines):
                            posterior['nBarriersM12'][post] = int(posterior['nBarriersM12'][post])
                            nBarriersM12 = randomBeta(posterior['nBarriersM12'], nMultilocus)
                        for i in range(nMultilocus):
                            nBarriersM12[i] = int(nBarriersM12[i])
                            nBarriersM12 = [ i if i <= nLoci else nLoci for i in nBarriersM12 ]
            else:
                M12 = [0]*nMultilocus
                shape_M12_a = [0]*nMultilocus
                shape_M12_b = [0]*nMultilocus
            if BA == '1':
                M21 = randomBeta(posterior['M21'], nMultilocus)
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M21_a = randomBeta(posterior['shape_M21_a'], nMultilocus)
                        shape_M21_b = randomBeta(posterior['shape_M21_b'], nMultilocus)
                    else:
                        for post in range(nLines):
                            posterior['nBarriersM21'][post] = int(posterior['nBarriersM21'][post])
                            nBarriersM21 = randomBeta(posterior['nBarriersM21'], nMultilocus)
                        for i in range(nMultilocus):
                            nBarriersM21[i] = int(nBarriersM21[i])
                            nBarriersM21 = [ i if i <= nLoci else nLoci for i in nBarriersM21 ]
            else:
                M21 = [0]*nMultilocus
                shape_M21_a = [0]*nMultilocus
                shape_M21_b = [0]*nMultilocus
    else:
        if AB == '1':
            M12 = [ posterior['M12'] * i/0.5
                    for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M12_a = [ posterior['shape_M12_a'] * i/0.5
                                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M12_b = [ posterior['shape_M12_b'] * i/0.5
                                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM12 = [ int(posterior['nBarriersM12'][i]) for i in used_posterior ]
                    nBarriersM12 = [ i if i <= nLoci else nLoci for i in nBarriersM12 ]
        else:
            M12 = [0]*nMultilocus
            shape_M12_a = [0]*nMultilocus
            shape_M12_b = [0]*nMultilocus

        if BA == '1':
            M21 = [ posterior['M21'] * i/0.5
                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M21_a = [ posterior['shape_M21_a'] * i/0.5
                                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M21_b = [ posterior['shape_M21_b'] * i/0.5
                                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM21 = [ int(posterior['nBarriersM21'][i])  for i in used_posterior ]
                    nBarriersM21 = [ i if i <= nLoci else nLoci for i in nBarriersM21 ]
        else:
            M21 = [0]*nMultilocus
            shape_M21_a = [0]*nMultilocus
            shape_M21_b = [0]*nMultilocus
else:
    if AB == '1':
        M12 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M12_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M12_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM12 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M12 = [0]*nMultilocus
        shape_M12_a = [0]*nMultilocus
        shape_M12_b = [0]*nMultilocus
    if BA == '1':
        M21 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M21_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M21_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM21 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M21 = [0]*nMultilocus
        shape_M21_a = [0]*nMultilocus
        shape_M21_b = [0]*nMultilocus

## times
## directly implementing shared and model specific parameters
epsilon = 0.001
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == 'joint':
            Tsplit = [ posterior['Tsplit'][i] for i in used_posterior ]
        if modePrior == 'randomBeta':
            Tsplit = randomBeta(posterior['Tsplit'], nMultilocus)
        else:
            used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            Tsplit = [ posterior['Tsplit'][i] for i in used_posterior ]

    else:
        Tsplit = [ posterior['Tsplit'] * i/0.5
                  for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]

else:
    Tsplit = uniform(low = T_bound[0], high = T_bound[1], size = nMultilocus)

if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == 'joint':
            if bott == 'Y':
                Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
            if (AB == '1' or BA == '1' ) and model == 'SC':
                Tsc = [ posterior['Tsc'][i]  for i in used_posterior ]
                Tsc = [ Tsc[i] if Tsc[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            elif (AB == '1' or BA == '1') and model == 'AM':
                Tam = [ posterior['Tam'][i]  for i in used_posterior ]
                Tam = [ Tam[i] if Tam[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc = [0] * nMultilocus
        if modePrior == 'disjoint':
            used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            Tsplit = [ posterior['Tsplit'][i]  for i in used_posterior ]
            Tsplit = [ Tsplit[i] if Tsplit[i]<Tsplit[i]
                     else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            if bott == 'Y':
                Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
            if (AB == '1' or BA == '1' ) and model == 'SC':
                used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
                Tsc = [ posterior['Tsc'][i]  for i in used_posterior ]
                Tsc = [ Tsc[i] if Tsc[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            elif (AB == '1' or BA == '1') and model == 'AM':
                used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
                Tam = [ posterior['Tam'][i]  for i in used_posterior ]
                Tam = [ Tam[i] if Tam[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc = [0] * nMultilocus
        if modePrior == 'randomBeta':
            if bott == 'Y':
                Tbott_1 = randomBeta(posterior['Tbott_1'], nMultilocus)
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                Tbott_2 = randomBeta(posterior['Tbott_2'], nMultilocus)
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit[i]/2.0
                           else Tsplit[i]/2.0 for i in range(nMultilocus) ]
            if (AB == '1' or BA == '1' ) and model == 'SC':
                Tsc = randomBeta(posterior['Tsc'], nMultilocus)
                Tsc = [ Tsc[i] if Tsc[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            elif (AB == '1' or BA == '1') and model == 'AM':
                Tam = randomBeta(posterior['Tam'], nMultilocus)
                Tam = [ Tam[i] if Tam[i]<Tsplit[i]
                          else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc = [0] * nMultilocus
    else:
        if bott == 'Y':
            Tbott_1 = [ posterior['Tbott_1'] * i/0.5
                       for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]
                else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tbott_2 = [ posterior['Tbott_2'] * i/0.5
                for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit[i]
                else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        if (AB == '1' or BA == '1') and model == 'SC':
            Tsc = [ posterior['Tsc'] * i/0.5
                for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsc = [ Tsc[i] if Tsc[i]<Tsplit[i]
                else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        elif (AB == '1' or BA == '1') and model == 'AM':
            Tam = [ posterior['Tam'] * i/0.5
                for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tam = [ Tam[i] if Tam[i]<Tsplit[i]
                else Tsplit[i]-epsilon for i in range(nMultilocus) ]
        else:
            Tsc = [0] * nMultilocus
else:
    Tsplit = [ uniform(low = T_bound[0], high = time_space*0.95*Tsplit[i], size = None)
                for i in range(nMultilocus) ]
    if bott == 'Y':
        Tbott_1 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit[i], size = None)
                for i in range(nMultilocus) ]
        Tbott_2 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit[i], size = None)
                for i in range(nMultilocus) ]

    if (AB == '1' or BA == '1') and model == 'SC':
        Tsc = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None)
                for i in range(nMultilocus) ]
    else:
        Tsc = [0] * nMultilocus

    if (AB == '1' or BA == '1') and model == 'AM':
        Tam = [ uniform(low = min_Tam*Tsplit[i], high = Tsplit[i], size = None)
                for i in range(nMultilocus) ]
    else:
        Tam = [0] * nMultilocus

## Exporting priorfile -
if bott == 'N' and (model in ('SI' 'SC')):
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\t\
          Tsplit\tTsc\t\
          M12\tshape_M12_a\tshape_M12_b\t\
          M21\tshape_M21_a\tshape_M21_b\n"
        for sim in range(nMultilocus):
            priorfile +=f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
          {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
          {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t\
          {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
          {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]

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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                         {nsamA[locus]}\t{nsamB[locus]}\t\
                         {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                         {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                         {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                         {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                         {Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))

        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()


    elif Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\tTsplit\tTsc\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                     {nsamA[locus]}\t{nsamB[locus]}\t\
                     {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                     {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                     {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                     {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

    elif Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\tTsc\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                    {Na[sim]:.5f}\t\
                    {Tsplit[sim]:.5f}\t\
                    {Tsc[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

    elif Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\t\
                Tsc\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {Na[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

# AM
#   hetero hetero
if bott == 'N' and model == 'AM':
    #for AM:
    #could be "topo1_AM_2M_2N" to define different models:
    #msnsam tbs 10000 -t tbs -r tbs tbs -I 3 tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs \
    #    -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -ej tbs 2 1 \
    # -en tbs 1 tbs -ej tbs 3 1 -eN tbs tbs\n"
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\tTsplit\tTam\t\
          M12\tshape_M12_a\tshape_M12_b\t\
          M21\tshape_M21_a\tshape_M21_b\t\n"

        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]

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

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ","")
                            )
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   hetero homoM
    elif Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\tTsplit\tTam\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   homoN heteroM
    elif Ne == '1N' and MigType == '2M':
       # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\tTam\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                    {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
#   homoN homoM
    elif Ne == '1N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\tTam\t\
                M12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t\
                    {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                            {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                            {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                            {nsamA[locus]}\t{nsamB[locus]}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                            {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                            {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                            {Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
# IM
#   hetero hetero
if bott == 'N' and model == 'IM':
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\tTsplit\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))

        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   hetero homoM
    if Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tshape_N_a\tshape_N_b\tTsplit\t\
                M12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   homoN heteroM
    if Ne == '1N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t{Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}"\
                        .replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
#   homoN homoM
    if Ne == '1N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tTsplit\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

## then repeat with bottleneck == Y:
if bott == 'Y' and (model in ('SI','SC')):
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
            Tsplit\tTsc\tTbott_1\tTbott_2\t\
            M12\tshape_M12_a\tshape_M12_b\t\
            M21\tshape_M21_a\tshape_M21_b\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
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

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
    elif Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
                Tsplit\tTsc\tTbott_1\tTbott_2\t\
                M12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
            N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
            N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

    elif Ne == '1N' and MigType == '2M':
        # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\t\
                Tsplit\tTsc\tTbott_1\tTbott_2\t\
                M12\tshape_M12_a\tshape_M12_b\t\
                M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

    elif Ne == '1N' and MigType == '1M':
        # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tTsplit\tTsc\tTbott_1\tTbott_2\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tsc[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsc[sim]:.5f}\t{Tsc[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
##AM
#   hetero hetero
if bott == 'Y' and model == 'AM':
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
            Tsplit\tTam\tTbott_1\tTbott_2\t\
            M12\tshape_M12_a\tshape_M12_b\t\
            M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t\
                {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                        {Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
#   hetero homoM
    elif Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
                Tsplit\tTam\tTbott_1\tTbott_2\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\n"
            priorfile = priorfile.replace("  ","")
            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
            N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
            N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   homoN heteroM
    elif Ne == '1N' and MigType == '2M':
       # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\t\
            Tsplit\tTam\tTbott_1\tTbott_2\t\
            M12\tshape_M12_a\tshape_M12_b\t\
            M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                {Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t\
                {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                      {nsamA[locus]}\t{nsamB[locus]}\t\
                      {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                      {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                      {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                      {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                      {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                      {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                      {nsamA[locus]}\t{nsamB[locus]}\t\
                      {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                      {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                      {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                      {Tam[sim]:.5f}\t{M12_vec[locus]:.5f}\t\
                      {Tam[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                      {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
#   homoN homoM
    elif Ne == '1N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\t\
            Tsplit\tTam\tTbott_1\tTbott_2\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tam[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\n"
            priorfile = priorfile.replace("  ","")

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M12[sim]:.5f}\t\
                        {Tam[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
# IM
#   hetero hetero
if bott == 'Y' and model == 'IM':
    if Ne == '2N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
            Tsplit\tTbott_1\tTbott_2\t\
            M12\tshape_M12_a\tshape_M12_b\t\
            M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   hetero homoM
    if Ne == '2N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tshape_N_a\tshape_N_b\t\
                Tsplit\tTbott_1\tTbott_2\t\
                M12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                {Na[sim]:.5f}\t\
                {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t\
                {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            # vectors of size 'nLoci' containing parameters
            scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
            median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
            N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
            N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
            Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
            N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
            N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()

#   homoN heteroM
    if Ne == '1N' and MigType == '2M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\t\
            Tsplit\tTbott_1\tTbott_2\t\
            M12\tshape_M12_a\tshape_M12_b\t\
            M21\tshape_M21_a\tshape_M21_b\t\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t\
                {M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\n"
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
            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
#   homoN homoM
    if Ne == '1N' and MigType == '1M':
    # param monolocus: values that will be read by ms
        priorfile = "N1\tN2\tNa\tN1_bott\tN2_bott\tTsplit\tTbott_1\tTbott_2\tM12\tM21\n"
        for sim in range(nMultilocus):
            priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{Na[sim]:.5f}\t{N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                {Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t\
                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\n"
            priorfile = priorfile.replace("  ","")

            for locus in range(nLoci):
                if mutation=='mu': # if mutations are conditionned on mu
                    print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
                else: # if mutation are conditionned on the number of SNPs
                    print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t\
                        {N1[sim]:.5f}\t{N2[sim]:.5f}\t\
                        {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                        {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                        {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                        {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]:.5f}".replace("  ",""))
        with gzip.open(f"{simulationpath}/priorfile.txt1.gz", "wt" ) as outfile:
            outfile.write(priorfile)
            outfile.close()
