#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
generate prior under a 4 population model
"""

import os
import sys
import gzip
from random import randint
from random import shuffle
import numpy
from numpy import median
from numpy.random import uniform
#from numpy.random import binomial
from numpy.random import beta
#from numpy.random import seed

#from numpy.random import seed
def produceBarriers(nLoc, nBarriers):
    """produces a vector of 0 (non barrier) or 1 (barrier), of size equal to the number of loci"""
    barriers = [0]*nBarriers + [1]*(nLoc-nBarriers)
    shuffle(barriers)
    return barriers

def randomBeta(posterior, nMultilocus):
    """ random beta to sample from posterior and rescale """
    estimate = median(posterior)
    a = 50.0
    b = 50.0
    scalar_tmp = beta(a=a, b=b, size=nMultilocus)
    scalar = [ i/(a/(a+b)) for i in scalar_tmp ]
    res = [ estimate * i for i in scalar ]
    return res

#these parameters will be read from config file instead of used as commandline arguments
list_topo = ['topo1', 'topo2','topo3']
list_model = ['SI','IM','AM','SC']
list_migration = ['1M','2M']
list_Ne = ['1N', '2N' ]
list_migdir = ['AB', 'AC', 'BC', 'BA', 'CA', 'CB', 'AD','DA', 'BD','DB','CD','DB']
list_mutation = ['mu', 'nSNPs']
list_bottleneck = ['Y', 'N' ]

#TO UPDATE:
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
HELP += "topo1 (A; ((B; C); D))\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs\033[0m\n\n" # topo1 : checked and valid !
HELP += "\t\033[1;32;40m#topo2 (A; (B; (C; D)))\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs\033[0m\n\n" # topo2 : checked and valid !
HELP += "\t\033[1;32;40m#topo3 ((A; B); (C; D))\033[0m\n\tmsnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\033[0m\n\n" # topo3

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

#TO UPDATE:
#if len(sys.argv) != 22:
#    print(help)
#    sys.exit()

datapath=None
simulationpath=None
model=None
nMultilocus=None
mutation=None
modeBarrier=None #defaults to beta
modePrior=None
MigType=None
Ne=None
Na=None
Na_12=None
Na_23=None
Na_24=None
Na_34=None
N1_bott=None
N2_bott=None
N3_bott=None
N4_bott=None
Tsplit=None
Tsplit_12=None
Tsplit_13=None
Tsplit_23=None
Tsplit_34=None
Tsplit_24=None
Tbott_1=None
Tbott_2=None
Tbott_3=None
Tbott_4=None
Tsc_12=None
Tsc_13=None
Tsc_14=None
Tsc_23=None
Tsc_24=None
Tsc_34=None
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
shape_M14_a=None
shape_M14_b=None
shape_M34_a=None
shape_M34_b=None
shape_M24_a=None
shape_M24_b=None
shape_M41_a=None
shape_M41_b=None
shape_M43_a=None
shape_M43_b=None
shape_M42_a=None
shape_M42_b=None
M12=None
M21=None
M13=None
M31=None
M23=None
M32=None
M14=None
M34=None
M24=None
M41=None
M43=None
M42=None

AB=None
BA=None
AC=None
CA=None
AD=None
DA=None
BC=None
CB=None
BD=None
DB=None
CD=None
DC=None
target=None
posteriorFile=None
N_bound = []
T_bound = []
M_bound = []
shape_bound = []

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
    if arg[0]=='AD':
        AD = arg[1]
    if arg[0]=='DA':
        DA = arg[1]
    if arg[0]=='BC':
        BC = arg[1]
    if arg[0]=='CB':
        CB = arg[1]
    if arg[0]=='BD':
        BD = arg[1]
    if arg[0]=='DB':
        DB = arg[1]
    if arg[0]=='CD':
        CD = arg[1]
    if arg[0]=='DC':
        DC = arg[1]
    if arg[0]=='N':
        N_bound.append(float(arg[1]))
    if arg[0]=='T':
        T_bound.append(float(arg[1]))
    if arg[0]=='M':
        M_bound.append(float(arg[1]))
    if arg[0]=='shape':
        shape_bound.append(float(arg[1]))
    if arg[0]=='target':
        target=arg[1]
    if arg[0]=='posteriorFile':
        posteriorFile=arg[1]

if datapath is None:
    print("please specify a path to the bpfile (for instance: datapath=/home/project\n")
    sys.exit()

if simulationpath is None:
    print("please specify a path to write the priorfile (for instance: datapath=/home/project\n")
    sys.exit()

if model is None:
    print("ERROR: please specify a correct model (i.e model=topo1, model=topo2 or model=topo3)\n")
    sys.exit()
if nMultilocus is None:
    print("ERROR: please specify a number of simulations to perform (for instance: nMultilocus=100)\n")
    sys.exit()
if AB is None or AB not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. A and B (i.e: AB=0 or AB=1)\n")
    sys.exit()
if AC is None or AC not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. A and C (i.e: AC=0 or AC=1)\n")
    sys.exit()
if AD is None or AD not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. A and D (i.e: AD=0 or AD=1)\n")
    sys.exit()
if BC is None or BC not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. B and C (i.e: BC=0 or BC=1)\n")
    sys.exit()
if BD is None or BD not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. B and D (i.e: BD=0 or BD=1)\n")
    sys.exit()
if CD is None or CD not in ['0', '1']:
    print("ERROR: please specify if there is migration or not between pop. C and D (i.e: CD=0 or CD=1)\n")
    sys.exit()

shape_bound = [0.01, 5]
N_bound = [0.001, 20] # number of diploid individuals in the population
T_bound = [0.001, 20] # number of generations
M_bound = [0.001, 20] # 4.N.m , so the number of diploid migrant copies is 2.N.m

with open("config4pop.yaml", 'r', encoding='utf-8' ) as config_yaml:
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
if len(N_bound)!=2:
    print("ERROR: please specify one bound of the prior distribution for N in coalescent units (N=0 or N=10)\n")
    sys.exit()
if len(T_bound)!=2:
    print("ERROR: please specify one bound of the prior distribution for T in coalescent units (T=0 or T=10)\n")
    sys.exit()
if len(M_bound)!=2:
    print("ERROR: please specify one bound of the prior distribution for M (M=0 or M=10 with M=4.N.m)\n")
    sys.exit()
if len(shape_bound)!=2:
    print("ERROR: please specify one bound of the prior distribution for shape parameters of beta distributions (shape=1, shape=10, etc...)\n")
    sys.exit()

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
    with open(posteriorFile , 'r', encoding='utf-8') as infile:
    #infile = open(posteriorFile, 'r')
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

shapeOpti = None
if target == 'opti1':
    shapeOpti = 10
if target == 'opti2':
    shapeOpti = 20
if target == 'opti3':
    shapeOpti = 50
if target == 'opti4':
    shapeOpti = 100
if target == 'opti5':
    shapeOpti = 500

# time_space
time_space = 0.9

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
    nsamD = [ int(i) for i in infile.readline().strip().split("\t") ]
    theta = [ float(i) for i in infile.readline().strip().split("\t") ]
    rho = [ float(i) for i in infile.readline().strip().split("\t") ]
infile.close()

# number of loci
nLoci = len(L)

# sum of nsamA + nsamB
nsam_tot = [ nsamA[i] + nsamB[i] + nsamC[i] + nsamD[i] for i in range(nLoci) ]
# param multilocus: values that will be printed in priorfile.txt
## N = N_pop_i / Nref
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == "joint":
            used_posterior = [ randint(0, nLines-1) if nLines>1 else 0 for i in range(nMultilocus) ]
            N1 = [ posterior['N1'] for i in range(nMultilocus) ]
            N2 = [ posterior['N2'] for i in range(nMultilocus) ]
            N3 = [ posterior['N3'] for i in range(nMultilocus) ]
            N4 = [ posterior['N4'] for i in range(nMultilocus) ]
            Na = [ posterior['Na'] for i in range(nMultilocus) ]

            if bott == 'Y':
                N1_bott = [ posterior['N1_bott'] for i in range(nMultilocus) ]
                N2_bott = [ posterior['N2_bott'] for i in range(nMultilocus) ]
                N3_bott = [ posterior['N3_bott'] for i in range(nMultilocus) ]
                N4_bott = [ posterior['N4_bott'] for i in range(nMultilocus) ]

            if topology == 'topo1':
                Na_23 = [ posterior['Na_23'] for i in range(nMultilocus) ]
                Na_24 = [ posterior['Na_24'] for i in range(nMultilocus) ]

            if topology == 'topo2':
                Na_34 = [ posterior['Na_34'] for i in range(nMultilocus) ]
                Na_24 = [ posterior['Na_24'] for i in range(nMultilocus) ]

            if topology == 'topo3':
                Na_12 = [ posterior['Na_12'] for i in range(nMultilocus) ]
                Na_34 = [ posterior['Na_34'] for i in range(nMultilocus) ]

            ## factor of local reduction in Ne. Model of "background selection"
            if Ne == '2N':
                shape_N_a = [ posterior['shape_N_a'][i] for i in used_posterior ]
                shape_N_b = [ posterior['shape_N_b'][i] for i in used_posterior ]

        if modePrior == 'randomBeta':
            N1 = randomBeta(posterior['N1'], nMultilocus)
            N2 = randomBeta(posterior['N2'], nMultilocus)
            N3 = randomBeta(posterior['N3'], nMultilocus)
            N4 = randomBeta(posterior['N4'], nMultilocus)
            Na = randomBeta(posterior['Na'], nMultilocus)

            if bott == 'Y':
                N1_bott = [ randomBeta(posterior['N1_bott'] , nMultilocus) ]
                N2_bott = [ randomBeta(posterior['N2_bott'] , nMultilocus) ]
                N3_bott = [ randomBeta(posterior['N3_bott'] , nMultilocus) ]
                N4_bott = [ randomBeta(posterior['N4_bott'] , nMultilocus) ]

            if  topology == 'topo1':
                Na_23 = randomBeta(posterior['Na_23'], nMultilocus)
                Na_24 = randomBeta(posterior['Na_24'], nMultilocus)

            if  topology == 'topo2':
                Na_34 = randomBeta(posterior['Na_34'], nMultilocus)
                Na_24 = randomBeta(posterior['Na_24'], nMultilocus)

            if  topology == 'topo3':
                Na_12 = randomBeta(posterior['Na_12'], nMultilocus)
                Na_34 = randomBeta(posterior['Na_34'], nMultilocus)
            ## factor of local reduction in Ne. Model of "background selection"
            if Ne == '2N':
                shape_N_a = randomBeta(posterior['shape_N_a'], nMultilocus)
                shape_N_b = randomBeta(posterior['shape_N_b'], nMultilocus)

    else:
        N1 = [ posterior['N1'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        N2 = [ posterior['N2'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        N3 = [ posterior['N3'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        N4 = [ posterior['N4'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        Na = [ posterior['Na'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]

        if bott == 'Y':
            N1_bott = [ posterior['N1_bott'] *i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size =nMultilocus) ]
            N2_bott = [ posterior['N2_bott'] *i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size =nMultilocus) ]
            N3_bott = [ posterior['N3_bott'] *i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size =nMultilocus) ]
            N4_bott = [ posterior['N4_bott'] *i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size =nMultilocus) ]

        if model == 'topo1':
            Na_23 = [ posterior['Na_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Na_24 = [ posterior['Na_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        if model == 'topo2':
            Na_34 = [ posterior['Na_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Na_24 = [ posterior['Na_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
        if model == 'topo3':
            Na_12 = [ posterior['Na_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Na_34 = [ posterior['Na_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]

        if Ne == '2N':
            ## factor of local reduction in Ne. Model of "background selection"
            shape_N_a = [ posterior['shape_N_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            shape_N_b = [ posterior['shape_N_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
else:
    N1 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    N2 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    N3 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    N4 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus)
    Na = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # N1N2-N3N4

    if bott == 'Y':
        N1_bott = uniform(low = min(N_bound), high = N1*0.8, size = nMultilocus)
        N2_bott = uniform(low = min(N_bound), high = N2*0.8, size = nMultilocus)
        N3_bott = uniform(low = min(N_bound), high = N3*0.8, size = nMultilocus)
        N4_bott = uniform(low = min(N_bound), high = N4*0.8, size = nMultilocus)

    if topology == 'topo1':
        Na_23 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N1 and N2
        Na_24 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N3 and N4
    if topology == 'topo2':
        Na_34 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N1 and N2
        Na_24 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N3 and N4
    if topology == 'topo3':
        Na_12 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N1 and N2
        Na_34 = uniform(low = min(N_bound), high = max(N_bound), size = nMultilocus) # ancestor between N1 and N2

    ## factor of local reduction in Ne. Model of "background selection"
    if Ne == '2N':
        shape_N_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
        shape_N_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)

## Migration rates
if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
    if target == 'gof':
        if modePrior == 'joint':
            if AB == '1':
                M12 = [ posterior['M12'] for i in range(nMultilocus) ]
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

            if AC == '1':
                M13 = [ posterior['M13'][i] for i in used_posterior ]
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
                M31 = [ posterior['M31'][i] for i in used_posterior ]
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
                M23 = [ posterior['M23'][i] for i in used_posterior ]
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
                M32 = [ posterior['M32'][i] for i in used_posterior ]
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

            if AD == '1':
                M14 = [ posterior['M14'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M14_a = [ posterior['shape_M14_a'][i] for i in used_posterior ]
                        shape_M14_b = [ posterior['shape_M14_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM14 = [ int(posterior['nBarriersM14'][i]) for i in used_posterior ]
                        nBarriersM14 = [ i if i <= nLoci else nLoci for i in nBarriersM14 ]
            else:
                M14 = [0]*nMultilocus
                shape_M14_a = [0]*nMultilocus
                shape_M14_b = [0]*nMultilocus

            if DA == '1':
                M41 = [ posterior['M41'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M41_a = [ posterior['shape_M41_a'][i] for i in used_posterior ]
                        shape_M41_b = [ posterior['shape_M41_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM41 = [ int(posterior['nBarriersM41'][i]) for i in used_posterior ]
                        nBarriersM41 = [ i if i <= nLoci else nLoci for i in nBarriersM41 ]
            else:
                M41 = [0]*nMultilocus
                shape_M41_a = [0]*nMultilocus
                shape_M41_b = [0]*nMultilocus


            if BD == '1':
                M24 = [ posterior['M24'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M24_a = [ posterior['shape_M24_a'][i] for i in used_posterior ]
                        shape_M24_b = [ posterior['shape_M24_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM24 = [ int(posterior['nBarriersM24'][i]) for i in used_posterior ]
                        nBarriersM24 = [ i if i <= nLoci else nLoci for i in nBarriersM24 ]
            else:
                M24 = [0]*nMultilocus
                shape_M24_a = [0]*nMultilocus
                shape_M24_b = [0]*nMultilocus

            if DB == '1':
                M42 = [ posterior['M42'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M42_a = [ posterior['shape_M42_a'][i] for i in used_posterior ]
                        shape_M42_b = [ posterior['shape_M42_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM42 = [ int(posterior['nBarriersM42'][i]) for i in used_posterior ]
                        nBarriersM42 = [ i if i <= nLoci else nLoci for i in nBarriersM42 ]
            else:
                M42 = [0]*nMultilocus
                shape_M42_a = [0]*nMultilocus
                shape_M42_b = [0]*nMultilocus

            if CD == '1':
                M34 = [ posterior['M34'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M34_a = [ posterior['shape_M34_a'][i] for i in used_posterior ]
                        shape_M34_b = [ posterior['shape_M34_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM34 = [ int(posterior['nBarriersM34'][i]) for i in used_posterior ]
                        nBarriersM34 = [ i if i <= nLoci else nLoci for i in nBarriersM34 ]
            else:
                M34 = [0]*nMultilocus
                shape_M34_a = [0]*nMultilocus
                shape_M34_b = [0]*nMultilocus

            if DC == '1':
                M43 = [ posterior['M43'] for i in range(nMultilocus) ]
                if MigType == '2M':
                    if modeBarrier == 'beta':
                        shape_M43_a = [ posterior['shape_M43_a'][i] for i in used_posterior ]
                        shape_M43_b = [ posterior['shape_M43_b'][i] for i in used_posterior ]
                    else:
                        nBarriersM43 = [ int(posterior['nBarriersM43'][i]) for i in used_posterior ]
                        nBarriersM43 = [ i if i <= nLoci else nLoci for i in nBarriersM43 ]
            else:
                M43 = [0]*nMultilocus
                shape_M43_a = [0]*nMultilocus
                shape_M43_b = [0]*nMultilocus

        #if modePrior == 'randomBeta':

            ##INSERT
            ##



    else:
        if AB == '1':
            M12 = [ posterior['M12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M12_a = [ posterior['shape_M12_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M12_b = [ posterior['shape_M12_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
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
                    shape_M21_a = [ posterior['shape_M21_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M21_b = [ posterior['shape_M21_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM21 = [ int(posterior['nBarriersM21'][i])  for i in used_posterior ]
                    nBarriersM21 = [ i if i <= nLoci else nLoci for i in nBarriersM21 ]

        else:
            M21 = [0]*nMultilocus
            shape_M21_a = [0]*nMultilocus
            shape_M21_b = [0]*nMultilocus

        if AC == '1':
            M13 = [ posterior['M13'] * i/0.5
                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M13_a = [ posterior['shape_M13_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M13_b = [ posterior['shape_M13_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM13 = [ int(posterior['nBarriersM13'][i])  for i in used_posterior ]
                    nBarriersM13 = [ i if i <= nLoci else nLoci for i in nBarriersM13 ]

        else:
            M13 = [0]*nMultilocus
            shape_M13_a = [0]*nMultilocus
            shape_M13_b = [0]*nMultilocus

        if CA == '1':
            M31 = [ posterior['M31'] * i/0.5
                   for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M31_a = [ posterior['shape_M31_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M31_b = [ posterior['shape_M31_b'] * i/0.5  for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM31 = [ int(posterior['nBarriersM31'][i])  for i in used_posterior ]
                    nBarriersM31 = [ i if i <= nLoci else nLoci for i in nBarriersM31 ]

        else:
            M31 = [0]*nMultilocus
            shape_M31_a = [0]*nMultilocus
            shape_M31_b = [0]*nMultilocus

        if BC == '1':
            M23 = [ posterior['M23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            M32 = [ posterior['M32'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M23_a = [ posterior['shape_M23_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M23_b = [ posterior['shape_M23_b'] * i/0.5  for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM23 = [ int(posterior['nBarriersM23'][i])  for i in used_posterior ]
                    nBarriersM23 = [ i if i <= nLoci else nLoci for i in nBarriersM23 ]

        else:
            M23 = [0]*nMultilocus
            shape_M23_a = [0]*nMultilocus
            shape_M23_b = [0]*nMultilocus

        if CB == '1':
            M32 = [ posterior['M32'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M32_a = [ posterior['shape_M32_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M32_b = [ posterior['shape_M32_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM32 = [ int(posterior['nBarriersM32'][i])  for i in used_posterior ]
                    nBarriersM32 = [ i if i <= nLoci else nLoci for i in nBarriersM32 ]
        else:
            M32 = [0]*nMultilocus
            shape_M32_a = [0]*nMultilocus
            shape_M32_b = [0]*nMultilocus

        if AD == '1':
            M14 = [ posterior['M14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M14_a = [ posterior['shape_M14_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M14_b = [ posterior['shape_M14_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM14 = [ int(posterior['nBarriersM14'][i])  for i in used_posterior ]
                    nBarriersM14 = [ i if i <= nLoci else nLoci for i in nBarriersM14 ]
        else:
            M14 = [0]*nMultilocus
            shape_M14_a = [0]*nMultilocus
            shape_M14_b = [0]*nMultilocus

        if DA == '1':
            M41 = [ posterior['M41'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M41_a = [ posterior['shape_M41_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M41_b = [ posterior['shape_M41_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM41 = [ int(posterior['nBarriersM41'][i])  for i in used_posterior ]
                    nBarriersM41 = [ i if i <= nLoci else nLoci for i in nBarriersM41 ]
        else:
            M41 = [0]*nMultilocus
            shape_M41_a = [0]*nMultilocus
            shape_M41_b = [0]*nMultilocus

        if BD == '1':
            M24 = [ posterior['M24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M24_a = [ posterior['shape_M24_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M24_b = [ posterior['shape_M24_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM24 = [ int(posterior['nBarriersM24'][i])  for i in used_posterior ]
                    nBarriersM24 = [ i if i <= nLoci else nLoci for i in nBarriersM24 ]
        else:
            M24 = [0]*nMultilocus
            shape_M24_a = [0]*nMultilocus
            shape_M24_b = [0]*nMultilocus

        if DB == '1':
            M42 = [ posterior['M42'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M42_a = [ posterior['shape_M42_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M42_b = [ posterior['shape_M42_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM42 = [ int(posterior['nBarriersM42'][i])  for i in used_posterior ]
                    nBarriersM42 = [ i if i <= nLoci else nLoci for i in nBarriersM42 ]
        else:
            M42 = [0]*nMultilocus
            shape_M42_a = [0]*nMultilocus
            shape_M42_b = [0]*nMultilocus


        if CD == '1':
            M34 = [ posterior['M34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M34_a = [ posterior['shape_M34_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M34_b = [ posterior['shape_M34_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM34 = [ int(posterior['nBarriersM34'][i])  for i in used_posterior ]
                    nBarriersM34 = [ i if i <= nLoci else nLoci for i in nBarriersM34 ]
        else:
            M34 = [0]*nMultilocus
            shape_M34_a = [0]*nMultilocus
            shape_M34_b = [0]*nMultilocus

        if DC == '1':
            M43 = [ posterior['M43'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            if MigType == '2M':
                if modeBarrier == 'beta':
                    shape_M43_a = [ posterior['shape_M43_a'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                    shape_M43_b = [ posterior['shape_M43_b'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                else:
                    nBarriersM43 = [ int(posterior['nBarriersM43'][i])  for i in used_posterior ]
                    nBarriersM43 = [ i if i <= nLoci else nLoci for i in nBarriersM43 ]
        else:
            M43 = [0]*nMultilocus
            shape_M43_a = [0]*nMultilocus
            shape_M43_b = [0]*nMultilocus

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

    if AC == '1':
        M13 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)

        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M13_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M13_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM13 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M13 = [0]*nMultilocus
        shape_M13_a = [0]*nMultilocus
        shape_M13_b = [0]*nMultilocus

    if CA == '1':
        M31 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M31_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M31_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M31 = [0]*nMultilocus
        shape_M31_a = [0]*nMultilocus
        shape_M31_b = [0]*nMultilocus

    if BC == '1':
        M23 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M23_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M23_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM23 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M23 = [0]*nMultilocus
        shape_M23_a = [0]*nMultilocus
        shape_M23_b = [0]*nMultilocus

    if CB == '1':
        M32 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M32_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M32_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M32 = [0]*nMultilocus
        shape_M32_a = [0]*nMultilocus
        shape_M32_b = [0]*nMultilocus

    if AD == '1':
        M14 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M14_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M14_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M14 = [0]*nMultilocus
        shape_M14_a = [0]*nMultilocus
        shape_M14_b = [0]*nMultilocus

    if DA == '1':
        M41 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M41_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M41_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M41 = [0]*nMultilocus
        shape_M41_a = [0]*nMultilocus
        shape_M41_b = [0]*nMultilocus

    if BD == '1':
        M24 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M24_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M24_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M24 = [0]*nMultilocus
        shape_M24_a = [0]*nMultilocus
        shape_M24_b = [0]*nMultilocus

    if DB == '1':
        M42 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M42_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M42_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M42 = [0]*nMultilocus
        shape_M42_a = [0]*nMultilocus
        shape_M42_b = [0]*nMultilocus

    if CD == '1':
        M34 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M34_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M34_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M34 = [0]*nMultilocus
        shape_M34_a = [0]*nMultilocus
        shape_M34_b = [0]*nMultilocus

    if DC == '1':
        M43 = uniform(low = min(M_bound), high = max(M_bound), size = nMultilocus)
        if MigType == '2M':
            if modeBarrier == 'beta':
                shape_M43_a = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
                shape_M43_b = uniform(low = min(shape_bound), high=max(shape_bound), size = nMultilocus)
            else:
                nBarriersM31 = [ randint(1, int(0.9*nLoci-1)) for i in range(nMultilocus) ]
    else:
        M43 = [0]*nMultilocus
        shape_M43_a = [0]*nMultilocus
        shape_M43_b = [0]*nMultilocus


## times
epsilon = 0.00001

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
        Tsplit = [ posterior['Tsplit'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]

else:
    Tsplit = uniform(low = T_bound[0], high = T_bound[1], size = nMultilocus)

if topology == 'topo1':
    if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
        if target == 'gof':
            if modePrior == 'joint':
                Tsplit_24 = [ posterior['Tsplit_24']  for i in range(nMultilocus) ]
                Tsplit_24 = [ Tsplit_24[i] if Tsplit_24[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
                Tsplit_23 = [ posterior['Tsplit_23']  for i in range(nMultilocus) ]
                Tsplit_23 = [ Tsplit_23[i] if Tsplit_23[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]

                if bott == 'Y':
                    Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
                    Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i]/2.0
                               else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                    Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
                    Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_23[i]/2.0
                               else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                    Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
                    Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_23[i]/2.0
                               else Tsplit[i]/2.0 for i in range(nMultilocus) ]
                    Tbott_4 = [ posterior['Tbott_4'][i]  for i in used_posterior ]
                    Tbott_4 = [ Tbott_4[i] if Tbott_4[i]<Tsplit_24[i]/2.0
                               else Tsplit[i]/2.0 for i in range(nMultilocus) ]

                if (AB == '1' or BA == '1' ) and model == 'SC':
                    Tsc_12 = [ posterior['Tsc_12']  for i in range(nMultilocus) ]
                    Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                elif (AB == '1' or BA == '1') and model == 'AM':
                    Tam_12 = [ posterior['Tam_12'][i]  for i in used_posterior ]
                    Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_23[i]
                              else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_12 = [0] * nMultilocus

                if (AC == '1' or CA == '1') and model == 'SC':
                    Tsc_13 = [ posterior['Tsc_13'][i]  for i in used_posterior ]
                    Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_23[i]
                              else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                elif (AC == '1' or CA == '1') and model == 'AM':
                    Tam_13 = [ posterior['Tam_13'][i]  for i in used_posterior ]
                    Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_23[i]
                        else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_13 = [0] * nMultilocus

                if (BC == '1' or CB == '1') and model == 'SC':
                    Tsc_23 = [ posterior['Tsc_23'] [i] for i in used_posterior ]
                    Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_23[i]
                        else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                elif (BC == '1' or CB == '1') and model == 'AM':
                    Tam_23 = [ posterior['Tam_23'][i]  for i in used_posterior ]
                    Tam_23 = [ Tam_23[i] if Tam_23[i]<Tsplit_23[i]
                        else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_23 = [0] * nMultilocus

                if (AD == '1' or DA == '1') and model == 'SC':
                    Tsc_14 = [ posterior['Tsc_14']  for i in range(nMultilocus) ]
                    Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<Tsplit_23[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
                elif (AD == '1' or DA == '1') and model == 'AM':
                    Tam_14 = [ posterior['Tam_14']  for i in range(nMultilocus) ]
                    Tam_14 = [ Tam_14[i] if Tam_14[i]<Tsplit_23[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_14 = [0] * nMultilocus

                if (BD == '1' or DB == '1') and model == 'SC':
                    Tsc_24 = [ posterior['Tsc_24']  for i in range(nMultilocus) ]
                    Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                elif (BD == '1' or DB == '1') and model == 'AM':
                    Tam_24 = [ posterior['Tam_24']  for i in range(nMultilocus) ]
                    Tam_24 = [ Tam_24[i] if Tam_24[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_24 = [0] * nMultilocus
                if (CD == '1' or DC == '1') and model == 'SC':
                    Tsc_34 = [ posterior['Tsc_34']  for i in range(nMultilocus) ]
                    Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                elif (CD == '1' or DC == '1') and model == 'AM':
                    Tam_34 = [ posterior['Tam_34']  for i in range(nMultilocus) ]
                    Tam_34 = [ Tam_34[i] if Tam_34[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
                else:
                    Tsc_34 = [0] * nMultilocus

        else:
            Tsplit_24 = [ posterior['Tsplit_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_24 = [ Tsplit_24[i] if Tsplit_24[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tsplit_23 = [ posterior['Tsplit_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_23 = [ Tsplit_23[i] if Tsplit_23[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]

            if bott == 'Y':
                Tbott_1 = [ posterior['Tbott_1'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit_24[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
                Tbott_2 = [ posterior['Tbott_2'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
                Tbott_3 = [ posterior['Tbott_3'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
                Tbott_4 = [ posterior['Tbott_4'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_4 = [ Tbott_4[i] if Tbott_4[i]<Tsplit[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]

            if (AB == '1' or BA == '1') and model == 'SC':
                Tsc_12 = [ posterior['Tsc_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            elif (AB == '1' or BA =='1') and model == 'AM':
                Tam_12 = [ posterior['Tam_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_12 = [0] * nMultilocus

            if (AC == '1' or CA == '1') and model == 'SC':
                Tsc_13 = [ posterior['Tsc_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            elif (AC == '1' or CA == '1') and model == 'AM':
                Tam_13 = [ posterior['Tam_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_13 = [0] * nMultilocus
            if (AD == '1' or DA =='1') and model == 'SC':
                Tsc_14 = [ posterior['Tsc_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<Tsplit_23[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            elif (AD == '1' or DA =='1') and model == 'AM':
                Tam_14 = [ posterior['Tam_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_14 = [ Tam_14[i] if Tam_14[i]<Tsplit_23[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_14 = [0] * nMultilocus
            if (BC == '1' or CB == '1') and model == 'SC':
                Tsc_23 = [ posterior['Tsc_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            elif (BC == '1' or CB == '1') and model == 'AM':
                Tam_23 = [ posterior['Tam_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_23 = [ Tam_23[i] if Tam_23[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_23 = [0] * nMultilocus
            if (BD == '1' or DB =='1') and model == 'SC':
                Tsc_24 = [ posterior['Tsc_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            elif (BD == '1' or DB =='1') and model == 'AM':
                Tam_24 = [ posterior['Tam_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_24 = [ Tam_24[i] if Tam_24[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_24 = [0] * nMultilocus
            if (CD == '1' or DC == '1') and model == 'SC':
                Tsc_34 = [ posterior['Tsc_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            elif (CD == '1' or DC == '1') and model == 'SC':
                Tam_34 = [ posterior['Tam_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_34 = [ Tam_34[i] if Tam_34[i]<Tsplit_23[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_34 = [0] * nMultilocus
    else:
        Tsplit_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None) for i in range(nMultilocus) ]
        Tsplit_23 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]

        #TO ADAPT DEPENDING ON TOPOLOGIES:
        if bott == 'Y':  #and model == 'SC':
            Tbott_1 = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None)  for i in range(nMultilocus) ]
            Tbott_2 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
            Tbott_3 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
            Tbott_4 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]

        if (AB == '1' or BA == '1') and model == 'SC':
            Tsc_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_12 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'SC':
            Tsc_13 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'SC':
            Tsc_14 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'SC':
            Tsc_23 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'SC':
            Tsc_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ] # maintenant limite par Tsplit_34 et non plus Tsplit_24
        else:
            Tsc_24 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'SC':
            Tsc_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_34 = [0] * nMultilocus
        if (AB == '1' or BA == '1') and model == 'AM':
            Tam_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_12 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'AM':
            Tam_13 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'AM':
            Tam_14 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'AM':
            Tam_23 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'AM':
            Tam_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ] # maintenant limite par Tsplit_34 et non plus Tsplit_24
        else:
            Tam_24 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'AM':
            Tam_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_23[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_34 = [0] * nMultilocus

if topology == 'topo2':
    if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
        if target == 'gof':
            Tsplit_24 = [ posterior['Tsplit_24'] for i in range(nMultilocus) ]
            Tsplit_24 = [ Tsplit_24[i] if Tsplit_24[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tsplit_34 = [ posterior['Tsplit_34'] for i in range(nMultilocus) ]
            Tsplit_34 = [ Tsplit_34[i] if Tsplit_34[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            if bott == 'Y':
                Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
                Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
                Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
                Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
                Tbott_4 = [ posterior['Tbott_4'][i]  for i in used_posterior ]
                Tbott_4 = [ Tbott_4[i] if Tbott_4[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]

            if (AB == '1' or BA =='1') and model == 'SC':
                Tsc_12 = [ posterior['Tsc_12'] for i in range(nMultilocus) ]
                Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_24[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_12 = [0] * nMultilocus
            if (AC == '1' or CA =='1') and model == 'SC':
                Tsc_13 = [ posterior['Tsc_13'] for i in range(nMultilocus) ]
                Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_13 = [0] * nMultilocus
            if (AD == '1' or DA =='1') and model == 'SC':
                Tsc_14 = [ posterior['Tsc_14'] for i in range(nMultilocus) ]
                Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<Tsplit_34[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_14 = [0] * nMultilocus
            if (BC == '1' or CB =='1') and model == 'SC':
                Tsc_23 = [ posterior['Tsc_23'] for i in range(nMultilocus) ]
                Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_23 = [0] * nMultilocus
            if (BD == '1' or DB =='1') and model == 'SC':
                Tsc_24 = [ posterior['Tsc_24'] for i in range(nMultilocus) ]
                Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_24 = [0] * nMultilocus
            if (CD == '1' or DC =='1') and model == 'SC':
                Tsc_34 = [ posterior['Tsc_34'] for i in range(nMultilocus) ]
                Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_34 = [0] * nMultilocus

            if (AB == '1' or BA =='1') and model == 'AM':
                Tam_12 = [ posterior['Tam_12'] for i in range(nMultilocus) ]
                Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_24[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_12 = [0] * nMultilocus
            if (AC == '1' or CA =='1') and model == 'AM':
                Tam_13 = [ posterior['Tam_13'] for i in range(nMultilocus) ]
                Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_13 = [0] * nMultilocus
            if (AD == '1' or DA =='1') and model == 'AM':
                Tam_14 = [ posterior['Tam_14'] for i in range(nMultilocus) ]
                Tam_14 = [ Tam_14[i] if Tam_14[i]<Tsplit_34[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_14 = [0] * nMultilocus
            if (BC == '1' or CB =='1') and model == 'AM':
                Tam_23 = [ posterior['Tam_23'] for i in range(nMultilocus) ]
                Tam_23 = [ Tam_23[i] if Tam_23[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_23 = [0] * nMultilocus
            if (BD == '1' or DB =='1') and model == 'AM':
                Tam_24 = [ posterior['Tam_24'] for i in range(nMultilocus) ]
                Tam_24 = [ Tam_24[i] if Tam_24[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_24 = [0] * nMultilocus
            if (CD == '1' or DC =='1') and model == 'AM':
                Tam_34 = [ posterior['Tam_34'] for i in range(nMultilocus) ]
                Tam_34 = [ Tam_34[i] if Tam_34[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_34 = [0] * nMultilocus

        else:
            Tsplit_24 = [ posterior['Tsplit_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_24 = [ Tsplit_24[i] if Tsplit_24[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tsplit_34 = [ posterior['Tsplit_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_34 = [ Tsplit_34[i] if Tsplit_34[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]

            if bott == 'Y':
                Tbott_1 = [ posterior['Tbott_1'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
                Tbott_3 = [ posterior['Tbott_3'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
                Tbott_2 = [ posterior['Tbott_2'] * i/0.5  for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_24[i] else Tsplit_24[i]-epsilon  for i in range(nMultilocus) ]
                Tbott_4 = [ posterior['Tbott_4'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_4 = [ Tbott_4[i] if Tbott_3[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]

            if (AB == '1' or BA == '1') and model =='SC':
                Tsc_12 = [ posterior['Tsc_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_24[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_12 = [0] * nMultilocus
            if (AC == '1' or CA == '1') and model =='SC':
                Tsc_13 = [ posterior['Tsc_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_13 = [0] * nMultilocus
            if (AD == '1' or DA == '1') and model =='SC':
                Tsc_14 = [ posterior['Tsc_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<Tsplit_34[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_14 = [0] * nMultilocus
            if (BC == '1' or CB == '1') and model =='SC':
                Tsc_23 = [ posterior['Tsc_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_23 = [0] * nMultilocus
            if (BD == '1' or DB == '1') and model =='SC':
                Tsc_24 = [ posterior['Tsc_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_24 = [0] * nMultilocus
            if (CD == '1' or DC == '1') and model =='SC':
                Tsc_34 = [ posterior['Tsc_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_34 = [0] * nMultilocus

            if (AB == '1' or BA == '1') and model =='AM':
                Tam_12 = [ posterior['Tam_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_24[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_12 = [0] * nMultilocus
            if (AC == '1' or CA == '1') and model =='AM':
                Tam_13 = [ posterior['Tam_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_13 = [0] * nMultilocus
            if (AD == '1' or DA == '1') and model =='AM':
                Tam_14 = [ posterior['Tam_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_14 = [ Tam_14[i] if Tam_14[i]<Tsplit_34[i] else Tsplit_24[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_14 = [0] * nMultilocus
            if (BC == '1' or CB == '1') and model =='AM':
                Tam_23 = [ posterior['Tam_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_23 = [ Tam_23[i] if Tam_23[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_23 = [0] * nMultilocus
            if (BD == '1' or DB == '1') and model =='AM':
                Tam_24 = [ posterior['Tam_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_24 = [ Tam_24[i] if Tam_24[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_24 = [0] * nMultilocus
            if (CD == '1' or DC == '1') and model =='AM':
                Tam_34 = [ posterior['Tam_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_34 = [ Tam_34[i] if Tam_34[i]<Tsplit_34[i] else Tsplit_23[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_34 = [0] * nMultilocus


    else:
        Tsplit_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None) for i in range(nMultilocus) ]
        Tsplit_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]
        #TO ADAPT DEPENDING ON TOPOLOGIES:
        if bott == 'Y':
            Tbott_1 = [ uniform(low = T_bound[0], high = time_space*0.8*Tsplit[i], size = None)  for i in range(nMultilocus) ]
            Tbott_2 = [ uniform(low = T_bound[0], high = time_space*0.8*min(Tsplit_24[i],Tsplit_34[i]), size = None) for i in range(nMultilocus) ]
            Tbott_3 = [ uniform(low = T_bound[0], high = time_space*0.8*min(Tsplit_34[i],Tsplit_24[i]), size = None) for i in range(nMultilocus) ]
            Tbott_4 = [ uniform(low = T_bound[0], high = time_space*0.8*min(Tsplit_34[i],Tsplit_24[i]), size = None) for i in range(nMultilocus) ]

        if (AB == '1' or BA == '1') and model == 'SC':
            Tsc_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_12 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'SC':
            Tsc_13 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'SC':
            Tsc_14 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'SC':
            Tsc_23 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'SC':
            Tsc_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ] # maintenant limite par Tsplit_34 et non plus Tsplit_24
        else:
            Tsc_24 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'SC':
            Tsc_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_34 = [0] * nMultilocus

        if (AB == '1' or BA == '1') and model == 'AM':
            Tam_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_24[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_12 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'AM':
            Tam_13 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'AM':
            Tam_14 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'AM':
            Tam_23 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'AM':
            Tam_24 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ] # maintenant limite par Tsplit_34 et non plus Tsplit_24
        else:
            Tam_24 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'AM':
            Tam_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_34 = [0] * nMultilocus


if topology == 'topo3':
    if target in ['opti1', 'opti2', 'opti3', 'opti4', 'opti5', 'gof']:
        if target == 'gof':
            Tsplit_12 = [ posterior['Tsplit_12'] for i in range(nMultilocus) ]
            Tsplit_12 = [ Tsplit_12[i] if Tsplit_12[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tsplit_34 = [ posterior['Tsplit_34'] for i in range(nMultilocus) ]
            Tsplit_34 = [ Tsplit_34[i] if Tsplit_34[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]

            if bott == 'Y':
                Tbott_2 = [ posterior['Tbott_2'][i]  for i in used_posterior ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_12[i]   else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
                Tbott_1 = [ posterior['Tbott_1'][i]  for i in used_posterior ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit_12[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
                Tbott_3 = [ posterior['Tbott_3'][i]  for i in used_posterior ]
                Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
                Tbott_4 = [ posterior['Tbott_4'][i]  for i in used_posterior ]
                Tbott_4 = [ Tbott_4[i] if Tbott_4[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]

            if (AB == '1' or BA =='1') and model == 'SC':
                Tsc_12 = [ posterior['Tsc_12'] for i in range(nMultilocus) ]
                Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_24[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_12 = [0] * nMultilocus
            if (AC == '1' or CA =='1') and model == 'SC':
                Tsc_13 = [ posterior['Tsc_13'] for i in range(nMultilocus) ]
                Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_13 = [0] * nMultilocus
            if (AD == '1' or DA =='1') and model == 'SC':
                Tsc_14 = [ posterior['Tsc_14'] for i in range(nMultilocus) ]
                Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_14 = [0] * nMultilocus
            if (BC == '1' or CB =='1') and model == 'SC':
                Tsc_23 = [ posterior['Tsc_23'] for i in range(nMultilocus) ]
                Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_23 = [0] * nMultilocus
            if (BD == '1' or DB =='1') and model == 'SC':
                Tsc_24 = [ posterior['Tsc_24'] for i in range(nMultilocus) ]
                Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_24 = [0] * nMultilocus
            if (CD == '1' or DC =='1') and model == 'SC':
                Tsc_34 = [ posterior['Tsc_34'] for i in range(nMultilocus) ]
                Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_34 = [0] * nMultilocus

            if (AB == '1' or BA =='1') and model == 'AM':
                Tam_12 = [ posterior['Tam_12'] for i in range(nMultilocus) ]
                Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_24[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_12 = [0] * nMultilocus
            if (AC == '1' or CA =='1') and model == 'AM':
                Tam_13 = [ posterior['Tam_13'] for i in range(nMultilocus) ]
                Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_13 = [0] * nMultilocus
            if (AD == '1' or DA =='1') and model == 'AM':
                Tam_14 = [ posterior['Tam_14'] for i in range(nMultilocus) ]
                Tam_14 = [ Tam_14[i] if Tam_14[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_14 = [0] * nMultilocus
            if (BC == '1' or CB =='1') and model == 'AM':
                Tam_23 = [ posterior['Tam_23'] for i in range(nMultilocus) ]
                Tam_23 = [ Tam_23[i] if Tam_23[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_23 = [0] * nMultilocus
            if (BD == '1' or DB =='1') and model == 'AM':
                Tam_24 = [ posterior['Tam_24'] for i in range(nMultilocus) ]
                Tam_24 = [ Tam_24[i] if Tam_24[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_24 = [0] * nMultilocus
            if (CD == '1' or DC =='1') and model == 'AM':
                Tam_34 = [ posterior['Tam_34'] for i in range(nMultilocus) ]
                Tam_34 = [ Tam_34[i] if Tam_34[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_34 = [0] * nMultilocus


        else:
            Tsplit_12 = [ posterior['Tsplit_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_12 = [ Tsplit_12[i] if Tsplit_12[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            Tsplit_34 = [ posterior['Tsplit_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
            Tsplit_34 = [ Tsplit_34[i] if Tsplit_34[i]<Tsplit[i] else Tsplit[i]-epsilon for i in range(nMultilocus) ]
            if bott == 'Y':
                Tbott_2 = [ posterior['Tbott_2'] * i/0.5  for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_2 = [ Tbott_2[i] if Tbott_2[i]<Tsplit_12[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
                Tbott_1 = [ posterior['Tbott_1'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_1 = [ Tbott_1[i] if Tbott_1[i]<Tsplit_12[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
                Tbott_3 = [ posterior['Tbott_3'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_3 = [ Tbott_3[i] if Tbott_3[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
                Tbott_4 = [ posterior['Tbott_4'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tbott_4 = [ Tbott_3[i] if Tbott_4[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]

            if (AB == '1' or BA == '1') and model == 'SC':
                Tsc_12 = [ posterior['Tsc_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_12 = [ Tsc_12[i] if Tsc_12[i]<Tsplit_24[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_12 = [0] * nMultilocus
            if (AC == '1' or CA == '1') and model == 'SC':
                Tsc_13 = [ posterior['Tsc_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_13 = [ Tsc_13[i] if Tsc_13[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_13 = [0] * nMultilocus
            if (AD == '1' or DA == '1') and model == 'SC':
                Tsc_14 = [ posterior['Tsc_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_14 = [ Tsc_14[i] if Tsc_14[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_14 = [0] * nMultilocus
            if (BC == '1' or CB == '1') and model == 'SC':
                Tsc_23 = [ posterior['Tsc_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_23 = [ Tsc_23[i] if Tsc_23[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_23 = [0] * nMultilocus
            if (BD == '1' or DB == '1') and model == 'SC':
                Tsc_24 = [ posterior['Tsc_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_24 = [ Tsc_24[i] if Tsc_24[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_24 = [0] * nMultilocus
            if (CD == '1' or DC == '1') and model == 'SC':
                Tsc_34 = [ posterior['Tsc_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tsc_34 = [ Tsc_34[i] if Tsc_34[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tsc_34 = [0] * nMultilocus

            if (AB == '1' or BA == '1') and model == 'AM':
                Tam_12 = [ posterior['Tam_12'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_12 = [ Tam_12[i] if Tam_12[i]<Tsplit_24[i] else Tsplit_12[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_12 = [0] * nMultilocus
            if (AC == '1' or CA == '1') and model == 'AM':
                Tam_13 = [ posterior['Tam_13'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_13 = [ Tam_13[i] if Tam_13[i]<Tsplit_34[i] else Tsplit_34[i]-epsilon for i in range(nMultilocus) ]
            else:
                Tam_13 = [0] * nMultilocus
            if (AD == '1' or DA == '1') and model == 'AM':
                Tam_14 = [ posterior['Tam_14'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_14 = [ Tam_14[i] if Tam_14[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_14 = [0] * nMultilocus
            if (BC == '1' or CB == '1') and model == 'AM':
                Tam_23 = [ posterior['Tam_23'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_23 = [ Tam_23[i] if Tam_23[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_23 = [0] * nMultilocus
            if (BD == '1' or DB == '1') and model == 'AM':
                Tam_24 = [ posterior['Tam_24'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_24 = [ Tam_24[i] if Tam_24[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_24 = [0] * nMultilocus
            if (CD == '1' or DC == '1') and model == 'AM':
                Tam_34 = [ posterior['Tam_34'] * i/0.5 for i in beta(a=shapeOpti, b=shapeOpti, size=nMultilocus) ]
                Tam_34 = [ Tam_34[i] if Tam_34[i]<min([Tsplit_12[i], Tsplit_34[i]]) else min([Tsplit_12[i], Tsplit_34[i]])-epsilon for i in range(nMultilocus) ]
            else:
                Tam_34 = [0] * nMultilocus

    else:
        Tsplit_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None) for i in range(nMultilocus) ]
        Tsplit_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit[i], size = None) for i in range(nMultilocus) ]
        if bott == 'Y':
            Tbott_1 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit_12[i], size = None)  for i in range(nMultilocus) ]
            Tbott_2 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit_12[i], size = None) for i in range(nMultilocus) ]
            Tbott_3 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
            Tbott_4 = [ uniform(low = T_bound[0], high = time_space*0.9*Tsplit_34[i], size = None) for i in range(nMultilocus) ]

        if (AB == '1' or BA == '1') and model == 'SC':
            Tsc_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_12[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_12 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'SC':
            Tsc_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tsc_34 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'SC':
            Tsc_13 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tsc_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'SC':
            Tsc_14 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tsc_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'SC':
            Tsc_23 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tsc_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'SC':
            Tsc_24 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tsc_24 = [0] * nMultilocus

        if (AB == '1' or BA == '1') and model == 'AM':
            Tam_12 = [ uniform(low = T_bound[0], high = time_space*Tsplit_12[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_12 = [0] * nMultilocus
        if (CD == '1' or DC == '1') and model == 'AM':
            Tam_34 = [ uniform(low = T_bound[0], high = time_space*Tsplit_34[i], size = None) for i in range(nMultilocus) ]
        else:
            Tam_34 = [0] * nMultilocus
        if (AC == '1' or CA == '1') and model == 'AM':
            Tam_13 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tam_13 = [0] * nMultilocus
        if (AD == '1' or DA == '1') and model == 'AM':
            Tam_14 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tam_14 = [0] * nMultilocus
        if (BC == '1' or CB == '1') and model == 'AM':
            Tam_23 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tam_23 = [0] * nMultilocus
        if (BD == '1' or DB == '1') and model == 'AM':
            Tam_24 = [ uniform(low = T_bound[0], high = time_space*min([Tsplit_12[i] , Tsplit_34[i]]), size = None) for i in range(nMultilocus) ]
        else:
            Tam_24 = [0] * nMultilocus


################################################################################
#PART2
#export - all topologies without bottleneck
if topology == "topo1":
    if bott == 'N' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':

            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                    {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                    {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                    {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                    {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                    {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]


                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))


            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                                {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                                {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


############################################################################
#### AM MODELS TOPO1  BOT N
############################################################################
    if bott == 'N' and model == 'AM':
        if Ne == '2N' and MigType == '2M':

            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                                {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                                {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]


                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                                {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                                {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                                {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                                {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))


            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


############################################################################
#### IM MODELS TOPO1 BOT N
############################################################################
    if bott == 'N' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
            #could be "topo1_IM_constant_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]


                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tTsplit_23\tTsplit_24\tTsplit\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t\
                               {M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t\
                               {M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                        {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t\
                        {nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
#            SI -- SC --- BOTTLENECK
################################################################################
    if bott == 'Y' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':

            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\t\
            Tbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tTbott_1\tTbott_2\tTbott_3\tTbott_4\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
 
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t\
                               {M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t\
                               {M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]


                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                                {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\t{Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                                {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
##### TOPO 1 AM -BOT Y
################################################################################
    if bott == 'Y' and model == 'AM':
        if Ne == '2N' and MigType == '2M':

            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\t\
            Tbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tTbott_1\tTbott_2\tTbott_3\tTbott_4\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t\
                               {M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\t{Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
####  TOPO 1 IM - BOT Y
################################################################################
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':

            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\t\
                    Tbott_1\tTbott_2\tTbott_3\tTbott_4\t\
                    M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                                {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t{M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t{M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t{M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t{M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                            {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                            {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t{M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t{M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t{M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t{M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                            {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                            {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_23_vec = [ Na_23[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]


                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
            # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            priorfile = "N1\tN2\tN3\tN4\tNa_23\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_23\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\t\
            M13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\t\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_23[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_23[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]}\t{theta[locus]}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))
                    else: # if mutation are conditionned on the number of SNPs
                        print(f"{nsam_tot[locus]}\t{int(nSNPs[locus])}\t{rho[locus]}\t{L[locus]}\t{nsamA[locus]}\t{nsamB[locus]}\t{nsamC[locus]}\t{nsamD[locus]}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_23[sim]:.5f}\t{Tsplit_23[sim]:.5f}\t{Na_23[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace("  ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#------------------------------------------------------------------------------
################################################################################
################################################################################
#
#                   TOPO2 NOW
#
################################################################################
################################################################################
#------------------------------------------------------------------------------

if topology == "topo2":
    if bott == 'N' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                             {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                             {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                             {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                             {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                             {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                             {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                             {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                             {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                {M13[sim]:.5f}\t{M31[sim]:.5f}{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                        {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t\
                                {nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                    outfile.write(priorfile)
                    outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ","")) 

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tTsc_23\tTsc_24\tTsc_14\tTsc_12\tTsc_13\tTsc_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                            {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                            {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                            {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                            {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                            {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                            {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                            {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                            {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                            {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                            {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                            {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                            {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                            {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
#------------------------------------------------------------------------------
#                    AM MODEL - TOPO2 - CONSTANT ET BOTT
#------------------------------------------------------------------------------
################################################################################

    if bott == 'N' and model =='AM':
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                        outfile.write(priorfile)
                        outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                            {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                            {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                            {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                            {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                            {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                            {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                            {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                            {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                            {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                            {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                            {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                            {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                            {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                            {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and model =='AM':
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                        outfile.write(priorfile)
                        outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tTam_23\tTam_24\tTam_14\tTam_12\tTam_13\tTam_34\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()


#------------------------------------------------------------------------------
#                    IM MODEL - TOPO2 - CONSTANT ET BOTT
#------------------------------------------------------------------------------

if topology == "topo2":
    if bott == 'N' and model == 'IM':
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                        outfile.write(priorfile)
                        outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tTsplit_34\tTsplit_24\tTsplit\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':

    #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
        # param monolocus: values that will be read by ms
            priorfile =  "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tM31\tM24\tM42\t\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                Na_24_vec = [ Na_24[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                        outfile.write(priorfile)
                        outfile.close()

        elif Ne == '1N' and MigType == '2M':
                #could be "topo1_SC_2M_2N" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                             {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                             {Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                             {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                             {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                             {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                             {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                             {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                             {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
               #could be "topo2_SC_constant_1N_1M" to define different models: msnsam tbs 10000 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs  -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs  -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 2 4 0 -em tbs 4 2 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs\n" # no migration
    # param monolocus: values that will be read by ms
            priorfile = "N1\tN2\tN3\tN4\tNa_34\tNa_24\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_34\tTsplit_24\tTsplit\tM13\tM31\tM24\tM42\tM12\tM21\tM23\tM32\tM14\tM41\tM34\tM43\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na_24[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t\
                               {Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                for locus in range(nLoci):
                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 3 tbs -m 3 1 tbs -m 2 4 tbs -m 4 2 tbs -m 1 2 tbs -m 2 1 tbs -m 2 3 tbs -m 3 2 tbs -m 1 4 tbs -m 4 1 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 3 4 0 -em tbs 4 3 0 -em tbs 3 2 0 -em tbs 2 3 0 -em tbs 3 1 0 -em tbs 1 3 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 2 1 0 -em tbs 1 2 0 -em tbs 4 1 0 -em tbs 1 4 0 -ej tbs 3 4 -en tbs 4 tbs -ej tbs 4 2 -en tbs 2 tbs -ej tbs 2 1 -eN tbs tbs
                    if mutation=='mu': # if mutations are conditionned on mu
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit_24[sim]:.5f}\t{Tsplit_24[sim]:.5f}\t{Na_24[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#------------------------------------------------------------------------------
################################################################################
################################################################################
#
#                   TOPO 3
#
################################################################################
################################################################################
#------------------------------------------------------------------------------
if topology == "topo3":
    if bott == 'N' and (model in ('SI' 'SC')):
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\t\
             shape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\t\
             M14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and (model in ('SI','SC')):
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTsc_12\tTsc_13\tTsc_14\tTsc_23\tTsc_24\tTsc_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tsc_12[sim]:.5f}\t{Tsc_13[sim]:.5f}\t{Tsc_14[sim]:.5f}\t{Tsc_23[sim]:.5f}\t{Tsc_24[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsc_12[sim]:.5f}\t{Tsc_12[sim]:.5f}\t\
                                {Tsc_13[sim]:.5f}\t{Tsc_13[sim]:.5f}\t\
                                {Tsc_14[sim]:.5f}\t{Tsc_14[sim]:.5f}\t\
                                {Tsc_23[sim]:.5f}\t{Tsc_23[sim]:.5f}\t\
                                {Tsc_24[sim]:.5f}\t{Tsc_24[sim]:.5f}\t\
                                {Tsc_34[sim]:.5f}\t{Tsc_34[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
##### AM - TOPO3 - BOT N and BOT Y
################################################################################
    if bott == 'N' and model =='AM':
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\t\
            M13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\t\
             shape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\t\
             M14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and model == 'AM':
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12_vec[locus]:.5f}\t{Tam_12[sim]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13_vec[locus]:.5f}\t{Tam_13[sim]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14_vec[locus]:.5f}\t{Tam_14[sim]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24_vec[locus]:.5f}\t{Tam_24[sim]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23_vec[locus]:.5f}\t{Tam_23[sim]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34_vec[locus]:.5f}\t{Tam_34[sim]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tTam_12\tTam_13\tTam_14\tTam_23\tTam_24\tTam_34\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {Tam_12[sim]:.5f}\t{Tam_13[sim]:.5f}\t{Tam_14[sim]:.5f}\t{Tam_23[sim]:.5f}\t{Tam_24[sim]:.5f}\t{Tam_34[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{M32[sim]:.5f}\t{M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tam_12[sim]:.5f}\t{M12[sim]:.5f}\t{Tam_12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {Tam_13[sim]:.5f}\t{M13[sim]:.5f}\t{Tam_13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {Tam_14[sim]:.5f}\t{M14[sim]:.5f}\t{Tam_14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {Tam_24[sim]:.5f}\t{M24[sim]:.5f}\t{Tam_24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {Tam_23[sim]:.5f}\t{M23[sim]:.5f}\t{Tam_23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {Tam_34[sim]:.5f}\t{M34[sim]:.5f}\t{Tam_34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

################################################################################
#  IM TOPO3
################################################################################
    if bott == 'N' and model == 'IM' :
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                              {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                              {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                              {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                              {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                              {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                              {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                              {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                              {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                              {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                              {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                              {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                              {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                              {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                              {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                              {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                              {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                              {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                              {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                              {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                              {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tTsplit_12\tTsplit_34\tTsplit\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\t{M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

#do bott:
    if bott == 'Y' and model == 'IM':
        if Ne == '2N' and MigType == '2M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tshape_M13_a\t\
            shape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\t\
            M23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '2N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tshape_N_a\tshape_N_b\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t{shape_N_a[sim]:.5f}\t{shape_N_b[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t\
                               {Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")

                # vectors of size 'nLoci' containing parameters
                scalar_N = beta(shape_N_a[sim], shape_N_b[sim], size=nLoci)
                median_beta =  shape_N_a[sim] / (shape_N_a[sim] + shape_N_b[sim])
                N1_vec = [ N1[sim]*i/median_beta for i in scalar_N ]
                N2_vec = [ N2[sim]*i/median_beta for i in scalar_N ]
                N3_vec = [ N3[sim]*i/median_beta for i in scalar_N ]
                N4_vec = [ N4[sim]*i/median_beta for i in scalar_N ]
                Na_vec = [ Na[sim]*i/median_beta for i in scalar_N ]
                Na_12_vec = [ Na_12[sim]*i/median_beta for i in scalar_N ]
                Na_34_vec = [ Na_34[sim]*i/median_beta for i in scalar_N ]
                N1_bott_vec = [ N1_bott[sim]*i/median_beta for i in scalar_N ]
                N2_bott_vec = [ N2_bott[sim]*i/median_beta for i in scalar_N ]
                N3_bott_vec = [ N3_bott[sim]*i/median_beta for i in scalar_N ]
                N4_bott_vec = [ N4_bott[sim]*i/median_beta for i in scalar_N ]


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1_vec[locus]:.5f}\t{N2_vec[locus]:.5f}\t{N3_vec[locus]:.5f}\t{N4_vec[locus]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott_vec[locus]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott_vec[locus]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott_vec[locus]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott_vec[locus]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12_vec[locus]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34_vec[locus]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na_vec[locus]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '2M':
            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\tshape_M13_a\tshape_M13_b\tM31\tshape_M31_a\tshape_M31_b\tM24\tshape_M24_a\tshape_M24_b\tM42\tshape_M42_a\tshape_M42_b\tM12\tshape_M12_a\tshape_M12_b\tM21\tshape_M21_a\tshape_M21_b\tM23\tshape_M23_a\tshape_M23_b\tM32\tshape_M32_a\tshape_M32_b\tM14\tshape_M14_a\tshape_M14_b\tM41\tshape_M41_a\tshape_M41_b\tM34\tshape_M34_a\tshape_M34_b\tM43\tshape_M43_a\tshape_M43_b\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{shape_M13_a[sim]:.5f}\t{shape_M13_b[sim]:.5f}\t{M31[sim]:.5f}\t{shape_M31_a[sim]:.5f}\t{shape_M31_b[sim]:.5f}\t\
                               {M24[sim]:.5f}\t{shape_M24_a[sim]:.5f}\t{shape_M24_b[sim]:.5f}\t{M42[sim]:.5f}\t{shape_M42_a[sim]:.5f}\t{shape_M42_b[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{shape_M12_a[sim]:.5f}\t{shape_M12_b[sim]:.5f}\t{M21[sim]:.5f}\t{shape_M21_a[sim]:.5f}\t{shape_M21_b[sim]:.5f}\t\
                               {M23[sim]:.5f}\t{shape_M23_a[sim]:.5f}\t{shape_M23_b[sim]:.5f}\t{M32[sim]:.5f}\t{shape_M32_a[sim]:.5f}\t{shape_M32_b[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{shape_M14_a[sim]:.5f}\t{shape_M14_b[sim]:.5f}\t{M41[sim]:.5f}\t{shape_M41_a[sim]:.5f}\t{shape_M41_b[sim]:.5f}\t\
                               {M34[sim]:.5f}\t{shape_M34_a[sim]:.5f}\t{shape_M34_b[sim]:.5f}\t{M43[sim]:.5f}\t{shape_M43_a[sim]:.5f}\t{shape_M43_b[sim]}\n"
                priorfile = priorfile.replace(" ","")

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

                if AD == '1':
                    if modeBarrier == "beta":
                        scalar_M14 = beta(shape_M14_a[sim], shape_M14_b[sim], size = nLoci)
                        median_beta =  shape_M14_a[sim] / (shape_M14_a[sim] + shape_M14_b[sim])
                        M14_vec = [ M14[sim] * i/median_beta for i in scalar_M14 ]
                    else:
                        M14_vec =[ M14[sim]*i for i in produceBarriers(nLoci, nBarriersM14[sim]) ]
                else:
                    M14_vec = [0]*nLoci

                if DA == '1':
                    if modeBarrier == "beta":
                        scalar_M41 = beta(shape_M41_a[sim], shape_M41_b[sim], size = nLoci)
                        median_beta =  shape_M41_a[sim] / (shape_M41_a[sim] + shape_M41_b[sim])
                        M41_vec = [ M41[sim] * i/median_beta for i in scalar_M41 ]
                    else:
                        M41_vec =[ M41[sim]*i for i in produceBarriers(nLoci, nBarriersM41[sim]) ]

                else:
                    M41_vec = [0]*nLoci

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

                if BD == '1':
                    if modeBarrier == "beta":
                        scalar_M24 = beta(shape_M24_a[sim], shape_M24_b[sim], size = nLoci)
                        median_beta =  shape_M24_a[sim] / (shape_M24_a[sim] + shape_M24_b[sim])
                        M24_vec = [ M24[sim] * i/median_beta for i in scalar_M24 ]
                    else:
                        M24_vec =[ M24[sim]*i for i in produceBarriers(nLoci, nBarriersM24[sim]) ]
                else:
                    M24_vec = [0]*nLoci
                if DB == '1':
                    if modeBarrier == "beta":
                        scalar_M42 = beta(shape_M42_a[sim], shape_M42_b[sim], size = nLoci)
                        median_beta =  shape_M42_a[sim] / (shape_M42_a[sim] + shape_M42_b[sim])
                        M42_vec = [ M42[sim] * i/median_beta for i in scalar_M42 ]
                    else:
                        M42_vec =[ M42[sim]*i for i in produceBarriers(nLoci, nBarriersM42[sim]) ]

                else:
                    M42_vec = [0]*nLoci

                if CD == '1':
                    if modeBarrier == "beta":
                        scalar_M34 = beta(shape_M34_a[sim], shape_M34_b[sim], size = nLoci)
                        median_beta =  shape_M34_a[sim] / (shape_M34_a[sim] + shape_M34_b[sim])
                        M34_vec = [ M34[sim] * i/median_beta for i in scalar_M34 ]
                    else:
                        M34_vec =[ M34[sim]*i for i in produceBarriers(nLoci, nBarriersM34[sim]) ]
                else:
                    M34_vec = [0]*nLoci

                if DC == '1':
                    if modeBarrier == "beta":
                        scalar_M43 = beta(shape_M43_a[sim], shape_M43_b[sim], size = nLoci)
                        median_beta =  shape_M43_a[sim] / (shape_M43_a[sim] + shape_M43_b[sim])
                        M43_vec = [ M43[sim] * i/median_beta for i in scalar_M43 ]
                    else:
                        M43_vec =[ M43[sim]*i for i in produceBarriers(nLoci, nBarriersM43[sim]) ]

                else:
                    M43_vec = [0]*nLoci

                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12_vec[locus]:.5f}\t{M21_vec[locus]:.5f}\t\
                                {M13_vec[locus]:.5f}\t{M31_vec[locus]:.5f}\t\
                                {M14_vec[locus]:.5f}\t{M41_vec[locus]:.5f}\t\
                                {M23_vec[locus]:.5f}\t{M32_vec[locus]:.5f}\t\
                                {M24_vec[locus]:.5f}\t{M42_vec[locus]:.5f}\t\
                                {M34_vec[locus]:.5f}\t{M43_vec[locus]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()

        elif Ne == '1N' and MigType == '1M':
            # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs
            # param monolocus: values that will be read by ms

            priorfile = "N1\tN2\tN3\tN4\tNa_12\tNa_34\tNa\tN1_bott\tN2_bott\tN3_bott\tN4_bott\tTsplit_12\tTsplit_34\tTsplit\tTbott_1\tTbott_2\tTbott_3\tTbott_4\tM13\t\t\tM31\t\t\tM24\t\t\tM42\t\t\tM12\t\t\tM21\t\t\tM23\t\t\tM32\t\t\tM14\t\t\tM41\t\t\tM34\t\t\tM43\t\t\n"
            for sim in range(nMultilocus):
                priorfile += f"{N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t{Na_12[sim]:.5f}\t{Na_34[sim]:.5f}\t{Na[sim]:.5f}\t\
                               {N1_bott[sim]:.5f}\t{N2_bott[sim]:.5f}\t{N3_bott[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                               {Tsplit_12[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Tbott_1[sim]:.5f}\t{Tbott_2[sim]:.5f}\t{Tbott_3[sim]:.5f}\t{Tbott_4[sim]:.5f}\t\
                               {M13[sim]:.5f}\t{M31[sim]:.5f}\t{M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                               {M12[sim]:.5f}\t{M21[sim]:.5f}\t{M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                               {M14[sim]:.5f}\t{M41[sim]:.5f}\t{M34[sim]:.5f}\t{M43[sim]:.5f}\n"
                priorfile = priorfile.replace(" ","")


                    # msnsam tbs nSIMULATIONS -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -m 1 2 tbs -m 2 1 tbs -m 1 3 tbs -m 3 1 tbs -m 1 4 tbs -m 4 1 tbs -m 2 3 tbs -m 3 2 tbs -m 2 4 tbs -m 4 2 tbs -m 3 4 tbs -m 4 3 tbs -em tbs 1 2 0 -em tbs 2 1 0 -em tbs 1 3 0 -em tbs 3 1 0 -em tbs 1 4 0 -em tbs 4 1 0 -em tbs 2 3 0 -em tbs 3 2 0 -em tbs 2 4 0 -em tbs 4 2 0 -em tbs 3 4 0 -em tbs 4 3 0 -ej tbs 2 1 -en tbs 1 tbs -ej tbs 4 3 -en tbs 3 tbs -ej tbs 3 1 -eN tbs tbs        for locus in range(nLoci):
                for locus in range(nLoci):
                    if mutation=='mu':
                        print(f"{nsam_tot[locus]:.5f}\t{theta[locus]:.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))
                    else:
                        print(f"{nsam_tot[locus]:.5f}\t{int(nSNPs[locus]):.5f}\t{rho[locus]:.5f}\t{L[locus]:.5f}\t{nsamA[locus]:.5f}\t{nsamB[locus]:.5f}\t{nsamC[locus]:.5f}\t{nsamD[locus]:.5f}\t\
                                {N1[sim]:.5f}\t{N2[sim]:.5f}\t{N3[sim]:.5f}\t{N4[sim]:.5f}\t\
                                {M12[sim]:.5f}\t{M21[sim]:.5f}\t\
                                {M13[sim]:.5f}\t{M31[sim]:.5f}\t\
                                {M14[sim]:.5f}\t{M41[sim]:.5f}\t\
                                {M23[sim]:.5f}\t{M32[sim]:.5f}\t\
                                {M24[sim]:.5f}\t{M42[sim]:.5f}\t\
                                {M34[sim]:.5f}\t{M43[sim]:.5f}\t\
                                {Tbott_1[sim]:.5f}\t{N1_bott[sim]:.5f}\t\
                                {Tbott_2[sim]:.5f}\t{N2_bott[sim]:.5f}\t\
                                {Tbott_3[sim]:.5f}\t{N3_bott[sim]:.5f}\t\
                                {Tbott_4[sim]:.5f}\t{N4_bott[sim]:.5f}\t\
                                {Tsplit_12[sim]:.5f}\t{Tsplit_12[sim]:.5f}\t{Na_12[sim]:.5f}\t\
                                {Tsplit_34[sim]:.5f}\t{Tsplit_34[sim]:.5f}\t{Na_34[sim]:.5f}\t\
                                {Tsplit[sim]:.5f}\t{Tsplit[sim]:.5f}\t{Na[sim]}".replace(" ",""))

            with gzip.open(f"{simulationpath}/priorfile.txt.gz", "wt" ) as outfile:
                outfile.write(priorfile)
                outfile.close()
