#!/usr/bin/env pypy
# assumes three populations with the following species tree:
# ((A,B),C)
import os
import sys
timeStamp = sys.argv[1]
#outgroup = inst(sys.argv[2])

def cr_sqrt(x):
    # returns the square root of a list of variables [x]
    if x == 0.0:
        return 0.0
    else:
        M = 1.0
        xN = x 
        while xN >= 2.0:
            xN = 0.25*xN
            M = 2.0*M
        while xN < 0.5:
            xN = 4.0*xN
            M = 0.5*M
        A = xN
        B = 1.0-xN
        while 1==1:
            A = A*(1.0+0.5*B)
            B = 0.25*(3.0+B)*B*B
            if B < 1.0E-15:
                return A*M


def cr_sum(x):
    # returns the sum of a list by removing 'na' values (-9)
    x2 = [ i for i in x if i!=-9 ]
    if len(x2) != 0:
        return(sum(x2))
    else:
        return(-9)


def cr_mean(x):
    # returns the mean of a list
    # removes the 'na' values from the list (-9)
    x2 = [ i for i in x if i!=-9 ] # -9 = 'na' value
    nElement = len(x2)
    if nElement == 0:
        return(-9)
    else:
        return(sum(x2)/(1.0 * nElement))

def cr_std(x, exp_X):
    # returns the standard variation of a list
    # removes the 'na' values from the list (-9)
    x2 = [ i for i in x if i!=-9 ] # -9 = 'na' value
    nElement = len(x2)
    if nElement == 0:
        return(-9)
    else:
        if sum(x2) == 0:
            return(0)
        else:
            A = sum( [ i**2 for i in x2 ] )
            A = A/(1.0 * nElement)
            return(cr_sqrt(A-exp_X**2))


def cr_pearsonR(x, y):
    # computes correlation between arrays x and y
    ## removes 'na' values (-9)
    x2 = [ x[i] for i in range(len(x)) if x[i]!=-9 and y[i]!=-9 ]
    y2 = [ y[i] for i in range(len(y)) if x[i]!=-9 and y[i]!=-9 ]
    
    sumXi = 0.0
    sumYi = 0.0
    sumSquareX = 0.0
    sumSquareY = 0.0
    sumXiYi = 0.0
    
    nX = len(x2)

    if nX!=0:
        for i in range(nX):
            sumXi += x2[i];
            sumYi += y2[i];
            sumSquareX += x2[i]*x2[i];
            sumSquareY += y2[i]*y2[i];
            sumXiYi += x2[i]*y2[i];
        
        numerator = nX*sumXiYi - sumXi * sumYi
        denom1 = cr_sqrt(nX*sumSquareX - sumXi*sumXi)
        denom2 = cr_sqrt(nX*sumSquareY - sumYi*sumYi)
        if denom1 == 0 or denom2 == 0:
            return(0)
        else:
            return(numerator/(denom1*denom2))
    else:
        return(-9)


def compFreq(sequences, segsites):
    # returns derived allele frequency for a number of 'segsites' positions
    nDerAll = []
    nInd = len(sequences)
    nPair = nInd*(nInd-1)/2.0
    for i in range(segsites):
        nDerAll.append(0)
        for j in sequences:
            if j[i] == "1":
                nDerAll[i] += 1.0
    pi = [ i * (nInd-i) / nPair for i in nDerAll ]
    freq = [ i/(1.0 * nInd) for i in nDerAll ]
    res = {}
    res['nDer'] = nDerAll # list of the number of occurence of the derived allele at each position
    res['pi_SNPs'] = pi # list of pi measured at each position
    res['pi'] = sum(pi) # total pi = sum of the pi = total number of differences over all positions + over pairwise comparisons between species
    res['freq'] = freq # frequencies of the derived allele at each position
    res['nSNPs'] = len([ i for i in freq if i>0.0 and i<1.0 ]) # number of SNPs (with frequencies in ]0, 1[) in the alignement
    return(res)


def piTot(nDerA, nDerB, nSamA, nSamB, segsites):
    # returns pi tot for the pooled populations from two vectors of allele count per locus
    piT = []
    nTot = nSamA + nSamB
    for i in range(segsites):
        if nDerA==nSamA and nDerB==nSamB:
            piT.append(-9)
        if nDerA==0 and nDerB==0:
            piT.append(-9)
        else:
            tmp = nDerA[i] + nDerB[i]
            tmp = (nTot - tmp) * tmp / (nTot*(nTot-1)/2.0) # "n ancesral" x "n derived" / C(2,k)
            piT.append(tmp)
    return(piT)


def Fst(piA, piB, piT):
    # returns Fst as: 1 - mean_pi_over_populations / pi_in_the_whole_alignment
    if piT==0:
        res = -9
    else:
        res = 1.0 - (piA+piB)/(2.0*piT)
    return(res)


def sites(freqA, freqB, segsites):
    # test whether the SNP is a polymorphism specific to species A (sxA), species B (sxB), is found in both species (Ss) or differentialy fixed among species (Sf)
    sxA, sxB, ss, sf, same = 0, 0, 0, 0, 0
    successive_ss = [0]
    previous_site = ""
    for i in range(segsites):
        if freqA[i] == 0:
            if freqB[i] == 0:
                same += 1
            if freqB[i] == 1:
                sf += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss.append(0)
                previous_site = "sf"
            if freqB[i] < 1:
                sxB += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss.append(0)
                previous_site = "sxB"
            continue
        if freqA[i] == 1:
            if freqB[i] == 1:
                same += 1
            if freqB[i] == 0:
                sf += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss.append(0)
                previous_site = "sf"
            if freqB[i] > 0:
                sxB += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss.append(0)
                previous_site = "sxB"
            continue
        else:
            if freqB[i] == 0 or freqB[i] == 1:
                sxA += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss.append(0)
                previous_site = "sxA"
            else:
                ss += 1
                if previous_site == "ss" or previous_site == "":
                    successive_ss[len(successive_ss)-1] += 1
                previous_site = "ss"
            continue
    res = {'sxA':sxA, 'sxB':sxB, 'sf':sf, 'ss':ss, 'same':same, 'successive_ss':max(successive_ss)}
    return(res)


def tajD(pi, theta, n, S, a1, a2):
    # returns Tajima D
    # pi = pi for a locus
    # theta = theta for a locus
    # n = sample size
    # S = number of polymorphic positions
    # a1 = sum(1/i)
    # a2 = sum(1/i**2)
    b1 = (n + 1.0) / (3*(n-1))
    b2 = 2.0 * (n**2 + n + 3) / (9*n*(n-1.0))
    c1 = b1 - 1.0/a1
    c2 = b2 - (n + 2.0)/(a1*n) + a2/(a1**2)
    e1 = c1/a1
    e2 = c2/(a1**2 + a2)
    denom = cr_sqrt(e1*S + e2*S*(S-1))
    if denom != 0:
        D = (pi - theta) / denom
    else:
        D = -9
    return(D)


def compDiv(spA, spB, segsites):
    # spA and spB are list of haplotypes sequenced from species A and from species B
    div = [] # vector of divergence between A and B: length = number of pairwise comparisons. Contains the number of differences between individuals spA_i and spB_j
    nPair = 0    
    for i in spA:
        for j in spB:
            nPair += 1
            div.append(0)
            for k in range(segsites):
                if i[k]!=j[k]:
                    div[nPair - 1] += 1
    res = {}
    res['div'] = cr_mean(div) # div = average of the raw divergence between individuals from A and those from B
    res['minDiv'] = min(div) # minimum div among all pairwises between A and B
    res['maxDiv'] = max(div)
    if res['div'] > 0:
        res['Gmin'] = res['minDiv']/res['div'] # Gmin = smallest divergence measured throughout all pairwise comp. / average div
        res['Gmax'] = res['maxDiv']/res['div']
    else:
        res['Gmin'] = -9
        res['Gmax'] = -9
    return(res)    


def nSs_nSf(ss, sf):
    # returns the number of loci with ss and sf, with ss but no sf, etc ...
    nLoci = len(ss)
    ss_sf, noSs_sf, ss_noSf, noSs_noSf = 0, 0, 0, 0
    for i in range(nLoci):
        if ss[i] == 0:
            if sf[i] == 0:
                noSs_noSf += 1
            if sf[i] > 0:
                noSs_sf += 1
        else:
            if sf[i] == 0:
                ss_noSf += 1
            if sf[i] > 0:
                ss_sf += 1
    res = {'ss_sf': ss_sf, 'ss_noSf': ss_noSf, 'noSs_sf': noSs_sf, 'noSs_noSf': noSs_noSf}
    return(res)


# read information about loci from the bpfile 
if os.path.isfile('{0}/bpfile'.format(timeStamp)) == False:
    sys.exit("\n\t\033[1;31;40mERROR: bpfile was not found\n\033[0m\n")

infile = open('{0}/bpfile'.format(timeStamp), "r")


tmp = infile.readline() # first empty line
L = [ float(i) for i in infile.readline().strip().split("\t") ]
# (((A, B), (C, D)), outgroup)
nSamA = [ int(i) for i in infile.readline().strip().split("\t") ]
nSamB = [ int(i) for i in infile.readline().strip().split("\t") ]
nSamC = [ int(i) for i in infile.readline().strip().split("\t") ]
nLoci = len(L) 
infile.close()

a1_spA, a1_spB, a2_spA, a2_spB= [], [], [], []
a1_spC,  a2_spC = [], [] #a1_spD, a2_spD, [], []
for nsam in nSamA:
    a1_spA.append(sum([ 1.0/i for i in range(1, nsam) ]))
    a2_spA.append(sum([ 1.0/(i**2) for i in range(1, nsam) ]))
for nsam in nSamB:
    a1_spB.append(sum([ 1.0/i for i in range(1, nsam) ]))
    a2_spB.append(sum([ 1.0/(i**2) for i in range(1, nsam) ]))
for nsam in nSamC:
    a1_spC.append(sum([ 1.0/i for i in range(1, nsam) ]))
    a2_spC.append(sum([ 1.0/(i**2) for i in range(1, nsam) ]))

## ms' output file
outfile = open('{0}/ABCstat.txt'.format(timeStamp), "w")

outfile_loci = open('{0}/ABCstat_loci.txt'.format(timeStamp), "w")
# header
res = "dataset\tbialsites_avg\tbialsites_std\t"

res += "sfAB_avg\tsfAB_std\t"
res += "sfAC_avg\tsfAC_std\t"
res += "sfBC_avg\tsfBC_std\t"

res += "sxA_avg\tsxA_std\t"
res += "sxB_avg\tsxB_std\t"
res += "sxC_avg\tsxC_std\t"

res += "ssAB_avg\tssAB_std\t"
res += "ssAC_avg\tssAC_std\t"
res += "ssBC_avg\tssBC_std\t"

res += "piA_avg\tpiA_std\t"
res += "piB_avg\tpiB_std\t"
res += "piC_avg\tpiC_std\t"

res += "pearson_r_pi_AB\t"
res += "pearson_r_pi_AC\t"
res += "pearson_r_pi_BC\t"

res += "thetaA_avg\tthetaA_std\t"
res += "thetaB_avg\tthetaB_std\t"
res += "thetaC_avg\tthetaC_std\t"

res += "pearson_r_theta_AB\t"
res += "pearson_r_theta_AC\t"
res += "pearson_r_theta_BC\t"

res += "DtajA_avg\tDtajA_std\t"
res += "DtajB_avg\tDtajB_std\t"
res += "DtajC_avg\tDtajC_std\t"

res += "divAB_avg\tdivAB_std\t"
res += "divAC_avg\tdivAC_std\t"
res += "divBC_avg\tdivBC_std\t"

res += "netdivAB_avg\tnetdivAB_std\t"
res += "netdivAC_avg\tnetdivAC_std\t"
res += "netdivBC_avg\tnetdivBC_std\t"

res += "minDivAB_avg\tminDivAB_std\t"
res += "minDivAC_avg\tminDivAC_std\t"
res += "minDivBC_avg\tminDivBC_std\t"

res += "maxDivAB_avg\tmaxDivAB_std\t"
res += "maxDivAC_avg\tmaxDivAC_std\t"
res += "maxDivBC_avg\tmaxDivBC_std\t"

#res += "GminAB_avg\tGminAB_std\t"
#res += "GminAC_avg\tGminAC_std\t"
#res += "GminBC_avg\tGminBC_std\t"
#res += "GmaxAB_avg\tGmaxAB_std\t"
#res += "GmaxAC_avg\tGmaxAC_std\t"
#res += "GmaxBC_avg\tGmaxBC_std\t"
res += "FST_AB_avg\tFST_AB_std\t"
res += "FST_AC_avg\tFST_AC_std\t"
res += "FST_BC_avg\tFST_BC_std\n"
outfile.write(res)


#by loci:
res = "dataset\tbialsites_avg\t"
res += "sfAB_avg\t"
res += "sfAC_avg\t"
res += "sfBC_avg\t"
res += "sxA_avg\t"
res += "sxB_avg\t"
res += "sxC_avg\t"
res += "ssAB_avg\t"
res += "ssAC_avg\t"
res += "ssBC_avg\t"
res += "piA_avg\t"
res += "piB_avg\t"
res += "piC_avg\t"
res += "thetaA_avg\t"
res += "thetaB_avg\t"
res += "thetaC_avg\t"
res += "DtajA_avg\t"
res += "DtajB_avg\t"
res += "DtajC_avg\t"
res += "divAB_avg\t"
res += "divAC_avg\t"
res += "divBC_avg\t"
res += "netdivAB_avg\t"
res += "netdivAC_avg\t"
res += "netdivBC_avg\t"
res += "minDivAB_avg\t"
res += "minDivAC_avg\t"
res += "minDivBC_avg\t"
res += "maxDivAB_avg\t"
res += "maxDivAC_avg\t"
res += "maxDivBC_avg\t"
#res += "GminAB_avg\t"
#res += "GminAC_avg\t"
#res += "GminBC_avg\t"
#res += "GmaxAB_avg\t"
#res += "GmaxAC_avg\t"
#res += "GmaxBC_avg\t"
res += "FST_AB_avg\t"
res += "FST_AC_avg\t"
res += "FST_BC_avg\n"
outfile_loci.write(res)

test = 0 
nSim_cnt = 0 # count the number of treated multilocus simulations
nLoci_cnt = 0 # count the number of treated loci within a simulation

dataset = [] # vector containing the loci names

# READ THE MS's OUTPUTFILE
##for line in infile:
for line in sys.stdin: # read the ms's output from the stdin
    line = line.strip()
    if '//' in line:
            dataset.append(line.split('//')[1])

    if "segsites" in line:
        if nLoci_cnt == 0:
            #ss_sf, noSs_sf, ss_noSf, noSs_noSf = 0, 0, 0, 0
            bialsites = []
            sfAB, sfAC, sfBC = [], [], []
            sxA, sxB, sxC = [], [], []
            ssAB, ssAC, ssBC = [], [], []
            #successive_ss = []
            piA, piB, piC = [], [], []
            thetaA, thetaB, thetaC = [], [], []
            DtajA, DtajB, DtajC = [], [], []
            divAB, divAC, divBC = [], [], []
            netdivAB, netdivAC, netdivBC = [], [], []
            FST_AB, FST_AC, FST_BC = [], [], []
            minDivAB, minDivAC, minDivBC  = [], [], []
            maxDivAB, maxDivAC, maxDivBC = [], [], []
            #GminAB, GminAC, GminBC = [], [], []
            #GmaxAB, GmaxAC, GmaxBC = [], [], []
            #D_AB_C, D_BA_C = [], []
            #fd_AB_C, fd_BA_C = [], []
            #fhom_AB_C, fhom_BA_C = [], []
        
        nLoci_cnt += 1
        nSam_cnt = 0 # count the number of treated individuals within a locus
        test = 1
        segsites = int(line.split(":")[1])
        bialsites.append(segsites)
        spA, spB, spC = [], [], []
        continue
    if test == 1:
        if segsites == 0:
            test = 0
            sfAB.append(0)
            sfAC.append(0)
            sfBC.append(0)
            
            sxA.append(0)
            sxB.append(0)
            sxC.append(0)
            
            ssAB.append(0)
            ssAC.append(0)
            ssBC.append(0)
            
            #successive_ss.append(0)
            piA.append(0)
            piB.append(0)
            piC.append(0)
            
            thetaA.append(0)
            thetaB.append(0)
            thetaC.append(0)
            
            DtajA.append(-9)
            DtajB.append(-9)
            DtajC.append(-9)
            
            divAB.append(0)
            divAC.append(0)
            divBC.append(0)
            
            netdivAB.append(0)
            netdivAC.append(0)
            netdivBC.append(0)
            
            minDivAB.append(0)
            minDivAC.append(0)
            minDivBC.append(0)
            
            maxDivAB.append(0)
            maxDivAC.append(0)
            maxDivBC.append(0)
            
            #GminAB.append(0)
            #GminAC.append(0)
            #GminBC.append(0)
            
            FST_AB.append(-9)
            FST_AC.append(-9)
            FST_BC.append(-9)
            
            #D_AB_C.append(0)
            #D_BA_C.append(0)
            
            #fd_AB_C.append(0)
            #fd_BA_C.append(0)
            
            #fhom_AB_C.append(0)
            #fhom_BA_C.append(0)
            #noSs_noSf += 1
        if segsites != 0:
            if "positions" not in line and line!="\n":
                nSam_cnt += 1
                if nSam_cnt <= nSamA[nLoci_cnt - 1]:
                    spA.append(line.strip())
                if nSam_cnt > nSamA[nLoci_cnt - 1] and nSam_cnt <= (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1]):
                    spB.append(line.strip())
                if nSam_cnt > (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1]) and nSam_cnt <= (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1] + nSamC[nLoci_cnt - 1]):
                    spC.append(line.strip())
                    
                # end of the block of sequences -> start the calculations of various statistics
                if nSam_cnt == (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1] + nSamC[nLoci_cnt - 1]):
                    #print("locus {0}".format(nLoci_cnt))
                    #print("spA\n{0}\n\nspB\n{1}\n\nspC\n{2}\n".format("\n".join(spA), "\n".join(spB), "\n".join(spC)))
                    tmpA = compFreq(spA, segsites)
                    freqA = tmpA['freq']
                    piA.append(tmpA['pi']/L[nLoci_cnt - 1])
                    
                    tmpB = compFreq(spB, segsites)
                    freqB = tmpB['freq']
                    piB.append(tmpB['pi']/L[nLoci_cnt - 1])
                    
                    tmpC = compFreq(spC, segsites)
                    freqC = tmpC['freq']
                    piC.append(tmpC['pi']/L[nLoci_cnt - 1])
                    
                    ## Sx
                    tmpAB = compFreq(spA+spB, segsites)
                    freqAB = tmpAB['freq']
                    tmpAC = compFreq(spA+spC, segsites)
                    freqAC = tmpAC['freq']
                    tmpBC = compFreq(spB+spC, segsites)
                    freqBC = tmpBC['freq']
                    
                    # SxA
                    tmp_A_BC = sites(freqA, freqBC, segsites)
                    sxA.append(tmp_A_BC['sxA']/(1.0*L[nLoci_cnt - 1]))
                    # SxB
                    tmp_B_AC = sites(freqB, freqAC, segsites)
                    sxB.append(tmp_B_AC['sxA']/(1.0*L[nLoci_cnt - 1]))
                    # SxC
                    tmp_C_AB = sites(freqC, freqAB, segsites)
                    sxC.append(tmp_C_AB['sxA']/(1.0*L[nLoci_cnt - 1]))
                    
                    # AB
                    tmp_AB = sites(freqA, freqB, segsites) # determines the # of sxA, sxB, ss, sf
                    sfAB.append(tmp_AB['sf']/(1.0*L[nLoci_cnt - 1]))
                    #sxA.append(tmp_AB['sxA']/(1.0*L[nLoci_cnt - 1]))
                    #sxB.append(tmp_AB['sxB']/(1.0*L[nLoci_cnt - 1]))
                    ssAB.append(tmp_AB['ss']/(1.0*L[nLoci_cnt - 1]))

                    # AC
                    tmp_AC = sites(freqA, freqC, segsites) # determines the # of sxA, sxC, ss, sf
                    sfAC.append(tmp_AC['sf']/(1.0*L[nLoci_cnt - 1]))
                    ssAC.append(tmp_AC['ss']/(1.0*L[nLoci_cnt - 1]))
                    
                    #BC                    # BC
                    tmp_BC = sites(freqB, freqC, segsites) # determines the # of sxB, sxC, ss, sf
                    sfBC.append(tmp_BC['sf']/(1.0*L[nLoci_cnt - 1]))
                    ssBC.append(tmp_BC['ss']/(1.0*L[nLoci_cnt - 1]))
                    
                    #successive_ss.append(tmp['successive_ss'])
                    # test if loci has both ss, sf, or only one of two, etc ...
                    #if tmp['sf'] > 0:
                    #    if tmp['ss'] > 0:
                    #        ss_sf += 1
                    #    if tmp['ss'] == 0:
                    #        noSs_sf += 1
                    #if tmp['sf'] == 0:
                    #    if tmp['ss'] > 0:
                    #        ss_noSf += 1
                    #    if tmp['ss'] == 0:
                    #        noSs_noSf += 1
                    
                    # theta = sx + ss
#                    thetaA_locus = (tmp['sxA']+tmp['ss'])/a1_spA[nLoci_cnt - 1]
#                    thetaB_locus = (tmp['sxB']+tmp['ss'])/a1_spB[nLoci_cnt - 1]
                    thetaA_locus = (tmpA['nSNPs'])/a1_spA[nLoci_cnt - 1]
                    thetaB_locus = (tmpB['nSNPs'])/a1_spB[nLoci_cnt - 1]
                    thetaC_locus = (tmpC['nSNPs'])/a1_spC[nLoci_cnt - 1]
                    thetaA.append(thetaA_locus/L[nLoci_cnt - 1 ])
                    thetaB.append(thetaB_locus/L[nLoci_cnt - 1 ])
                    thetaC.append(thetaC_locus/L[nLoci_cnt - 1 ])
                    
                    # Taj
#                    DtajA.append(tajD(tmpA['pi'], thetaA_locus, nSamA[nLoci_cnt - 1], tmp['sxA']+tmp['ss'], a1_spA[nLoci_cnt-1], a2_spA[nLoci_cnt-1]))
#                    DtajB.append(tajD(tmpB['pi'], thetaB_locus, nSamB[nLoci_cnt - 1], tmp['sxB']+tmp['ss'], a1_spB[nLoci_cnt-1], a2_spB[nLoci_cnt-1]))
#                    DtajC.append(tajD(tmpC['pi'], thetaC_locus, nSamC[nLoci_cnt - 1], tmp['sxC']+tmp['ss'], a1_spC[nLoci_cnt-1], a2_spC[nLoci_cnt-1]))
#                    #DtajD.append(tajD(tmpD['pi'], thetaD_locus, nSamD[nLoci_cnt - 1], tmp['sxD']+tmp['ss'], a1_spD[nLoci_cnt-1], a2_spD[nLoci_cnt-1]))
                    DtajA.append(tajD(tmpA['pi'], thetaA_locus, nSamA[nLoci_cnt - 1], tmpA['nSNPs'], a1_spA[nLoci_cnt-1], a2_spA[nLoci_cnt-1]))
                    DtajB.append(tajD(tmpB['pi'], thetaB_locus, nSamB[nLoci_cnt - 1], tmpB['nSNPs'], a1_spB[nLoci_cnt-1], a2_spB[nLoci_cnt-1]))
                    DtajC.append(tajD(tmpC['pi'], thetaC_locus, nSamC[nLoci_cnt - 1], tmpC['nSNPs'], a1_spC[nLoci_cnt-1], a2_spC[nLoci_cnt-1]))
                    
                    ## divergences AB, AC, BC                    
                    # divAB
                    divAB_tmp = compDiv(spA, spB, segsites)
                    divAB.append(divAB_tmp['div']/L[nLoci_cnt - 1 ])
                    netdivAB.append(divAB_tmp['div']/L[nLoci_cnt - 1 ] - (tmpA['pi']/L[nLoci_cnt - 1] + tmpB['pi']/L[nLoci_cnt - 1]) / 2.0)
                    minDivAB.append(divAB_tmp['minDiv']/L[nLoci_cnt - 1 ])
                    maxDivAB.append(divAB_tmp['maxDiv']/L[nLoci_cnt - 1 ])
                    #GminAB.append(divAB_tmp['Gmin'])
                    #GmaxAB.append(divAB_tmp['Gmax'])
                    
                    # divAC
                    divAC_tmp = compDiv(spA, spC, segsites)
                    divAC.append(divAC_tmp['div']/L[nLoci_cnt - 1 ])
                    netdivAC.append(divAC_tmp['div']/L[nLoci_cnt - 1 ] - (tmpA['pi']/L[nLoci_cnt - 1] + tmpC['pi']/L[nLoci_cnt - 1]) / 2.0)
                    minDivAC.append(divAC_tmp['minDiv']/L[nLoci_cnt - 1 ])
                    maxDivAC.append(divAC_tmp['maxDiv']/L[nLoci_cnt - 1 ])
                    #GminAC.append(divAC_tmp['Gmin'])
                    #GmaxAC.append(divAC_tmp['Gmax'])
                    
                    # divBC
                    divBC_tmp = compDiv(spB, spC, segsites)
                    divBC.append(divBC_tmp['div']/L[nLoci_cnt - 1 ])
                    netdivBC.append(divBC_tmp['div']/L[nLoci_cnt - 1 ] - (tmpB['pi']/L[nLoci_cnt - 1] + tmpC['pi']/L[nLoci_cnt - 1]) / 2.0)
                    minDivBC.append(divBC_tmp['minDiv']/L[nLoci_cnt - 1 ])
                    maxDivBC.append(divBC_tmp['maxDiv']/L[nLoci_cnt - 1 ])
                    #GminBC.append(divBC_tmp['Gmin'])
                    #GmaxBC.append(divBC_tmp['Gmax'])
                    
                    # Fst
                    # vector of piT over segsites
                    piT_AB = piTot(tmpA['nDer'], tmpB['nDer'], nSamA[nLoci_cnt - 1], nSamB[nLoci_cnt - 1], segsites)
                    piT_AC = piTot(tmpA['nDer'], tmpC['nDer'], nSamA[nLoci_cnt - 1], nSamC[nLoci_cnt - 1], segsites)
                    piT_BC = piTot(tmpB['nDer'], tmpC['nDer'], nSamB[nLoci_cnt - 1], nSamC[nLoci_cnt - 1], segsites)
                    
                    # mean Fst
                    FST_AB.append(Fst(cr_sum(tmpA['pi_SNPs']), cr_sum(tmpB['pi_SNPs']), cr_sum(piT_AB)))
                    FST_AC.append(Fst(cr_sum(tmpA['pi_SNPs']), cr_sum(tmpC['pi_SNPs']), cr_sum(piT_AC)))
                    FST_BC.append(Fst(cr_sum(tmpB['pi_SNPs']), cr_sum(tmpC['pi_SNPs']), cr_sum(piT_BC)))
                    
                    # ABBA_BABA
                    #ABBA_BABA_res = ABBA_BABA(spA, spB, spC, spD)
                    #D_AB_C.append(ABBA_BABA_res['D_AB_C'])
                    #D_AB_D.append(ABBA_BABA_res['D_AB_D'])
                    #D_BA_C.append(ABBA_BABA_res['D_BA_C'])
                    #D_BA_D.append(ABBA_BABA_res['D_BA_D'])
                    #D_CD_A.append(ABBA_BABA_res['D_CD_A'])
                    #D_CD_B.append(ABBA_BABA_res['D_CD_B'])
                    #D_DC_A.append(ABBA_BABA_res['D_DC_A'])
                    #D_DC_B.append(ABBA_BABA_res['D_DC_B'])

                    #fd_AB_C.append(ABBA_BABA_res['fd_AB_C'])
                    #fd_AB_D.append(ABBA_BABA_res['fd_AB_D'])
                    #fd_BA_C.append(ABBA_BABA_res['fd_BA_C'])
                    #fd_BA_D.append(ABBA_BABA_res['fd_BA_D'])
                    #fd_CD_A.append(ABBA_BABA_res['fd_CD_A'])
                    #fd_CD_B.append(ABBA_BABA_res['fd_CD_B'])
                    #fd_DC_A.append(ABBA_BABA_res['fd_DC_A'])
                    #fd_DC_B.append(ABBA_BABA_res['fd_DC_B'])
                    
                        
                #    ABBA_BABA_AB_C = ABBA_BABA_v2(tmpA['freq'], tmpB['freq'], tmpC['freq'])
                #    ABBA_BABA_BA_C = ABBA_BABA_v2(tmpB['freq'], tmpA['freq'], tmpC['freq'])
                    
                #    D_AB_C.append(ABBA_BABA_AB_C['D'])
                #    D_BA_C.append(ABBA_BABA_BA_C['D'])
                    
                #    fd_AB_C.append(ABBA_BABA_AB_C['fd'])
                #    fd_BA_C.append(ABBA_BABA_BA_C['fd'])
                    
                #    fhom_AB_C.append(ABBA_BABA_AB_C['fhom'])
                #    fhom_BA_C.append(ABBA_BABA_BA_C['fhom'])
                    
    # compute average and std over of statistics over loci
    if nLoci_cnt != 0 and len(sxA) == nLoci:
        test = 0
        nSim_cnt += 1
        nLoci_cnt = 0
        
        # statistics
        bialsites_avg = cr_mean(bialsites)
        bialsites_std = cr_std(bialsites, bialsites_avg)
        sfAB_avg = cr_mean(sfAB)
        sfAB_std = cr_std(sfAB, sfAB_avg)
        sfAC_avg = cr_mean(sfAC)
        sfAC_std = cr_std(sfAC, sfAC_avg)
        sfBC_avg = cr_mean(sfBC)
        sfBC_std = cr_std(sfBC, sfBC_avg)
        
        sxA_avg = cr_mean(sxA)
        sxA_std = cr_std(sxA, sxA_avg)
        sxB_avg = cr_mean(sxB)
        sxB_std = cr_std(sxB, sxB_avg)
        sxC_avg = cr_mean(sxC)
        sxC_std = cr_std(sxC, sxC_avg)
        
        ssAB_avg = cr_mean(ssAB)
        ssAB_std = cr_std(ssAB, ssAB_avg)
        ssAC_avg = cr_mean(ssAC)
        ssAC_std = cr_std(ssAC, ssAC_avg)
        ssBC_avg = cr_mean(ssBC)
        ssBC_std = cr_std(ssBC, ssBC_avg)
        
        #successive_ss_avg = cr_mean(successive_ss)
        #successive_ss_std = cr_std(successive_ss, successive_ss_avg)
        
        piA_avg = cr_mean(piA)
        piA_std = cr_std(piA, piA_avg)
        piB_avg = cr_mean(piB)
        piB_std = cr_std(piB, piB_avg)
        piC_avg = cr_mean(piC)
        piC_std = cr_std(piC, piC_avg)
        
        pearson_r_pi_AB = cr_pearsonR(piA, piB)
        pearson_r_pi_AC = cr_pearsonR(piA, piC)
        pearson_r_pi_BC = cr_pearsonR(piB, piC)
        
        thetaA_avg = cr_mean(thetaA)
        thetaA_std = cr_std(thetaA, thetaA_avg)
        thetaB_avg = cr_mean(thetaB)
        thetaB_std = cr_std(thetaB, thetaB_avg)
        thetaC_avg = cr_mean(thetaC)
        thetaC_std = cr_std(thetaC, thetaC_avg)
        
        pearson_r_theta_AB = cr_pearsonR(thetaA, thetaB)
        pearson_r_theta_AC = cr_pearsonR(thetaA, thetaC)
        pearson_r_theta_BC = cr_pearsonR(thetaB, thetaC)
        
        DtajA_avg = cr_mean(DtajA)
        DtajA_std = cr_std(DtajA, DtajA_avg)
        DtajB_avg = cr_mean(DtajB)
        DtajB_std = cr_std(DtajB, DtajB_avg)
        DtajC_avg = cr_mean(DtajC)
        DtajC_std = cr_std(DtajC, DtajC_avg)
        
        divAB_avg = cr_mean(divAB)
        divAB_std = cr_std(divAB, divAB_avg)
        divAC_avg = cr_mean(divAC)
        divAC_std = cr_std(divAC, divAC_avg)
        divBC_avg = cr_mean(divBC)
        divBC_std = cr_std(divBC, divBC_avg)
        
        netdivAB_avg = cr_mean(netdivAB)
        netdivAB_std = cr_std(netdivAB, netdivAB_avg)
        netdivAC_avg = cr_mean(netdivAC)
        netdivAC_std = cr_std(netdivAC, netdivAC_avg)
        netdivBC_avg = cr_mean(netdivBC)
        netdivBC_std = cr_std(netdivBC, netdivBC_avg)
        
        minDivAB_avg = cr_mean(minDivAB)
        minDivAB_std = cr_std(minDivAB, minDivAB_avg)
        minDivAC_avg = cr_mean(minDivAC)
        minDivAC_std = cr_std(minDivAC, minDivAC_avg)
        minDivBC_avg = cr_mean(minDivBC)
        minDivBC_std = cr_std(minDivBC, minDivBC_avg)
        
        maxDivAB_avg = cr_mean(maxDivAB)
        maxDivAB_std = cr_std(maxDivAB, maxDivAB_avg)
        maxDivAC_avg = cr_mean(maxDivAC)
        maxDivAC_std = cr_std(maxDivAC, maxDivAC_avg)
        maxDivBC_avg = cr_mean(maxDivBC)
        maxDivBC_std = cr_std(maxDivBC, maxDivBC_avg)
        
        #GminAB_avg = cr_mean(GminAB)
        #GminAB_std = cr_std(GminAB, GminAB_avg)
        #GminAC_avg = cr_mean(GminAC)
        #GminAC_std = cr_std(GminAC, GminAC_avg)
        #GminBC_avg = cr_mean(GminBC)
        #GminBC_std = cr_std(GminBC, GminBC_avg)
        
        #GmaxAB_avg = cr_mean(GmaxAB)
        #GmaxAB_std = cr_std(GmaxAB, GmaxAB_avg)
        #GmaxAC_avg = cr_mean(GmaxAC)
        #GmaxAC_std = cr_std(GmaxAC, GmaxAC_avg)
        #GmaxBC_avg = cr_mean(GmaxBC)
        #GmaxBC_std = cr_std(GmaxBC, GmaxBC_avg)
        
        FST_AB_avg = cr_mean(FST_AB)
        FST_AB_std = cr_std(FST_AB, FST_AB_avg)
        FST_AC_avg = cr_mean(FST_AC)
        FST_AC_std = cr_std(FST_AC, FST_AC_avg)
        FST_BC_avg = cr_mean(FST_BC)
        FST_BC_std = cr_std(FST_BC, FST_BC_avg)
        
        #D_AB_C_avg = cr_mean(D_AB_C)
        #D_AB_C_std = cr_std(D_AB_C, D_AB_C_avg)
        #D_BA_C_avg = cr_mean(D_BA_C)
        #D_BA_C_std = cr_std(D_BA_C, D_BA_C_avg)
        
        #fd_AB_C_avg = cr_mean(fd_AB_C)
        #fd_AB_C_std = cr_std(fd_AB_C, fd_AB_C_avg)
        #fd_BA_C_avg = cr_mean(fd_BA_C)
        #fd_BA_C_std = cr_std(fd_BA_C, fd_BA_C_avg)
        
        #fhom_AB_C_avg = cr_mean(fhom_AB_C)
        #fhom_AB_C_std = cr_std(fhom_AB_C, fhom_AB_C_avg)
        #fhom_BA_C_avg = cr_mean(fhom_BA_C)
        #fhom_BA_C_std = cr_std(fhom_BA_C, fhom_BA_C_avg)
        #pearson_r_div_netDiv = cr_pearsonR(divAB, netdivAB)
        #pearson_r_div_FST = cr_pearsonR(divAB, FST)
        #pearson_r_netDiv_FST = cr_pearsonR(netdivAB, FST)
        
        #print("dataset {0}: {1} loci".format(nSim_cnt-1, len(ss)))
        res = ""
        res += "{0}\t{1:.5f}\t{2:.5f}\t".format(nSim_cnt-1, bialsites_avg, bialsites_std)
        res += "{0:.5f}\t{1:.5f}\t".format(sfAB_avg, sfAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(sfAC_avg, sfAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(sfBC_avg, sfBC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(sxA_avg, sxA_std)
        res += "{0:.5f}\t{1:.5f}\t".format(sxB_avg, sxB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(sxC_avg, sxC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(ssAB_avg, ssAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(ssAC_avg, ssAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(ssBC_avg, ssBC_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(successive_ss_avg, successive_ss_std)

        res += "{0:.5f}\t{1:.5f}\t".format(piA_avg, piA_std)
        res += "{0:.5f}\t{1:.5f}\t".format(piB_avg, piB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(piC_avg, piC_std)
        
        res += "{0:.5f}\t".format(pearson_r_pi_AB)
        res += "{0:.5f}\t".format(pearson_r_pi_AC)
        res += "{0:.5f}\t".format(pearson_r_pi_BC)
        
        res += "{0:.5f}\t{1:.5f}\t".format(thetaA_avg, thetaA_std)
        res += "{0:.5f}\t{1:.5f}\t".format(thetaB_avg, thetaB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(thetaC_avg, thetaC_std)
        
        res += "{0:.5f}\t".format(pearson_r_theta_AB)
        res += "{0:.5f}\t".format(pearson_r_theta_AC)
        res += "{0:.5f}\t".format(pearson_r_theta_BC)
        
        res += "{0:.5f}\t{1:.5f}\t".format(DtajA_avg, DtajA_std)
        res += "{0:.5f}\t{1:.5f}\t".format(DtajB_avg, DtajB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(DtajC_avg, DtajC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(divAB_avg, divAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(divAC_avg, divAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(divBC_avg, divBC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(netdivAB_avg, netdivAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(netdivAC_avg, netdivAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(netdivBC_avg, netdivBC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(minDivAB_avg, minDivAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(minDivAC_avg, minDivAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(minDivBC_avg, minDivBC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(maxDivAB_avg, maxDivAB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(maxDivAC_avg, maxDivAC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(maxDivBC_avg, maxDivBC_std)
        
        #res += "{0:.5f}\t{1:.5f}\t".format(GminAB_avg, GminAB_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(GminAC_avg, GminAC_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(GminBC_avg, GminBC_std)
        
        #res += "{0:.5f}\t{1:.5f}\t".format(GmaxAB_avg, GmaxAB_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(GmaxAC_avg, GmaxAC_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(GmaxBC_avg, GmaxBC_std)
        
        res += "{0:.5f}\t{1:.5f}\t".format(FST_AB_avg, FST_AB_std)
        res += "{0:.5f}\t{1:.5f}\t".format(FST_AC_avg, FST_AC_std)
        res += "{0:.5f}\t{1:.5f}\t".format(FST_BC_avg, FST_BC_std)
        
        #res += "{0:.5f}\t{1:.5f}\t".format(D_AB_C_avg, D_AB_C_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(D_AB_C.count(-1), D_AB_C.count(1))
        #res += "{0:.5f}\t{1:.5f}\t".format(fd_AB_C_avg, fd_AB_C_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(fhom_AB_C_avg, fhom_AB_C_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(D_BA_C_avg, D_BA_C_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(D_BA_C.count(-1), D_BA_C.count(1))
        #res += "{0:.5f}\t{1:.5f}\t".format(fd_BA_C_avg, fd_BA_C_std)
        #res += "{0:.5f}\t{1:.5f}\t".format(fhom_BA_C_avg, fhom_BA_C_std)
        
        #res += "{0:.5f}\t".format(pearson_r_div_netDiv)
        #res += "{0:.5f}\t".format(pearson_r_div_FST)
        #res += "{0:.5f}\t".format(pearson_r_netDiv_FST)
        #res += "{0:.5f}\t{1:.5f}\t{2:.5f}\t{3:.5f}".format(ss_sf, ss_noSf, noSs_sf, noSs_noSf) # total number of ss_sf, ss_noSf and noSs_sf noSs_noSf loci
        #res += "{0:.5f}\t{1:.5f}\t{2:.5f}\t{3:.5f}".format(ss_sf/(1.0*nLoci), ss_noSf/(1.0*nLoci), noSs_sf/(1.0*nLoci), noSs_noSf/(1.0*nLoci)) # proportion of ss_sf, ss_noSf, etc ... loci
        res += "\n"
        outfile.write(res)

        # write ABCstat for all loci
        for locus_tmp in range(nLoci):
            bialsites_avg = bialsites[locus_tmp]
            sfAB_avg = sfAB[locus_tmp]
            sfAC_avg = sfAC[locus_tmp]
            sfBC_avg = sfBC[locus_tmp]
            sxA_avg = sxA[locus_tmp]
            sxB_avg = sxB[locus_tmp]
            sxC_avg = sxC[locus_tmp]
            ssAB_avg = ssAB[locus_tmp]
            ssAC_avg = ssAC[locus_tmp]
            ssBC_avg = ssBC[locus_tmp]
            piA_avg = piA[locus_tmp]
            piB_avg = piB[locus_tmp]
            piC_avg = piC[locus_tmp]
            thetaA_avg = thetaA[locus_tmp]
            thetaB_avg = thetaB[locus_tmp]
            thetaC_avg = thetaC[locus_tmp]
            DtajA_avg = DtajA[locus_tmp]
            DtajB_avg = DtajB[locus_tmp]
            DtajC_avg = DtajC[locus_tmp]
            divAB_avg = divAB[locus_tmp]
            divAC_avg = divAC[locus_tmp]
            divBC_avg = divBC[locus_tmp]
            netdivAB_avg = netdivAB[locus_tmp]
            netdivAC_avg = netdivAC[locus_tmp]
            netdivBC_avg = netdivBC[locus_tmp]
            minDivAB_avg = minDivAB[locus_tmp]
            minDivAC_avg = minDivAC[locus_tmp]
            minDivBC_avg = minDivBC[locus_tmp]
            maxDivAB_avg = maxDivAB[locus_tmp]
            maxDivAC_avg = maxDivAC[locus_tmp]
            maxDivBC_avg = maxDivBC[locus_tmp]
#            GminAB_avg = GminAB[locus_tmp]
#            GminAC_avg = GminAC[locus_tmp]
#            GminBC_avg = GminBC[locus_tmp]
#            GmaxAB_avg = GmaxAB[locus_tmp]
#            GmaxAC_avg = GmaxAC[locus_tmp]
#            GmaxBC_avg = GmaxBC[locus_tmp]
            FST_AB_avg = FST_AB[locus_tmp]
            FST_AC_avg = FST_AC[locus_tmp]
            FST_BC_avg = FST_BC[locus_tmp]
            
            #print("dataset {0}: {1} loci".format(nSim_cnt-1, len(ss)))
            res = ""
            res += "{0}\t{1:.5f}\t".format(dataset[locus_tmp], bialsites_avg)
            res += "{0:.5f}\t".format(sfAB_avg)
            res += "{0:.5f}\t".format(sfAC_avg)
            res += "{0:.5f}\t".format(sfBC_avg)
            res += "{0:.5f}\t".format(sxA_avg)
            res += "{0:.5f}\t".format(sxB_avg)
            res += "{0:.5f}\t".format(sxC_avg)
            res += "{0:.5f}\t".format(ssAB_avg)
            res += "{0:.5f}\t".format(ssAC_avg)
            res += "{0:.5f}\t".format(ssBC_avg)
            res += "{0:.5f}\t".format(piA_avg)
            res += "{0:.5f}\t".format(piB_avg)
            res += "{0:.5f}\t".format(piC_avg)
            res += "{0:.5f}\t".format(thetaA_avg)
            res += "{0:.5f}\t".format(thetaB_avg)
            res += "{0:.5f}\t".format(thetaC_avg)
            res += "{0:.5f}\t".format(DtajA_avg)
            res += "{0:.5f}\t".format(DtajB_avg)
            res += "{0:.5f}\t".format(DtajC_avg)
            res += "{0:.5f}\t".format(divAB_avg)
            res += "{0:.5f}\t".format(divAB_avg)
            res += "{0:.5f}\t".format(divAB_avg)
            res += "{0:.5f}\t".format(netdivAB_avg)
            res += "{0:.5f}\t".format(netdivAC_avg)
            res += "{0:.5f}\t".format(netdivBC_avg)
            res += "{0:.5f}\t".format(minDivAB_avg)
            res += "{0:.5f}\t".format(minDivAC_avg)
            res += "{0:.5f}\t".format(minDivBC_avg)
            res += "{0:.5f}\t".format(maxDivAB_avg)
            res += "{0:.5f}\t".format(maxDivAC_avg)
            res += "{0:.5f}\t".format(maxDivBC_avg)
            res += "{0:.5f}\t".format(FST_AB_avg)
            res += "{0:.5f}\t".format(FST_AC_avg)
            res += "{0:.5f}\t".format(FST_BC_avg)
            res += "\n"
            outfile_loci.write(res)


infile.close()
outfile.close()
