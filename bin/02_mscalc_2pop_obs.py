#!/usr/bin/env pypy

'''
Compute summary statistics from observed data (reformatted in ms-like shape).
input : bpfile and ms-like empirical data
'''
import os
import sys

timeStamp=sys.argv[1]       #01_results in general
outgroup = int(sys.argv[2]) # if 0: no outgroup, and so, no SFS. If 1: outgroup, and so, SFS

def cr_sqrt(x):
    '''
    # returns the square root of a list of variables [x]
    '''
    T = 1
    if x == 0.0:
        return 0.0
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
    while T==1:
        A = A*(1.0+0.5*B)
        B = 0.25*(3.0+B)*B*B
        if B < 1.0E-15:
            return A*M


def cr_sum(x):
    '''
    # returns the sum of a list by removing 'na' values (-9)
    '''
    x2 = [ i for i in x if i!=-9 ]
    if len(x2) != 0:
        return sum(x2)
    return -9


def cr_mean(x):
    '''
    # returns the mean of a list
    # removes the 'na' values from the list (-9)
    '''
    x2 = [ i for i in x if i!=-9 ] # -9 = 'na' value
    nElement = len(x2)
    if nElement == 0:
        return -9
    return(sum(x2)/(1.0 * nElement))

def cr_std(x, exp_X):
    '''
    # returns the standard variation of a list
    # removes the 'na' values from the list (-9)
    '''
    x2 = [ i for i in x if i!=-9 ] # -9 = 'na' value
    nElement = len(x2)
    if nElement == 0:
        return -9
    if sum(x2) == 0:
        return 0
    A = sum( i**2 for i in x2  )
    A = A/(1.0 * nElement)
    return cr_sqrt(A-exp_X**2)

def cr_pearsonR(x, y):
    '''
    # computes correlation between arrays x and y
    ## removes 'na' values (-9)
    '''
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
            sumXi += x2[i]
            sumYi += y2[i]
            sumSquareX += x2[i]*x2[i]
            sumSquareY += y2[i]*y2[i]
            sumXiYi += x2[i]*y2[i]

        numerator = nX*sumXiYi - sumXi * sumYi
        denom1 = cr_sqrt(nX*sumSquareX - sumXi*sumXi)
        denom2 = cr_sqrt(nX*sumSquareY - sumYi*sumYi)
        if denom1 == 0 or denom2 == 0:
            return 0
        return numerator/(denom1*denom2)
    return -9


def compFreq(sequences, segSites):
    '''
    # returns derived allele frequency for a number of 'segsites' positions
    '''
    nDerAll = []
    nInd = len(sequences)
    nPair = nInd*(nInd-1)/2.0
    for i in range(segSites):
        nDerAll.append(0)
        for j in sequences:
            if j[i] == "1":
                nDerAll[i] += 1.0
    pi = [ i * (nInd-i) / nPair for i in nDerAll ]
    freq = [ i/(1.0 * nInd) for i in nDerAll ]
    result = {}
    result['nDer'] = nDerAll # list of the number of occurence of the derived allele at each position
    result['pi_SNPs'] = pi # list of pi measured at each position
    result['pi'] = sum(pi) # total pi = sum of the pi = total number of differences over all positions + over pairwise comparisons between species
    result['freq'] = freq # frequencies of the derived allele at each position
    result['nSNPs'] = len([ i for i in freq if 0.0 < i <1.0 ]) # number of SNPs (with frequencies in ]0, 1[) in the alignement
    return result


def piTot(nDerA, nDerB, nSampA, nSampB, segSites):
    '''
    # returns pi tot for the pooled populations from two vectors of allele count per locus
    '''
    piT = []
    nTot = nSampA + nSampB
    for i in range(segSites):
        if nDerA==nSampA and nDerB==nSampB:
            piT.append(-9)
        if nDerA==0 and nDerB==0:
            piT.append(-9)
        else:
            piTmp = nDerA[i] + nDerB[i]
            piTmp = (nTot - piTmp) * piTmp / (nTot*(nTot-1)/2.0) # "n ancesral" x "n derived" / C(2,k)
            piT.append(piTmp)
    return piT


def Fst(pi_A, pi_B, piT):
    '''
    # returns Fst as: 1 - mean_pi_over_populations / pi_in_the_whole_alignment
    '''
    if piT==0:
        result = -9
    else:
        result = 1.0 - (pi_A+pi_B)/(2.0*piT)
    return result


def sites(FreqA, FreqB, segSites):
    '''
    # test whether the SNP is a polymorphism specific to species A (sxA), species B (sxB), is found in both species (Ss) or differentialy fixed among species (Sf)
    '''
    sxA, sxB, ss, sf, same = 0, 0, 0, 0, 0
    successive_ss = [0]
    previous_site = ""
    for i in range(segSites):
        if FreqA[i] == 0:
            if FreqB[i] == 0:
                same += 1
            if FreqB[i] == 1:
                sf += 1
                if previous_site in("ss",''):
                    successive_ss.append(0)
                previous_site = "sf"
            if FreqB[i] < 1:
                sxB += 1
#                if previous_site == "ss" or previous_site == "":
                if previous_site in("ss",''):
                    successive_ss.append(0)
                previous_site = "sxB"
            continue
        if FreqA[i] == 1:
            if FreqB[i] == 1:
                same += 1
            if FreqB[i] == 0:
                sf += 1
#                if previous_site == "ss" or previous_site == "":
                if previous_site in("ss",''):
                    successive_ss.append(0)
                previous_site = "sf"
            if FreqB[i] > 0:
                sxB += 1
#                if previous_site == "ss" or previous_site == "":
                if previous_site in("ss",''):
                    successive_ss.append(0)
                previous_site = "sxB"
            continue
        if FreqB[i] == 0 or FreqB[i] == 1:
            sxA += 1
#            if previous_site == "ss" or previous_site == "":
            if previous_site in("ss",''):
                successive_ss.append(0)
            previous_site = "sxA"
        else:
            ss += 1
#            if previous_site == "ss" or previous_site == "":
            if previous_site in("ss",''):
                successive_ss[len(successive_ss)-1] += 1
            previous_site = "ss"
        continue
    result = {'sxA':sxA, 'sxB':sxB, 'sf':sf, 'ss':ss, 'same':same, 'successive_ss':max(successive_ss)}
    return result


def tajD(pi, theta, n, S, a1, a2):
    '''
    # returns Tajima D
    # pi = pi for a locus
    # theta = theta for a locus
    # n = sample size
    # S = number of polymorphic positions
    # a1 = sum(1/i)
    # a2 = sum(1/i**2)
    '''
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
    return D


def compDiv(sp_A, sp_B, segSites):
    '''
    # sp_A and sp_B are list of haplotypes sequenced from species A and from species B
    '''
    div = [] # vector of divergence between A and B: length = number of pairwise comparisons. Contains the number of differences between individuals sp_A_i and sp_B_j
    nPair = 0
    for i in sp_A:
        for j in sp_B:
            nPair += 1
            div.append(0)
            for k in range(segSites):
                if i[k]!=j[k]:
                    div[nPair - 1] += 1
    result = {}
    result['div'] = cr_mean(div) # div = average of the raw divergence between individuals from A and those from B
    result['minDiv'] = min(div) # minimum div among all pairwises between A and B
    result['maxDiv'] = max(div)
    if result['div'] > 0:
        result['Gmin'] = result['minDiv']/result['div'] # Gmin = smallest divergence measured throughout all pairwise comp. / average div
        result['Gmax'] = result['maxDiv']/result['div']
    else:
        result['Gmin'] = -9
        result['Gmax'] = -9
    return result


def nSs_nSf(ss, sf):
    '''
    # returns the number of loci with ss and sf, with ss but no sf, etc ...
    '''
    nLocii = len(ss)
    ss_sf, noSs_sf, ss_noSf, noSs_noSf = 0, 0, 0, 0
    for i in range(nLocii):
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
    result = {'ss_sf': ss_sf, 'ss_noSf': ss_noSf, 'noSs_sf': noSs_sf, 'noSs_noSf': noSs_noSf}
    return result



# read information about loci from the bpfile
if os.path.isfile(timeStamp + "/bpfile") is False:
    print("\n\t\033[1;31;40mERROR: bpfile was not found\n\033[0m\n")
    sys.exit(1)
with open(timeStamp +"/bpfile", "r", encoding='utf-8') as infile:
    tmp = infile.readline() # first empty line
    L = [ float(i) for i in infile.readline().strip().split("\t") ]
    # (((A, B), (C, D)), outgroup)
    nSamA = [ int(i) for i in infile.readline().strip().split("\t") ]
    nSamB = [ int(i) for i in infile.readline().strip().split("\t") ]
    nSamC = [ int(i) for i in infile.readline().strip().split("\t") ]
    nLoci = len(L)
    infile.close()

a1_spA, a1_spB, a2_spA, a2_spB= [], [], [], []
for nsam in nSamA:
    a1_spA.append(sum( 1.0/i for i in range(1, nsam) ))
    a2_spA.append(sum( 1.0/(i**2) for i in range(1, nsam) ))
for nsam in nSamB:
    a1_spB.append(sum( 1.0/i for i in range(1, nsam) ))
    a2_spB.append(sum( 1.0/(i**2) for i in range(1, nsam) ))

# jSFS
nBins_spA = max(nSamA)+1
nBins_spB = max(nSamB)+1
sfs = []
for i in range(nBins_spA):
    sfs.append([0]*nBins_spB)


# ms' output file
if outgroup == 1:
    outfile_jsfs = open(timeStamp + "ABCjsfs.txt", "w", encoding = 'utf-8')
header = ''
for i in range(nBins_spA):
    for j in range(nBins_spB):
        header += 'fA{i}_fB{j}\t'
header = header.strip() + '\n'
if outgroup == 1:
    outfile_jsfs.write(header)

outfile = open(timeStamp + "/ABCstat_global.txt", "w", encoding = 'utf-8')
outfile_loci = open(timeStamp + "/ABCstat_loci.txt", "w", encoding = 'utf-8')

res = "dataset\tbialsites_avg\tbialsites_std\t"
res += "sf_avg\tsf_std\t"
res += "sxA_avg\tsxA_std\t"
res += "sxB_avg\tsxB_std\t"
res += "ss_avg\tss_std\t"
res += "successive_ss_avg\tsuccessive_ss_std\t"
res += "piA_avg\tpiA_std\t"
res += "piB_avg\tpiB_std\t"
res += "pearson_r_pi\t"
res += "thetaA_avg\tthetaA_std\t"
res += "thetaB_avg\tthetaB_std\t"
res += "pearson_r_theta\t"
res += "DtajA_avg\tDtajA_std\t"
res += "DtajB_avg\tDtajB_std\t"
res += "divAB_avg\tdivAB_std\t"
res += "netdivAB_avg\tnetdivAB_std\t"
res += "minDivAB_avg\tminDivAB_std\t"
res += "maxDivAB_avg\tmaxDivAB_std\t"
res += "Gmin_avg\tGmin_std\t"
res += "Gmax_avg\tGmax_std\t"
res += "FST_avg\tFST_std\t"
res += "pearson_r_divAB_netDivAB\t"
res += "pearson_r_divAB_FST\t"
res += "pearson_r_netDivAB_FST\t"
res += "ss_sf\t" # number of loci with both ss and sf
res += "ss_noSf\t" # number of loci with ss but no sf
res += "noSs_sf\t" # number of loci without ss but with sf
res += "noSs_noSf\n" # number of loci with no Ss or Sf
outfile.write(res)

res = "dataset\tbialsites_avg\t"
res += "sf_avg\t"
res += "sxA_avg\t"
res += "sxB_avg\t"
res += "ss_avg\t"
res += "successive_ss_avg\t"
res += "piA_avg\t"
res += "piB_avg\t"
res += "thetaA_avg\t"
res += "thetaB_avg\t"
res += "DtajA_avg\t"
res += "DtajB_avg\t"
res += "divAB_avg\t"
res += "netdivAB_avg\t"
res += "minDivAB_avg\t"
res += "maxDivAB_avg\t"
res += "Gmin_avg\t"
res += "Gmax_avg\t"
res += "FST_avg\t"
res += "ss_sf\t" # number of loci with both ss and sf
res += "ss_noSf\t" # number of loci with ss but no sf
res += "noSs_sf\t" # number of loci without ss but with sf
res += "noSs_noSf\n" # number of loci with no Ss or Sf
outfile_loci.write(res)

#infile = open(msfile, "r")

test = 0
nSim_cnt = 0 # count the number of treated multilocus simulations
nLoci_cnt = 0 # count the number of treated loci within a simulation

dataset = [] # vector containing the loci names
#for line in infile:
for line in sys.stdin: # read the ms's output from the stdin
    line = line.strip()
    if '//' in line:
        dataset.append(line.split('//')[1])
    if "segsites" in line:
        if nLoci_cnt == 0:
            # vector to recort the sfs
            sfs = []
            for i in range(nBins_spA):
                sfs.append([0]*nBins_spB)
            # end of the vector recording the sfs
            ss_sf, noSs_sf, ss_noSf, noSs_noSf = 0, 0, 0, 0
            bialsites = []
            sf = []
            sxA = []
            sxB = []
            ss = []
            successive_ss = []
            piA = []
            piB = []
            thetaA = []
            thetaB = []
            DtajA = []
            DtajB = []
            divAB = []
            netdivAB = []
            minDivAB = []
            maxDivAB = []
            Gmin = []
            Gmax = []
            FST = []
        nLoci_cnt += 1
        nSam_cnt = 0 # count the number of treated individuals within a locus
        test = 1
        segsites = int(line.split(":")[1])
        bialsites.append(segsites)
        spA, spB = [], []
        continue
    if test == 1:
        if segsites == 0:
            test = 0
            sf.append(0)
            sxA.append(0)
            sxB.append(0)
            ss.append(0)
            successive_ss.append(0)
            piA.append(0)
            piB.append(0)
            thetaA.append(0)
            thetaB.append(0)
            DtajA.append(0)
            DtajB.append(0)
            divAB.append(0)
            netdivAB.append(0)
            minDivAB.append(0)
            maxDivAB.append(0)
            Gmin.append(0)
            Gmax.append(0)
            FST.append(0)
            noSs_noSf += 1
        if segsites != 0:
            if "positions" not in line and line!="\n":
                nSam_cnt += 1
                if nSam_cnt <= nSamA[nLoci_cnt - 1]:
                    spA.append(line.strip())
                if nSam_cnt > nSamA[nLoci_cnt - 1] and nSam_cnt <= (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1]):
                    spB.append(line.strip())
                if nSam_cnt == (nSamA[nLoci_cnt - 1] + nSamB[nLoci_cnt - 1]):
                    tmpA = compFreq(spA, segsites)
                    freqA = tmpA['freq']
                    piA.append(tmpA['pi']/L[nLoci_cnt - 1])

                    tmpB = compFreq(spB, segsites)
                    freqB = tmpB['freq']
                    piB.append(tmpB['pi']/L[nLoci_cnt - 1])

                    tmp = sites(freqA, freqB, segsites) # determines the # of sxA, sxB, ss, sf
                    sf.append(tmp['sf']/(1.0*L[nLoci_cnt - 1]))
                    sxA.append(tmp['sxA']/(1.0*L[nLoci_cnt - 1]))
                    sxB.append(tmp['sxB']/(1.0*L[nLoci_cnt - 1]))
                    ss.append(tmp['ss']/(1.0*L[nLoci_cnt - 1]))
                    successive_ss.append(tmp['successive_ss'])
                    # test if loci has both ss, sf, or only one of two, etc ...
                    if tmp['sf'] > 0:
                        if tmp['ss'] > 0:
                            ss_sf += 1
                        if tmp['ss'] == 0:
                            noSs_sf += 1
                    if tmp['sf'] == 0:
                        if tmp['ss'] > 0:
                            ss_noSf += 1
                        if tmp['ss'] == 0:
                            noSs_noSf += 1

                    # theta = sx + ss
                    thetaA_locus = (tmp['sxA']+tmp['ss'])/a1_spA[nLoci_cnt - 1]
                    thetaB_locus = (tmp['sxB']+tmp['ss'])/a1_spB[nLoci_cnt - 1]
                    thetaA.append(thetaA_locus/L[nLoci_cnt - 1 ])
                    thetaB.append(thetaB_locus/L[nLoci_cnt - 1 ])

                    # Taj
                    DtajA.append(tajD(tmpA['pi'], thetaA_locus, nSamA[nLoci_cnt - 1], tmp['sxA']+tmp['ss'], a1_spA[nLoci_cnt-1], a2_spA[nLoci_cnt-1]))
                    DtajB.append(tajD(tmpB['pi'], thetaB_locus, nSamB[nLoci_cnt - 1], tmp['sxB']+tmp['ss'], a1_spB[nLoci_cnt-1], a2_spB[nLoci_cnt-1]))

                    # divAB
                    div = compDiv(spA, spB, segsites)
                    divAB.append(div['divAB']/L[nLoci_cnt - 1 ])
                    netdivAB.append(div['divAB']/L[nLoci_cnt - 1 ] - (tmpA['pi']/L[nLoci_cnt - 1] + tmpB['pi']/L[nLoci_cnt - 1]) / 2.0)
                    minDivAB.append(div['minDivAB']/L[nLoci_cnt - 1 ])
                    maxDivAB.append(div['maxDivAB']/L[nLoci_cnt - 1 ])
                    Gmin.append(div['Gmin'])
                    Gmax.append(div['Gmax'])

                    # Fst
                    # vector of piT over segsites
                    piT = piTot(tmpA['nDer'], tmpB['nDer'], nSamA[nLoci_cnt - 1], nSamB[nLoci_cnt - 1], segsites)
                    # mean Fst
                    FST.append(Fst(sum(tmpA['pi_SNPs']), sum(tmpB['pi_SNPs']), sum(piT), segsites))

                    # SFS
                    for SNPi in range(len(tmpA['nDer'])):
                        sfs[int(tmpA['nDer'][SNPi])][int(tmpB['nDer'][SNPi])] += 1

    # compute average and std over of statistics over loci
    if nLoci_cnt != 0 and len(ss) == nLoci:
        test = 0
        nSim_cnt += 1
        nLoci_cnt = 0

        # statistics
        bialsites_avg = cr_mean(bialsites)
        bialsites_std = cr_std(bialsites, bialsites_avg)
        sf_avg = cr_mean(sf)
        sf_std = cr_std(sf, sf_avg)
        sxA_avg = cr_mean(sxA)
        sxA_std = cr_std(sxA, sxA_avg)
        sxB_avg = cr_mean(sxB)
        sxB_std = cr_std(sxB, sxB_avg)
        ss_avg = cr_mean(ss)
        ss_std = cr_std(ss, ss_avg)
        successive_ss_avg = cr_mean(successive_ss)
        successive_ss_std = cr_std(successive_ss, successive_ss_avg)
        piA_avg = cr_mean(piA)
        piA_std = cr_std(piA, piA_avg)
        piB_avg = cr_mean(piB)
        piB_std = cr_std(piB, piB_avg)
        pearson_r_pi = cr_pearsonR(piA, piB)
        thetaA_avg = cr_mean(thetaA)
        thetaA_std = cr_std(thetaA, thetaA_avg)
        thetaB_avg = cr_mean(thetaB)
        thetaB_std = cr_std(thetaB, thetaB_avg)
        pearson_r_theta = cr_pearsonR(thetaA, thetaB)
        DtajA_avg = cr_mean(DtajA)
        DtajA_std = cr_std(DtajA, DtajA_avg)
        DtajB_avg = cr_mean(DtajB)
        DtajB_std = cr_std(DtajB, DtajB_avg)
        divAB_avg = cr_mean(divAB)
        divAB_std = cr_std(divAB, divAB_avg)
        netdivAB_avg = cr_mean(netdivAB)
        netdivAB_std = cr_std(netdivAB, netdivAB_avg)
        minDivAB_avg = cr_mean(minDivAB)
        minDivAB_std = cr_std(minDivAB, minDivAB_avg)
        maxDivAB_avg = cr_mean(maxDivAB)
        maxDivAB_std = cr_std(maxDivAB, maxDivAB_avg)
        Gmin_avg = cr_mean(Gmin)
        Gmin_std = cr_std(Gmin, Gmin_avg)
        Gmax_avg = cr_mean(Gmax)
        Gmax_std = cr_std(Gmax, Gmax_avg)
        FST_avg = cr_mean(FST)
        FST_std = cr_std(FST, FST_avg)
        pearson_r_div_netDiv = cr_pearsonR(divAB, netdivAB)
        pearson_r_div_FST = cr_pearsonR(divAB, FST)
        pearson_r_netDiv_FST = cr_pearsonR(netdivAB, FST)

        res = ""
        res += f"{nSim_cnt-1}\t{bialsites_avg}\t{bialsites_std}\t"
        res += f"{sf_avg:.5f}\t{sf_std:.5f}\t"
        res += f"{sxA_avg:.5f}\t{sxA_std:.5f}\t"
        res += f"{sxB_avg:.5f}\t{sxB_std:.5f}\t"
        res += f"{ss_avg:.5f}\t{ss_std:.5f}\t"
        res += f"{successive_ss_avg:.5f}\t{successive_ss_std:.5f}\t"
        res += f"{piA_avg:.5f}\t{piA_std:.5f}\t"
        res += f"{piB_avg:.5f}\t{piB_std:.5f}\t"
        res += f"{pearson_r_pi:.5f}\t"
        res += f"{thetaA_avg:.5f}\t{thetaA_std:.5f}\t"
        res += f"{thetaB_avg:.5f}\t{thetaB_std:.5f}\t"
        res += f"{pearson_r_theta:.5f}\t"
        res += f"{DtajA_avg:.5f}\t{DtajA_std:.5f}\t"
        res += f"{DtajB_avg:.5f}\t{DtajB_std:.5f}\t"
        res += f"{divAB_avg:.5f}\t{divAB_std:.5f}\t"
        res += f"{netdivAB_avg:.5f}\t{netdivAB_std:.5f}\t"
        res += f"{minDivAB_avg:.5f}\t{minDivAB_std:.5f}\t"
        res += f"{maxDivAB_avg:.5f}\t{maxDivAB_std:.5f}\t"
        res += f"{Gmin_avg:.5f}\t{Gmin_std:.5f}\t"
        res += f"{Gmax_avg:.5f}\t{Gmax_std:.5f}\t"
        res += f"{FST_avg:.5f}\t{FST_std:.5f}\t"
        res += "f{pearson_r_div_netDiv:.5f}\t"
        res += "f{pearson_r_div_FST:.5f}\t"
        res += "f{pearson_r_netDiv_FST:.5f}\t"
        res += "{ss_sf/(1.0*nLoci):.5f}\t{ss_noSf/(1.0*nLoci):.5f}\t{noSs_sf/(1.0*nLoci):.5f}\t{noSs_noSf/(1.0*nLoci:.5f}" # proportion of ss_sf, ss_noSf, etc ... loci
        res += "\n"
        outfile.write(res)

        # write ABCstat for all loci
        for locus_tmp in range(nLoci):
            bialsites_avg = bialsites[locus_tmp]
            sf_avg = sf[locus_tmp]
            sxA_avg = sxA[locus_tmp]
            sxB_avg = sxB[locus_tmp]
            ss_avg = ss[locus_tmp]
            successive_ss_avg = successive_ss[locus_tmp]
            piA_avg = piA[locus_tmp]
            piB_avg = piB[locus_tmp]
            thetaA_avg = thetaA[locus_tmp]
            thetaB_avg = thetaB[locus_tmp]
            DtajA_avg = DtajA[locus_tmp]
            DtajB_avg = DtajB[locus_tmp]
            divAB_avg = divAB[locus_tmp]
            netdivAB_avg = netdivAB[locus_tmp]
            minDivAB_avg = minDivAB[locus_tmp]
            maxDivAB_avg = maxDivAB[locus_tmp]
            Gmin_avg = Gmin[locus_tmp]
            Gmax_avg = Gmax[locus_tmp]
            FST_avg = FST[locus_tmp]
            ss_sf_tmp = 0
            ss_noSf_tmp = 0
            noSs_sf_tmp = 0
            noSs_noSf_tmp = 0
            if ss_avg>0 and sf_avg>0:
                ss_sf_tmp = 1
            if ss_avg>0 and sf_avg==0:
                ss_noSf_tmp = 1
            if ss_avg==0 and sf_avg>0:
                noSs_sf_tmp = 1
            if ss_avg==0 and sf_avg==0:
                noSs_noSf_tmp = 1
            res = ""
            res += f"{dataset[locus_tmp]}\t{bialsites_avg}\t"
            res += f"{sf_avg:.5f}\t"
            res += f"{sxA_avg:.5f}\t"
            res += f"{sxB_avg:.5f}\t"
            res += f"{ss_avg:.5f}\t"
            res += f"{successive_ss_avg:.5f}\t"
            res += f"{piA_avg:.5f}\t"
            res += f"{piB_avg:.5f}\t"
            res += f"{thetaA_avg:.5f}\t"
            res += f"{thetaB_avg:.5f}\t"
            res += f"{DtajA_avg:.5f}\t"
            res += f"{DtajB_avg:.5f}\t"
            res += f"{divAB_avg:.5f}\t"
            res += f"{netdivAB_avg:.5f}\t"
            res += f"{minDivAB_avg:.5f}\t"
            res += f"{maxDivAB_avg:.5f}\t"
            res += f"{Gmin_avg:.5f}\t"
            res += f"{Gmax_avg:.5f}\t"
            res += f"{FST_avg:.5f}\t"
            res += f"{ss_sf_tmp:.5f}\t{ss_noSf_tmp:.5f}\t{noSs_sf_tmp:.5f}\t{noSs_noSf_tmp:.5f}"
            res += "\n"
            outfile_loci.write(res)
        # write sfs
        vector_sfs = []
        for i_spA in range(nBins_spA):
            for i_spB in range(nBins_spB):
                vector_sfs.append(sfs[i_spA][i_spB])
        vector_sfs = '\t'.join( [ str(fifj) for fifj in vector_sfs ]) + '\n'
        if outgroup == 1:
            outfile_jsfs.write(vector_sfs)

outfile_loci.close()
if outgroup == 1:
    outfile_jsfs.close()

infile.close()
outfile.close()
