#!/usr/bin/env python

'''
converts vcf2fasta - filter vcf based on genotype quality and depth
'''

from __future__ import print_function
#import sys
import gzip
import argparse
import numpy as np
#import optparse

def findPosInFORMATStr(infoStr, str2ID):
    '''
    # Function to find information in position in FORMAT field
    '''
    RETURNPOS = 0
    info = infoStr.split(":")
    for i in info:
        if i == str2ID:
            break
        RETURNPOS = RETURNPOS+1
    return RETURNPOS

def myopen(_file, mode="rt"):
    '''
    function to read compressed file
    '''
    if _file.endswith(".gz"):
        return gzip.open(_file, mode=mode) #, encoding = 'utf-8')
    return open(_file, mode=mode)

parser = argparse.ArgumentParser(prog='vcf2fasta.py', description='converts a vcf to fasta')
parser.add_argument('-Q', action="store", dest="QUALThreshold", type=float, default=-1)
parser.add_argument('-q', action="store", dest="GQUALThreshold", type=float, default=-1)
parser.add_argument('-m', '--min_cov', action="store", dest="minCoverageThreshold", type=int, default=1)
parser.add_argument('-M', '--max_cov', action="store", dest="maxCoverageThreshold", type=int, default=9999)
parser.add_argument('-f', '--vcf_file', action="store", dest="namefp") #, type=string)
args = parser.parse_args()
options = args
# Unpack user parameters
#(options, args) = parser.parse_args()
minCoverageThreshold = int(options.minCoverageThreshold)
maxCoverageThreshold = int(options.maxCoverageThreshold)
# FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
GQThreshold = float(options.GQUALThreshold)
QUALTThreshold = float(options.QUALThreshold)  # Global QUAL parameter
namefile = str(options.namefp)

# Open input vcf
vcfin = myopen(namefile)

#parser = optparse.OptionParser()
#parser.add_option('-q', action="store", dest="QUALThreshold", type="float")
#parser.add_option('-m', '--min_cov',action="store", dest="minCoverageThreshold", type="int")
#parser.add_option('-M', '--max_cov',action="store", dest="maxCoverageThreshold", type="int")
#parser.add_option('-f', '--vcf_file',action="store", dest="namefp", type="string")
#(options, args) = parser.parse_args()
#minCoverageThreshold = int(options.minCoverageThreshold)
#maxCoverageThreshold = int(options.maxCoverageThreshold)

############## MAIN ############
nameSeq = []
nameInd = []
sequenceDNA = ""

seqName = ""
countSNP = 0
countSite = 0
NumberOfSeq = ""
sites = []

pos = 0
oldpos = 0

for line in vcfin:
    line = line.rstrip()

    # count number of individuals and store names in array
    if line[0:6] == "#CHROM" and len(nameInd) == 0:
        arrline = line.split()
        for i in arrline[9:]:
            indseq1 = i+".1"
            indseq2 = i+".2"
            nameSeq.append(indseq1)
            nameSeq.append(indseq2)
            nameInd.append(i)
        NumberOfSeq = len(nameSeq)
        print("There is "+str(NumberOfSeq/2)+" individuals")
    if line[0] != "#":
        arrline = line.split()
        chromosome = arrline[0]
        pos = int(arrline[1])
        REF = str(arrline[3])
        ALT = str(arrline[4])
        site = []

        if (pos % 50000) == 0:
            print("Positions "+str(pos)+" of "+chromosome)


        if chromosome != seqName and seqName != "": # print seq when new chromosome found
            #R1714: Consider merging these comparisons with 'in' by using 'seqName not in (chromosome, '')'. Use a set instead if elements are hashable. (consider-using-in)
            print("Print  " + seqName)
            fasta = open(seqName+".fst", "w", encoding='utf-8')
            sites = np.ravel(sites)
            sequenceDNA = np.reshape(sites, newshape=(len(sites)/NumberOfSeq, NumberOfSeq))
            for i, seqName in enumerate(nameSeq):
                print(">"+seqName, file=fasta)
                print(''.join(map(str, sequenceDNA[1:,i])), file=fasta)

            seqName = chromosome
            sites = []

        if seqName == "":
            seqName = chromosome

        if oldpos+1 < pos: # if current site is not exactly one position after oldpos site put "N"
            numberSite = int(pos-oldpos)
            for j in range(1,numberSite):
                site = []
                for i in range(0, len(nameSeq)):
                    site.append("N")
                sites.append(site)
            site = []


        if len(REF) > 1 or len(ALT) > 1 or ALT == "*" :  # exlcude indels
            for i in range(0, len(nameSeq)):
                site.append("N")
        else:
            covPos = findPosInFORMATStr(arrline[8], "DP") # find coverage position in INFO field
            if ALT == ".": # if no ALT allele ( = monorphic site)
                if arrline[6] == "LowQual" : # exclude LowQual for HaplotypeCaller and GenotypeGVCFs SNP
                    for i in range(0, len(nameSeq)):
                        site.append("N")
                else:
                    for i in range(0, len(nameInd)):
                        ind = arrline[i+9]
                        arrInd = ind.split(":")
                        if len(arrInd) < int(covPos+1): # if individual doesn't have DP field
                            site.append("N")
                            site.append("N")
                        else:
                            cov = arrInd[covPos]
                            if cov == ".":
                                site.append("N")
                                site.append("N")
                                continue
                            cov = int(cov)
                            if cov > minCoverageThreshold and cov < maxCoverageThreshold:
                                site.append(REF)
                                site.append(REF)
                            else:
                                site.append("N")
                                site.append("N")
            else:
                if arrline[6] != "PASS" : # exclude lowQ SNP
                    for i in range(0, len(nameSeq)):
                        site.append("N")
                else:
                    adPos = findPosInFORMATStr(arrline[8], "AD") #FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
                    gqPos = findPosInFORMATStr(arrline[8], "GQ") #FORMAT=<ID=FT,Number=.,Type=String,Description="Genotype-level filter">
                    for i in range(0, len(nameInd)):
                        ind = arrline[i+9]
                        arrInd = ind.split(":")
                        if len(arrInd) < int(gqPos+1): # if individual doesn't have GQ field
                            site.append("N")
                            site.append("N")
                            continue

                        GQ = arrInd[gqPos]
                        if GQ == "." or int(GQ) < GQThreshold :
                            site.append("N")
                            site.append("N")
                            continue
                        arrInd = ind.split(":")
                        ad = arrInd[adPos].split(",")
                        if int(ad[0]) > 0:
                            site.append(REF)
                        else:
                            site.append(ALT)
                        if int(ad[1]) > 0:
                            site.append(ALT)
                        else:
                            site.append(REF)
                sites.append(site)
        oldpos = pos

print("Print  " + seqName)
fasta = open(seqName+".fst", "w", encoding = 'utf-8')
sites = np.ravel(sites)
sequenceDNA = np.reshape(sites, newshape=(len(sites)/NumberOfSeq, NumberOfSeq))
for i, seqName in enumerate(nameSeq):
    print(">"+seqName, file=fasta)
    print(''.join(map(str, sequenceDNA[1:,i])), file=fasta)

vcfin.close()
