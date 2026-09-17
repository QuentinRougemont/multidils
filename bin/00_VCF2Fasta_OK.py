#! /usr/bin/env python

'''
code to convert vcf to fasta
'''

from __future__ import print_function

import gzip
import argparse
from time import time
import numpy as np
START = time()

def findposinformatstr(info_str, str2_id):
    '''
    # Function to find information in position in FORMAT field
    '''
    returnpos = 0
    info = info_str.split(":")
    for i in info:
        if i == str2_id:
            break
        returnpos = returnpos + 1
    return returnpos

def check_bad_pos(ref, alt, infos, qualthreshold):
    '''
    function to find bad quality position
    '''
    qual = float(infos[5]) if infos[5] != "." else 0.0

    return ((len(ref) > 1 or len(alt) > 1 or ALT == "*") or
            (qual < qualthreshold) or
            (infos[6] != "PASS" and infos[6] != "."))

def check_bad_geno(formatind, covpos, mincovthresh, maxcovthresh):
    '''
    function to find bad genotype
    '''
    cov = int(formatind[covpos]) if formatind[covpos] != "." else -1
    return formatind[0] == "./." or not mincovthresh < cov < maxcovthresh

def check_bad_snp(formatind, covpos, mincovthresh, maxcovthresh, gqpos, gqthresh):
    '''
    function to find bad snp
    '''
    # check geno for each individual
    gq = int(formatind[gqpos]) if formatind[gqpos] != "." else -1
    cov = int(formatind[covpos]) if formatind[covpos] != "." else -1
    return formatind[0] == "./." or gq <= gqthresh  or not mincovthresh < cov < maxcovthresh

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

# MAIN
# Init samples / chromosome names
nameSeq = []
nameInd = []
sequenceDNA = ""
#chromSize = dict()  # **NEW: dictionary that will contain contig length
chromSize = {} #dict()  # **NEW: dictionary that will contain contig length

# init position loop / memory of preceding lines
oldchrom = ""
countSNP = 0
NumberOfSeq = ""
sites = []
pos = 0
oldpos = 0

for line in vcfin:
    line = line.rstrip()
    # ***NEW: Parsing chromosome length to fill up potential gap at end of chromosome [IE:BCFTOOLS]
    if line.startswith("##contig"):
        chromSize[line[13:line.find(",")]] = int(line.split("=")[-1].strip(">"))

    # count number of individuals and store names in array
    if line.startswith("#CHROM") and len(nameInd) == 0:
        arrline = line.split()

        for i in arrline[9:]:
            indseq1 = i + ".1"
            indseq2 = i + ".2"
            nameSeq.append(indseq1)
            nameSeq.append(indseq2)
            nameInd.append(i)
        NumberOfSeq = len(nameSeq)
        print("There is " + str(NumberOfSeq / 2) + " individuals")
        continue

    if line.startswith("#"):
        continue

    # init infos variables
    arrline = line.split()
    chromosome = arrline[0]
    pos = int(arrline[1])
    REF = str(arrline[3])
    ALT = str(arrline[4])
    site = []

    # init chromosome name NOT SURE WHY stocking this two times?
    if oldchrom == "":
        oldchrom = chromosome

    if (pos % 50000) == 0:
        print("Positions " + str(pos) + " of " + chromosome)

    # ***NEW: for indels, bcftools sometimes report several time the same position
    if pos == oldpos and chromosome == oldchrom:
        print("Multiple entry for one position, first entry kept")
        continue
    # ***End of New

    if chromosome != oldchrom:  # HANDLES NEW CHROMOSOMES
        # **NEW: when switch to a new chromosome, add "N" at the end
        # if last parsed position is not equal to chromosome length

        if oldpos < chromSize[oldchrom]:
            numberSite = int(chromSize[oldchrom]) - oldpos
            [sites.append(["N"] * len(nameSeq)) for _ in range(numberSite)]
            #W0106: Expression "[sites.append(['N'] * len(nameSeq)) for _ in range(numberSite)]" is assigned to nothing (expression-not-assigned)
       # **ENDofNEW

        print("Print  " + oldchrom)
        fasta = open(oldchrom + '.fst', 'w', encoding = 'utf-8')
        sites = np.ravel(sites)
        sequenceDNA = np.reshape(sites, newshape=(len(sites) // NumberOfSeq, NumberOfSeq))
        for i, oldchrom in enumerate(nameSeq):
            print(">" + oldchrom, file=fasta)
            print(''.join(map(str, sequenceDNA[0:, i])), file=fasta)

        oldchrom = chromosome
        oldpos = 0  # ***NEW: reset oldpos to 0 to handle new chromosome not begining at 0
        sites = []

    # print(time()- START)
    if (oldpos + 1) < pos:  # if current site is not exactly one position after oldpos site put "N"
        numberSite = int(pos - oldpos)
        [sites.append(["N"] * len(nameSeq)) for _ in range(1, numberSite)]
        #W0106: Expression "[sites.append(['N'] * len(nameSeq)) for _ in range(1, numberSite)]" is assigned to nothing (expression-not-assigned)

    # print(time() - START)
    if check_bad_pos(REF, ALT, arrline, QUALTThreshold):
        sites.append(["N"] * len(nameSeq))
        oldpos = pos
        continue

    # print(time() - START)
    covPos = findposinformatstr(arrline[8], "DP")  # find coverage position in INFO field
    gqPos = findposinformatstr(arrline[8], "GQ")
    if len(arrline[8].split(":")) < int(covPos + 1):  # if individual doesn't have DP field
        sites.append(["N"] * len(nameSeq))
        oldpos = pos
        continue

    if ALT == ".":
        [site.extend(["N", "N"]) if check_bad_geno(arrline[i+9].split(":"), covPos, minCoverageThreshold, maxCoverageThreshold)
         #Expression "[site.extend(['N', 'N']) if check_bad_geno(arrline[i + 9].split(':'), covPos, minCoverageThreshold, maxCoverageThreshold) else site.extend([REF, REF]) for i in range(len(nameInd))]" is assigned to nothing (expression-not-assigned)
        else site.extend([REF, REF]) for i in range(len(nameInd))]
        sites.append(site)
        oldpos = pos
        continue

    if len(arrline[8].split(":")) < int(gqPos + 1): 
        print("A")# if individual doesn't have DP field
        sites.append(["N"] * len(nameSeq))
        oldpos = pos
        continue

    for i in range(0, len(nameInd)):
        arrInd = arrline[i + 9].split(":")
        if check_bad_snp(arrInd, covPos, minCoverageThreshold, maxCoverageThreshold, gqPos, GQThreshold):
            site.extend(["N", "N"])
            continue
        site.extend(arrInd[0].replace("0", REF).replace("1", ALT).split("/"))

    sites.append(site)
    oldpos = pos
    # print(time() - START)

# ***NEW: when switch to a new chromosome, add "N" at the end if last parsed position is not equal to chromosome length
if oldpos < chromSize[oldchrom]:
    numberSite = int(chromSize[oldchrom] - oldpos)
    [sites.append(["N","N"] * len(nameInd)) for _ in range(0, numberSite)]
    #W0106: Expression "[sites.append(['N', 'N'] * len(nameInd)) for _ in range(0, numberSite)]" is assigned to nothing (expression-not-assigned)
# ENDofNEW

print("Print  " + oldchrom)
fasta = open(oldchrom + '.fst', 'w', encoding='utf-8')
sites = np.ravel(sites)
sequenceDNA = np.reshape(sites, newshape=(len(sites) // NumberOfSeq, NumberOfSeq))
for i, oldchrom in enumerate(nameSeq):
    print(">" + oldchrom, file=fasta)
    print(''.join(map(str, sequenceDNA[0:, i])), file=fasta)

vcfin.close()
END = time()

print(END-START)
