SLURM=NO                                   #[YES NO]
mail_address=user@mail
infile="/full/path/to/fastaORvcfFile.gz"    # path to input
input="FASTA"                               # VCF/FASTA            
binpath=/full/path/to/multidils/bin/        # path to binaries
region=noncoding                            # string: coding or noncoding
nspecies=3                                  # float : number of species 2 3 or 4
nameA=pop1                                  # string: id of pop1
nameB=pop2                                  # string: id of pop2
nameC=pop2                                  # string: id of pop3
nameD=NA                                    # if none set to "NA" 
list_topo=("topo1" "topo2" )                # used if NO SLURM scheduler  [1 or 2 if 1 = popul2 derived from pop1, if 2: pop2 derived from pop3 ]
topo1="YES"                                 # if SLURM    
topo2="YES"                                 # if SLURM
topo3="NO"                                  # if SLURM
list_bottleneck=("Y" "N")                   #used if NO SLURM scheduler for post-divergence reduction in Ne in descending pop
bottleneck="YES"                            # YES or NO for post-divergence reduction in Ne in descending pop
outgroup=NA                                 # ID of outgroup 
nCPUsSims=40                                # either 20/40/80/100 the number of CPU that will be used in job_array or parallel mode 
nCPUsABC=12                                 # either 8/10/12 higher probably not usefull
timeStamp=01_results                        # better let it like that  

#population_growth: constant #[constant or bottleneck]
modeBarrier=beta                            # string: [beta, uniform] 
max_N_tolerated=0.25                         # amount of missing data in seq
Lmin=400                                    # minimal seq length
nMin=4                                      # minimal number of indv
mutations=mu                                #mutation rate for the species
mu=0.00000001                               # the species estimated mutation rate
rho_over_theta=0.5
N_min=15000                                 # lower  bound of prior for Ne
N_max=6000000.0                             # higher bound of prior for Ne
Tsplit_min=10000                            # lower  bound of prior for T
Tsplit_max=1200000                          # higher bound of prior for T
M_min=0.1                                   # lower  bound of prior for the number of migrants per generation
M_max=10                                    # higher bound of prior for the number of migrants per generation
#migdir parameters 
m12=1 #[0 = no migration 1 = migration ]    #shared by : 2-3-4 populations models
m21=1 #[0 = no migration 1 = migration ]    #shared by : 2-3-4 populations models
m13=1 #[0 = no migration 1 = migration ]    #shared by : 3-4 populations models
m31=1 #[0 = no migration 1 = migration ]    #shared by : 3-4 populations models
m23=0 #[0 = no migration 1 = migration ]    #shared by : 3-4 populations models
m32=0 #[0 = no migration 1 = migration ]    #shared by : 3-4 populations models
m14=0                                       #only for : 4 populations models
m41=0                                       #only for : 4 populations models
m24=0                                       #only for : 4 populations models
m42=0                                       #only for : 4 populations models
m34=0                                       #only for : 4 populations models
m43=0                                       #only for : 4 populations models
RefTabSize=10000
testGhost=NO                                #a string YES/NO
FAI=""                                      #if a fasta index file is provided the barriers/introgression landscape can be plotted 
