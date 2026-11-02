SLURM=NO
mail_address=user@gmail.com
infile=helenor_pops_allchr_hic_intergenic_min100.fa2
binpath=/home/quentin/Bureau/multidils/bin/
region=noncoding
nspecies=4
nameA=hel_AM
nameB=hel_AT
nameC=hel_CA
nameD=ZORO #NA if none
list_topo=("topo1" "topo2" ) #[1 or 2 if 1 = population 2 derived from pop 1, if 2: population 2 derived from pop 3 ]
list_bottleneck=("Y" "N")
topo1="YES" #
topo2="YES" #
topo3="NO"  #
outgroup="" #ach_AM
lightMode=FALSE
nCPUsSims=80   #either 20/40/80/100 the number of CPU that will be used in job_array or parallel mode 
nCPUsABC=12  #either 8/10/12
timeStamp=01_results
#population_growth: constant #[constant or bottleneck]
modeBarrier=beta
max_N_tolerated=0.6
Lmin=4000
nMin=20
mutations=mu
mu=0.00000001
rho_over_theta=0.5
N_min=15000
N_max=6000000.0
Tsplit_min=10000
Tsplit_max=1200000
M_min=0.1
M_max=10
#migdir parameters
m12=1 #[0 = no migration 1 = migration ]
m21=1 #[0 = no migration 1 = migration ]
m13=1 #[0 = no migration 1 = migration ]
m31=1 #[0 = no migration 1 = migration ]
m23=0 #[0 = no migration 1 = migration ]
m32=0 #[0 = no migration 1 = migration ]
m14=0
m41=0
m24=0
m42=0
m34=0
m43=0

bottleneck="YES" #YES or NO for post-divergence reduction in Ne in descending pop
