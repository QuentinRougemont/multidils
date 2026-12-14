# multidils

ABC and ABC-RF demographic inference with linked selection for 3 and 4 populations


## purpose : 


- [ ] 1 ->  perform hierarchical model comparison 

- [ ] 2 ->  estimates demographic parameters of the best model

- [ ] 3 ->  identify barriers to gene flow or introgressed region for each loci along the genome

- [ ] **Hierarchical model comparisons :**
	- [ ] 1.1. Model **with versus without Bottleneck** are compared First
	- [ ] 1.2. Then **Topologies** are compared using only the best model from 1.1.
	- [ ] 1.3. all models **with (IM+SC) versus without gene flow (AM+SI)** are then compared using only the best topology from 1.2
	- [ ] 1.4. using the best model from 1.3 a comparison of either **IM versus SC** or **AM vs SI** is performed.
	- [ ] 1.5. using best 1.4. models **with (Ne heterogenous ) versus without linked selection (N homogeneous)** are compared.
	- [ ] 1.6. Models **with (M-homogeneous versus without barriers (M-homogeneous)** are finally compared.

- [ ] 2. Demographic parameters estimations :
	- [ ] 2.1. Five optimization run are performed before getting the final estimates
	- [ ] 2.2. Goodness of fit are obtained using another set of simulation to estimate p-values
	- [ ] 2.3. Another round of simulations is performed to perform PCA plots.
	 
- [ ] 3. Identification of **barriers** to gene flow or **introgressed regions** : 
	 Depending on the best model identified:
* If the best model is one with migration (IM/SC) then lcal barriers to gene flow can be identified along the genome.
* if the best model is one without migration (AM/SI) then locally introgressed segment can be identified.
*  to that aim the best fit model is used to run simulations based on the estimated posterior distributions of the parameters from the latests optimization run.
*   the same run of simulation are performed with or without gene flow.
*   then a model comparison approach is used for each loci along the genome in order to statistically test support for model with vs without gene flow.
  


# Workflow overwiew : 

## TO DO:  

**insert image of the workflow here** 






# Model topology : 



<img src="/home/quentin/Bureau/DILS/multidils/pictures/1.svg" alt="Figure1" width="600" />

**Figure 1**: Basic topologies shared by all models (AM, IM, SC, SI). Post-divergence population size change can take place under all topologies (not shown for simplicity).  TsplitXY indicates split time for population/species X and Y. NaXY indicates effective population size of the considered population.

<img src="/home/quentin/Bureau/DILS/multidils/pictures/2.svg" alt="Figure2" width="600" />

**Figure 2**: Basic topologies along with migration models for **IM/SC**. For IM gene flow is continuous from split time to present. Under SC gene flow occurs at Tsc.


<img src="/home/quentin/Bureau/DILS/multidils/pictures/3.svg" alt="Figure2" width="600" />

**Figure 3**: Basic topologies along with migration under **AM** models. 



# variation common to 3 and 4 pop models 
|major model|topologies|post-divergence size change |Migration|Linked selection | Barriers to gene flow | ghost  |
|:----:|:--------:|:---------------------:|:-------:|:---------------:|:---------------------:|:------:|      
|SI |topo1 topo2 topo3 | Yes                        |No       |Yes              |No       | to be implemented    | 
|AM |topo1 topo2 topo3 | Yes                        |Yes      |Yes              |Yes      | to be implemented    |
|IM |topo1 topo2 topo3 | Yes                        |Yes      |Yes              |Yes      | to be implemented    |
|SC |topo1 topo2 topo3 | Yes                        |Yes      |Yes              |Yes      | to be implemented    |


**A total of 85 alternative model can thus be compared** 

**Note: all topologies might not be relevant though**  


# Migration patterns: 

you can choose the migration directions (asymetric or not) and among which pop to set migration 

## 3 and 4 pop 

|------------|
| migdir | 0 = no 1 = YES |pop/species |
|:----:|:------------:|:------:|
M12 = |1 | 3 and 4 pop |
M21 = |1 | 3 and 4 pop |
M13 = |0 | 3 and 4 pop |
M31 = |0 | 3 and 4 pop |
M23 = |1 | 3 and 4 pop |
M32 = |1 | 3 and 4pop |
M24 = |0 |4pop |
M42 = |0 |4pop |
M34 = |0 |4pop |
M43 = |0 |4pop |
M14 = |0 |4pop |
M41 = |0 |4pop |

# installation : 

## global environment : 
through **mamba**

```
mamba install multidils_env.yml   
```

if you want to take a slow coffee ```conda``` works as well 

## binaries compilation
then precompiled binaries are provided for *msnsam* though depending on your architecture you may want to compile it yourself

to compile yourself :

```
gcc -O2 -o msnsam  msnsam.c  rand1.c streec.c -lm
gcc -o samplestats tajd.c sample_stats.c -lm
gcc -o mean_std stats.c -lm
```

with icc:

```
icc -O3 -xHost *.c -o ../../bin/mscalc -lm
```




# input file : 

* VCF or FASTA
* If working from a VCF a population map is needed as well 
* If working from a FASTA the input should be formatted as follows: 

```sh
>locus_id|POP_ID|IND_ID|ALLELE1
ACTGACTGACTGACTGACTG................
>locus_id|POP_ID|IND_ID|ALLELE2
```

with :  

 * locus_id : the ID of each locus  
 * POP_ID : a common identifier for each population/species of interest
 * IND_ID: an ID for each individual within a population
 * ALLELE1/ALLELE2 



# SO HOW DOES THIS WORKS ?? 

every model, path to data, CPU configurations so on should be specified in the **config.sh** file

##  config file SNAPshot and detailed informations :

**config.sh:** 
```sh 
SLURM=NO									#[YES, NO]
mail_address=user@mail						#
infile="/full/path/to/fastaORvcfFile.gz"    #full path to input
input="FASTA"                               #VCF/FASTA
binpath=/full/path/to/multidils/bin/        #full path to binaries
region=noncoding                            #[coding noncoding]
nspecies=3                                  #[sting: 3 or 4 ] 
nameA=pop1                                  #pop1 ID
nameB=pop2                                  #pop2 ID
nameC=hel_CA                                #pop3 ID
nameD=NA #                                  #pop4 ID NA if none
list_topo=("topo1" "topo2" )                #[if 1 = population2 derived from pop1, if 2: pop2 derived from pop3, topo3: if 3 from pop1 ]
list_bottleneck=("Y" "N")					#only necessay if no SLURM
bottleneck="YES" 							#YES or NO to test statiscally the support for post-divergence reduction in Ne in descending population
topo1="YES"                                 #if using SLURM
topo2="YES"                                 #if using SLURM
topo3="NO"                                  #if using SLURM
outgroup=""                                 #outgroup ID: example : pop_outgroup # leave blank if no outgroup
RefTabSize=10000
nCPUsSims=40                                #either 20/40/80/100 the number of CPU that will be used in job_array or parallel mode 
nCPUsABC=12                                 #either 8/10/12/24 above probably not usefull
timeStamp=01_results
#population_growth: constant #[constant or bottleneck]
modeBarrier=beta                           #barrier are modeled either from a beta distribution or from simple 0/1
max_N_tolerated=0.6                        #number of NA tolerated for a given seq in the fasta
Lmin=800                                   #min size of a seq
nMin=4                                     #min number of indviduals
mutations=mu                               #simulation are either based on theta (4Ne*µ*L) or only SNPs are to be simulated (option -s from ms)
mu=0.00000001                              #the species estimated mutation rate
rho_over_theta=0.5                         #the ratio of rho over theta
N_min=15000                                #minimum Ne 
N_max=6000000.0                            #maximum Ne
Tsplit_min=10000                           #min Tsplit
Tsplit_max=1200000                         #max tsplit
M_min=0.1                                  #min number of migrants per generation
M_max=10                                   #max number of migrants per generation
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
FAI=myfasta.fai #optional: index file to plot landscape of introgression/barriers and test correlation between chromosome size and barriers
```

# how to run: 

once you have carefully setup the config.sh simply execute:
```
./00_runall.sh 2>1& |tee logDILS
```


# ENJOY

