#!/usr/bin/env Rscript
#################################################################################################################################
#################################################################################################################################
#####                                                                                                                       #####
#####    This file is part of Demographic Inferences with Linked Selection : DILS.                                          #####
#####                                                                                                                       #####   
#####    DILS is free software: you can redistribute it and/or modify                                                       #####
#####    it under the terms of the GNU General Public License as published by                                               #####
#####    the Free Software Foundation, either version 3 of the License, or                                                  #####
#####    (at your option) any later version.                                                                                #####
#####                                                                                                                       #####    
#####    DILS is distributed in the hope that it will be useful,                                                            #####
#####    but WITHOUT ANY WARRANTY; without even the implied warranty of                                                     #####
#####    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                                                      #####
#####    GNU General Public License for more details.                                                                       #####
#####                                                                                                                       #####    
#####    You should have received a copy of the GNU General Public License                                                  #####
#####    along with DILS.  If not, see <https://www.gnu.org/licenses/>.                                                     #####
#####                                                                                                                       #####    
#####    Please send bugreports with examples or suggestions to                                                             #####
#####    camille.roux@univ-lille.fr                                                                                         #####
#####                                                                                                                       #####    
#####    Or write a post on https://groups.google.com/forum/#!forum/dils---demographic-inferences-with-linked-selection     #####
#####                                                                                                                       #####
#################################################################################################################################
#################################################################################################################################
libs <- c('dplyr','abcrf','viridis','tidyverse','magrittr')
install.packages(setdiff(libs, rownames(installed.packages())), repos="https://cloud.r-project.org" )
invisible(lapply(libs, suppressWarnings(suppressMessages(library)), character.only = TRUE))

# model_comp_2pop.R nameA=txn nameB=ama nSubdir=20  ntree=1000 
for(i in commandArgs()){
    tmp = strsplit(i, '=')
    if(tmp[[1]][1] == 'timeStamp'){ timeStamp = tmp[[1]][2] }
    if(tmp[[1]][1] == 'ncores'){ ncores = as.integer(tmp[[1]][2]) } # number of cores for the random forest
    if(tmp[[1]][1] == 'ntree'){ ntree = as.integer(tmp[[1]][2]) }
}

#remove of std
ss_obs   <- read.table(paste('01_results/ABCstat_global.txt', sep=''), h=T)
ss_obsLoci <- read.table(paste('01_results/ABCstat_loci.txt', sep=''), h=T)

listsimul <- list.files(path=paste0(timeStamp,'/04_locusComp/'), pattern="ABCstat.txt.gz", recursive=T, full.names=T)

#priors <- lapply(listfiles, fread)
sims <- do.call(rbind, 
        lapply(listsimul, 
             function(x) 
             cbind(read.table(x,h=T), modelname=strsplit(x,'/')[[1]][4])))

modelname <- select(sims, modelname)
modelname <- modelname |> separate(modelname, c("type","rep_id"), "_")
#===============================================================================
# remove uninformative statistics: those with no variation
#colsd <- map_dbl(ss_obsLoci[,-1], sd)
#get id of stats:
ss2remove <-sapply(ss_obsLoci[,-1],sd) <0.0001 
ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
ss_obsLoci<- ss_obsLoci[,sapply(ss_obsLoci[-1],sd) >0.0001 , drop =TRUE]

#same on simulations: 
sims <- sims[,(colnames(sims) %in% colnames(ss_obsLoci)), drop =TRUE]
#then sd by model:
ss2remove <-sapply(sims[,-1],sd) <0.0001 
ssSims2removeId <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))

#to remove in both empirical and simulated data:
torm <- unique(ssSims2removeId,ss2removeID)

obs_loci <- select(ss_obsLoci, -(torm))
sims <- select(sims, -all_of(torm))
print("zoro")
##
tmp <- cbind(modelname$type,sims) %>% set_colnames(.,c("type",colnames(sims)))
ag <- aggregate(. ~ type, tmp, function(x) c(sd=sd(x)))
torm2 <- reshape2::melt(ag) %>% filter(value < 4.3e-5) %>% select(variable) %>% unique()
sims <- select(sims, -all_of(as.character(torm2$variable)), -dataset)

rm(tmp)
obs_loci <- obs_loci[,colnames(obs_loci) %in% colnames(sims), drop = TRUE]

#===============================================================================
modIndexes <- as.factor(modelname$type)
data <- data.frame(modelname$type, sims[,-1])

best_model = read.table(paste(timeStamp, '/00_modelComp/hierarchical_models.txt', sep=''), h=T, sep='\t')
model_demographic = best_model$migration.versus.isolation[1]
submodel_demographic = best_model$IM.versus.SC[1]

### LOCUS SPECIFIC MODEL COMPARISON
outfile = paste(timeStamp, '/04_locusComp/locus_specific_modelComp.txt', sep='')
if(model_demographic == 'migration'){
    model_genomic = best_model$M.homo.versus.M.hetero[1]

    mod_iso_mig = abcrf(modIndexes~., data = sims, ntree = ntree, paral = T, ncores = ncores)
    predicted_model_iso_mig = predict(mod_iso_mig, data.frame(obs_loci), 
        training=data.frame(modIndexes, sims), 
        ntree = ntree, paral = T, ncores = ncores)

    allocation = predicted_model_iso_mig$allocation
    post_proba = predicted_model_iso_mig$post.prob
    vote = predicted_model_iso_mig$vote
    res = data.frame(ss_obsLoci$dataset, obs_loci, allocation, vote, post_proba)
    write.table(res, outfile, col.names=T, row.names=F, quote=F, sep='\t', append=F)
}else{
    # change directory
    model_genomic = best_model$N.homo.versus.N.hetero[1]

    mod_iso_mig = abcrf(modIndexes~., data = sims, ntree = ntree, paral = T, ncores = ncores)
    predicted_model_iso_mig = predict(mod_iso_mig, data.frame(obs_loci), 
        training=data.frame(modIndexes, sims), 
        ntree = ntree, paral = T, ncores = ncores)

    allocation = predicted_model_iso_mig$allocation
    post_proba = predicted_model_iso_mig$post.prob
    vote = predicted_model_iso_mig$vote
    res = data.frame(ss_obsLoci$dataset, obs_loci, allocation, vote, post_proba)
    write.table(res, outfile, col.names=T, row.names=F, quote=F, sep='\t', append=F)
}
