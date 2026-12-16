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
libs <- c('tidyverse','data.table')
install.packages(setdiff(libs, rownames(installed.packages())), repos="https://cloud.r-project.org" )
invisible(lapply(libs, suppressWarnings(suppressMessages(suppressPackageStartupMessages(library))), character.only = TRUE))

for(i in commandArgs()){
    tmp = strsplit(i, '=')
    if(tmp[[1]][1] == 'timeStamp'){ timeStamp = tmp[[1]][2] } # name of the directory where the project is written 
    if(tmp[[1]][1] == 'sub_dir'){ sub_dir = tmp[[1]][2] } # name of the directory where the simulations were run
    if(tmp[[1]][1] == 'model'){ model = tmp[[1]][2] } # number of iterations : ~/timeStamp/sub_dir_{i} where i = range(nIterations_gof)
    if(tmp[[1]][1] == 'writeDistribution'){ writeDistribution = as.logical(tmp[[1]][2]) }
}
### Summary Stats
# simulations
fullpath   <-  paste0(timeStamp, sub_dir)

list_stats <- list.files(path=fullpath,
                        pattern="ABCstat.txt.gz", recursive=T, full.names=T)
x <- do.call(rbind, lapply(list_stats, function(x) read.table(x,h=T)))
print(dim(x))

# get observed data
y <- read.table(paste(timeStamp, '/ABCstat_global.txt', sep=''), h=T)
print(dim(y))
# function to compute the pval
pvalue <- function(distribution, obs){
    median_x = median(distribution)
    if(obs==median_x){
        pval=0.5
    }else if(as.numeric(obs)>median_x){
        pval <- length(which(distribution>as.numeric(obs)))/length(distribution)
    }else{
        pval <- length(which(distribution<as.numeric(obs)))/length(distribution)
    }
    x <- do.call(rbind,lapply(list_stats, function(x) read.table(x,h=T)))
    return(pval)
}

print(writeDistribution)

if(writeDistribution==TRUE){
    ### Summary Stats
    prior_ss = gof1_ss = gof2_ss = NULL
    
    # simulations
	path2prior <- paste0(timeStamp,'/01_paramEstim/', model,'*' )
	list_prior <- list.files(path=Sys.glob(path2prior), pattern='ABCstat.txt.gz', recursive=T, full.names=T)
        prior_ss <-  do.call(rbind, lapply(list_prior, function(x) read.table(x,h=T)))
        gof1_ss <- x # rbind(gof1_ss, read.table(paste(timeStamp, '/gof/gof_', i, '/ABCstat.txt.gz', sep=''), h=T))
    

    # sub sample the stats in order to reduce the size
    finalSize = 2000
    if( nrow(prior_ss) > finalSize ){
        sub_prior = sample(1:nrow(prior_ss), finalSize, replace=F)
        prior_ss = prior_ss[sub_prior, ]
    }

    if( nrow(gof1_ss) > finalSize ){
        sub_gof1 = sample(1:nrow(gof1_ss), finalSize, replace=F)
        gof1_ss = gof1_ss[sub_gof1, ]
    }
    
    # output for the web interface
    origin = c('observed dataset', rep('prior', nrow(prior_ss)), rep('posterior', nrow(gof1_ss)) ) #, rep('optimized posterior', nrow(gof2_ss)))
    #PCA = rbind(cbind(obs_ss, obs_sfs), cbind(prior_ss, prior_sfs), cbind(gof1_ss, gof1_sfs), cbind(gof2_ss, gof2_sfs))
    PCA = rbind(y,prior_ss,gof1_ss)
    PCA = cbind(PCA, origin)
    
    PCA = as_tibble(PCA)
    #PCA = PCA %>% select( -c(minDivAB_avg, minDivAB_std, maxDivAB_avg, maxDivAB_std,Gmin_avg, Gmin_std, Gmax_avg, Gmax_std ) )
    write.table(PCA, paste(timeStamp, sub_dir, '/distribution_PCA.txt', sep=''), col.names=T, row.names=F, quote=F, sep='\t')
}

# measure the pval over all statistics
ss <- c(2:ncol(y))

stats <- NULL
pvals <- NULL
mean_exp <- NULL
mean_obs <- NULL

for(i in ss){
    stats = c(stats, colnames(x)[i])
    pvals = c(pvals, round(pvalue(x[,i], y[i]), 5))
    mean_exp = c(mean_exp, round(mean(x[,i]), 5))
    mean_obs = c(mean_obs, round(as.numeric(y[i]), 5))
}

pvals_fdr_corrected = round(p.adjust(pvals, "fdr"), 5)

res = data.frame(stats, mean_exp, mean_obs, pvals_fdr_corrected)

# outfile
outfile = paste(timeStamp, sub_dir, '/goodness_of_fit_test.txt', sep='')

write.table(x=res, file=outfile, quote=FALSE, sep='\t', col.names=T, row.names=F)


pdf("PPC.pdf",width=12,height=12)
par(mfrow=c(5,5))
for (i in 2:ncol(x)){
   hist(x[-1,i], xlab=colnames(x[i]), main=colnames(x[i]))
   abline(v=y[1,i], col='red')
 }
dev.off()


