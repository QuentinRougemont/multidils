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
# Rscript 00_code/Rscripts/04_estimates_3pop_best.R Nref=1e5 \
#   nameA=sp1 nameB=sp2 nameC=spC ncores=8 sub_dir_model=iter0 \
#   bestModel=01_results/best_model.txt nPosterior=1000 binpath=00_code/ path2observation=01_results
# Rscript 00_code/Rscripts/04_estimates_3pop_best.R Nref=1e5 nameA=sp1 nameB=sp2 nameC=spC ncores=8 sub_dir_model=iter0 bestModel=01_results/best_model.txt nPosterior=1000 binpath=00_code/ path2observation=01_results
for(i in commandArgs()){
	tmp = strsplit(i, '=')
	if(tmp[[1]][1] == 'Nref'){ Nref = as.double(tmp[[1]][2]) }
	if(tmp[[1]][1] == 'nameA'){ nameA = tmp[[1]][2] }
	if(tmp[[1]][1] == 'nameB'){ nameB = tmp[[1]][2] }
	if(tmp[[1]][1] == 'nameC'){ nameC = tmp[[1]][2] }
	if(tmp[[1]][1] == 'nameD'){ nameC = tmp[[1]][2] }
	if(tmp[[1]][1] == 'ncores'){ ncores = as.integer(tmp[[1]][2]) } # number of cores for the random forest
	if(tmp[[1]][1] == 'sub_dir_model'){ sub_dir_model = (tmp[[1]][2]) } # iter0 /iter1/ iter2 ....
	if(tmp[[1]][1] == 'bestModel'){ bestModel = tmp[[1]][2] } # name of the best model #in 01_results/best_model.txt
	if(tmp[[1]][1] == 'nPosterior'){ nPosterior = as.integer(tmp[[1]][2]) } #use a default value to 1000
	if(tmp[[1]][1] == 'binpath'){ binpath = tmp[[1]][2] } # binpath = path where to source get_parameters
	if(tmp[[1]][1] == 'path2observation'){ path2observation = tmp[[1]][2] } # path2observation = path where the observed data to fit can be found
}

timeStamp="01_results"
outfile = paste(timeStamp,  '/report_', nameA, '_', nameB, '_', nameC,'_',nameD, '.txt', sep='')

if(missing(nameA)){
    nameA = 'sp1'
}
if(missing(nameB)){
    nameB = 'sp2'
}
if(missing(nameC)){
    nameC = 'sp3'
}
if(missing(nameD)){
    nameD = 'sp4'
}
if(missing(ncores)){
    ncores = 8
}

model <- read.table(bestModel)

#===============================================================================
source(paste0(binpath, '/Rscripts/01_get_parameters_4pop.R', sep=''))
options(digits=5)
list_models_param = c(bestModel)
for(model_tmp in list_models_param){
    write(paste('\n#####\n\n
          parameters of model using neural_network (upper lines) and random_forest (lower lines): ', 
          model_tmp, sep=''), 
          outfile, append=T)
    
    posterior = get_posterior(nameA=nameA, nameB=nameB, nameC=nameC, 
                              model=model,
                              sub_dir_model=sub_dir_model,
                              nPosterior=nPosterior, 
                              figure=T, 
                              timeStamp=timeStamp, 
                              path2observation=path2observation, 
                              ncores=ncores)

    write('param\tHPD2.5%\tmedian\tHPD%97.5', outfile, append=T)

    for(i in 1:ncol(posterior[['neural_network']])){
        param_i = colnames(posterior[['neural_network']])[i]
    if(param_i=='N1'      || param_i=='N2'      || param_i=='N3'       || param_i=='N4'      || 
       param_i=='N1_bott' || param_i=='N2_bott' ||  param_i=='N3_bott' || param_i=='N4_bott' || 
       param_i=='Na'      || param_i=='Na_12'   || param_i=='Na_13'    || param_i=='Na_23'   || param_i=='Na_24' || param_i=='Na_34' ){
        write(paste(param_i, 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.025))*Nref, 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.5))*Nref, 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.975))*Nref, sep='\t'), 
                outfile, append=T)
        write(paste(param_i, 
                as.numeric(posterior[['random_forest']][[param_i]][['quantile025']])*Nref, 
                as.numeric(posterior[['random_forest']][[param_i]][['expectation']])*Nref, 
                as.numeric(posterior[['random_forest']][[param_i]][['quantile975']])*Nref, sep='\t'), 
                outfile, append=T)
        
    }else if(param_i=='Tsplit'              || param_i=='Tsplit_12' || param_i=='Tsplit_23'  ||  param_i=='Tsplit_24' || param_i=='Tsplit_34' || 
        param_i=='Tam' || param_i=='Tam_12' || param_i=='Tam_13' || param_i=='Tam_23' || param_i=='Tam_14' || param_i=='Tam_24' || param_i=='Tam_34' || 
        param_i=='Tsc' || param_i=='Tsc_12' || param_i=='Tsc_13' || param_i=='Tsc_23' || param_i=='Tsc_14' || param_i=='Tsc_24' ||  param_i=='Tsc_34' || 
        param_i=="Tbott_1" || param_i=='Tbott_2' || param_i=='Tbott_3' || param_i=='Tbott_4' || 
        param_i=='Tdem1' || param_i=='Tdem2'){
        write(paste(param_i, 
            as.numeric(quantile(posterior[['neural_network']][,i], 0.025))*4*Nref, 
            as.numeric(quantile(posterior[['neural_network']][,i], 0.5))*4*Nref, 
            as.numeric(quantile(posterior[['neural_network']][,i], 0.975))*4*Nref, sep='\t'), 
            outfile, append=T)
        write(paste(param_i, 
            as.numeric(posterior[['random_forest']][[param_i]][['quantile025']])*4*Nref, 
            as.numeric(posterior[['random_forest']][[param_i]][['expectation']])*4*Nref, 
            as.numeric(posterior[['random_forest']][[param_i]][['quantile975']])*4*Nref, sep='\t'), 
            outfile, append=T)
        
        } else{
            write(paste(param_i, 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.025)), 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.5)), 
                as.numeric(quantile(posterior[['neural_network']][,i], 0.975)), sep='\t'), 
                outfile, append=T)
            write(paste(param_i, 
                as.numeric(posterior[['random_forest']][[param_i]][['quantile025']]), 
                as.numeric(posterior[['random_forest']][[param_i]][['expectation']]), 
                as.numeric(posterior[['random_forest']][[param_i]][['quantile975']]), sep='\t'), 
                outfile, append=T)
        }
    }
}

