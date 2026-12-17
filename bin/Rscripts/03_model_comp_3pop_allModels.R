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
libs <- c('dplyr','ggplot2','data.table', 'abcrf','viridis','tidyverse','hrbrthemes' )
install.packages(setdiff(libs, rownames(installed.packages())), repos="https://cloud.r-project.org" )
invisible(lapply(libs, suppressWarnings(suppressMessages(library)), character.only = TRUE))

# ex: model_comp_2pop.R nameA=pif nameB=paf nameC=pouf ncores=10  ntree=2000 
for(i in commandArgs()){
    tmp = strsplit(i, '=')
    if(tmp[[1]][1] == 'nameA'){ nameA = tmp[[1]][2] }
    if(tmp[[1]][1] == 'nameB'){ nameB = tmp[[1]][2] }
    if(tmp[[1]][1] == 'nameC'){ nameC = tmp[[1]][2] }
    if(tmp[[1]][1] == 'ncores'){ ncores = as.integer(tmp[[1]][2]) } #nb cores for RF
    if(tmp[[1]][1] == 'ntree'){ ntree = as.integer(tmp[[1]][2]) }
}
nSims=1e4
timeStamp="01_results/00_modelComp/"

#===============================================================================
options(error = function() {
  sink(stderr())
  on.exit(sink(NULL))
  traceback(3, max.lines = 1L)
  if (!interactive()) {
    q(status = 1)
  }
})
#===============================================================================

outfile = paste('01_results/report_', nameA, '_', nameB,'_', nameC, '.txt', sep='')
outfile_best = paste('01_results/best_model.txt', sep='')

# observed data 
# global statistics over all loci (avg and std)
ss_obs    <- read.table(paste('01_results/ABCstat_global.txt', sep=''), h=T)
listfiles <- list.files(path=timeStamp, pattern="priorfile.txt1.gz", recursive=T, full.names=T)
listsimul <- list.files(path=timeStamp, pattern="ABCstat.txt.gz", recursive=T, full.names=T)

sims <- do.call(rbind,lapply(listsimul, function(x) 
                cbind(read.table(x,h=T), modelname=strsplit(x,'/')[[1]][4])))
#make sur to keep same number of row by model:
sims <- sims |> 
    group_by(modelname) |> 
    slice_max(modelname, n = nSims, with_ties=FALSE) 
print(table(sims$modelname))

#===============================================================================
# remove uninformative summary statistics (ss): those with no variation
ss2remove <-sapply(sims[,-c(1,76)],sd) <0.0001  #this will have to be attapt to the 4-pops sumstat - 
# a better solution is to grepl the std/avg into a matrice 
# separate it from the model name to have it fixed.
 
ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
sims <- sims |> 
    select(-all_of(ss2removeID)) |> 
    separate(modelname, c("topology", "bottleneck","model", "NeType","MigType"), "_")
#sims <- sims[,sapply(sims[-c(1,76)],sd) >0.0001 , drop =TRUE]

summary_modelComp = NULL # 
summary_bestModel = NULL #
summary_proba = NULL # ex: c(0.9, 0.6, 0.8, 0.7)
#===============================================================================
# model comparison #0 --> two models: constant size versus bottleneck
modIndexes <- as.factor(sims$bottleneck)
sumstat <- sims |> 
    select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType)

data <- data.frame(modIndexes, sumstat)

#keep same stats in obs:
ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])

#same idea but with topologies before migration first
mod = abcrf(modIndexes~., 
                 data = data, 
                 ntree = ntree, paral = T, ncores = ncores)

#plot:
pdf(file=paste0(timeStamp,"VarImp.comp0_bott_nobott.pdf"))
variableImpPlot(mod)
dev.off()
pdf(file=paste0(timeStamp,"error.Comp0.pdf"))
e0 <- err.abcrf(mod, data)
dev.off()
e0 <- as.data.frame(e0)
e0$model <- "comp0: Bott - No Bott"


predicted_model = predict(mod, 
                         data.frame(ss_obsComp), 
                         training=data, 
                         ntree = ntree, paral = T, ncores = ncores)

write.table('\n=================================================\n
   MODEL COMPARISON #0: bottleneck versus constant size\n', outfile, append=F,
   col.names=F,row.names=F,quote=F)
write.table('#confusion matrix:', outfile, append=T)
write.table(mod$model.rf$confusion.matrix,outfile, append=T,sep='\t', quote=F)
write.table(paste('\n#best model: ',
    predicted_model$allocation,
    sep=''),
    outfile,
    col.names=F,
    row.names=F,
    append=T)
write(paste('#proba best model: ',
    predicted_model$post.prob,
    sep=''),
    outfile,
    append=T)
write.table('\n#votes:',
    outfile,
    col.names=F,
    row.names=F,
    append=T)
write.table(t(as.matrix(predicted_model$vote,
    ncol=1)),
    outfile,
    append=T,
    col.names=F,
    row.names=T,
    sep='\t',
    quote=F)

summary_modelComp = c(summary_modelComp, 'bottleneck versus constant')
summary_bestModel = c(summary_bestModel, as.character(predicted_model$allocation))
summary_proba = c(summary_proba, predicted_model$post.prob)

best_size = as.character(predicted_model$allocation)

#===============================================================================
# model comparison #1 --> two models: topology1 versus topology2
if(predicted_model$allocation=='bott'){
  sims <- sims %>%
        filter(str_detect(bottleneck, "^bott"))
} else{
    sims <- sims %>%
        filter(str_detect(bottleneck, "^constant"))
}

modIndexes <- as.factor(sims$topology)

ss2remove <-sapply(sims[,-c(1,76:80)],sd) <0.0001 #this will have to be attapt to the 4models sumstat 
ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
sumstat <- sims |> 
    select(-all_of(ss2removeID)) |> 
    select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType)

data <- data.frame(modIndexes, sumstat)

#keep same stats in obs:
ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])

#same idea but with topologies before migration first
mod_topo = abcrf(modIndexes~., 
                 data = data, 
                 ntree = ntree, 
                 paral = T, 
                 ncores = ncores)

pdf(file=paste0(timeStamp,"VarImp.comp1_topo.pdf"))
variableImpPlot(mod_topo)
dev.off()
pdf(file=paste0(timeStamp,"error.Comp1_topo.pdf"))
e1 <- err.abcrf(mod_topo, data)
dev.off()
e1 <- as.data.frame(e1)
e1$model <- "comp1: topo"


predicted_model_topo = predict(mod_topo, 
                             data.frame(ss_obsComp), 
                             training=data, 
                             ntree = ntree, 
                             paral = T, 
                             ncores = ncores)

write.table('\n=================================================\n
            MODEL COMPARISON #1: topology1  versus topology2',
        outfile,
        append=T,col.names=F,row.names=F,quote=F)
write.table('#confusion matrix:',
        outfile,
        append=T)
write.table(mod_topo$model.rf$confusion.matrix,
        outfile,
        append=T,
        col.names=T,
        row.names=T,
        sep='\t',
        quote=F)
write(paste('\n#best model: ',
        predicted_model_topo$allocation,
        sep=''),
        outfile,
        append=T)
write(paste('#proba best model: ',
        predicted_model_topo$post.prob,
        sep=''),
        outfile,
        append=T)
write.table('\n#votes:',
        outfile,
    col.names=F,
    row.names=F,
        append=T)
write.table(t(as.matrix(predicted_model_topo$vote,
        ncol=1)),
        outfile,
        append=T,
        col.names=F,
        row.names=T,
        sep='\t',
        quote=F)

summary_modelComp = c(summary_modelComp, 'topo1 versus topo2')
summary_bestModel = c(summary_bestModel, as.character(predicted_model_topo$allocation))
summary_proba = c(summary_proba, predicted_model_topo$post.prob)

best_topo = as.character(predicted_model_topo$allocation)
best_hierarchical = paste0(best_topo, "_", best_size)

#===============================================================================
# model comparison #2 --> two models: isolation versus migration
# -- selecting best topo
if(predicted_model_topo$allocation=='topo1'){
  sims <- sims %>%
        filter(str_detect(topology, "^topo1"))
}else if (predicted_model_topo$allocation=='topo2'){
    sims <- sims %>%
        filter(str_detect(topology, "^topo2"))
}else{
    sims <- sims %>%
        filter(str_detect(topology, "^topo3"))
}

# -- create vector index "iso" vs "mig"
sims$migration <- if_else(sims$model == "IM", "migration",
                  if_else(sims$model == "SC", "migration", "isolation"))

modIndexes <- select(sims, migration)
modIndexes <- as.vector(modIndexes$migration)
modIndexes <- as.factor(modIndexes)

ss2remove <-sapply(sims[,-c(1,76:81)],sd) <0.0001 
ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
sumstat <- sims |> 
    select(-all_of(ss2removeID)) |> 
    select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType, -migration)

data <- data.frame(modIndexes, sumstat)

#keep same stats in obs:
ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])

mod_iso_mig = abcrf(modIndexes~., 
                    data = data, 
                    ntree = ntree, paral = T, ncores = ncores)
pdf(file=paste0(timeStamp,"VarImp.comp2_iso_mig.pdf"))
variableImpPlot(mod_iso_mig)
dev.off()
pdf(file=paste0(timeStamp,"error.Comp2_iso_mig.pdf"))
e2 <- err.abcrf(mod_iso_mig, data)
dev.off()
e2 <- as.data.frame(e2)
e2$model <- "comp2: Iso vs Mig"

predicted_model_iso_mig = predict(mod_iso_mig, 
                                  data.frame(ss_obsComp), 
                                  training=data, 
                                  ntree = ntree, 
                                  paral = T, ncores = ncores)

write.table('\n=================================================\n
      MODEL COMPARISON #2: migration versus isolation', outfile, append=T,
      col.names=F,row.names=F,quote=F)
write('#confusion matrix:', outfile, append=T)
write.table(mod_iso_mig$model.rf$confusion.matrix,
        outfile,
        append=T,
        col.names=T,
        row.names=T,
        sep='\t',
        quote=F)
write(paste('\n#best model: ',
        predicted_model_iso_mig$allocation,
        sep=''),
        outfile,
        append=T)
write(paste('#proba best model: ',
        predicted_model_iso_mig$post.prob,
        sep=''),
        outfile,
        append=T)
write('\n#votes:',
        outfile,
        append=T)
write.table(t(as.matrix(predicted_model_iso_mig$vote,
        ncol=1)),
        outfile,
        append=T,
        col.names=F,
        row.names=T,
        sep='\t',
        quote=F)

summary_modelComp = c(summary_modelComp, 'migration versus isolation')
summary_bestModel = c(summary_bestModel, 
                      as.character(predicted_model_iso_mig$allocation))
summary_proba = c(summary_proba, predicted_model_iso_mig$post.prob)
#==========================================================================
# if ongoing migration
if(predicted_model_iso_mig$allocation=='migration'){
    # model comparison #3 --> IM versus SC
    all <- sims %>% filter(model=="IM" | model=="SC")

    modIndexes <- as.factor(all$model)

    # remove useless stats    
    ss2remove <-sapply(all[,-c(1,76:81)],sd) < 0.0001 
    ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
    #print("ss2removeID:")
    #print(ss2removeID)
    #print("dim all:")
    #print(dim(all))
    sumstat <- all |> 
        select(-all_of(ss2removeID)) |> 
        select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType, -migration)
    
    #print("dim sumstat:")
    #print(dim(sumstat))

    data <- data.frame(modIndexes, sumstat)
    
    #keep same stats in obs:
    ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])
    #print("dim ss_obscomp")
    #print(dim(ss_obsComp))
    #model comparison    
    mod = abcrf(modIndexes~., 
                data = data, 
                ntree = ntree, 
                paral = T, 
                ncores = ncores)
pdf(file=paste0(timeStamp,"VarImp.comp3_IM_SC.pdf"))
variableImpPlot(mod)
dev.off()
pdf(file=paste0(timeStamp,"error.Comp3_IM_SC.pdf"))
e3 <- err.abcrf(mod, data)
dev.off()
e3 <- as.data.frame(e3)
e3$model <- "comp3: IM vs SC"

    predicted_model = predict(mod, data.frame(ss_obsComp), 
                              training=data, 
                              ntree = ntree, 
                              paral = T, 
                              ncores = ncores)
    
    write.table('\n=================================================\n
          MODEL COMPARISON #3: IM versus SC', outfile, append=T,
          col.names=F,row.names=F,quote=F)
    write('#confusion matrix:', outfile, append=T)
    write.table(mod$model.rf$confusion.matrix, 
            outfile, 
            append=T, 
            col.names=T, 
            row.names=T, 
            sep='\t', 
            quote=F)
    write(paste('\n#best model: ',
            predicted_model$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_model$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_model$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)

    
    summary_modelComp = c(summary_modelComp, 'IM versus SC')
    summary_bestModel = c(summary_bestModel, 
                          as.character(predicted_model$allocation))
    summary_proba = c(summary_proba, predicted_model$post.prob)

    best_model = as.character(predicted_model$allocation)
    best_hierarchical = paste0(best_hierarchical, "_", best_model)

    #===============================================================================
    # model comparison #4 --> two models: mig homo versus mig hetero
    modIndexes <- as.factor(all$MigType)
    data <- data.frame(modIndexes, sumstat)
    

    #model comparison
    mod_Mhomo_Mhetero = 
        abcrf(modIndexes~., 
              data = data, 
              ntree = ntree,
              paral = T,
              ncores = ncores)
     pdf(file=paste0(timeStamp,"VarImp.comp4_1M_2M.pdf"))
     variableImpPlot(mod_Mhomo_Mhetero)
     dev.off()
     pdf(file=paste0(timeStamp,"error.Comp4_1M_2M.pdf"))
     e4 <- err.abcrf(mod_Mhomo_Mhetero, data)
     dev.off()
     e4 <- as.data.frame(e4)
     e4$model <- "comp4: 1M vs 2M"


    predicted_model_Mhomo_Mhetero = 
        predict(mod_Mhomo_Mhetero, 
                data.frame(ss_obsComp), 
                training=data, 
                ntree = ntree, 
                paral = T, 
                ncores = ncores)

    write.table('\n=================================================\n
          MODEL COMPARISON #4: Mhomo versus Mhetero', outfile, append=T,
              col.names=F,row.names=F,quote=F)
    write('#confusion matrix:', outfile, append=T)
    write.table(mod_Mhomo_Mhetero$model.rf$confusion.matrix,
            outfile,
            append=T,
            col.names=T,
            row.names=T,
            sep='\t',
            quote=F)
    write(paste('\n#best model: ',
            predicted_model_Mhomo_Mhetero$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_model_Mhomo_Mhetero$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_model_Mhomo_Mhetero$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)
    
    summary_modelComp = c(summary_modelComp, 'M-homo versus M-hetero')
    summary_bestModel = c(summary_bestModel, 
                          as.character(predicted_model_Mhomo_Mhetero$allocation))
    summary_proba = c(summary_proba, predicted_model_Mhomo_Mhetero$post.prob)

    if(as.character(predicted_model_Mhomo_Mhetero$allocation) == '1M'){
        best_M = paste('1M')
    }else{
        best_M = paste('2M')
    }
#===============================================================================
# model comparison #5 --> Nhomo versus Nhetero
    #model comparison
    modIndexes <- as.factor(all$NeType)
    data <- data.frame(modIndexes, sumstat)
    
       mod_Nhomo_Nhetero = abcrf(modIndexes~., 
                        data = data, 
                        ntree = ntree, paral = T, ncores = ncores)
    predicted_model_Nhomo_Nhetero = 
        predict(mod_Nhomo_Nhetero, 
                data.frame(ss_obsComp), 
                training=data, 
                ntree = ntree, 
                paral = T, 
                ncores = ncores)
    pdf(file=paste0(timeStamp,"VarImp.comp5_1N_2N.pdf"))
    variableImpPlot(mod_Nhomo_Nhetero)
    dev.off()
    pdf(file=paste0(timeStamp,"error.Comp5_1N_2N.pdf"))
    e5 <- err.abcrf(mod_Nhomo_Nhetero, data)
    dev.off()
    e5 <- as.data.frame(e5)
    e5$model <- "comp5 - 1N vs 2N"

    write.table('\n=================================================\n
          MODEL COMPARISON #5: Nhomo versus Nhetero', outfile, append=T,
              col.names=F,row.names=F,quote=F)
    write('#confusion matrix:', outfile, append=T)
    write.table(mod_Nhomo_Nhetero$model.rf$confusion.matrix,
            outfile,
            append=T,
            col.names=T,
            row.names=T,
            sep='\t',
            quote=F)
    write(paste('\n#best model: ',
            predicted_model_Nhomo_Nhetero$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_model_Nhomo_Nhetero$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_model_Nhomo_Nhetero$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)

    summary_modelComp = c(summary_modelComp, 'N-homo versus N-hetero')
    summary_bestModel = c(summary_bestModel, as.character(predicted_model_Nhomo_Nhetero$allocation))
    summary_proba = c(summary_proba, predicted_model_Nhomo_Nhetero$post.prob)

    if(as.character(predicted_model_Nhomo_Nhetero$allocation) == '1N'){
        best_hierarchical = paste(best_hierarchical, '1N', best_M, sep='_')
    }else{
        best_hierarchical = paste(best_hierarchical, '2N', best_M, sep='_')

    }
    write(paste(best_hierarchical, '\n', sep=''), outfile_best, append=F)


    summary_modelComp = c(summary_modelComp, 'N-homo versus N-hetero')
    summary_bestModel = c(summary_bestModel, as.character(predicted_model_Nhomo_Nhetero$allocation))
    summary_proba = c(summary_proba, predicted_model_Nhomo_Nhetero$post.prob)

    err<- rbind(e0,e1,e2,e3,e4,e5)
    write.table(err,paste0(timeStamp, "err.txt"),quote=F,row.names=F,sep="\t")
    pdf(file=paste0(timeStamp,"errorall.pdf"))
    ggplot(err, aes(x=ntree, y = error.rate, group = model, color=model)) + 
	    geom_line() +      
	    scale_color_viridis(discrete = TRUE)  +
	    theme_ipsum_rc(base_family='serif') 
	    #theme_classic()
   dev.off()
}
#===============================================================================
#===============================================================================

# if no-ongoing migration
if(predicted_model_iso_mig$allocation=='isolation'){

    allIso <- sims %>% filter(model=="AM" | model=="SI")
    modIndexes = as.factor(allIso$model)
    # remove useless stats    
    ss2remove <-sapply(allIso[,-c(1,76:81)],sd) <1e-04 
    ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
    sumstat <- allIso |> select(-all_of(ss2removeID)) |> 
        select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType, -migration)
    
    data <- data.frame(modIndexes, sumstat)
    
    #keep same stats in obs:
    ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])

    # model comparison #2 --> AM versus SI
    #model comparison
    mod = abcrf(modIndexes~., 
            data = data, 
            ntree = ntree,
            paral = T,
            ncores = ncores)
    predicted_model = predict(mod, data.frame(ss_obsComp), 
                      training=data,
            ntree = ntree,
            paral = T,
            ncores = ncores)
    pdf(file=paste0(timeStamp,"VarImp.comp2_AM_SI.pdf"))
    variableImpPlot(mod)
    dev.off()
   
    write.table('\n#####\n\nMODEL COMPARISON #2: AM versus SI', outfile, append=T,
              col.names=F,row.names=F,quote=F)
    write('#confusion matrix:', outfile, append=T)
    write.table(mod$model.rf$confusion.matrix,
            outfile,
            append=T,
            col.names=T,
            row.names=T,
            sep='\t',
            quote=F)
    write(paste('\n#best model: ',
            predicted_model$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_model$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_model$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)

    summary_modelComp = c(summary_modelComp, 'AM versus SI')
    summary_bestModel = c(summary_bestModel, as.character(predicted_model$allocation))
    summary_proba = c(summary_proba, predicted_model$post.prob)
    
    #===============================================================================
    # model comparison #3 --> Nhomo versus Nhetero
    modIndexes <- as.factor(allIso$NeType)
    data <- data.frame(modIndexes, sumstat)

    #model comparison
    mod_Nhomo_Nhetero = abcrf(modIndexes~., 
            data = data, 
            ntree = ntree,
            paral = T,
            ncores = ncores)
    predicted_model_Nhomo_Nhetero = 
            predict(mod_Nhomo_Nhetero, 
            data.frame(ss_obsComp), 
            training=data, 
            ntree = ntree,
            paral = T,
            ncores = ncores)
    pdf(file=paste0(timeStamp,"VarImp.comp3_1N_2N.pdf"))
    variableImpPlot(mod_Nhomo_Nhetero)
    dev.off()
   
    write.table('\n#####\n\nMODEL COMPARISON #3: Nhomo versus Nhetero', outfile, append=T,
              col.names=F,row.names=F,quote=F)
    write('#confusion matrix:', outfile, append=T)
    write.table(mod_Nhomo_Nhetero$model.rf$confusion.matrix,
            outfile,
            append=T,
            col.names=T,
            row.names=T,
            sep='\t',
            quote=F)
    write(paste('\n#best model: ',
            predicted_model_Nhomo_Nhetero$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_model_Nhomo_Nhetero$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_model_Nhomo_Nhetero$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)
    
    summary_modelComp = c(summary_modelComp, 'N-homo versus N-hetero')
    summary_bestModel = c(summary_bestModel, as.character(predicted_model_Nhomo_Nhetero$allocation))
    summary_proba = c(summary_proba, predicted_model_Nhomo_Nhetero$post.prob)
    
    
    # model comparison #4 --> within demographic scenario
    if( predicted_model$allocation == 'SI' ){
        write('\n#####\n\nMODEL COMPARISON #5: within SI', outfile, append=T)
        
        SI <- filter(allIso, model == "SI")
        SI$full <- paste0(SI$model,'_', SI$NeType)
        modIndexes <- as.factor(SI$full) 
        SI <- SI |> select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType, -migration, -full)

        ss2remove <-sapply(SI,sd) <1e-04 
        ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
        sumstat <- SI |> select(-all_of(ss2removeID))

        data <- data.frame(modIndexes, sumstat) 

        ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])

        #model comparison
        mod_best = abcrf(modIndexes~., 
            data = data, 
            ntree = ntree,
            paral = T,
            ncores = ncores)
        predicted_best = 
            predict(mod_best, data.frame(ss_obsComp), 
                    training=data, 
                    ntree = ntree,
                    paral = T,
                    ncores = ncores)
        pdf(file=paste0(timeStamp,"VarImp.comp5_SI_1N_2N.pdf"))
        variableImpPlot(mod_best)
        dev.off()

    } else if( predicted_model$allocation == 'AM' ){
        write.table('\n#####\n\nMODEL COMPARISON #4: within AM', outfile, append=T, col.names=F,row.names=F,quote=F)

        AM <- filter(allIso, model == "AM")
        AM$full <- paste0(AM$model,'_', AM$NeType, "_", AM$MigType)
        modIndexes <- as.factor(AM$full)

        # remove useless stats
        AM <- AM |> select(-dataset, -topology, -bottleneck,-model, -NeType, -MigType, -migration, -full)
        ss2remove <-sapply(AM,sd) <1e-05 
        ss2removeID <- rownames(filter(data.frame(ss2remove) , ss2remove == "TRUE"))
        sumstat <- AM |> select(-all_of(ss2removeID))

        data <- data.frame(modIndexes, sumstat) 

        ss_obsComp <- data.frame(ss_obs[,(colnames(ss_obs) %in% colnames(sumstat)), drop =TRUE])
  
        #model comparison
        modIndexes = as.factor(modIndexes)
        mod_best = abcrf(modIndexes~., 
                         data = data, 
                         ntree = ntree,
                         paral = T,
                         ncores = ncores)
        predicted_best = 
            predict(mod_best, data.frame(ss_obsComp), 
                    training=data, 
                    ntree = ntree,
                    paral = T,
                    ncores = ncores)
        }
        pdf(file=paste0(timeStamp,"VarImp.comp5_AM_1N_2N.pdf"))
        variableImpPlot(mod_best)
        dev.off()
       
    write('#confusion matrix:', outfile, append=T)
    write.table(mod_best$model.rf$confusion.matrix,
            outfile,
            append=T,
            col.names=T,
            row.names=T,
            sep='\t',
            quote=F)
    write(paste('\n#best model: ',
            predicted_best$allocation,
            sep=''),
            outfile,
            append=T)
    write(paste('#proba best model: ',
            predicted_best$post.prob,
            sep=''),
            outfile,
            append=T)
    write('\n#votes:',
            outfile,
            append=T)
    write.table(t(as.matrix(predicted_best$vote,
            ncol=1)),
            outfile,
            append=T,
            col.names=F,
            row.names=T,
            sep='\t',
            quote=F)

    best_hierarchical <- paste(best_hierarchical, 
                predicted_best$allocation, 
                sep = "_")
         
    write(paste(best_hierarchical, 
                '\n', 
                sep=''), 
                outfile_best, 
                append=F)

    #write(paste(predicted_best$allocation,
            #'\n',
            #sep=''),
            #outfile_best,
            #append=F)
       
}

# summarized output
summary_outfile = paste(timeStamp,  '/hierarchical_models.txt', sep='')
write(paste(c(summary_modelComp), collapse='\t'), summary_outfile, append=F)
write(paste(c(summary_bestModel), collapse='\t'), summary_outfile, append=T)
write(paste(c(summary_proba), collapse='\t'), summary_outfile, append=T)

traceback()
