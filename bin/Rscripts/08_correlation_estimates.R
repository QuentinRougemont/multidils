#!/usr/bin/env Rscript
libs <- c('dplyr','ggplot2','ggpubr')
#install.packages(setdiff(libs, rownames(installed.packages())), repos="https://cloud.r-project.org" )
#---------------- load libraries ---------------------------------------------#
invisible(lapply(libs, suppressWarnings(suppressMessages(suppressPackageStartupMessages(library))), character.only = TRUE))

argv <-  commandsArgs(T)                                
                                                        
timeStamp = argv[1]                                     
p <- read.table(paste0(timeStamp,"/param.txt"),h=T)     

ABC <- filter(p, method == "ABC")
RF <- filter(p, method == "RF")
#cor(ABC$median,RF$median)
d <- data.frame(ABC, RF)

th_plot3<-  theme(axis.title.x=element_text(size=8, family="Helvetica",face="bold"),
    axis.text.x=element_text(size=8,family="Helvetica",face="bold", angle=0, hjust=0, vjust=0.5),
    axis.title.y=element_text(size=8, family="Helvetica",face="bold",angle=90, hjust=0.5, vjust=0.5),
    axis.text.y=element_text(size=8,family="Helvetica",face="bold"),
    strip.text.x = element_text(size=8),panel.grid.major = element_blank())

p <- ggplot(d, aes(x=median, y=median.1)) +
    geom_smooth(method=lm) +
    geom_point() + 
    ylab("median parameter estimate RF") +
    xlab("median parameter estimate ABC") +
    theme_classic() +
    th_plot3

svg(paste0(timeStamp,'/correlationRF_ABC.svg')
p + stat_cor(method="pearson")
dev.off()

