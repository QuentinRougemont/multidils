
libs <- c('dplyr','ggplot2','ggpubr')
#install.packages(setdiff(libs, rownames(installed.packages())), repos="https://cloud.r-project.org" )
#---------------- load libraries ---------------------------------------------#
invisible(lapply(libs, suppressWarnings(suppressMessages(suppressPackageStartupMessages(library))), character.only = TRUE))
    
## ------------------ GGPLOT  CUSTOMISATION ----------------------------------#
th_plot <- theme(axis.title.x=element_text(size=14, family="Helvetica",face="bold"),
   axis.text.x=element_text(size=14,family="Helvetica",face="bold", 
                            angle=90, hjust=0, vjust=0.5),
   axis.title.y=element_text(size=18, family="Helvetica",face="bold",
                             angle=90, hjust=0.5, vjust=0.5),
   axis.text.y=element_text(size=14,family="Helvetica",face="bold"),
   strip.text.x = element_text(size=18),
   panel.grid.major = element_blank(),
   plot.title=element_text(family='Helvetica', face='bold', size=22))
    


param <- read.table("01_results/param.txt", h=T)

ABC <- filter(param,method=="ABC") %>% select(median)
RF <- filter(param,method=="RF") %>% select(median)
d <-  data.frame(c(ABC,RF))
colnames(d) <- c("ABC","RF")

p <- ggplot(d,aes(ABC, RF)) + geom_point() + geom_smooth(method='lm') + theme_bw() + th_plot

svg(paste0(timeStamp,'correlationRF_ABC.svg')
p + stat_cor(method="pearson")
dev.off()

