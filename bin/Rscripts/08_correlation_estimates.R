#!/usr/bin/env Rscript
#note param : same as the final HPD table but insert a column with method and makes it nicer
p <- read.table("param",h=T)

library(dplyr)
library(ggplot2)
ABC <- filter(p, method == "ABC")
RF <- filter(p, method == "RF")
cor(ABC$median,RF$median)
d <- data.frame(ABC, RF)

th_plot3<-  theme(axis.title.x=element_text(size=8, family="Helvetica",face="bold"),
    axis.text.x=element_text(size=8,family="Helvetica",face="bold", angle=0, hjust=0, vjust=0.5),
    axis.title.y=element_text(size=8, family="Helvetica",face="bold",angle=90, hjust=0.5, vjust=0.5),
    axis.text.y=element_text(size=8,family="Helvetica",face="bold"),
    strip.text.x = element_text(size=8),panel.grid.major = element_blank())

pdf(file = "correlation.pdf")
ggplot(d, aes(x=median, y=median.1)) +
    geom_smooth(method=lm) +
    geom_point() + 
    ylab("median parameter estimate RF") +
    xlab("median parameter estimate ABC") +
    theme_classic() +
    th_plot3
dev.off()
