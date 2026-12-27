library(tidyverse)
library(ggplot2)
library(dplyr)
library(patchwork)
#MS
#human
load("rt_common.RData")
load("readcount_humanCell.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1:2]])
compRep$young<- composite(readcount[ names(readcount)[3:4]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#2.333434e-53

RT_lung <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_lung$type <- "Lung fibroblasts WI38"
dfmrg_H_lung1 <- dfmrg
RT_H_lung1 <- RT_lung


#human_muscle
load("rt_common.RData")
load("readcount_humanTissueAge.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[4:5]])
compRep$young<- composite(readcount[ names(readcount)[1:3]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#0.0002524633

RT_muscle <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_muscle$type <- "Muscle"
dfmrg_H_muscle <- dfmrg
RT_H_muscle <- RT_muscle


#human_BJcell
load("rt_common.RData")
load("readcount_human_p53.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1:2]])
compRep$young<- composite(readcount[ names(readcount)[3:5]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#0.01989369

RT_BJcell <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_BJcell$type <- "Skin"
dfmrg_H_skin <- dfmrg
RT_H_skin <- RT_BJcell


#human_Ionizing_Radiation
load("rt_common.RData")
load("readcount_human_2type.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[4:6]])
compRep$young<- composite(readcount[ names(readcount)[7:9]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#0.004006605

RT_Ionizing <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_Ionizing$type <- "Lung fibroblasts IMR90"
dfmrg_H_Ionizing <- dfmrg
RT_H_Ionizing <- RT_Ionizing



#mouse
#mouse_Liver
load("rt_common.RData")
load("readcount_mouseAge.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[19:21]])
compRep$young<- composite(readcount[ names(readcount)[26:28]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#1.056362e-12

RT_Liver <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_Liver$type <- "Liver"
dfmrg_M_Liver <- dfmrg
RT_M_Liver <- RT_Liver


#mouse_muscle
load("rt_common.RData")
load("readcount_mouse_muscle.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[6:11]])
compRep$young<- composite(readcount[ names(readcount)[1:5]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#1.002008e-08

RT_muscle <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_muscle$type <- "Muscle"
dfmrg_M_muscle <- dfmrg
RT_M_muscle <- RT_muscle

#mouse_Kidney
load("rt_common.RData")
load("readcount_mouseAge.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[16:18]])
compRep$young<- composite(readcount[ names(readcount)[22:25]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#0.99
RT_kidney <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_kidney$type <- "Kidney"
dfmrg_M_kidney <- dfmrg
RT_M_kidney <- RT_kidney

#mouse_brain
load("rt_common.RData")
load("readcount_mouse_brain.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1:2]])
compRep$young<- composite(readcount[ names(readcount)[3:4]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  filter(young<0.5 & old <0.5) %>%
  filter(young>0 & old >0)

wilcox.test(dfmrg$young,dfmrg$old,paired = T, alternative = "l")$p.value
# 0.0005778801
RT_brain <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_brain$type <- "Brain"
dfmrg_M_brain <- dfmrg
RT_M_brain <- RT_brain


#Yeast
#yeast_ChrAge
load("rt_common.RData")
load("readcount_yeastChrAge.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[9:12]])
compRep$young<- composite(readcount[ names(readcount)[1:4]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#1.300069e-16

RT_ChrAge <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_ChrAge$type <- "Yeast1"
dfmrg_Y_Chr <- dfmrg
RT_Y_Chr <- RT_ChrAge


#yeast_ReplicAge
load("rt_common.RData")
load("readcount_yeastReplicAge.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[7:9]])
compRep$young<- composite(readcount[ names(readcount)[1:3]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#0.01185757

RT_ReplicAge <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_ReplicAge$type <- "Yeast2"
dfmrg_Y_Rep <- dfmrg
RT_Y_Rep <- RT_ReplicAge


#yeast_RQC
load("rt_common.RData")
load("readcount_yeast_RQC.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1:3]])
compRep$young<- composite(readcount[ names(readcount)[4:6]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#1.437543e-07

RT_RQC <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_RQC$type <- "Yeast3"
dfmrg_Y_RQC <- dfmrg
RT_Y_RQC <- RT_RQC



#yeast_fungi
load("rt_common.RData")
load("readcount_yeast_fungi.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0;
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1]])
compRep$young<- composite(readcount[ names(readcount)[2:3]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg<-merge(young,old)%>%dplyr::select(2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 

wilcox.test(dfmrg$young,dfmrg$old,paired = T,alternative = "l")$p.value
#n=36,p-value =  2.693957e-05

RT_fungi <- dfmrg %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
RT_fungi$type <- "Yeast4"
dfmrg_Y_fungi <- dfmrg
RT_Y_fungi <- RT_fungi




save(dfmrg_H_lung1,dfmrg_H_muscle,dfmrg_H_skin,dfmrg_H_Ionizing,RT_H_lung1,RT_H_muscle,RT_H_skin,RT_H_Ionizing,
     dfmrg_M_Liver,dfmrg_M_kidney,dfmrg_M_brain,dfmrg_M_muscle,RT_M_brain,RT_M_Liver,RT_M_kidney,RT_M_muscle,
     dfmrg_Y_Chr,dfmrg_Y_Rep,dfmrg_Y_RQC,dfmrg_Y_fungi,RT_Y_Chr,RT_Y_Rep,RT_Y_RQC,RT_Y_fungi,
     file="RTplot_data.RData")
