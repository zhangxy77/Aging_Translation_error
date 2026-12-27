library(tidyverse)
library(ggplot2)
library(dplyr)
library(patchwork)
#MS
#human
#human_Intervertebral disc
load("dfqsubs_flt_human.RData")
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#1.689245e-12

MTP_disc <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_disc$type <- "Intervertebral disc"
dfqsubs_H_disc <- dfqsubs_flt
MTP_H_disc <- MTP_disc

#human_brain
load("dfqsubs_brain_PXD035997.RData")
wilcox.test(dfqsubs_brain$young,dfqsubs_brain$old,paired = T,alternative = "l")$p.value
#0.0234375

MTP_brain <- dfqsubs_brain %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_brain$type <- "Brain"
dfqsubs_H_brain <- dfqsubs_brain
MTP_H_brain <- MTP_brain

#human_breast
load("dfqsubs_breast.RData")
wilcox.test(dfqsubs_breast$young,dfqsubs_breast$old,paired = T,alternative = "l")$p.value
#0.02912903

MTP_breast <- dfqsubs_breast %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_breast$type <- "Mammary gland"
dfqsubs_H_breast <- dfqsubs_breast
MTP_H_breast <- MTP_breast

#human_bone
load("dfsubs_compile_bone.RData")
dfqsubs_flt<-dfsubs_compile
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.7845066

MTP_bone <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_bone$type <- "Bone"
dfqsubs_H_bone <- dfqsubs_flt
MTP_H_bone <- MTP_bone


#mouse
#mouse_lung
load("dfqsubs_flt_mouse.RData")
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.002146623

MTP_lung <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_lung$type <- "Lung"
dfqsubs_M_lung <- dfqsubs_flt
MTP_M_lung <- MTP_lung

#mouse_Liver
load("dfqsubs_liv_PXD057407.RData")
wilcox.test(dfqsubs_liv$young,dfqsubs_liv$old,paired = T,alternative = "l")$p.value
#0.004202816

MTP_liver <- dfqsubs_liv %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_liver$type <- "Liver"
dfqsubs_M_liver <- dfqsubs_liv
MTP_M_liver <- MTP_liver


#mouse_10tissue_neocortex
load("dfqsubs_mouse_Neo.RData")
wilcox.test(dfqsubs_Neo$young,dfqsubs_Neo$old,paired = T,alternative = "l")$p.value
#0.02408532

MTP_Neo <- dfqsubs_Neo %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_Neo$type <- "Brain"
dfqsubs_M_Neo <- dfqsubs_Neo
MTP_M_Neo <- MTP_Neo


#mouse_heart
load("dfqsubs_mouse_Heart.RData")
dfqsubs_flt<-dfqsubs_flt_Heart
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value

#4.317842e-07

MTP_Heart <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_Heart$type <- "Heart"
dfqsubs_M_Heart <- dfqsubs_flt
MTP_M_Heart <- MTP_Heart

#mouse_Muscle
load("dfqsubs_mouse_Muscle.RData")
dfqsubs_flt<-dfqsubs_flt_muscle
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value

#0.0001602848 

MTP_Muscle <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_Muscle$type <- "Muscle"
dfqsubs_M_Muscle <- dfqsubs_flt
MTP_M_Muscle <- MTP_Muscle

#mouse
load("dfsubs_compile_M_10tissue.RData")
#white_adipose
#young
young_white_adipose <- dfsubs_white_adipose[dfsubs_white_adipose$type=="Young",c("substype","RMTP")]
colnames(young_white_adipose)[[2]] <- "young_white_adipose"
#old
old_white_adipose <- dfsubs_white_adipose[dfsubs_white_adipose$type=="Old",c("substype","RMTP")]
colnames(old_white_adipose)[[2]] <- "old_white_adipose"
dfqsubs_flt<-data.frame(young=young_white_adipose$young_white_adipose,old= old_white_adipose$old_white_adipose)

wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.2179079

MTP_white_adipose <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_white_adipose$type <- "White adipose"
dfqsubs_M_white_adipose <- dfqsubs_flt
MTP_M_white_adipose <- MTP_white_adipose



#Hippocampus
#young
young_Hippocampus <- dfsubs_hippocampus[dfsubs_hippocampus$type=="Young",c("substype","RMTP")]
colnames(young_Hippocampus)[[2]] <- "young_Hippocampus"
#old
old_Hippocampus <- dfsubs_hippocampus[dfsubs_hippocampus$type=="Old",c("substype","RMTP")]
colnames(old_Hippocampus)[[2]] <- "old_Hippocampus"
dfqsubs_flt<-data.frame(young=young_Hippocampus$young_Hippocampus,old= old_Hippocampus$old_Hippocampus)

wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.373463

MTP_Hippocampus <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_Hippocampus$type <- "Hippocampus"
dfqsubs_M_Hippocampus <- dfqsubs_flt
MTP_M_Hippocampus <- MTP_Hippocampus

#cerebellum
#young
young_cerebellum <- dfsubs_cerebellum[dfsubs_cerebellum$type=="Young",c("substype","RMTP")]
colnames(young_cerebellum)[[2]] <- "young_cerebellum"
#old
old_cerebellum <- dfsubs_cerebellum[dfsubs_cerebellum$type=="Old",c("substype","RMTP")]
colnames(old_cerebellum)[[2]] <- "old_cerebellum"
dfqsubs_flt<-data.frame(young=young_cerebellum$young_cerebellum,old= old_cerebellum$old_cerebellum)

wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.07391348

MTP_cerebellum <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_cerebellum$type <- "Cerebellum"
dfqsubs_M_cerebellum <- dfqsubs_flt
MTP_M_cerebellum <- MTP_cerebellum

#Yeast

load("dfqsubs_flt_yeast.RData")
wilcox.test(dfqsubs_flt$young,dfqsubs_flt$old,paired = T,alternative = "l")$p.value
#0.01202157

MTP_yeast <- dfqsubs_flt %>%
  pivot_longer(cols = c(young, old), names_to = "group", values_to = "value")
MTP_yeast$type <- "Yeast"
dfqsubs_yeast <- dfqsubs_flt
MTP_yeast <- MTP_yeast



save(dfqsubs_H_brain,dfqsubs_H_breast,dfqsubs_H_disc,dfqsubs_H_bone,MTP_H_brain,MTP_H_breast,MTP_H_disc,MTP_H_bone,
     dfqsubs_M_liver,dfqsubs_M_lung,dfqsubs_M_Neo,dfqsubs_M_Heart,dfqsubs_M_white_adipose,dfqsubs_M_Muscle,dfqsubs_M_Hippocampus,dfqsubs_M_cerebellum,
     MTP_M_Muscle,MTP_M_white_adipose,MTP_M_Heart,MTP_M_Hippocampus,MTP_M_cerebellum,MTP_M_liver,MTP_M_lung,MTP_M_Neo,
     dfqsubs_yeast,MTP_yeast,
     file="MSplot_data.RData")
