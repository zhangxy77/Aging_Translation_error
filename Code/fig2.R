library(tidyverse)
library(ggplot2)
library(dplyr)
library(plyr)
library(data.table)
library(patchwork)
#fig2a================
data <- data.frame(species=c("Human","Mouse","Yeast"),Misincorporation=c(4,8,1),Readthrough=c(4,4,4))
df_long <- data |>
  pivot_longer(cols = c(Misincorporation, Readthrough),
               names_to = "error_type",
               values_to = "count")
df_long$species <- factor(df_long$species, levels = c("Yeast", "Mouse", "Human"))
fig2a <- ggplot(df_long, aes(x = error_type, y = count, fill = species)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2,alpha = 0.9) +
  scale_fill_manual(values = c(Human = "#3AA76D",
                               Mouse = "#E8663C",
                               Yeast = "#1B7FD4")) +
  scale_y_continuous(limits=c(0,15),breaks = c(0,4,8,12))+
  geom_text(aes(label = count), position = position_stack(vjust = 0.5), color = "black", size = 6)+
  labs(x = NULL, y = "Data set count", fill = NULL) +
  theme_test() +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    legend.position = "top", 
    legend.text = element_text(size = 16)
  )

fig2a

#fig2b-c================
#MS
load("MSplot_data.RData")
MS_data <- data.frame(species=c(rep("human",4),rep("mouse",8),"yeast"),
                      tissue=c("Intervertebral disc","Brain","Breast","Bone",
                               "Lung","Liver","Neocortex","White adipose","Heart","Hippocampus","Cerebellum","Muscle","Yeast"),
                      mean_young=NA,mean_old=NA,sd_young=NA,se_young=NA,sd_old=NA,se_old=NA)
MS_data_list <- list(dfqsubs_H_disc,dfqsubs_H_brain,dfqsubs_H_breast,dfqsubs_H_bone,
                     dfqsubs_M_lung,dfqsubs_M_liver,dfqsubs_M_Neo,dfqsubs_M_Muscle,dfqsubs_M_Heart,
                     dfqsubs_M_Hippocampus,dfqsubs_M_cerebellum,dfqsubs_M_Muscle,
                     dfqsubs_yeast)
for(i in seq(1,13))
{
  data <- MS_data_list[[i]]
  MS_data$mean_young[[i]] <- mean(data$young)
  MS_data$mean_old[[i]] <- mean(data$old)
  MS_data$sd_young[[i]] <- sd(data$young)
  MS_data$se_young[[i]] <- sd(data$young)/sqrt(nrow(data))
  MS_data$sd_old[[i]] <- sd(data$old)
  MS_data$se_old[[i]] <- sd(data$old)/sqrt(nrow(data))
}
MS_data$species <- factor(MS_data$species,
                          levels = c("human", "mouse", "yeast"),
                          labels = c("Human", "Mouse", "Yeast"))

cols <- c(Human = "#3AA76D",
          Mouse = "#E8663C",
          Yeast = "#1B7FD4")

MS_data$diff <- MS_data$mean_old - MS_data$mean_young
t_res <- t.test(MS_data$mean_old, MS_data$mean_young,
                paired = TRUE, alternative = "greater")
t_res
#0.004892

n_greater <- sum(MS_data$mean_old > MS_data$mean_young)
n_total   <- nrow(MS_data)
binom.test(x = n_greater, n = n_total, p = 0.5, alternative = "greater")
#0.001709


fig2b <- ggplot(MS_data, aes(x = mean_young, y = mean_old, color = species)) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed", linewidth = 0.8) +
  scale_x_continuous(limits = c(0.0005,0.005))+
  scale_y_continuous(limits = c(0.0005,0.005))+
  geom_errorbar(aes(ymin = mean_old - se_old, ymax = mean_old + se_old),
                width = 0, linewidth = 0.6, alpha = 0.8) +
  geom_errorbarh(aes(xmin = mean_young - se_young, xmax = mean_young + se_young),
                 height = 0, linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 5) +
  scale_color_manual(values = cols) +
  labs(x = "Young", y = "Aged",title = "Misincorporation rates",color = "Species") +
  theme_test() +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    plot.title = element_text(size = 18,hjust = 0.5),
    legend.position ="none"
  )
fig2b


load("RTplot_data2.RData")
RT_data <- data.frame(species=c(rep("human",4),rep("mouse",4),rep("yeast",4)),
                      tissue=c("Skin","IMR-90","WI-38","Muscle",
                               "Liver","Muscle","Kidney","Brain",
                               "BY4741","BY4743","ZYH2","YPS1009"),
                      mean_young=NA,mean_old=NA,sd_young=NA,se_young=NA,sd_old=NA,se_old=NA)
RT_data_list <- list(dfmrg_H_skin,dfmrg_H_Ionizing,dfmrg_H_lung1,dfmrg_H_muscle,
                     dfmrg_M_Liver,dfmrg_M_muscle1,dfmrg_M_kidney,dfmrg_M_brain,
                     dfmrg_Y_Chr,dfmrg_Y_fungi,dfmrg_Y_Rep,dfmrg_Y_RQC)
for(i in seq(1,12))
{
  data <- RT_data_list[[i]]
  RT_data$mean_young[[i]] <- mean(data$young)
  RT_data$mean_old[[i]] <- mean(data$old)
  RT_data$sd_young[[i]] <- sd(data$young)
  RT_data$se_young[[i]] <- sd(data$young)/sqrt(nrow(data))
  RT_data$sd_old[[i]] <- sd(data$old)
  RT_data$se_old[[i]] <- sd(data$old)/sqrt(nrow(data))
}
RT_data$species <- factor(RT_data$species,
                          levels = c("human", "mouse", "yeast"),
                          labels = c("Human", "Mouse", "Yeast"))

RT_data$diff <- RT_data$mean_old - RT_data$mean_young
t_res <- t.test(RT_data$mean_old, RT_data$mean_young,
                paired = TRUE, alternative = "greater")
t_res
#0.01478

n_greater <- sum(RT_data$mean_old > RT_data$mean_young)
n_total   <- nrow(RT_data)
binom.test(x = n_greater, n = n_total, p = 0.5, alternative = "greater")
#0.003174

fig2c <- ggplot(RT_data, aes(x = mean_young, y = mean_old, color = species)) +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed", linewidth = 0.8) +
  scale_x_continuous(limits = c(0.01,0.15))+
  scale_y_continuous(limits = c(0.01,0.15))+
  geom_errorbar(aes(ymin = mean_old - se_old, ymax = mean_old + se_old),
                width = 0, linewidth = 0.6, alpha = 0.8) +
  geom_errorbarh(aes(xmin = mean_young - se_young, xmax = mean_young + se_young),
                 height = 0, linewidth = 0.6, alpha = 0.8) +
  geom_point(size = 5) +
  scale_color_manual(values = cols) +
  labs(x = "Young", y = "Aged",title = "Readthrough rates",color = "Species") +
  theme_test() +
  theme(
    axis.text = element_text(size = 16),
    axis.title = element_text(size = 18),
    plot.title = element_text(size = 18,hjust = 0.5),
    legend.position = "none"
  )
fig2c

#fig2d-i
color_yeast <- c("#1B7FD4","#A6D3F5")
color_mouse <- c("#E8663C","#FBC7A8")
color_human <- c("#3AA76D","#B5E6C9")
FUN_plot_0.01 <- function(data, p_lab,y_limit,breaks,color,ylab = TRUE) {
  color_aged <- color[[1]]
  color_young <- color[[2]]
  p <- ggplot(data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA,
      color = "black", linewidth = 0.3
    ) +
    scale_fill_manual(values = c("Young" = color_young, "Aged" = color_aged)) +
    scale_y_continuous(
      limits = c(-0.001, y_limit+0.0035),
      breaks = breaks
    ) +
    annotate("text", x = 1.5, y = y_limit+0.001, label = p_lab, parse = TRUE, size = 5) +
    theme_test() +
    theme(
      axis.text = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.position = "none"
    )
  
  if (ylab) {
    p <- p + labs(x = "", y = "Misincorporation rates")
  } else {
    p <- p + labs(x = "", y = NULL) +
      theme(axis.title.y = element_blank())
  }
  return(p)
}
FUN_plot_0.005 <- function(data, p_lab,color,ylab = TRUE) {
  color_aged <- color[[1]]
  color_young <- color[[2]]
  p <- ggplot(data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA,
      color = "black", linewidth = 0.3
    ) +
    scale_fill_manual(values = c("Young" = color_young, "Aged" = color_aged)) +
    scale_y_continuous(
      limits = c(-0.0005, 0.005),
      breaks = c(0,0.002,0.004)
    ) +
    annotate("text", x = 1.5, y = 0.004, label = p_lab, parse = TRUE, size = 5) +
    theme_test() +
    theme(
      axis.text = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.position = "none"
    )
  
  if (ylab) {
    p <- p + labs(x = "", y = "Misincorporation rates")
  } else {
    p <- p + labs(x = "", y = NULL) +
      theme(axis.title.y = element_blank())
  }
  return(p)
}

#Yeast
#yeast
#0.01202157
p_lab_yeast<- "italic(P)~'= 1.20×'~10^-2"
p_yeast <- FUN_plot_0.01(MTP_yeast,p_lab_yeast,0.01,c(0,0.005,0.01),color_yeast,ylab=T)
p_yeast

fig2d <- p_yeast



#mouse
#mouse_lung
#0.002146623
# 转成长格式
p_lab_lung<- "italic(P)~'= 2.14×'~10^-3"
MTP_M_lung$group <- factor(MTP_M_lung$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_lung <- FUN_plot_0.01(MTP_M_lung,p_lab_lung,0.01,c(0,0.005,0.01),color_mouse,ylab=F)
p_M_lung

#mouse_Liver
#0.004202816
p_lab_liver<- "italic(P)~'= 4.20×'~10^-3"
MTP_M_liver$group <- factor(MTP_M_liver$group,
                            levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_liver <- FUN_plot_0.005(MTP_M_liver,p_lab_liver,color_mouse,ylab=T)
p_M_liver

#mouse_Heart
#4.318e-07
p_lab_Heart<- "italic(P)~'= 4.32×'~10^-7"
MTP_M_Heart$group <- factor(MTP_M_Heart$group,
                            levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Heart <- FUN_plot_0.01(MTP_M_Heart,p_lab_Heart,0.01,c(0,0.005,0.01),color_mouse,ylab=F)
p_M_Heart

#mouse_Muscle
# 0.0001603
p_lab_Muscle<- "italic(P)~'= 1.60×'~10^-3"
MTP_M_Muscle$group <- factor(MTP_M_Muscle$group,
                             levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Muscle <- FUN_plot_0.01(MTP_M_Muscle,p_lab_Muscle,0.01,c(0,0.005,0.01),color_mouse,ylab=F)
p_M_Muscle

#mouse_neocortex
#0.02408532
p_lab_Neo<- "italic(P)~'= 2.41×'~10^-2"
MTP_M_Neo$group <- factor(MTP_M_Neo$group,
                          levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Neo <- FUN_plot_0.01(MTP_M_Neo,p_lab_Neo,0.01,c(0,0.005,0.01),color_mouse,ylab=T)
p_M_Neo

#mouse_white adipose 
#0.2179079
p_lab_Wat<- "italic(P)~'= 0.218'"
MTP_M_white_adipose$group <- factor(MTP_M_white_adipose$group,
                                    levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Wat <- FUN_plot_0.005(MTP_M_white_adipose,p_lab_Wat,color_mouse,ylab=F)
p_M_Wat



#mouse_hippocampus
#0.373463
p_lab_Hip<- "italic(P)~'= 0.373'"
MTP_M_Hippocampus$group <- factor(MTP_M_Hippocampus$group,
                                  levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Hip <- FUN_plot_0.01(MTP_M_Hippocampus,p_lab_Hip,0.01,c(0,0.005,0.01),color_mouse,ylab=F)
p_M_Hip

#mouse_cerebellum
#0.07391348
p_lab_Cer<- "italic(P)~'= 0.074'"
MTP_M_cerebellum$group <- factor(MTP_M_cerebellum$group,
                                 levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Cer <- FUN_plot_0.005(MTP_M_cerebellum,p_lab_Cer,color_mouse,ylab=F)
p_M_Cer

M_plot_1 <- p_M_liver|p_M_lung|p_M_Heart|p_M_Muscle
M_plot_2 <- p_M_Neo|p_M_Cer|p_M_Hip|p_M_Wat
fig2e <- M_plot_1/M_plot_2
fig2e

#human
#human_Intervertebral disc
#1.689245e-12
p_lab_disc<- "italic(P)~'= 1.69×'~10^-12"
MTP_H_disc$group <- factor(MTP_H_disc$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_disc <- FUN_plot_0.005(MTP_H_disc,p_lab_disc,color_human,ylab = T)
p_H_disc

#human_brain
#0.0234375
p_lab_brain<- "italic(P)~'= 2.34×'~10^-2"
MTP_H_brain$group <- factor(MTP_H_brain$group,
                            levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_brain <- FUN_plot_0.01(MTP_H_brain,p_lab_brain,0.01,c(0,0.005,0.01),color_human,ylab = F)
p_H_brain

#human_breast
#0.02912903
# 转成长格式
p_lab_breast<- "italic(P)~'= 2.91×'~10^-2"
MTP_H_breast$group <- factor(MTP_H_breast$group,
                             levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_breast <- FUN_plot_0.01(MTP_H_breast,p_lab_breast,0.01,c(0,0.005,0.01),color_human,ylab=F)
p_H_breast

#human_bone
#0.7845066
# 转成长格式
p_lab_bone<- "italic(P)~'= 0.785'"
MTP_H_bone$group <- factor(MTP_H_bone$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_bone <- FUN_plot_0.005(MTP_H_bone,p_lab_bone,color_human,ylab=F)
p_H_bone

fig2f <- p_H_disc|p_H_brain|p_H_breast|p_H_bone
fig2f

#RT
FUN_plot_0.4 <- function(data, p_lab,y_limit,breaks,color,ylab = TRUE) {
  color_aged <- color[[1]]
  color_young <- color[[2]]
  p <- ggplot(data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA,
      color = "black", linewidth = 0.3
    ) +
    scale_fill_manual(values = c("Young" = color_young, "Aged" = color_aged)) +
    scale_y_continuous(
      limits = c(-0.01, y_limit+0.1),
      breaks = breaks
    ) +
    annotate("text", x = 1.5, y = y_limit, label = p_lab, parse = TRUE, size = 5) +
    theme_test() +
    theme(
      axis.text = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.position = "none"
    )
  
  if (ylab) {
    p <- p + labs(x = "", y = "Readthrough rates")
  } else {
    p <- p + labs(x = "", y = NULL) +
      theme(axis.title.y = element_blank())
  }
  return(p)
}
FUN_plot_0.2 <- function(data, p_lab,y_limit,breaks,color,ylab = TRUE) {
  color_aged <- color[[1]]
  color_young <- color[[2]]
  p <- ggplot(data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA,
      color = "black", linewidth = 0.3
    ) +
    scale_fill_manual(values = c("Young" = color_young, "Aged" = color_aged)) +
    scale_y_continuous(
      limits = c(-0.01, y_limit+0.02),
      breaks = breaks
    ) +
    annotate("text", x = 1.5, y = y_limit-0.02, label = p_lab, parse = TRUE, size = 5) +
    theme_test() +
    theme(
      axis.text = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.position = "none"
    )
  
  if (ylab) {
    p <- p + labs(x = "", y = "Readthrough rates")
  } else {
    p <- p + labs(x = "", y = NULL) +
      theme(axis.title.y = element_blank())
  }
  return(p)
}
FUN_plot_0.1 <- function(data, p_lab,y_limit,breaks,color,ylab = TRUE) {
  color_aged <- color[[1]]
  color_young <- color[[2]]
  p <- ggplot(data, aes(x = group, y = value, fill = group)) +
    geom_boxplot(
      width = 0.6, outlier.shape = NA,
      color = "black", linewidth = 0.3
    ) +
    scale_fill_manual(values = c("Young" = color_young, "Aged" = color_aged)) +
    scale_y_continuous(
      limits = c(-0.01, y_limit+0.02),
      breaks = breaks
    ) +
    annotate("text", x = 1.5, y = y_limit, label = p_lab, parse = TRUE, size = 5) +
    theme_test() +
    theme(
      axis.text = element_text(size = 16),
      axis.title = element_text(size = 18),
      legend.position = "none"
    )
  
  if (ylab) {
    p <- p + labs(x = "", y = "Readthrough rates")
  } else {
    p <- p + labs(x = "", y = NULL) +
      theme(axis.title.y = element_blank())
  }
  return(p)
}

#Yeast
#yeast_ChrAge
#1.300069e-16
p_lab_Chr<- "italic(P)~'= 1.30×'~10^-16"
RT_Y_Chr$group <- factor(RT_Y_Chr$group,
                         levels = c("young", "old"),labels = c("Young", "Aged"))
p_Y_Chr <- FUN_plot_0.2(RT_Y_Chr,p_lab_Chr,0.2,c(0,0.1,0.2),color_yeast,ylab = T)
p_Y_Chr

#yeast_ReplicAge
#0.01185757
p_lab_Rep<- "italic(P)~'= 1.19×'~10^-2"
RT_Y_Rep$group <- factor(RT_Y_Rep$group,
                         levels = c("young", "old"),labels = c("Young", "Aged"))
p_Y_Rep <- FUN_plot_0.4(RT_Y_Rep,p_lab_Rep,0.5,c(0,0.2,0.4,0.6),color_yeast,ylab = F)
p_Y_Rep

#yeast_RQC
#1.437543e-07
p_lab_RQC<- "italic(P)~'= 1.44×'~10^-7"
RT_Y_RQC$group <- factor(RT_Y_RQC$group,
                         levels = c("young", "old"),labels = c("Young", "Aged"))
p_Y_RQC <- FUN_plot_0.4(RT_Y_RQC,p_lab_RQC,0.5,c(0,0.2,0.4,0.6),color_yeast,ylab = F)
p_Y_RQC


#yeast_fungi
# 2.693957e-05
p_lab_fungi<- "italic(P)~'= 2.69×'~10^-5"
RT_Y_fungi$group <- factor(RT_Y_fungi$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_Y_fungi <- FUN_plot_0.2(RT_Y_fungi,p_lab_fungi,0.2,c(0,0.1,0.2),color_yeast,ylab = F)
p_Y_fungi

fig2g <- p_Y_Chr|p_Y_fungi|p_Y_Rep|p_Y_RQC
fig2g



#mouse
#mouse_Liver
#1.056362e-12
p_lab_Liver<- "italic(P)~'= 1.06×'~10^-12"
RT_M_Liver$group <- factor(RT_M_Liver$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_Liver <- FUN_plot_0.1(RT_M_Liver,p_lab_Liver,0.1,c(0,0.05,0.1),color_mouse,ylab = T)
p_M_Liver

#mouse_muscle
#1.002008e-08
p_lab_muscle1<- "italic(P)~'= 1.00×'~10^-8"
RT_M_muscle1$group <- factor(RT_M_muscle1$group,
                             levels = c("young", "old"),labels = c("Young", "Aged"))
p_M_muscle1 <- FUN_plot_0.4(RT_M_muscle1,p_lab_muscle1,0.5,c(0,0.2,0.4,0.6),color_mouse,ylab = F)
p_M_muscle1

#mouse_brain
# 0.0005778801
p_lab_brain<- "italic(P)~'= 5.78×'~10^-4"
RT_M_brain$group <- factor(RT_M_brain$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
y_pos <- max(RT_M_brain$value, na.rm = TRUE) * 1.01
p_M_brain <- FUN_plot_0.4(RT_M_brain,p_lab_brain,0.5,c(0,0.2,0.4,0.6),color_mouse,ylab = F)
p_M_brain

#mouse_kidney
#0.99
p_lab_kidney<- "italic(P)~'= 0.999'"
RT_M_kidney$group <- factor(RT_M_kidney$group,
                            levels = c("young", "old"),labels = c("Young", "Aged"))
y_pos <- max(RT_M_kidney$value, na.rm = TRUE) * 1.0005
p_M_kidney <- FUN_plot_0.4(RT_M_kidney,p_lab_kidney,0.5,c(0,0.2,0.4,0.6),color_mouse,ylab = F)
p_M_kidney

fig2h <- p_M_Liver|p_M_muscle1|p_M_brain|p_M_kidney
fig2h 

#human
#human_lung1
#2.333434e-53
p_lab_lung1<- "italic(P)~'= 2.33×'~10^-53"
RT_H_lung1$group <- factor(RT_H_lung1$group,
                           levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_lung1 <- FUN_plot_0.4(RT_H_lung1,p_lab_lung1,0.5,c(0,0.2,0.4,0.6),color_human,ylab = F)
p_H_lung1

#human_muscle
#0.0002524633
p_lab_muscle<- "italic(P)~'= 2.52×'~10^-4"
RT_H_muscle$group <- factor(RT_H_muscle$group,
                            levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_muscle <- FUN_plot_0.4(RT_H_muscle,p_lab_muscle,0.5,c(0,0.2,0.4,0.6),color_human,ylab = F)
p_H_muscle

#human_BJcell
#0.01989369
p_lab_skin<- "italic(P)~'= 1.99×'~10^-2"
RT_H_skin$group <- factor(RT_H_skin$group,
                          levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_skin <- FUN_plot_0.1(RT_H_skin,p_lab_skin,0.1,c(0,0.05,0.1),color_human,ylab = T)
p_H_skin

#human_Ionizing_Radiation
#0.004006605
p_lab_Ionizing<- "italic(P)~'= 4.00×'~10^-3"
RT_H_Ionizing$group <- factor(RT_H_Ionizing$group,
                              levels = c("young", "old"),labels = c("Young", "Aged"))
p_H_Ionizing <- FUN_plot_0.2(RT_H_Ionizing,p_lab_Ionizing,0.2,c(0,0.1,0.2),color_human,ylab = F)
p_H_Ionizing

fig2i <- p_H_skin|p_H_Ionizing|p_H_lung1|p_H_muscle
fig2i

