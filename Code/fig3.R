library(tidyverse)
library(ggplot2)
library(dplyr)
library(plyr)
library(data.table)
#common-------------------------------------------------------------------
load("/mnt/data5/disk/zxy77/ygw/MS_RT_total/RT_RData/rt_common.RData")

lvls_AA<-c("A","C","D","E","F","G","H","K","I/L",
           "M","N","P","Q","R","S","T","V","W","Y","allAA")

lvls_codon<-c("allCodon","GCC","GCU","GCA","GCG","UGC","UGU","GAC","GAU","GAG","GAA","UUC","UUU",
              "GGC","GGA","GGG","GGU","CAC","CAU","AAG","AAA","AUC","AUU","AUA","CUG","CUC","CUU",
              "UUG","CUA","UUA","AUG","AAC","AAU","CCC","CCU", "CCA","CCG","CAG","CAA","CGG","AGA",
              "AGG","CGC","CGA","CGU","AGC","UCC","UCU","UCA","AGU","UCG","ACC","ACA","ACU","ACG",
              "GUG","GUC","GUU","GUA","UGG","UAC","UAU")
# fig3a -------------------------------------------------------------------
load("volcano.RData")
dfallMtr_human$type <- "Human"
dfallMtr_mouse$type <- "Mouse"
dfallMtr_yeast$type <- "Yeast"
dfallMtr <- rbind(dfallMtr_human,dfallMtr_mouse,dfallMtr_yeast)
volcano_df <- dfallMtr %>%
  filter(!nobio, !is.na(rel), !is.na(pvalue)) %>%
  filter(is.finite(rel), is.finite(pvalue))
volcano_df$type <- factor(volcano_df$type,
                          levels = c("Yeast","Mouse","Human"))
dfallMtr_human <- dfallMtr_human %>%
  filter(!nobio, !is.na(rel), !is.na(pvalue)) %>%
  filter(is.finite(rel), is.finite(pvalue))
volcano_H_plot <- ggplot(dfallMtr_human,
                         aes(x = rel, y = -log10(pvalue),
                             color = rel > 0,
                             shape = pvalue < 0.05,
                             alpha = pvalue < 0.05)) +
  geom_point(size = 6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(`TRUE` = "#E64B35FF", `FALSE` = "#6ca5cc")) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16)) +
  scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.3)) +
  geom_text(data = subset(dfallMtr_human, pvalue < 0.05),
            aes(label = substype), size = 6, vjust = -0.8,
            color = "black", alpha = 1, show.legend = FALSE) +
  scale_y_continuous(limits = c(-0.01,6))+
  scale_x_continuous(limits = c(-2.2,2.2))+
  labs(x = "log2 Fold Change (Aged versus Young)",
       y = expression(-log[10](italic(P))),
       color = "effeSize > 0",
       shape = "p < 0.05") +
  theme_test() +
  theme(legend.position = "none",
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 18),
        strip.text = element_text(size = 20),
        panel.spacing = unit(1.5, "lines"))
volcano_H_plot

dfallMtr_mouse <- dfallMtr_mouse %>%
  filter(!nobio, !is.na(rel), !is.na(pvalue)) %>%
  filter(is.finite(rel), is.finite(pvalue))
volcano_M_plot <- ggplot(dfallMtr_mouse,
                         aes(x = rel, y = -log10(pvalue),
                             color = rel > 0,
                             shape = pvalue < 0.05,
                             alpha = pvalue < 0.05)) +
  geom_point(size = 6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(`TRUE` = "#E64B35FF", `FALSE` = "#6ca5cc")) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16)) +
  scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.3)) +
  geom_text(data = subset(dfallMtr_mouse, pvalue < 0.05),
            aes(label = substype), size = 6, vjust = -0.8,
            color = "black", alpha = 1, show.legend = FALSE) +
  scale_y_continuous(limits = c(-0.01,6))+
  scale_x_continuous(limits = c(-2.2,2.2))+
  labs(x = NULL,
       y = expression(-log[10](italic(P))),
       color = "effeSize > 0",
       shape = "p < 0.05") +
  theme_test() +
  theme(legend.position = "none",
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 18),
        strip.text = element_text(size = 20),
        panel.spacing = unit(1.5, "lines"))
volcano_M_plot

dfallMtr_yeast <- dfallMtr_yeast %>%
  filter(!nobio, !is.na(rel), !is.na(pvalue)) %>%
  filter(is.finite(rel), is.finite(pvalue))
volcano_Y_plot <- ggplot(dfallMtr_yeast,
                         aes(x = rel, y = -log10(pvalue),
                             color = rel > 0,
                             shape = pvalue < 0.05,
                             alpha = pvalue < 0.05)) +
  geom_point(size = 6) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(`TRUE` = "#E64B35FF", `FALSE` = "#6ca5cc")) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16)) +
  scale_alpha_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.3)) +
  geom_text(data = subset(dfallMtr_yeast, pvalue < 0.05),
            aes(label = substype), size = 6, vjust = -0.8,
            color = "black", alpha = 1, show.legend = FALSE) +
  scale_y_continuous(limits = c(-0.01,6))+
  scale_x_continuous(limits = c(-2.2,2.2))+
  labs(x = NULL,
       y = expression(-log[10](italic(P))),
       color = "effeSize > 0",
       shape = "p < 0.05") +
  theme_test() +
  theme(legend.position = "none",
        axis.text = element_text(size = 16),
        axis.title = element_text(size = 18),
        strip.text = element_text(size = 20),
        panel.spacing = unit(1.5, "lines"))
volcano_Y_plot

Fig3a <- volcano_Y_plot/volcano_M_plot/volcano_H_plot
Fig3a

# Fig3b-c -------------------------------------------------------------------
amino_acids = c("A","C","D","E","F","G","H","K","I/L",
                "M","N","P","Q","R","S","T","V","W","Y")
AllCodons<-c()
allnucle<-c("U","C","A","G")
for (a in allnucle){
  a=a
  for (b in allnucle) {
    b=b
    for (c in allnucle) {
      c=c
      df=paste(a,b,c,sep = "")
      AllCodons<-c(AllCodons,df)
    }
  }
}
amino_acids_64 = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG' %>%
  str_split("")%>%unlist()
dfcodon_AA_coord<-data.frame(codon=AllCodons,AA=amino_acids_64)%>%
  mutate(AA_poll=ifelse((AA=="I" | AA=="L") ,"I/L",AA))%>%
  mutate(AAcor=paste(codon,AA_poll,sep = " to "))

allSubsType<-c()
for (a in AllCodons){
  a=a
  for (b in amino_acids) {
    b=b
    df=paste(a,b,sep = " to ")
    allSubsType<-c(allSubsType,df)
    
  }
}

dfdat<-data.frame(substype=allSubsType) %>%
  filter(!grepl("UAA|UAG|UGA",substype))%>%
  filter(!(substype %in% (dfcodon_AA_coord$AAcor%>%unique()) )) %>%
  separate(col = substype,into = c("codon","dest"),sep=" to ")

dfcognate<-lapply(1:nrow(dfdat), function(i){
  eachrow<-dfdat[i,]
  codon<-eachrow$codon
  dest<-eachrow$dest
  dest_codon<-dfcodon_AA_coord%>%filter(AA==dest) %>%getElement("codon")
  
  {
    check_match <- function(codon, dest_codon) {
      
      for (target in dest_codon) {
        
        match_count <- 0
        
        
        for (i in 1:3) {
          if (substr(codon, i, i) == substr(target, i, i)) {
            match_count <- match_count + 1
          }
        }
        
        # 如果有 2 个字符匹配，返回 1
        if (match_count >= 2) {
          return(1)
        }
      }
      
      
      return(0)
    }
    
    
    cognate <- check_match(codon, dest_codon)
  }
  
  eachrow$cognate<-cognate
  return(eachrow)
})%>%rbind.fill()
dfcognate$cognate%>%table() %>%as.numeric()
#788 310
load("dfmisincorpration_info.RData")

#young
#human
dfqsubs_compile_H_disc_young$cognate%>%table() %>%as.numeric()
#398 312
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_H_disc_young$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p=9.52711e-12

#mouse
dfqsubs_compile_M_lung_young$cognate%>%table() %>%as.numeric()
#140 185
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_M_lung_young$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p= 1.342155e-20

#yeast
dfqsubs_compile_Yeast_young$cognate%>%table() %>%as.numeric()
#7 20
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_Yeast_young$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p=1.476957e-06


data <- data.frame(
  species = rep(c("Null expectation","Yeast", "Mouse", "Human"), each = 2),
  category = rep(c("NoCE", "NeCE"), times = 4),
  value = c(788, 310,7,20 , 140,185, 398,312)
)
# 
data$total <- ave(data$value, data$species, FUN = sum)
data$species <- factor(data$species,levels = c("Null expectation","Yeast", "Mouse", "Human"))
# 
data$percent <- data$value / data$total * 100
# 
Fig3b<-ggplot(data, aes(x = species, y = percent, fill = category)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.25) +

  labs(y = "Fraction of detected misincorporations\nin young samples") +
  theme_classic() +
  theme(legend.position = "top") +
  geom_text(aes(label = sprintf("%.1f%%", percent)), 
            position = position_stack(vjust = 0.5),  # 
            size = 3.5, color = "black")+
  scale_fill_manual(values = c(NeCE = "#f08078", NoCE = "#ffd6d6")) +
  scale_y_continuous(breaks = c(0,25,50,75,100),labels =c(0,25,50,75,100) )+
  theme(axis.title.x = element_blank(),legend.title = element_blank())+
  annotate("segment", x = 1, xend = 2, y = 102, yend = 102)+
  annotate("text",x=1.5,y=107,label=expression(italic(P) * " = " * "1×" *10**-6 ),size=3)+
  annotate("segment", x = 1, xend = 3, y = 112, yend = 112)+
  annotate("text",x=2,y=117,label=expression(italic(P) * " = " * "1×" *10**-20 ),size=3)+
  annotate("segment", x = 1, xend = 4, y = 122, yend = 122)+
  annotate("text",x=2.5,y=127,label=expression(italic(P) * " = " * "9×" *10**-12 ),size=3)
Fig3b

#old
#human
dfqsubs_compile_H_disc_old$cognate%>%table() %>%as.numeric()
#555 417
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_H_disc_old$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p=3.97273e-12

#mouse
dfqsubs_compile_M_lung_old$cognate%>%table() %>%as.numeric()
#150 167
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_M_lung_old$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p=2.377904e-15

#yeast
dfqsubs_compile_Yeast_old$cognate%>%table() %>%as.numeric()
#14 34
dffish<-matrix(c(dfcognate$cognate%>%table() %>%as.numeric(),
                 dfqsubs_compile_Yeast_old$cognate%>%table() %>%as.numeric()),nrow = 2)
colnames(dffish)<-c("expected","observed")
rownames(dffish)<-c("NoCE","NeCE")
a=fisher.test(dffish)
a$p.value
#p=2.939153e-09


data <- data.frame(
  species = rep(c("Null expectation","Yeast", "Mouse", "Human"), each = 2),
  category = rep(c("NoCE", "NeCE"), times = 4),
  value = c(788, 310,14,34,150,167, 555,417)
)
# 
data$total <- ave(data$value, data$species, FUN = sum)
data$species <- factor(data$species,levels = c("Null expectation","Yeast", "Mouse", "Human"))
# 
data$percent <- data$value / data$total * 100
# 
Fig3c<-ggplot(data, aes(x = species, y = percent, fill = category)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.25) +
  
  labs(y = "Fraction of detected misincorporations\nin aged samples") +
  theme_classic() +
  theme(legend.position = "top") +
  geom_text(aes(label = sprintf("%.1f%%", percent)), 
            position = position_stack(vjust = 0.5),  # 
            size = 3.5, color = "black")+
  scale_fill_manual(values = c(NeCE = "#f08078", NoCE = "#ffd6d6")) +
  scale_y_continuous(breaks = c(0,25,50,75,100),labels =c(0,25,50,75,100) )+
  theme(axis.title.x = element_blank(),legend.title = element_blank())+
  annotate("segment", x = 1, xend = 2, y = 102, yend = 102)+
  annotate("text",x=1.5,y=107,label=expression(italic(P) * " = " * "3×" *10**-9 ),size=3)+
  annotate("segment", x = 1, xend = 3, y = 112, yend = 112)+
  annotate("text",x=2,y=117,label=expression(italic(P) * " = " * "2×" *10**-15 ),size=3)+
  annotate("segment", x = 1, xend = 4, y = 122, yend = 122)+
  annotate("text",x=2.5,y=127,label=expression(italic(P) * " = " * "4×" *10**-12 ),size=3)
Fig3c

# Fig3d -------------------------------------------------------------------
load("dfmisincorpration_info.RData");
## near-cognate : cognate = 1

nSample <- 100; ## number of random samples
min_Nsite <- 10; ## codons with at least 10 misincorporations detected in a species
set.seed(2);
dfNeCE <- dfmisincorpration_info %>%
  #filter(species == "human", codon == "AAC") -> myDf;
  group_by(species, codon) %>%
  #group_by(species)  %>%
  do({
    myDf <- .;
    obsNeCE <- myDf %>% filter(cognate == 1) %>% getElement("rel") %>% mean(na.rm=T);
    dfResNeCE <- data.frame(NULL);
    if(is.finite(obsNeCE) && nrow(myDf) >= min_Nsite) {
      N_Nearcognate <- myDf %>% filter(cognate == 1) %>% nrow();
      expNeCE <- lapply(1:nSample,function(x){
        myDf %>% sample_n(N_Nearcognate)%>% getElement("rel") %>% mean
      }) %>% unlist();
      test.NeCE <- wilcox.test(expNeCE,mu=obsNeCE);
      dfResNeCE <- dfResNeCE %>%
        rbind.fill(
          data.frame(expNeCE = expNeCE,
                     obsNeCE = obsNeCE,
                     test.NeCE.p = test.NeCE$p.value))
    }
    dfResNeCE;
  });
dfNeCE %>%
  group_by(species, codon) %>%
  #group_by(species)  %>%
  dplyr::summarise(exp.rel = median(expNeCE),obs.rel=obsNeCE[1], mw.p=test.NeCE.p[1]) %>%
  mutate(diff.rel = obs.rel - exp.rel) %>%
  ungroup() %>%
  filter(mw.p<0.05)%>%
  #filter(p.adjust(mw.p,method="bonferroni") < 0.05) %>%
  summarise(mean(diff.rel < 0 ));


dfNoCE <- dfmisincorpration_info %>%
  #filter(species == "human", codon == "CCT") -> myDf;
  group_by(species, codon) %>%
  #group_by(species)  %>%
  do({
    myDf <- .;
    obsNoCE <- myDf %>% filter(cognate == 0) %>% getElement("rel") %>% mean(na.rm=T);
    dfResNoCE <- data.frame(NULL);
    if(is.finite(obsNoCE) && nrow(myDf) >= min_Nsite) {
      N_Noncognate <- myDf %>% filter(cognate == 0) %>% nrow();
      expNoCE <- lapply(1:nSample,function(x){
        myDf %>% sample_n(N_Noncognate)%>% getElement("rel") %>% mean
      }) %>% unlist();
      test.NoCE <- wilcox.test(expNoCE,mu=obsNoCE);
      dfResNoCE <- dfResNoCE %>%
        rbind.fill(
          data.frame(expNoCE = expNoCE,
                     obsNoCE = obsNoCE,
                     test.NoCE.p = test.NoCE$p.value))
    }
    dfResNoCE
  });
dfNoCE %>%
  group_by(species, codon) %>%
  #group_by(species)  %>%
  dplyr::summarise(exp.rel = median(expNoCE),obs.rel=obsNoCE[1], mw.p=test.NoCE.p[1]) %>%
  mutate(diff.rel = obs.rel - exp.rel) %>%
  ungroup() %>%
  filter(mw.p<0.05)%>%
  #filter(p.adjust(mw.p,method="bonferroni") < 0.05) %>%
  summarise(mean(diff.rel > 0 ));

dfplot<-dfNoCE %>%
  group_by(species, codon) %>%
  #group_by(species)  %>%
  dplyr::summarise(
    exp.rel = median(expNoCE),
    obs.rel=obsNoCE[1],
    mw.p=test.NoCE.p[1]) %>%
  mutate(type="NoCE") %>%
  rbind.fill(
    dfNeCE %>%
      group_by(species, codon) %>%
      #group_by(species)  %>%
      dplyr::summarise(exp.rel = median(expNeCE),
                       obs.rel=obsNeCE[1],
                       mw.p=test.NeCE.p[1]) %>%
      mutate(type="NeCE")) %>%
  mutate(percDiff = obs.rel - exp.rel) %>%
  #filter(mw.p<0.05)%>%
  #filter(percDiff != 0) %>%
  mutate(direction=ifelse(percDiff < 0,"Observed < Null expectation","Observed >= Null expectation"))

dft<-dfplot%>%filter(species=="human")
table(dft$type,dft$direction)
phyper(10,15,13,14,lower.tail = F)
#p=0.01065045

dft<-dfplot%>%filter(species=="mouse")
table(dft$type,dft$direction)
phyper(3,4,6,4,lower.tail = F)
#p=0.004761905

data <- data.frame(
  species = rep(c("Human", "Human","Mouse", "Mouse"), each = 2),
  type = rep(c("NeCE", "NeCE","NoCE", "NoCE"), times = 2),
  direction=rep(c("Observed < Null expectation","Observed >= Null expectation"),times=4),
  value = c(10, 4, 5, 9, 3, 1, 1, 5)
) %>%group_by(species,type) %>%dplyr::mutate(total=sum(value),
                                             percent=value/total *100)

data$species <- factor(data$species,levels = c("Mouse","Human"))

Fig3d<-ggplot(data, aes(x = type, y = percent, fill = direction)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.25) +
  facet_grid(. ~ species)+
  labs(y="Fraction of misincorporations")+
  theme_classic() +
  theme(legend.position = "top") +
  geom_text(aes(label = sprintf("%.1f%%", percent)), 
            position = position_stack(vjust = 0.5),  
            size = 3.5, color = "black")+
  theme(strip.text = element_blank(),axis.title.x = element_blank(),
        legend.title.position = "top",
        legend.title.align = 0.5)+
  scale_y_continuous(breaks = c(0,25,50,75,100),labels =c(0,25,50,75,100) )+
  annotate("segment", x = 1, xend = 2, y = 105, yend = 105)+
  annotate("text",x=1.5,y=110,label=expression(italic(P) * " = " * "0.01" ),size=3)+
  scale_fill_manual(
    values = c("Observed < Null expectation" = "#E6F1F3", "Observed >= Null expectation" = "#90BEE0"), 
    name = "Average aged-versus-young relative\nincreases in error rates"  
  )

Fig3d



# Fig3efg -------------------------------------------------------------------
#human
load("rt_common.RData")
load("readcount_humanCell.RData")
load("stopCdnSeq_human.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0
compRep <- list() # Composite replicates read count
names(readcount)
compRep$old<- composite(readcount[ names(readcount)[1:2]])
compRep$young<- composite(readcount[ names(readcount)[3:4]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg_human<-merge(young,old)%>%merge(stopCdnSeq)%>%
  dplyr::mutate(relRatio=(old-young)/((old+young)/2),spec="human")%>%na.omit() %>%
  dplyr::filter(young < 0.5 & old <0.5)

summary(dfmrg_human$relRatio)

table(dfmrg_human$stopcdn)
#TAA TAG TGA 
#246 167 444 
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_human%>%filter(stopcdn=="TAG"))$young)
# p-value = 0.07285 
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$young)
# p-value = 0.3031
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAG"))$young,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$young)
#p-value = 0.002993 

wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_human%>%filter(stopcdn=="TAG"))$old)
#p-value = 0.0147
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$old)
#p-value = 0.501
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAG"))$old,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$old)
#p-value = 0.04252 

wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_human%>%filter(stopcdn=="TAG"))$relRatio)
#p-value = 0.3343
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.03778
wilcox.test((dfmrg_human%>%filter(stopcdn=="TAG"))$relRatio,
            (dfmrg_human%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.4089

#mouse
load("readcount_mouseAge.RData")
load("stopCdnSeq_mouse.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0
compRep <- list() # Composite replicates read count
names(readcount)
compRep$young<- composite(readcount[ names(readcount)[26:28]])
compRep$old<- composite(readcount[ names(readcount)[19:21]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3,exten_m5)

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg_mouse<-merge(young,old)%>%merge(stopCdnSeq)%>%
  dplyr::mutate(relRatio=(old-young)/((old+young)/2),spec="mouse")%>%na.omit() %>%
  dplyr::filter(young <0.5 & old < 0.5)

summary(dfmrg_mouse$relRatio)

table(dfmrg_mouse$stopcdn)
#TAA TAG TGA 
#140 119 274 
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_mouse%>%filter(stopcdn=="TAG"))$young)
# p-value = 0.3305
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$young)
# p-value = 0.01076
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAG"))$young,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$young)
#p-value = 0.1569

wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_mouse%>%filter(stopcdn=="TAG"))$old)
#p-value = 0.01766
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$old)
#p-value = 0.003535
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAG"))$old,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$old)
#p-value = 0.9649

wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_mouse%>%filter(stopcdn=="TAG"))$relRatio)
#p-value = 0.3542
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.6163
wilcox.test((dfmrg_mouse%>%filter(stopcdn=="TAG"))$relRatio,
            (dfmrg_mouse%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.1188



#yeast
load("readcount_yeastChrAge.RData")
load("stopCdnSeq_yeast.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5 = 0
compRep <- list() # Composite replicates read count
names(readcount)
compRep$young<- composite(readcount[ names(readcount)[1:4]])
compRep$old<- composite(readcount[ names(readcount)[9:12]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3,exten_m5)

young<-RTscore$young%>%dplyr::select(transcript,young=rte_ext)
old<-RTscore$old %>%dplyr::select(transcript,old=rte_ext)
dfmrg_yeast<-merge(young,old)%>%separate(col = "transcript",into = c("transcript"))%>%
  merge(stopCdnSeq)%>%
  dplyr::mutate(relRatio=(old-young)/((old+young)/2),spec="yeast")%>%na.omit() %>%
  dplyr::filter(young < 0.5 & old <0.5)

summary(dfmrg_yeast$relRatio)
table(dfmrg_yeast$stopcdn)
#TAA TAG TGA 
#364 175 221 

wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_yeast%>%filter(stopcdn=="TAG"))$young)
#p-value = 0.001553
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$young,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$young)
# p-value = 9.641e-06
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAG"))$young,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$young)
#p-value = 0.4361

wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_yeast%>%filter(stopcdn=="TAG"))$old)
#p-value = 0.1909
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$old,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$old)
#p-value = 6.012e-05
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAG"))$old,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$old)
#p-value = 0.01654

wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_yeast%>%filter(stopcdn=="TAG"))$relRatio)
#p-value = 0.1459
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAA"))$relRatio,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.6416
wilcox.test((dfmrg_yeast%>%filter(stopcdn=="TAG"))$relRatio,
            (dfmrg_yeast%>%filter(stopcdn=="TGA"))$relRatio)
#p-value = 0.0878

##合并数据

alldat<-rbind(dfmrg_human,dfmrg_mouse)%>%rbind(dfmrg_yeast) %>%
  dplyr::mutate(stopcdn=(case_when(stopcdn=="TAA" ~ "UAA",stopcdn=="TAG" ~ "UAG",
                                   stopcdn=="TGA" ~ "UGA")),
                context3=case_when(context3=="T" ~"U",context3!="T"~ context3),
                context5=case_when(context5=="T" ~"U",context5!="T"~ context5)
  )
alldat$spec<-factor(alldat$spec,levels = c("yeast","mouse","human"),
                    labels =c("Yeast","Mouse","Human") )

Fig3e<-ggplot(alldat,aes(x=factor(spec),y=young,fill=stopcdn))+
  geom_boxplot(outlier.colour=NA,position=position_dodge(0.8),
               key_glyph="rect",width=0.5,lwd=0.2,fatten =0.8)+
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  scale_fill_manual(name="",values = c("#FFDF92","#FC8C5A","#DB3124"))+
  labs(x="Species",y="Readthrough rates in young samples")+
  theme_test()+
  theme(legend.position = "top",legend.key   = element_blank(),legend.key.size = unit(3,"mm"))+
  scale_y_continuous(breaks=c(0,0.1,0.2), labels = c(0,0.1,0.2),limits = c(0,0.25))+
  scale_x_discrete()

Fig3e


Fig3f<-ggplot(alldat,aes(x=factor(spec),y=old,fill=stopcdn))+
  geom_boxplot(outlier.colour=NA,position=position_dodge(0.8),
               key_glyph="rect",width=0.5,lwd=0.2,fatten =0.8)+
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  scale_fill_manual(name="",values = c("#FFDF92","#FC8C5A","#DB3124"))+
  labs(x="Species",y="Readthrough rates in aged samples")+
  theme_test()+
  theme(legend.position = "top",legend.key   = element_blank(),legend.key.size = unit(3,"mm"))+
  scale_y_continuous(breaks=c(0,0.1,0.2), labels = c(0,0.1,0.2),limits = c(0,0.25))+
  scale_x_discrete()

Fig3f

Fig3g<-ggplot(alldat,aes(x=factor(spec),y=relRatio,fill=stopcdn))+
  geom_boxplot(outlier.colour=NA,position=position_dodge(0.8),
               key_glyph="rect",width=0.5,lwd=0.2,fatten =0.8)+
  stat_boxplot(geom = "errorbar",aes(ymin=..ymax..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  stat_boxplot(geom = "errorbar",aes(ymax=..ymin..), width=0.2,lwd=0.2,outlier.shape = NA,
               position =position_dodge(0.8))+
  scale_fill_manual(name="",values = c("#FFDF92","#FC8C5A","#DB3124"))+
  labs(x="Species",y="Aged-versus-young relative increase\nin readthrough rates")+
  theme_test()+
  theme(legend.position = "top",legend.key   = element_blank(),legend.key.size = unit(3,"mm"))+
  scale_y_continuous(limits = c(-2,2.7))+
  scale_x_discrete()+
  theme_test()+
  theme(legend.position = "top",legend.key   = element_blank(),legend.key.size = unit(3,"mm"))

Fig3g
# combine--------------------------------------------------------------------
library(cowplot)
Fig3a <- plot_grid(Fig3a,ncol = 1,
                   labels = c("a"))  
Fig3bcdefg <- plot_grid(Fig3b,Fig3c,Fig3d,Fig3e,Fig3f,Fig3g,ncol = 2,byrow = FALSE,labels = c("b","c","d","e","f","g"))  
Fig3 <- plot_grid(Fig3a,Fig3bcdefg,ncol = 2,rel_widths  = c(0.5,1))
Fig3