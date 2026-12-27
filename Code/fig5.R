library(data.table)
library(dplyr)
library(readr)
library(tidyverse)
library(riboWaltz)
library(plyr)
library(ggplot2)
library(patchwork)

load("rt_common.RData")
cds_m5 = 15;cds_m3 = 33;exten_m5=0;frame_ = "0"

# 1 Fig5a  ----------------------------------------------------------------
# 1.1 Genetic manipulation to alter lifespan ----------------------------------------------------
load("readcount_lifespan.RData")
compRep <- list() 
names(readcount)
compRep$S1_long_lifespan<- composite(readcount[ names(readcount)[1:3] ])
compRep$S2_long_lifespan<- composite(readcount[ names(readcount)[7:9] ])
compRep$S1_short_lifespan<- composite(readcount[names(readcount)[4:6]  ]) 
compRep$S2_short_lifespan<- composite(readcount[ names(readcount)[10:11] ])
compRep$S3_short_lifespan<- composite(readcount[ names(readcount)[12:14] ])
compRep$wt<- composite(readcount[ names(readcount)[15:17] ])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )
S1_long<-RTscore$S1_long_lifespan %>%dplyr::select(transcript,S1_long=rte_ext)
S2_long<-RTscore$S2_long_lifespan %>%dplyr::select(transcript,S2_long=rte_ext)
#It is uncertain whether rpl6a/rpl15b/rpl27 leads to shortened lifespan, so we removed
# S1_short<-RTscore$S1_short_lifespan %>%dplyr::select(transcript,S1_short=rte_ext)
# S2_short<-RTscore$S2_short_lifespan %>%dplyr::select(transcript,S2_short=rte_ext)
# S3_short<-RTscore$S3_short_lifespan %>%dplyr::select(transcript,S3_short=rte_ext)
wt<-RTscore$wt %>%dplyr::select(transcript,wt=rte_ext)

dfmrg<-merge(S1_long,S2_long)%>%merge(wt)

dfmrg<-dfmrg%>%dplyr::rename(gene_name=transcript)%>%
  dplyr::mutate(gene_name=gsub("_mRNA","",gene_name))

dfdat<-dfmrg%>%column_to_rownames(var = "gene_name")
dfdat[dfdat==0]<-0.000001
dfdat<-(dfdat-dfdat$wt)/((dfdat+dfdat$wt)/2)

wilcox.test(dfdat$S1_long,mu = 0,alternative = "l")$p.value #1.27894e-07
wilcox.test(dfdat$S2_long,mu = 0,alternative = "l")$p.value #86.015491e-08


dfplot1<-data.frame(treated=c("S1_long","S2_long"),
                    mean_error=c(mean(dfdat$S1_long),mean(dfdat$S2_long)),
                    sd_error=c(sd(dfdat$S1_long),sd(dfdat$S2_long)),
                    se_error=c(sd(dfdat$S1_long)/sqrt(nrow(dfdat)),
                               sd(dfdat$S2_long)/sqrt(nrow(dfdat)) ),
                    pvalue=c(1.27894e-07,6.015491e-08))

plot2dat<-dfdat%>%rownames_to_column(var = "gene")%>%dplyr::select(-wt)
# GR----------------------------------------------------------------------
load("readcount_yeastGlucoseRestriction.RData")
compRep <- list() 
names(readcount)
#Merge protocols A and B data
compRep$SD<- composite(readcount[ names(readcount)[4:6]])
compRep$GR<- composite(readcount[ names(readcount)[1:3]])
RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3, exten_m5 )
SD<-RTscore$SD %>% dplyr::select(transcript,SD=rte_ext)
GR<-RTscore$GR %>% dplyr::select(transcript,GR=rte_ext)


dfmrg<-merge(GR,SD)%>%dplyr::rename(gene_name=transcript)%>%
  dplyr::mutate(gene_name=gsub("_mRNA","",gene_name))

dfdat<-dfmrg%>%column_to_rownames(var = "gene_name")
dfdat[dfdat==0]<-0.000001
dfdat<-(dfdat-dfdat$SD)/((dfdat+dfdat$SD)/2)

wilcox.test(dfdat$GR,mu = 0,alternative = "l")$p.value #8.225053e-19

dfplot1<-rbind(dfplot1,
               data.frame(treated=c("GR"),
                          mean_error=mean(dfdat$GR),
                          sd_error=sd(dfdat$GR),
                          se_error=sd(dfdat$GR)/sqrt(nrow(dfdat)),
                          pvalue=8.225053e-19
               ) )

plot2dat2<-dfdat%>%rownames_to_column(var = "gene")%>%dplyr::select(-SD)%>%merge(plot2dat,all = T)

# Rapamycin treatment ------------------------------------------------------------------
load("readcount_yeastRap1h3h.RData")
compRep <- list() 
names(readcount)
compRep$ypd<- composite(readcount[ names(readcount)[1:2]])
compRep$rapa<- composite(readcount[ names(readcount)[5]])

RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3 ,exten_m5)

ypd<-RTscore$ypd %>%dplyr::select(transcript,ypd=rte_ext)
rapa<-RTscore$rapa %>%dplyr::select(transcript,rapa=rte_ext)

dfmrg<-merge(ypd,rapa)%>%dplyr::rename(gene_name=transcript)%>%
  dplyr::mutate(gene_name=gsub("_mRNA","",gene_name))

dfdat<-dfmrg%>%column_to_rownames(var = "gene_name")
dfdat[dfdat==0]<-0.000001
dfdat<-(dfdat-dfdat$ypd)/((dfdat+dfdat$ypd)/2)

wilcox.test(dfdat$rapa,mu = 0,alternative = "l")$p.value #1.171764e-13

dfplot1<-rbind(dfplot1,
               data.frame(treated=c("rapa"),
                          mean_error=mean(dfdat$rapa),
                          sd_error=sd(dfdat$rapa),
                          se_error=sd(dfdat$rapa)/sqrt(nrow(dfdat)),
                          pvalue=1.171764e-13) )
plot2dat4<-dfdat%>%rownames_to_column(var = "gene")%>%dplyr::select(-ypd)%>%merge(plot2dat2,all = T)
# Paromomycin treatment ------------------------------------------------------------------
load("readcount_yeastParo.RData")
compRep <- list() 
names(readcount)
compRep$ypd<- composite(readcount[ names(readcount)[7:9] ])
compRep$paro<- composite(readcount[ names(readcount)[1:3] ])
compRep$rapa<- composite(readcount[ names(readcount)[4:6] ])

RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3 ,exten_m5)
ypd<-RTscore$ypd %>%dplyr::select(transcript,ypd=rte_ext)
paro<-RTscore$paro %>%dplyr::select(transcript,paro=rte_ext)
rapa<-RTscore$rapa %>%dplyr::select(transcript,rapa=rte_ext)

dfmrg<-merge(ypd,rapa)%>%merge(paro)%>%
  dplyr::rename(gene_name=transcript)%>%
  dplyr::mutate(gene_name=gsub("_mRNA","",gene_name))

dfdat<-dfmrg%>%column_to_rownames(var = "gene_name")
dfdat[dfdat==0]<-0.000001
dfdat<-(dfdat-dfdat$ypd)/((dfdat+dfdat$ypd)/2)


wilcox.test(dfdat$rapa,mu = 0,alternative = "l")$p.value #0.007410955
wilcox.test(dfdat$paro,mu = 0,alternative = "g")$p.value #7.279755e-23

dfplot1<-rbind(dfplot1,
               data.frame(treated=c("paro"),
                          mean_error=mean(dfdat$paro),
                          sd_error=sd(dfdat$paro),
                          se_error=sd(dfdat$paro)/sqrt(nrow(dfdat)),
                          pvalue=7.279755e-23
               ) )

plot2dat5<-dfdat%>%rownames_to_column(var = "gene")%>%dplyr::select(-c(ypd,rapa))%>%merge(plot2dat4,all = T)
# plot ----------------------------------------------------------------------

fig5a<-ggplot(dfplot1,
              aes(x=treated,y=mean_error,fill=treated))+
  geom_bar(stat = "identity")+
  geom_errorbar(aes(ymin =mean_error-se_error,ymax = mean_error+se_error ),
                width=0.1)+
  #geom_hline(yintercept = 0,linetype="dashed")+
  scale_x_discrete(limits=c("paro","GR","rapa",
                            "S1_long","S2_long"),
                   labels=c("Paromomycin","Glucose restriction","Rapamycin",
                            "Long lived S1","Long lived S2"))+
  scale_fill_manual(values = c( "#90BEE0","#4B74B2","#90BEE0","#90BEE0","#90BEE0"))+
  annotate("text",x=1,y=1.5,label = "italic(P)~' < '~10^-22", parse = TRUE,size=5)+
  annotate("text",x=2,y=-0.7,label = "italic(P)~' < '~10^-18", parse = TRUE,size=5)+
  annotate("text",x=3,y=-0.7,label = "italic(P)~' < '~10^-12", parse = TRUE,size=5)+
  annotate("text",x=4,y=-0.8,label = "italic(P)~' < '~10^-6", parse = TRUE,size=5)+
  annotate("text",x=5,y=-0.9,label = "italic(P)~' < '~10^-7", parse = TRUE,size=5)+
  theme_test()+
  theme(plot.title=element_text(hjust=0.5))+
  xlab("Treatment for lifespan changes")+
  ylab("Treatment-to-WT relative\nincrease in readthrough rate") +
  theme(axis.text.x = element_text(size=16,hjust = 1,vjust = 1,angle = 45),
        axis.text.y = element_text(size=16),
        axis.title  = element_text(size = 18),
        legend.position = "none")


fig5a


# fig5b -------------------------------------------------------------------

plot5bDat<-plot2dat5 %>%rowwise()%>%
  dplyr::mutate(long=mean(c(S1_long,S2_long),na.rm=T))%>%
  column_to_rownames(var = "gene")%>%
  dplyr::select(-c(paro,S1_long,S2_long))
plot5bDat[is.na(plot5bDat)]<-0

cutoff=quantile(as.matrix(plot5bDat),probs = 0.25)

commu=((plot5bDat < cutoff) %>%rowSums(na.rm=T))==3
dfcommu=plot5bDat[commu,]

spec=((plot5bDat < cutoff) %>%rowSums(na.rm=T))==1
dfspec=plot5bDat[spec,]

rapa=dfspec[(dfspec$rapa< cutoff),] 
gr=dfspec[(dfspec$GR< cutoff),] 
long=dfspec[(dfspec$long< cutoff),]


dfclustered<-rbind(dfcommu,gr)%>%rbind(rapa)%>%rbind(long)
colnames(dfclustered)<-c("Rapamycin","Glucose restriction","Long lived")
mat<-dfclustered%>%as.matrix()

df_treat <- reshape2::melt(mat)
colnames(df_treat) <- c("row", "col", "value")
fig5b <- ggplot(df_treat, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(
    high = "#F08078",mid = "white",low="#90BEE0",midpoint = 0,
    name = NULL,
    limits = c(-2, 2),
    guide = guide_colorbar(
      title.position = "top",
      barwidth  = unit(0.85, "npc"),   # 关键：占图例区域宽度的 85%
      barheight = unit(0.6, "cm")
    )
  ) +
  labs(x = NULL, y = NULL,title = "Treatment-to-WT relative\nincrease in readthrough rate")+
  scale_y_discrete(limits = rev(levels(factor(df_treat$row)))) +  # 行序从上到下
  theme_void() +
  theme(
    axis.text.x = element_text(size = 18,angle = 45),
    plot.title = element_text(size=18,hjust = 0.5),
    legend.position = "top",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  ) 

fig5b


#fig5c======================
load("fig5c.RData")
fig5c<-ggplot(go_all_top5,aes(x=Description,y=pvalue))+
  geom_bar(stat="identity",width=0.8,fill="#a6b3d7",alpha=0.9)+
  geom_text(aes(y=0,
                label=Description),
            size=3,hjust=0)+
  scale_y_continuous(expand=c(0,0.05))+
  facet_grid(type~. ,scales = "free_y",space = "free_y")+
  labs(x=NULL,y="-log10 (p.adjust)")+
  theme_bw()+coord_flip()+
  theme(
    axis.text.y=element_blank(),
    axis.ticks.y=element_blank(),
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank()
  )+
  theme(strip.background=element_rect(fill=c("#4B74B2")),
        strip.text=element_text(size=10,colour="white"))

fig5c