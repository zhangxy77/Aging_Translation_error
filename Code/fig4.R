library(data.table)
library(dplyr)
library(readr)
library(tidyverse)
library(riboWaltz)
library(plyr)
library(patchwork)
#fig1a-c=====================
load("dfsubs_compile_M_lung.RData")
dfsubs_compile_lung <-dfsubs_compile
load("dfsubs_compile_M_liver.RData")
dfsubs_compile_liver <-dfsubs_compile
load("dfsubs_compile_M_10tissue.RData")
load("dfqsubs_compile_total.RData")
dfsubs_compile_heart <- dfqsubs_compile[dfqsubs_compile$tissue=="Heart",]
dfsubs_compile_muscle <- dfqsubs_compile[dfqsubs_compile$tissue=="Muscle",]
#young
young_lung<-dfsubs_compile_lung%>%dplyr::select(substype,young_lung=young)%>%group_by(substype)%>%
  dplyr::summarise(young_lung=mean(young_lung))
young_liver<-dfsubs_compile_liver%>%dplyr::select(substype,young_liver=young)%>%group_by(substype)%>%
  dplyr::summarise(young_liver=mean(young_liver))
young_heart<-dfsubs_compile_heart%>%dplyr::select(substype,young_heart=young)%>%group_by(substype)%>%
  dplyr::summarise(young_heart=mean(young_heart))
young_muscle<-dfsubs_compile_muscle%>%dplyr::select(substype,young_muscle=young)%>%group_by(substype)%>%
  dplyr::summarise(young_muscle=mean(young_muscle))

tissue_list <- list(
  young_lung   = young_lung,
  young_liver = young_liver,
  young_white_adipose = young_white_adipose,
  young_heart = young_heart,
  young_neocortex = young_neocortex,
  young_hippocampus = young_hippocampus,
  young_cerebellum = young_cerebellum,
  young_muscle = young_muscle
)

tissues <- c(
  "young_lung","young_liver","young_white_adipose","young_heart","young_neocortex","young_hippocampus",
  "young_cerebellum","young_muscle")

combos <- combn(tissues, 2, simplify = FALSE)

cor_res_young <- map_dfr(combos, function(x) {
  
  df <- merge(tissue_list[[x[1]]],tissue_list[[x[2]]],all = TRUE)
  df[is.na(df)] <- 0
  df <- df %>%
    filter(.data[[x[1]]] > 0 |.data[[x[2]]] > 0 )
  ct <- cor.test(df[[x[1]]],df[[x[2]]],method = "pearson")
  
  tibble(tissue1 = x[1],tissue2 = x[2],
         cor = ct$estimate,pvalue = ct$p.value)
})


cor_mat_young <- cor_res_young %>%
  dplyr::select(tissue1, tissue2, cor) %>%
  bind_rows(
    dplyr::transmute(.,
                     tissue1 = tissue2,
                     tissue2 = tissue1,
                     cor = cor
    )
  ) %>%
  complete(tissue1, tissue2, fill = list(cor = 1)) %>%
  pivot_wider(
    names_from = tissue2, values_from = cor
  ) %>%
  column_to_rownames("tissue1") %>%
  as.matrix()

cor_res_young <- cor_res_young %>%
  mutate(
    tissue1 = str_remove(tissue1, "^young_"),
    tissue2 = str_remove(tissue2, "^young_"))


tissue_labels <- c(
  lung = "Lung",liver = "Liver",white_adipose="White adipose",heart = "Heart",
  neocortex = "Neocortex",hippocampus = "Hippocampus",cerebellum = "Cerebellum",
  muscle= "Muscle")

cor_df_young <- cor_res_young %>%
  mutate(
    tissue1 = factor(
      tissue1,levels = c(unique(cor_res_young$tissue1))),
    tissue2 = factor(
      tissue2,levels = c(unique(cor_res_young$tissue2))),
    sig = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      TRUE           ~ "ns"
    )
  )


fig4a <- ggplot(cor_df_young, aes(x = tissue2,y = tissue1,fill = cor )) +
  geom_tile(color = "white",linewidth = 1) +

  geom_text(
    aes(label = sprintf("%.2f", cor)),size = 5,fontface = "plain",vjust = -0.35) +
  geom_text(
    aes(label = sig),size = 4.5,fontface = "plain",vjust = 1.4) +
  scale_fill_gradient2(
    low = "#90BEE0",mid = "#F7FCF5",high="#F08078",midpoint = 0,
    limits = c(-0.65, 0.65),breaks = c( -0.6,-0.3,0,0.3,0.6),name = "Pearson's R" ) +
  scale_x_discrete(labels = tissue_labels) +
  scale_y_discrete(labels = tissue_labels,position = "right") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45,hjust = 1,vjust=1),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 16 ),
    legend.text = element_text(size = 15)
  )
fig4a

#old
old_lung<-dfsubs_compile_lung%>%dplyr::select(substype,old_lung=old)%>%group_by(substype)%>%
  dplyr::summarise(old_lung=mean(old_lung))
old_liver<-dfsubs_compile_liver%>%dplyr::select(substype,old_liver=old)%>%group_by(substype)%>%
  dplyr::summarise(old_liver=mean(old_liver))
old_heart<-dfsubs_compile_heart%>%dplyr::select(substype,old_heart=old)%>%group_by(substype)%>%
  dplyr::summarise(old_heart=mean(old_heart))
old_muscle<-dfsubs_compile_muscle%>%dplyr::select(substype,old_muscle=old)%>%group_by(substype)%>%
  dplyr::summarise(old_muscle=mean(old_muscle))

tissue_list <- list(
  old_lung   = old_lung,
  old_liver = old_liver,
  old_white_adipose = old_white_adipose,
  old_heart = old_heart,
  old_neocortex = old_neocortex,
  old_hippocampus = old_hippocampus,
  old_cerebellum = old_cerebellum,
  old_muscle = old_muscle
)

tissues <- c(
  "old_lung","old_liver","old_white_adipose","old_heart","old_neocortex","old_hippocampus",
  "old_cerebellum","old_muscle")

combos <- combn(tissues, 2, simplify = FALSE)

cor_res_old <- map_dfr(combos, function(x) {
  
  df <- merge(tissue_list[[x[1]]],tissue_list[[x[2]]],all = TRUE)
  df[is.na(df)] <- 0
  df <- df %>%
    filter(.data[[x[1]]] > 0 |.data[[x[2]]] > 0 )
  ct <- cor.test(df[[x[1]]],df[[x[2]]],method = "pearson")
  
  tibble(tissue1 = x[1],tissue2 = x[2],
         cor = ct$estimate,pvalue = ct$p.value)
})


cor_mat_old <- cor_res_old %>%
  dplyr::select(tissue1, tissue2, cor) %>%
  bind_rows(
    dplyr::transmute(.,
                     tissue1 = tissue2,
                     tissue2 = tissue1,
                     cor = cor
    )
  ) %>%
  complete(tissue1, tissue2, fill = list(cor = 1)) %>%
  pivot_wider(
    names_from = tissue2, values_from = cor
  ) %>%
  column_to_rownames("tissue1") %>%
  as.matrix()


cor_res_old <- cor_res_old %>%
  mutate(
    tissue1 = str_remove(tissue1, "^old_"),
    tissue2 = str_remove(tissue2, "^old_"))

tissue_labels <- c(
  lung = "Lung",liver = "Liver",white_adipose="White adipose",heart = "Heart",
  neocortex = "Neocortex",hippocampus = "Hippocampus",cerebellum = "Cerebellum",
  muscle= "Muscle")


cor_df_old <- cor_res_old %>%
  mutate(
    tissue1 = factor(
      tissue1,levels = c(unique(cor_res_old$tissue1))),
    tissue2 = factor(
      tissue2,levels = c(unique(cor_res_old$tissue2))),
    sig = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      TRUE           ~ "ns"
    )
  )


fig4b <- ggplot(cor_df_old, aes(x = tissue2,y = tissue1,fill = cor )) +
  geom_tile(color = "white",linewidth = 1) +
  geom_text(
    aes(label = sprintf("%.2f", cor)),size = 5,fontface = "plain",vjust = -0.35) +
  geom_text(
    aes(label = sig),size = 4.5,fontface = "plain",vjust = 1.4) +
  scale_fill_gradient2(
    low = "#90BEE0",mid = "#F7FCF5",high="#F08078",midpoint = 0,
    limits = c(-0.65, 0.65),breaks = c( -0.6,-0.3,0,0.3,0.6),name = "Pearson's R" ) +
  scale_x_discrete(labels = tissue_labels) +
  scale_y_discrete(labels = tissue_labels,position = "right") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45,hjust = 1,vjust=1),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 16 ),
    legend.text = element_text(size = 15)
  )
fig4b

#rel
rel_lung<-dfsubs_compile_lung%>%dplyr::mutate(
  rel_incr_lung=(old-young) / ( (old+young)/2 ) )%>%
  group_by(substype) %>%
  dplyr::summarise(rel_lung=mean(rel_incr_lung,na.rm = T))
rel_liver<-dfsubs_compile_liver%>%dplyr::mutate(
  rel_liver=(old-young) / ( (old+young)/2 ) )%>%
  group_by(substype) %>%
  dplyr::summarise(rel_liver=mean(rel_liver,na.rm = T))

rel_heart<-dfsubs_compile_heart%>%dplyr::mutate(
  rel_heart=(old-young) / ( (old+young)/2 ) )%>%
  group_by(substype) %>%
  dplyr::summarise(rel_heart=mean(rel_heart,na.rm = T))
rel_muscle<-dfsubs_compile_muscle%>%dplyr::mutate(
  rel_muscle=(old-young) / ( (old+young)/2 ) )%>%
  group_by(substype) %>%
  dplyr::summarise(rel_muscle=mean(rel_muscle,na.rm = T))


tissue_list <- list(
  rel_lung   = rel_lung,
  rel_liver = rel_liver,
  rel_white_adipose = rel_white_adipose,
  rel_heart = rel_heart,
  rel_neocortex = rel_neocortex,
  rel_hippocampus = rel_hippocampus,
  rel_cerebellum = rel_cerebellum,
  rel_muscle = rel_muscle
)

tissues <- c(
  "rel_lung","rel_liver","rel_white_adipose","rel_heart","rel_neocortex","rel_hippocampus",
  "rel_cerebellum","rel_muscle")

combos <- combn(tissues, 2, simplify = FALSE)

cor_res_rel <- map_dfr(combos, function(x) {
  
  df <- merge(tissue_list[[x[1]]],tissue_list[[x[2]]],all = TRUE)
  df[is.na(df)] <- 0
  df <- df %>%
    filter(.data[[x[1]]] > 0 |.data[[x[2]]] > 0 )
  ct <- cor.test(df[[x[1]]],df[[x[2]]],method = "pearson")
  
  tibble(tissue1 = x[1],tissue2 = x[2],
         cor = ct$estimate,pvalue = ct$p.value)
})


cor_mat_rel <- cor_res_rel %>%
  dplyr::select(tissue1, tissue2, cor) %>%
  bind_rows(
    dplyr::transmute(.,
                     tissue1 = tissue2,
                     tissue2 = tissue1,
                     cor = cor
    )
  ) %>%
  complete(tissue1, tissue2, fill = list(cor = 1)) %>%
  pivot_wider(
    names_from = tissue2, values_from = cor
  ) %>%
  column_to_rownames("tissue1") %>%
  as.matrix()


cor_res_rel <- cor_res_rel %>%
  mutate(
    tissue1 = str_remove(tissue1, "^rel_"),
    tissue2 = str_remove(tissue2, "^rel_"))

tissue_labels <- c(
  lung = "Lung",liver = "Liver",white_adipose="White adipose",heart = "Heart",
  neocortex = "Neocortex",hippocampus = "Hippocampus",cerebellum = "Cerebellum",
  muscle= "Muscle")


cor_df_rel <- cor_res_rel %>%
  mutate(
    tissue1 = factor(
      tissue1,levels = c(unique(cor_res_rel$tissue1))),
    tissue2 = factor(
      tissue2,levels = c(unique(cor_res_rel$tissue2))),
    sig = case_when(
      pvalue < 0.001 ~ "***",
      pvalue < 0.01  ~ "**",
      pvalue < 0.05  ~ "*",
      TRUE           ~ "ns"
    )
  )



fig4c <- ggplot(cor_df_rel, aes(x = tissue2,y = tissue1,fill = cor )) +
  geom_tile(color = "white",linewidth = 1) +

  geom_text(
    aes(label = sprintf("%.2f", cor)),size = 5,fontface = "plain",vjust = -0.35) +

  geom_text(
    aes(label = sig),size = 4.5,fontface = "plain",vjust = 1.4) +
  scale_fill_gradient2(
    low = "#90BEE0",mid = "#F7FCF5",high="#F08078",midpoint = 0,
    limits = c(-0.85, 0.85),breaks = c( -0.8,-0.4,0,0.4,0.8),name = "Pearson's R" ) +
  scale_x_discrete(labels = tissue_labels) +
  scale_y_discrete(labels = tissue_labels,position = "right") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45,hjust = 1,vjust=1),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 16 ),
    legend.text = element_text(size = 15)
  )
fig4c

#fig4d==============================
load("rt_common.RData")
load("readcount_mouseAge.RData")
readcount_liver_Kidney <- readcount
load("readcount_mouse_muscle.RData")
readcount_muscle <- readcount
load("readcount_mouse_brain.RData")
readcount_brain <- readcount
cds_m5 = 15;cds_m3 = 33;exten_m5=0; 

compRep <- list() # Composite replicates read count
names(readcount_liver_Kidney)
names(readcount_muscle)
names(readcount_brain)

compRep$Kidney_old<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[16:18] ])
compRep$Liver_old<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[19:21] ])
compRep$Kidney_young<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[22:25] ])
compRep$Liver_young<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[26:28] ])
compRep$Muscle_old <- composite(readcount_muscle[ names(readcount_muscle)[7:11] ])
compRep$Muscle_young <- composite(readcount_muscle[ names(readcount_muscle)[1:6] ])
compRep$Brain_old <- composite(readcount_brain[ names(readcount_brain)[1:2] ])
compRep$Brain_young <- composite(readcount_brain[ names(readcount_brain)[3:4] ])

RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3,exten_m5 )

dfmrg<-lapply(names(RTscore), function(thistissue){
  eachtissue<-RTscore[[thistissue]]%>%dplyr::select(transcript,rte_ext)%>%
    filter(rte_ext<=0.1)
  eachtissue$tissue<-thistissue
  return(eachtissue)
})%>%rbind.fill() %>% 
  pivot_wider(id_cols = "transcript",names_from = "tissue",values_from = "rte_ext")
dfmrg[is.na(dfmrg)]<-0

dfmrg_flt<-dfmrg%>%rowwise()%>%
  dplyr::mutate(sum_young=sum(c(Kidney_young,Liver_young,Muscle_young,Brain_young),na.rm=T))%>%
  dplyr::mutate(sum_old=sum(c(Kidney_old,Liver_old,Muscle_old,Brain_old),na.rm=T))%>%
  dplyr::mutate(Kidney_rel=(Kidney_old - Kidney_young)/( (Kidney_old + Kidney_young)/2 ),
                Liver_rel=(Liver_old - Liver_young)/( (Liver_old + Liver_young)/2 ),
                Muscle_rel=(Muscle_old - Muscle_young)/( (Muscle_old + Muscle_young)/2 ),
                Brain_rel=(Brain_old - Brain_young)/( (Brain_old + Brain_young)/2 )) %>%
  dplyr::mutate(dfvar=var(c(Kidney_rel,Liver_rel,Muscle_rel,Brain_rel) ,na.rm = T))%>%
  filter(sum_young>0 & sum_old>0,dfvar!=0)%>%dplyr::select(-c(sum_young,sum_old,dfvar)) %>%
  column_to_rownames(var="transcript")
dfmrg_flt[is.na(dfmrg_flt)]<-0

###rel
dfdat_rel<-dfmrg_flt%>% dplyr::select(contains("rel"))
colnames(dfdat_rel)<-c("Kidney","Liver","Muscle","Brain")
#cutoff
cutoff<-quantile(as.matrix(dfdat_rel),probs = 0.5)
commu_up<-((dfdat_rel > cutoff) %>%rowSums(na.rm=T))>=2
dfcommu_up<-dfdat_rel[commu_up,]
spec<-((dfdat_rel > cutoff) %>%rowSums(na.rm=T))==1
dfspec<-dfdat_rel[spec,]
kidney<-dfspec[(dfspec$Kidney > cutoff),] 
liver<- dfspec[(dfspec$Liver > cutoff),] 
muscle <- dfspec[(dfspec$Muscle > cutoff),] 
brain <- dfspec[(dfspec$Brain > cutoff),] 
dfclustered<-rbind(dfcommu_up)%>%rbind(kidney)%>%rbind(liver)%>%rbind(muscle)%>%rbind(brain)
mat<-dfclustered%>%as.matrix()
df_rel <- reshape2::melt(mat)
colnames(df_rel) <- c("row", "col", "value")
rel_plot <- ggplot(df_rel, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(
    high = "#F08078",mid = "white",low="#90BEE0",midpoint = 0,
    name = NULL,
    limits = c(-2, 2),
    guide = guide_colorbar(
      title.position = "top",
      barwidth  = unit(0.75, "npc"), 
      barheight = unit(0.6, "cm")
    )
  ) +
  labs(x = NULL, y = NULL,title="Aged-to-young relative\nincrease in readthrough rate")+
  scale_y_discrete(limits = rev(levels(factor(df_rel$row)))) + 
  theme_void() +
  theme(
    axis.text.x = element_text(size = 18,angle = 45,hjust = 0.5),
    plot.title = element_text(size=18,hjust = 0.5),
    legend.position = "top",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  ) 
rel_plot

###young
dfdat_young<-dfmrg_flt%>% dplyr::select(contains("young"))
colnames(dfdat_young)<-c("Kidney","Liver","Muscle","Brain")
dfdat_young<-dfdat_young[rownames(dfclustered),]
mat<-dfdat_young%>%as.matrix()
df_young <- reshape2::melt(mat)
colnames(df_young) <- c("row", "col", "value")
young_plot <- ggplot(df_young, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  scale_fill_gradient(
    high = "#90BEE0",low = "#EEEEFF",
    name = NULL,
    breaks = c(0, 0.025, 0.05, 0.075,0.1),
    guide = guide_colorbar(
      title.position = "top",
      barwidth  = unit(0.75, "npc"), 
      barheight = unit(0.6, "cm")
    )
  ) +
  labs(x = NULL, y = NULL,title="Readthrough rate in young samples")+
  scale_y_discrete(limits = rev(levels(factor(df_rel$row)))) + 
  theme_void() +
  theme(
    axis.text.x = element_text(size = 18,angle = 45,hjust = 0.5),
    plot.title = element_text(size=18,hjust = 0.5),
    legend.position = "top",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  ) 
young_plot

###old
dfdat_old<-dfmrg_flt%>% dplyr::select(contains("old"))
colnames(dfdat_old)<-c("Kidney","Liver","Muscle","Brain")
dfdat_old<-dfdat_old[rownames(dfclustered),]
mat<-dfdat_old%>%as.matrix()
df_old <- reshape2::melt(mat)
colnames(df_old) <- c("row", "col", "value")
old_plot <- ggplot(df_old, aes(x = col, y = row, fill = value)) +
  geom_tile() +
  scale_fill_gradient(
    high = "#F08078",low = "#FFEEEE",
    name=NULL,
    breaks = c(0, 0.025, 0.05, 0.075,0.1),
    guide = guide_colorbar(
      title.position = "top",
      barwidth  = unit(0.75, "npc"),
      barheight = unit(0.6, "cm")
    )
  ) +
  labs(x = NULL, y = NULL,title="Readthrough rate in aged samples")+
  scale_y_discrete(limits = rev(levels(factor(df_rel$row)))) + 
  theme_void() +
  theme(
    axis.text.x = element_text(size = 18,angle = 45,hjust = 0.5),
    plot.title = element_text(size=18,hjust = 0.5),
    legend.position = "top",
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  ) 
old_plot

fig4d <- rel_plot|young_plot|old_plot

# fig4e -------------------------------------------------------------------

dfdat_go=list(dfcommu_up,kidney,liver,muscle,brain)
dfname=c("Common","Kidney","Liver","Muscle","Brain")
go_all<-lapply(1:length(dfdat_go), function(i){
  gene=rownames(dfdat_go[[i]]) 
  gene=bitr(gene,fromType="ENSEMBL",toType="ENTREZID",OrgDb="org.Mm.eg.db")
  gene=dplyr::distinct(gene,ENSEMBL,.keep_all=T)
  go=enrichGO(gene = gene$ENTREZID,OrgDb ="org.Mm.eg.db",keyType = "ENTREZID",ont = "ALL")
  go_result<-go@result%>%filter(p.adjust<0.05 &Count >=2 )
  if(nrow(go_result)==0){return(NULL)}
  go_result$type=dfname[i]
  return(go_result)
  
})%>%rbind.fill() 

go_all_top5<-go_all%>%dplyr::select(c(Description,p.adjust,type))%>%
  dplyr::group_by(Description)%>%dplyr::mutate(dflen=length(Description))%>%
  filter(dflen==1)%>%
  filter(!grepl("biological process involved in symbiotic interaction|wound healing|
                isomerase activity",
                Description,ignore.case=T))%>%
  dplyr::mutate(pvalue=-log10(p.adjust))%>%
  dplyr::group_by(type)%>%arrange(type, pvalue)%>%
  top_n(n=5,wt=pvalue)%>%
  dplyr::group_by(type)%>%
  sample_n(min(n(), 5))%>%arrange(type, pvalue)%>%
  rownames_to_column()


go_all_top5$Description <- str_c(str_to_title(str_sub(go_all_top5$Description, 1, 1)), 
                                 str_sub(go_all_top5$Description, 2))
go_all_top5$Description<- factor(as.integer(go_all_top5$rowname),labels = go_all_top5$Description)
go_all_top5$type<-factor(go_all_top5$type,levels = c("Common","Kidney","Liver","Muscle","Brain"))
fig4e<-ggplot(go_all_top5,aes(x=Description,y=pvalue))+
  geom_bar(stat="identity",width=0.8,fill="#a6b3d7",alpha=0.9)+
  geom_text(aes(y=0,
                label=Description),
            size=6,hjust=0)+
  scale_y_continuous(expand=c(0,0.05))+
  facet_grid(type~. ,scales = "free_y",space = "free_y")+
  labs(x=NULL,y="-log10 (P.adjust)")+
  theme_bw()+coord_flip()+
  theme(
    axis.text.x = element_text(size=16),
    axis.title.x = element_text(size=18),
    axis.text.y=element_blank(),
    axis.ticks.y=element_blank(),
    panel.grid.major = element_blank(),  
    panel.grid.minor = element_blank()
  )+
  theme(strip.background=element_rect(fill=c("#4B74B2")),
        strip.text=element_text(size=15,colour="white")) 
fig4e

# fig4f -------------------------------------------------------------------
load("rt_common.RData")
load("readcount_mouseAge.RData")
readcount_liver_Kidney <- readcount
load("readcount_mouse_muscle.RData")
readcount_muscle <- readcount
load("readcount_mouse_brain.RData")
readcount_brain <- readcount
readcount <- c(readcount_liver_Kidney,readcount_muscle,readcount_brain)
cds_m5 = 15;cds_m3 = 33;exten_m5=0;
RTscore <- lapply(readcount, rt_efficiency, cds_m5, cds_m3,exten_m5 )
names(RTscore)
dfmrg_raw<-lapply(names(RTscore)[c(22:25,26:28,16:21,29:39,40:43)], function(thistissue){
  eachtissue<-RTscore[[thistissue]]%>%dplyr::select(transcript,rte_ext)%>%filter(rte_ext<0.5)
  eachtissue$tissue<-thistissue
  return(eachtissue)
})%>%rbind.fill() %>% 
  pivot_wider(id_cols = "transcript",names_from = "tissue",values_from = "rte_ext") %>%
  column_to_rownames("transcript")
colnames(dfmrg_raw) <- c("young_kidney_1","young_kidney_2","young_kidney_3","young_kidney_4","young_Liver_1","young_Liver_2",     
                         "young_Liver_3","old_kidney_1","old_kidney_2","old_kidney_3","old_Liver_1","old_Liver_2",    
                         "old_Liver_3","young_muscle_1","young_muscle_2","young_muscle_3","young_muscle_4" ,"young_muscle_5",       
                         "young_muscle_6","old_muscle_1","old_muscle_2" ,"old_muscle_3","old_muscle_4","old_muscle_5",
                         "young_brain_1","young_brain_2","old_brain_1","old_brain_2")


keep<- rowSums(dfmrg_raw >0 ,na.rm=T) >=1
dfmrg<-dfmrg_raw[keep,]

dfmrg[is.na(dfmrg)]<-0

#young
dfyoung<-dfmrg%>%dplyr::select(contains("young_"))%>%t()
combos <- combn(rownames(dfyoung), 2)
dfyoung_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfyoung_dist$tissue1 <- sub("^young_(.*)_[0-9]+$", "\\1", dfyoung_dist$sample1)
dfyoung_dist$tissue2 <- sub("^young_(.*)_[0-9]+$", "\\1", dfyoung_dist$sample2)
dfyoung_dist <- dfyoung_dist[dfyoung_dist$tissue1!= dfyoung_dist$tissue2,]
dfyoung_dist$cor_p <- NA;dfyoung_dist$pvalue_p <- NA
dfyoung_dist$cor_s <- NA;dfyoung_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfyoung_dist)))
{
  a <- which(rownames(dfyoung)==as.character(dfyoung_dist$sample1[i]))
  b <- which(rownames(dfyoung)==as.character(dfyoung_dist$sample2[i]))
  tt <- rbind(dfyoung[a,],dfyoung[b,])
  dfyoung_dist$cor_p[[i]] <- cor.test(dfyoung[a,],dfyoung[b,],method="pearson")$estimate
  dfyoung_dist$pvalue_p[[i]] <- cor.test(dfyoung[a,],dfyoung[b,],method="pearson")$p.value
  dfyoung_dist$cor_s[[i]] <- cor.test(dfyoung[a,],dfyoung[b,],method="spearman")$estimate
  dfyoung_dist$pvalue_s[[i]] <- cor.test(dfyoung[a,],dfyoung[b,],method="spearman")$p.value
}

#old
dfold<-dfmrg%>%dplyr::select(contains("old_"))%>%t()
combos <- combn(rownames(dfold), 2)
dfold_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfold_dist$tissue1 <- sub("^old_(.*)_[0-9]+$", "\\1", dfold_dist$sample1)
dfold_dist$tissue2 <- sub("^old_(.*)_[0-9]+$", "\\1", dfold_dist$sample2)
dfold_dist <- dfold_dist[dfold_dist$tissue1!= dfold_dist$tissue2,]
dfold_dist$cor_p <- NA;dfold_dist$pvalue_p <- NA
dfold_dist$cor_s <- NA;dfold_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfold_dist)))
{
  a <- which(rownames(dfold)==as.character(dfold_dist$sample1[i]))
  b <- which(rownames(dfold)==as.character(dfold_dist$sample2[i]))
  tt <- rbind(dfold[a,],dfold[b,])
  dfold_dist$cor_p[[i]] <- cor.test(dfold[a,],dfold[b,],method="pearson")$estimate
  dfold_dist$pvalue_p[[i]] <- cor.test(dfold[a,],dfold[b,],method="pearson")$p.value
  dfold_dist$cor_s[[i]] <- cor.test(dfold[a,],dfold[b,],method="spearman")$estimate
  dfold_dist$pvalue_s[[i]] <- cor.test(dfold[a,],dfold[b,],method="spearman")$p.value
}
dfold_dist <- dfold_dist[dfold_dist$tissue1 != "kidney" & dfold_dist$tissue2 != "kidney",]
wilcox.test(dfyoung_dist$cor_p,dfold_dist$cor_p,alternative = "g")
t.test(dfyoung_dist$cor_p,dfold_dist$cor_p)
#p-value = 0.4531

#sameTissue
dfkidney<-dfmrg%>%dplyr::select(contains("kidney_"))%>%t()
combos <- combn(rownames(dfkidney), 2)
dfkidney_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfkidney_dist$type1 <- sub("^(young|old)_.*$", "\\1", dfkidney_dist$sample1)
dfkidney_dist$type2 <- sub("^(young|old)_.*$", "\\1", dfkidney_dist$sample2)
dfkidney_dist <- dfkidney_dist[dfkidney_dist$type1!= dfkidney_dist$type2,]
dfkidney_dist$cor_p <- NA;dfkidney_dist$pvalue_p <- NA
dfkidney_dist$cor_s <- NA;dfkidney_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfkidney_dist)))
{
  a <- which(rownames(dfkidney)==as.character(dfkidney_dist$sample1[i]))
  b <- which(rownames(dfkidney)==as.character(dfkidney_dist$sample2[i]))
  tt <- rbind(dfkidney[a,],dfkidney[b,])
  dfkidney_dist$cor_p[[i]] <- cor.test(dfkidney[a,],dfkidney[b,],method="pearson")$estimate
  dfkidney_dist$pvalue_p[[i]] <- cor.test(dfkidney[a,],dfkidney[b,],method="pearson")$p.value
  dfkidney_dist$cor_s[[i]] <- cor.test(dfkidney[a,],dfkidney[b,],method="spearman")$estimate
  dfkidney_dist$pvalue_s[[i]] <- cor.test(dfkidney[a,],dfkidney[b,],method="spearman")$p.value
}
dfliver<-dfmrg%>%dplyr::select(contains("liver_"))%>%t()
combos <- combn(rownames(dfliver), 2)
dfliver_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfliver_dist$type1 <- sub("^(young|old)_.*$", "\\1", dfliver_dist$sample1)
dfliver_dist$type2 <- sub("^(young|old)_.*$", "\\1", dfliver_dist$sample2)
dfliver_dist <- dfliver_dist[dfliver_dist$type1!= dfliver_dist$type2,]
dfliver_dist$cor_p <- NA;dfliver_dist$pvalue_p <- NA
dfliver_dist$cor_s <- NA;dfliver_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfliver_dist)))
{
  a <- which(rownames(dfliver)==as.character(dfliver_dist$sample1[i]))
  b <- which(rownames(dfliver)==as.character(dfliver_dist$sample2[i]))
  tt <- rbind(dfliver[a,],dfliver[b,])
  dfliver_dist$cor_p[[i]] <- cor.test(dfliver[a,],dfliver[b,],method="pearson")$estimate
  dfliver_dist$pvalue_p[[i]] <- cor.test(dfliver[a,],dfliver[b,],method="pearson")$p.value
  dfliver_dist$cor_s[[i]] <- cor.test(dfliver[a,],dfliver[b,],method="spearman")$estimate
  dfliver_dist$pvalue_s[[i]] <- cor.test(dfliver[a,],dfliver[b,],method="spearman")$p.value
}

dfmuscle<-dfmrg%>%dplyr::select(contains("muscle_"))%>%t()
combos <- combn(rownames(dfmuscle), 2)
dfmuscle_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfmuscle_dist$type1 <- sub("^(young|old)_.*$", "\\1", dfmuscle_dist$sample1)
dfmuscle_dist$type2 <- sub("^(young|old)_.*$", "\\1", dfmuscle_dist$sample2)
dfmuscle_dist <- dfmuscle_dist[dfmuscle_dist$type1!= dfmuscle_dist$type2,]
dfmuscle_dist$cor_p <- NA;dfmuscle_dist$pvalue_p <- NA
dfmuscle_dist$cor_s <- NA;dfmuscle_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfmuscle_dist)))
{
  a <- which(rownames(dfmuscle)==as.character(dfmuscle_dist$sample1[i]))
  b <- which(rownames(dfmuscle)==as.character(dfmuscle_dist$sample2[i]))
  tt <- rbind(dfmuscle[a,],dfmuscle[b,])
  dfmuscle_dist$cor_p[[i]] <- cor.test(dfmuscle[a,],dfmuscle[b,],method="pearson")$estimate
  dfmuscle_dist$pvalue_p[[i]] <- cor.test(dfmuscle[a,],dfmuscle[b,],method="pearson")$p.value
  dfmuscle_dist$cor_s[[i]] <- cor.test(dfmuscle[a,],dfmuscle[b,],method="spearman")$estimate
  dfmuscle_dist$pvalue_s[[i]] <- cor.test(dfmuscle[a,],dfmuscle[b,],method="spearman")$p.value
}

dfbrain<-dfmrg%>%dplyr::select(contains("brain_"))%>%t()
combos <- combn(rownames(dfbrain), 2)
dfbrain_dist <- data.frame(
  sample1 = combos[1, ],
  sample2 = combos[2, ],
  stringsAsFactors = FALSE
)
dfbrain_dist$type1 <- sub("^(young|old)_.*$", "\\1", dfbrain_dist$sample1)
dfbrain_dist$type2 <- sub("^(young|old)_.*$", "\\1", dfbrain_dist$sample2)
dfbrain_dist <- dfbrain_dist[dfbrain_dist$type1!= dfbrain_dist$type2,]
dfbrain_dist$cor_p <- NA;dfbrain_dist$pvalue_p <- NA
dfbrain_dist$cor_s <- NA;dfbrain_dist$pvalue_s <- NA
for(i in seq(1,nrow(dfbrain_dist)))
{
  a <- which(rownames(dfbrain)==as.character(dfbrain_dist$sample1[i]))
  b <- which(rownames(dfbrain)==as.character(dfbrain_dist$sample2[i]))
  tt <- rbind(dfbrain[a,],dfbrain[b,])
  dfbrain_dist$cor_p[[i]] <- cor.test(dfbrain[a,],dfbrain[b,],method="pearson")$estimate
  dfbrain_dist$pvalue_p[[i]] <- cor.test(dfbrain[a,],dfbrain[b,],method="pearson")$p.value
  dfbrain_dist$cor_s[[i]] <- cor.test(dfbrain[a,],dfbrain[b,],method="spearman")$estimate
  dfbrain_dist$pvalue_s[[i]] <- cor.test(dfbrain[a,],dfbrain[b,],method="spearman")$p.value
}

dfdis_sameTissue<-rbind(dfliver_dist,dfmuscle_dist,dfbrain_dist)

t.test(dfyoung_dist$cor_p,dfdis_sameTissue$cor_p)
#p-value = 2.022e-13
t.test(dfold_dist$cor_p,dfdis_sameTissue$cor_p)
#p-value = 8.109e-14
dfdatplot<-data.frame(dfvalue=c(dfyoung_dist$cor_p,dfold_dist$cor_p,dfdis_sameTissue$cor_p),
                      dfpvalue=c(dfyoung_dist$pvalue_p,dfold_dist$pvalue_p,dfdis_sameTissue$pvalue_p),
                      dftype=c(rep("Young",nrow(dfyoung_dist)),
                               rep("Old",nrow(dfold_dist)),
                               rep("Young vs Old",nrow(dfdis_sameTissue)) ))
dfdatplot$dftype<-factor(dfdatplot$dftype,levels = c("Young","Old","Young vs Old"))
dfdatplot$group<-factor(c(rep("Between different tissues at the same age",
                              length(c(dfyoung_dist$cor_p,dfold_dist$cor_p))),
                          rep("Between different ages for the same tissue",length(c(dfdis_sameTissue$cor_p)))),
                        levels = c("Between different tissues at the same age",
                                   "Between different ages for the same tissue"))


dfdatplot <- dfdatplot %>%
  mutate(
    fill_group = ifelse(dfpvalue < 0.05, as.character(dftype), NA_character_)
  )

fill_cols  <- c("Young" = "#90BEE0", "Old" = "#F08078", "Young vs Old" = "#FC8C5A")
color_cols <- c("Young" = "#90BEE0", "Old" = "#F08078", "Young vs Old" = "#FC8C5A")

fig4f <- ggplot(dfdatplot, aes(x = dftype, y = dfvalue)) +
  stat_boxplot(geom = "errorbar", width = 0.15) +
  geom_boxplot(outliers = FALSE, fill = "white", outlier.fill = "white", outlier.color = "white") +
  geom_jitter(
    aes(fill = fill_group, colour = dftype),
    width = 0.2, shape = 21, size = 2.5, stroke = 0.8
  ) +
  # 关键: na.value = "transparent" 让不显著的点填充透明 -> 只留彩色边框(空心)
  scale_fill_manual(values = fill_cols, na.value = "transparent") +
  scale_color_manual(values = color_cols) +
  ylab("Readthrough rate difference of\na tissue pair(Pearson's correlation of\nshared readthrough genes)") +
  xlab("Type of comparison") +
  scale_x_discrete(
    breaks = c("Young", "Old", "Young vs Old"),
    labels = c(
      "Young samples from\ndifferent tissues",
      "Aged samples from\ndifferent tissues",
      "Aged versus young samples\nfrom the same tissue"
    )
  ) +
  theme_test() +
  theme(
    plot.title = element_text(hjust = 0.5), legend.position = "none",
    axis.text.x = element_text(size = 21, angle = 40, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 21),
    axis.title = element_text(size = 24)
  ) +
  annotate("segment", x = 1, xend = 1.95, y = 0.35, yend = 0.35) +
  annotate("text", x = 1.5, y = 0.38, label = "italic(P)~'= 0.45'", parse = TRUE, size = 6) +
  annotate("segment", x = 1, xend = 3, y = 0.41, yend = 0.41) +
  annotate("text", x = 2, y = 0.44, label = "italic(P)~'= 2.02 ×'~10^-13", parse = TRUE, size = 6) +
  annotate("segment", x = 2.05, xend = 3, y = 0.35, yend = 0.35) +
  annotate("text", x = 2.5, y = 0.38, label = "italic(P)~'= 8.11 ×'~10^-14", parse = TRUE, size = 6)

fig4f

#fig4g=========================
load("rt_common.RData")
load("readcount_mouseAge.RData")
readcount_liver_Kidney <- readcount
load("readcount_mouse_muscle.RData")
readcount_muscle <- readcount
load("readcount_mouse_brain.RData")
readcount_brain <- readcount
cds_m5 = 15;cds_m3 = 33;exten_m5=0; 

compRep <- list() # Composite replicates read count
names(readcount_liver_Kidney)
names(readcount_muscle)

compRep$Kidney_old<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[16:18] ])
compRep$Liver_old<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[19:21] ])
compRep$Kidney_young<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[22:25] ])
compRep$Liver_young<- composite(readcount_liver_Kidney[ names(readcount_liver_Kidney)[26:28] ])
compRep$Muscle_old <- composite(readcount_muscle[ names(readcount_muscle)[7:11] ])
compRep$Muscle_young <- composite(readcount_muscle[ names(readcount_muscle)[1:6] ])
compRep$Brain_old <- composite(readcount_brain[ names(readcount_brain)[1:2] ])
compRep$Brain_young <- composite(readcount_brain[ names(readcount_brain)[3:4] ])

RTscore <- lapply(compRep, rt_efficiency, cds_m5, cds_m3,exten_m5 )

dfmrg<-lapply(names(RTscore), function(thistissue){
  eachtissue<-RTscore[[thistissue]]%>%dplyr::select(transcript,rte_ext)%>%
    filter(rte_ext<=0.1)
  eachtissue$tissue<-thistissue
  return(eachtissue)
})%>%rbind.fill() %>% 
  pivot_wider(id_cols = "transcript",names_from = "tissue",values_from = "rte_ext")
dfmrg[is.na(dfmrg)]<-0

dfmrg_flt<-dfmrg%>%rowwise()%>%
  dplyr::mutate(sum_young=sum(c(Kidney_young,Liver_young,Muscle_young,Brain_young),na.rm=T))%>%
  dplyr::mutate(sum_old=sum(c(Kidney_old,Liver_old,Muscle_old,Brain_old),na.rm=T))%>%
  dplyr::mutate(Kidney_rel=(Kidney_old - Kidney_young)/( (Kidney_old + Kidney_young)/2 ),
                Liver_rel=(Liver_old - Liver_young)/( (Liver_old + Liver_young)/2 ),
                Muscle_rel=(Muscle_old - Muscle_young)/( (Muscle_old + Muscle_young)/2 ),
                Brain_rel=(Brain_old - Brain_young)/( (Brain_old + Brain_young)/2 )) %>%
  dplyr::mutate(dfvar=var(c(Kidney_rel,Liver_rel,Muscle_rel,Brain_rel) ,na.rm = T))%>%
  filter(sum_young>0 & sum_old>0,dfvar!=0)%>%dplyr::select(-c(sum_young,sum_old,dfvar)) %>%
  column_to_rownames(var="transcript")
dfmrg_flt[is.na(dfmrg_flt)]<-0

load("stopCdnSeq_mouse.RData")
names(stopCdnSeq)[1]<-"gene"
dfdat_rel<-dfmrg_flt%>% dplyr::select(contains("rel"))
colnames(dfdat_rel)<-c("Kidney","Liver","Muscle","Brain")
dfdat<-dfdat_rel%>%rownames_to_column(var="gene")

dfmrg<-merge(dfdat,stopCdnSeq)%>%dplyr::select(1:6)%>%
  pivot_longer(cols = c("Kidney","Liver","Muscle","Brain"),
               names_to = "tissue",values_to ="rel_rate"  )

lmRes <- lm(rel_rate ~ stopcdn * tissue, data=dfmrg)
summary(lmRes)

dfanv<-anova(lmRes)
dfanv$`Pr(>F)`
#stopcodon P :3.422091e-01
#tissue P:8.728136e-48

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
dfmrg<-merge(young,old)%>%dplyr::select(1,2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 
colnames(dfmrg)[[1]] <- "gene"
dfmrg$rel <- (dfmrg$old - dfmrg$young)/((dfmrg$old + dfmrg$young)/2)
dfmrg <- na.omit(dfmrg)
dfmrg_muscle<-merge(dfmrg,stopCdnSeq)%>%dplyr::select(c(1,4,5))%>%
  mutate(tissue="Muscle")
# kidney
load("dfmrg_flt_2tissue.RData")
dfmrg_flt_kidney <- dfmrg_flt[,c(1,3,7)]
dfmrg_flt_kidney<-dfmrg_flt_kidney%>%rownames_to_column(var="gene")
colnames(dfmrg_flt_kidney)[[4]] <- "Kidney"
dfmrg_kidney<-merge(dfmrg_flt_kidney,stopCdnSeq)%>%dplyr::select(c(1,4,5))%>%
  pivot_longer(cols = c("Kidney"),
               names_to = "tissue",values_to ="rel"  )
dfmrg_kidney <- dfmrg_kidney[,c(1,4,2,3)]
# liver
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
dfmrg<-merge(young,old)%>%dplyr::select(1,2,3)%>%
  dplyr::filter(young<0.5 & old <0.5) 
colnames(dfmrg)[[1]] <- "gene"
dfmrg$rel <- (dfmrg$old - dfmrg$young)/((dfmrg$old + dfmrg$young)/2)
dfmrg <- na.omit(dfmrg)
dfmrg_liver<-merge(dfmrg,stopCdnSeq)%>%dplyr::select(c(1,4,5))%>%
  mutate(tissue="Liver")

# brain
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
dfmrg<-merge(young,old)%>%dplyr::select(1,2,3)%>%
  filter(young<0.5 & old <0.5) %>%
  filter(young>0 & old >0)
colnames(dfmrg)[[1]] <- "gene"
dfmrg$rel <- (dfmrg$old - dfmrg$young)/((dfmrg$old + dfmrg$young)/2)
dfmrg <- na.omit(dfmrg)
dfmrg_brain<-merge(dfmrg,stopCdnSeq)%>%dplyr::select(c(1,4,5))%>%
  mutate(tissue="Brain")



dfmrg_tissue <- rbind(dfmrg_kidney,dfmrg_liver,dfmrg_muscle,dfmrg_brain)%>%group_by(tissue)%>%
  dplyr::summarise(dfmean=mean(rel), 
                   se=sd(rel)/sqrt(length(rel)))
colnames(dfmrg_tissue)[1]<-"type"

dfmrg_stopcdn<-rbind(dfmrg_kidney,dfmrg_liver,dfmrg_muscle,dfmrg_brain)%>%group_by(stopcdn)%>%
  dplyr::summarise(dfmean=mean(rel), 
                   se=sd(rel)/sqrt(length(rel)))
colnames(dfmrg_stopcdn)[1]<-"type"

dfpool<-rbind(dfmrg_tissue,dfmrg_stopcdn)
dfpool$type<-factor(dfpool$type,levels = c("Kidney","Liver","Muscle","Brain","TGA","TAA","TAG"))
dfpool$dffactor<-c(rep("tisuue",4),rep("ycodon",3))

#stopcodon P :3.422091e-01
#tissue P:8.728136e-48
fig4g <-ggplot(dfpool,aes(x=type,y=dfmean))+
  geom_errorbar(aes(ymax=dfmean+se,ymin=dfmean-se,width=0.2))+
  scale_y_continuous(limits = c(0,0.7))+
  geom_point(size=0.8)+
  geom_vline(xintercept = 4.5, color = "red", linetype = "dashed", size = 1)+
  annotate("segment",x=1,xend = 4,y=0.6,yend = 0.6)+
  annotate("segment",x=5,xend = 7,y=0.6,yend = 0.6)+
  annotate("text",x=2.5,y=0.65,label = "ANOVA~italic(P)~'= 8.73×'~10^-48",parse = TRUE,size=5)+
  annotate("text",x=6,y=0.65,label="italic(P)~'= 0.34'",parse = TRUE,size=5)+
  labs(x=NULL,y="Average aged−to−young relative\nincrease for readthrough rate" )+
  theme_test()+
  theme(axis.text.x = element_text(size = 18),
        axis.text.y= element_text(size=16),
        axis.title = element_text(size=18))

fig4g