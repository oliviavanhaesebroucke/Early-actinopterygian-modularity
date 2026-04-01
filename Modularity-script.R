##########################################################################
############ Variationnal modularity early jawed gnathostomes ############
######################### Octobre 2025 ###################################
##########################################################################


# Data selection####

getwd()
setwd("C:/Users/olivi/Documents/UQAR/DOC/Redaction-Articles-These/Article_3_Modularity/Actinopterygians/Modularité-lateral")

# Library ####

library(geomorph)
library(Morpho)
library(factoextra)
library(FactoMineR)
library(MASS)
library(gplots)
library(ggplot2)
library(Momocs)
library(ggfortify)
library(ggthemes)
library(ggdark)
library(readxl)
library(dplyr)
library(vegan)
library(divDyn)
library(dispRity)
library(scales)
library(ggpubr)
library(forcats)
library(readxl)
library(writexl)
library(phangorn)
library(ape)

#################################### PLOTTING TREE from Mickle 2012 ##########################################
newick <- "(((((((((((((((((((((((((((((Platysomus_schultzei,Platysomus_swaffordae),(Platysomus_gibbosus,Ebenaqua_richtei)),Chirodus_granulosus),Amphicentrum_jurgenai),Platysomus_parvulus),Platysomus_striatus),Platysomus_superbus),Cheirodopsis_geikiei),Paramesolepis_tuberculata),(((((Microhaplolepis_ovoidea,Parahaplolepis_tuberculata),Haplolepis_corrugata)), (Aeduella_blainvillei,Bourbonnella_guilloti)), (Beishanichthys_brevicaudalis,Bourbonella_jocelynae))),Canobius_elegantulus), (((Redfieldius_gracilis,Dictyipyge_sp),Boreosomus_pivetaeau ), Mesopoma_planti,Mesopoma_carricki)), (((((Kalops_monophrys,Kalops_diophrys), Gonatodus_punctatus), New_Brunswick_fish), Palaeoniscum_freieslebeni),((Cycloptychius_concentricus, Novogonatodus_kasantsevae),Rhadinichthys_canobiensis))),(Amblyterus_latus, Paramblypterus_decorus)), ((((((((Wendyichthys_lautreci,Wendyichthys_dicksoni), Cyranorhis_bergeraci),((Spinofacia_pectinatus,Coccocephalus_wildi), (Lineagruan_snowyi,Lineagruan_judithi,Beagiascus_pulcherrimus)))), ((Elonichthys_palatinus,Mansfieldiscus_sweeti),(Aesopichthys_erinaceus, Proceramala_montanensis)))),Guntherichthys_lehiensis), Pteronisculus_stensioei)), Osorioichthys_marginis), Moythomasia_nitida), (((Cuneognathus_gardineri,Melanecta_anneae),Limnomis_delaneyi),Stegotrachelus_finlayi)), (Donnrosenia_schaefferi,Howqualepis_rostridens)), (Gogosardina_coatesi,Mimipiscis_toombsi)),Woodichthys_bearsdeni), Kentuckia_deani),Tegeolepis_clarcki), ((Cheirolepis_canadensis,Cheirolepis_schultzei),Cheirolepis_trailli)), Dialipina_salgueiroensis),(Discoserra_pectinodon,Guilayichthys_carnegiei)), (Paratarrasius_hibbardi,Tarrasius_problematicus)), (((((Lepisosteus_osseus,Obaichthys_decoratus),(Amia_calva,Solnhofenamia_elongata)),((Poludon_spathula, Acipenser_brevirostrum),Chondrosteus_acipenseroides))),Polypterus_bichir)), (((Miguashaia, Onychodus),Psarolepis), Diabolepis));"
tree <- read.tree(text = newick)

plot(tree, cex = 0.5 )

########################################################################################################
############################################# COLOR CODES ##############################################
########################################################################################################

cols_epoch <- c("Lower Devonian" = "#E5AC4D", "Middle Devonian" = "#F1C868", "Upper Devonian" = "#F1E19D", "Mississippian" = "#678F66", "Pennsylvanian" = "#7EBCC6") #international chronostratigraphic chart colors

# Color for ages #
cols_age <- c("Emsian" = "#e9ba6a", "Eifelian" = "#F1D576", "Givetian" = "#F1E185", "Frasnian" = "#F2EDAD", "Famennian" = "#F2EDB3" , "Tournaisian" = "#8CB06C", "Visean"= "#A6B96C", "Serpukhovian" = "#BFC26B", "Bashkirian" = "#99C2B5", "Moscovian" = "#B3CBB9", "Kasimovian" = "#BFD0C5", "Gzhelian" = "#CCD4C7") #color codes following the international chronostratigraphic chart 

########################################################################################################
################################# CONVEX HULL FUNCTION -- LAURENT HOULE ################################
########################################################################################################

# Creating convex hull: if there is only one observation for one category, the point is left alone in the graph
convex.hulls <- function(data, name.x, name.y, name.fill){
  
  library(tidyverse)
  library(grDevices)
  library(swaRm)
  
  data$X <- pca.class[[name.x]]
  data$Y <- data[[name.y]]
  data$FILL <- factor(data[[name.fill]])
  
  hull1 <- data %>%
    dplyr::slice(chull(X, Y))
  hull1 <- hull1[NULL,]
  SA <- c()
  ind <- 0
  for(j in 1:length(levels(data$FILL))){
    new <- filter(data, FILL == levels(data$FILL)[j])
    
    if(length(new$X) > 2){
      ind <- ind + 1
      hull.new <- new %>%
        dplyr::slice(chull(X, Y))
      
      Surf_area <- chull_area(hull.new$X,hull.new$Y)
      SA <- c(SA, Surf_area)
      names(SA)[ind] <- levels(data$FILL)[j]
      hull1 <- rbind(hull1,hull.new)
    }
    
  }
  
  return(list(table = hull1, surface_area = SA))
}
# end of the function

##############################################################################################################
##################################### SPECIES RICHNESS THROUGH TIME ##########################################
##############################################################################################################

data(stages) # loading dataset from divDyn package containing information about chronostratigraphic chart
stages_upd <- read_excel(file.choose(),1) #open stages-update.xlsx : the time for each stage from Ordovician, Silurian, Devonian and Carboniferous periods has been updated following the chronostratigraphic time chart 2024.

list_actino <- read_excel(file.choose(),1) #open List-species-modularity.xlsx 
list_actino<- list_actino %>%
  mutate_if(is.character, as.factor)

list_all <- read_excel(file.choose(),1) #open Matrix-all-species.xlsx
list_all <- list_all %>%
  mutate_if(is.character, as.factor)

list_actino %>% mutate_at(c("max_ma", "min_ma"), as.numeric) #transform LAD/FAD column from character to numeric
list_actino$me_ma <- apply(list_actino[, c("max_ma", "min_ma")], 1, mean) # calculate the median age of each species

list_all %>% mutate_at(c("max_ma", "min_ma"), as.numeric) #transform LAD/FAD column from character to numeric
list_all$me_ma <- apply(list_all[, c("max_ma", "min_ma")], 1, mean) # calculate the median age of each species

flDual <- fadlad(list_actino, tax = "Species", age = c("max_ma", "min_ma")) # create a species x FAD/LAD matrix
flDual_all <- fadlad(list_all, tax = "Species", age = c("max_ma", "min_ma")) # create a species x FAD/LAD matrix

# Occurrence sarcopterygian species #
actino_occu <- divDyn(list_actino, tax = "Species", age = "me_ma", breaks = c(425.6, 407.5,389.4,371.3,353.2,335.1,317,298.9)) #calculate occurrence for the timebins --> A MODIFIER
plot(actino_occu$me_ma, actino_occu$divSIB, xlim = rev(range(actino_occu$me_ma)))

list_actino$mid <- stages$mid[list_actino$Time_bin] #create a new column in the dataframe with the median age of the timebin
tsplot(stages_upd, shading="stage", boxes=c("short","series"),xlim=c(410,298.9), labels.args=list(cex=0.7), boxes.col=c("seriesCol", "systemCol")) #create background with the timechart
divDyn::ranges(list_actino, tax="Species", bin=c("max_ma","min_ma"), labs=T, labels.args=list(cex=0.6, font = 3), occs=TRUE, filt="orig") #add duration of each species; font = 3 is italic

# Diversity through time

actino_div <- divDyn(list_actino, bin = "Time_bin", tax = "Species")
all_div <- divDyn(list_all, bin = "Time_bin", tax = "Species")

tsplot(stages_upd, shading="stage", boxes=c("short", "series"), xlim=19:29, ylab="Richness (diversity)", ylim=c(0,50), labels.args = list(cex=0.7), boxes.col = c("seriesCol", "systemCol"))
lines(stages$mid[27:42], actino_div$divRT[27:42], col="maroon3", lwd = 3)
lines(stages$mid[27:42], all_div$divRT[27:42], col="black", lwd = 2, lty = 2)


#############################################################################################################
########################################### ACTINOPTERYGIANS ################################################
#############################################################################################################

########################################## Data import ####################################################

# TPS file selection #
actino <- readland.tps("Modularity-actino-curves-R.TPS",specID="imageID",negNA = TRUE,readcurves = TRUE,warnmsg = TRUE)
dim(actino)

name_actino <- dimnames(actino)[[3]]
name_actino

# Excel file with the list of species and their ages
Period_actino <- read_excel(file.choose(), 1) #Open List-species-modularity.xlsx
Period_actino

Period_actino<- Period_actino %>%
  mutate_if(is.character, as.factor)

# Convert curves into semi-landmarks
matrice_actino <- rbind(define.sliders(24:53), define.sliders(54:93), define.sliders(94:123), define.sliders(124:143), define.sliders(144:163), define.sliders(164:173))

########################################## GPA and PCA ####################################################

# Procrustes superimposition #
data.super_actino <- gpagen(actino, curves = matrice_actino, ProcD = FALSE)
attributes(data.super_actino)

plot(data.super_actino) 

# Principal component analyses #
pca_actino <- gm.prcomp(data.super_actino$coords)
pca_actino

plot_actino <- plot(pca_actino, axis1 = 1, axis2 = 2)
text(pca_actino[["x"]][,1], pca_actino[["x"]][,2], labels = name_actino) # PCA 1 vs 2

plot_PC2_actino <- plot(pca_actino, axis1=2, axis2=3)
text(pca_actino[["x"]][,2], pca_actino[["x"]][,3], labels = name_actino) # PCA 2 vs 3

var_expl_actino <- (pca_actino$sdev^2) / sum(pca_actino$sdev^2) * 100  

# Plot
plot(var_expl_actino, type = "b", pch = 19, col = "steelblue",
     xlab = "Principal component",
     ylab = "Explained variance (%)",
     main = "Scree plot PC (Procrustes PCA)")

# threshold 5%
abline(h = 5, col = "red", lty = 2) 

# Saving PC scores #

PC.scores_actino <- pca_actino$x 
as.data.frame(PC.scores_actino) # Save PC scores as a data frame object

write.csv(PC.scores_actino,"PC.scores_actino.csv",row.names=TRUE) # Save PC scores as a csv file

##################################### Graphical representations ############################################

########### PCA ###########

#PC1 vs PC2 -- color epoch
ggplot(as.data.frame(PC.scores_actino), aes(x=PC.scores_actino[,1], y=PC.scores_actino[,2], label = name_actino, fontface = "italic")) +
  labs(fill="Epoque")+
  coord_fixed(ratio = 1) +
  geom_point(aes(fill = Period_actino$Epoque), color = "black", size = 8, shape = 21, stroke = 0.10)  +
  scale_fill_manual(values = cols_epoch)+
  lims(x=c(-0.4,0.3), y = c(-0.3,0.2)) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 15, color="black", margin = margin(t = 5, r = 0, b = 0, l = 0)),
        axis.text.y = element_text(size = 15, color="black", margin = margin(t = 0, r = 5, b = 0, l = 0)), 
        axis.title.x = element_text(size = 15, margin = margin(t = 15, r = 0, b = 0, l = 0)), 
        axis.title.y = element_text(size = 15, margin = margin(t = 0, r = 15, b = 0, l = 0))) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position = "none") +
  labs(x = "PC1 = 41.17 %", y = "PC2 = 14.54 %" ) 

#PC2 vs PC3 -- color epoch
ggplot(as.data.frame(PC.scores_actino), aes(x=PC.scores_actino[,2], y=PC.scores_actino[,3], label = name_actino, fontface = "italic")) +
  labs(fill="Epoque") +
  coord_fixed(ratio = 1) +
  geom_point(aes(fill = Period_actino$Epoque), color = "black", size = 8, shape = 21, stroke = 0.10)  +
  scale_fill_manual(values = cols_epoch)+
  lims(x=c(-0.4,0.3), y = c(-0.3,0.2)) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 15, color="black", margin = margin(t = 5, r = 0, b = 0, l = 0)),
        axis.text.y = element_text(size = 15, color="black", margin = margin(t = 0, r = 5, b = 0, l = 0)), 
        axis.title.x = element_text(size = 15, margin = margin(t = 15, r = 0, b = 0, l = 0)), 
        axis.title.y = element_text(size = 15, margin = margin(t = 0, r = 15, b = 0, l = 0))) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position = "none") +
  labs(x = "PC2 = 14.54 %", y = "PC3 = 10.30 %" )

################################################################################
########################## Warp Grids for each PC ##############################
################################################################################

# Use this to find which specimen is closest to the mean shape:
actino <- findMeanSpec(data.super_actino$coords) # turned out to be "Australichthys longidorsalis (2)"

# Estimate the mean shape for a set of aligned specimens
msh_actino <- mshape(data.super_actino$coords)

#Compare the minimum and maximum values to the global consensus:

# Full body 
plotRefToTarget(pca_actino$shapes$shapes.comp1$min, msh_actino) 
plotRefToTarget(msh_actino, pca_actino$shapes$shapes.comp1$max) # PC 1
plotRefToTarget(msh_actino, data.super_actino$coords[,,18], mag = 0.8) # target one specimen

plotRefToTarget(pca_actino$shapes$shapes.comp2$min, msh_actino) 
plotRefToTarget(msh_actino, pca_actino$shapes$shapes.comp2$max) # PC 2

plotRefToTarget(pca_actino$shapes$shapes.comp3$min, msh_actino) 
plotRefToTarget(msh_actino, pca_actino$shapes$shapes.comp3$max) # PC 3


#########################################################################################################
################################## MORPHOLOGICAL DISPARITY ##############################################
#########################################################################################################

################### Calculating convex hulls for the PC1 vs PC2 #######################

# Add classifier variables (group, age, habitats) by hand to .csv file
# loading .csv file with PC scores and classifiers:
pca.class <- read.csv(file.choose()) #Open PC.scores_actino.csv

# for the epochs
CHull_epoch <- convex.hulls(data = pca.class, name.x = "Comp1", name.y = "Comp2", name.fill = "Age")

CHull_epoch.table <- CHull_epoch$table
CHull_epoch$surface_area

ggplot(pca.class, aes(x = Comp1,y = Comp2, fill = Epoch, shape = Epoch)) +
  labs(fill="Epoch") +
  coord_fixed(ratio = 1) +
  geom_point(aes(fill = Epoch), shape = 21, size = 3, stroke = 0.10) + 
  scale_fill_manual(values = cols_epoch) +
  scale_color_manual(values= cols_age)+
  lims(x=c(-0.5,0.3), y = c(-0.3,0.2)) +
  theme_bw() +
  theme(axis.text.x = element_text(size = 15, color="black", margin = margin(t = 5, r = 0, b = 0, l = 0)),
        axis.text.y = element_text(size = 15, color="black", margin = margin(t = 0, r = 5, b = 0, l = 0)), 
        axis.title.x = element_text(size = 15, margin = margin(t = 15, r = 0, b = 0, l = 0)), 
        axis.title.y = element_text(size = 15, margin = margin(t = 0, r = 15, b = 0, l = 0))) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), legend.position = "none") +
  labs(x = "PC1 =  %", y = "PC2 =  %" ) +
  geom_polygon(data = CHull_epoch.table, aes(x = X, y = Y), alpha = 0.5)

# Weightened area
var_explained <- (pca_actino$sdev)^2 / sum(pca_actino$sdev^2)
var_explained # Explained variance
var_explained <- as.data.frame(var_explained)

# Explained variance for two axes - Simple additive weighting
saw_12 <- (sum(var_explained$var_explained[1:2]))/2
saw_13 <- (sum(var_explained$var_explained[1],var_explained$var_explained[3]))/2
saw_14 <- (sum(var_explained$var_explained[1],var_explained$var_explained[4]))/2

saw_23 <- (sum(var_explained$var_explained[2],var_explained$var_explained[3]))/2
saw_24 <- (sum(var_explained$var_explained[2],var_explained$var_explained[4]))/2

saw_34 <- (sum(var_explained$var_explained[3],var_explained$var_explained[4]))/2

# Explained variance for two axes - Weighted sum of pairwise area
wspa_12 <- var_explained$var_explained[1]*var_explained$var_explained[2]
wspa_13 <- var_explained$var_explained[1]*var_explained$var_explained[3]
wspa_14 <- var_explained$var_explained[1]*var_explained$var_explained[4]

wspa_23 <- var_explained$var_explained[2]*var_explained$var_explained[3]
wspa_24 <- var_explained$var_explained[2]*var_explained$var_explained[4]

wspa_34 <- var_explained$var_explained[3]*var_explained$var_explained[4]


# Create data frame with the PCs pairs weight
pc_pairs <- c("PC1 vs PC2", "PC1 vs PC3", "PC1 vs PC4", "PC2 vs PC3", "PC2 vs PC4", "PC3 vs PC4")

SAW <- c(saw_12, saw_13, saw_14, saw_23, saw_24, saw_34)
WSPA <- c(wspa_12, wspa_13, wspa_14, wspa_23, wspa_24, wspa_34)

weight <- data.frame(pc_pairs, SAW, WSPA)

print(weight)

################################# Morphological disparity analyses ###########################################

gdf_epoch <- geomorph.data.frame(data.super_actino, species = Period_actino$Species, Time = Period_actino$Epoque) #gdf for the epochs

gdf_age <- geomorph.data.frame(data.super_actino, species = Period_actino$Species, Time = Period_actino$Age) #gdf for the ages

# Sum of Procrustes variances : Epoch ######################

SOV_mean_epoch <- morphol.disparity(coords ~ 1, groups= ~ Time, partial = TRUE, data = gdf_epoch, iter = 999, print.progress = FALSE) #calculate disparity of the time bins and comparing it to the grand mean
summary(SOV_mean_epoch)

SOV_epoch <- morphol.disparity(coords~Time,groups=~Time, data = gdf_epoch, iter = 999) # calculate the disparity within each bin, and compare that to the disparity within other bins. This tells me which time bin is most/least disparate
summary(SOV_epoch)

# Contribution of each time bin : Pie chart

PPV.epoch <- c("0.09932564", "0.12643235", "0.58674169", "0.18750031") # copy the SOV_mean_age results
Epoch <- c("Middle Devonian", "Upper Devonian", "Mississippian", "Pennsylvanian")
PPV.epoch <- as.numeric(as.character(PPV.epoch))
Epoch <- as.factor(as.character(Epoch))

DF_PPV.epoch <- data.frame(Epoch = Epoch, PPV = PPV.epoch)
DF_PPV.epoch # Create data frame Epoch x Proportion of variance

level_order <- factor(DF_PPV.epoch$Epoch, level = c("Middle Devonian", "Upper Devonian", "Mississippian", "Pennsylvanian"))

# Compute percentages
DF_PPV.epoch$fraction = DF_PPV.epoch$PPV / sum(DF_PPV.epoch$PPV)

# Compute the cumulative percentages (top of each rectangle)
DF_PPV.epoch$ymax = cumsum(DF_PPV.epoch$fraction)

# Compute the bottom of each rectangle
DF_PPV.epoch$ymin = c(0, head(DF_PPV.epoch$ymax, n=-1))

DF_PPV.epoch$labelPosition <- (DF_PPV.epoch$ymax + DF_PPV.epoch$ymin) / 2

# Compute a good label
DF_PPV.epoch$label <- paste0(DF_PPV.epoch$PPV)

# Make the plot
ggplot(DF_PPV.epoch, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Epoch)) +
  geom_rect() + 
  coord_polar(theta="y") +
  scale_fill_manual(values = cols_epoch) +
  xlim(c(2, 4)) +
  geom_label( x=3.5, aes(y=labelPosition, label=label, size=6)) +
  theme_void() +
  theme(legend.position = "none") #donut chart

ggplot(DF_PPV.epoch, aes(x="", y=PPV, fill=Epoch)) +
  geom_bar(stat="identity", width=1) +
  coord_polar("y", start=0) +
  scale_fill_manual(values = cols_epoch) +
  theme_void() #Pie chart

# Sum of Procrustes variances : age ######################

SOV_mean_age <- morphol.disparity(coords ~ 1, groups= ~ Time, partial = TRUE, data = gdf_age, iter = 999, print.progress = FALSE) #calculate disparity of the time bins and comparing it to the grand mean
summary(SOV_mean_age)

SOV_age <- morphol.disparity(coords~Time,groups=~Time, data = gdf_age, iter = 999) # calculate the disparity within each bin, and compare that to the disparity within other bins. This tells me which time bin is most/least disparate
summary(SOV_age)

# Graphical representation #

cols_age <- c("Eifelian" = "#F1D576", "Givetian" = "#F1E185", "Frasnian" = "#F2EDAD", "Famennian" = "#F2EDB3" , "Tournaisian" = "#8CB06C", "Viséan"= "#A6B96C", "Serpukhovian" = "#BFC26B", "Bashkirian" = "#99C2B5", "Kasimovian" = "#BFD0C5", "Moscovian" = "#B3CBB9", "Gzhelian" = "#CCD4C7") #color codes following the international chronostratigraphic chart 

# figure of the variation of the disparity through time
SoV.age <- c("0.000000000", "0.014331073", "0.014667188", "0.021250017", "0.034052496", "0.049724769", "0.025084393", "0.008310407", "0.016236561", "0.022069976", "0.026335616") # copy the SOV_age results
Age <- c("Eifelian", "Givetian", "Frasnian", "Famennian","Tournaisian", "Viséan", "Serpukhovian", "Bashkirian", "Moscovian", "Kasimovian", "Gzhelian")
SoV.age <- as.numeric(as.character(SoV.age))
Age <- as.factor(as.character(Age))

DF_SoV.age <- data.frame(Age = Age, SoV = SoV.age)
DF_SoV.age # Create data frame Age x SoV

level_order <- factor(DF_SoV.age$Age, level = c("Eifelian", "Givetian", "Frasnian", "Famennian","Tournaisian", "Viséan", "Serpukhovian", "Bashkirian", "Moscovian", "Kasimovian", "Gzhelian"))

ggplot(DF_SoV.age, aes(x=level_order, y=SoV.age, group = 1)) +
  geom_line(color = "black", linewidth=1) +
  geom_point(color = cols_age, size=5)+
  scale_y_continuous(labels = label_number(accuracy = 0.001),limits = c(0,0.05))+
  xlab("Age") +
  ylab("Procrustes variance")  +
  theme_bw()+
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), axis.line = element_line(colour = "black")) +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_text(color="black", size=20),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(angle = 90, hjust=0.5, size = 14))

# Contribution of each time bin : Pie chart

PPV.age <- c("0.04173310", "0.05759254", "0.07850273", "0.04792962", "0.12851033", "0.35127215", "0.10695921", "0.01566851", "0.10072748", "0.03703650", "0.03406782") # copy the SOV_mean_age results
Age <- c("Eifelian", "Givetian", "Frasnian", "Famennian","Tournaisian", "Viséan", "Serpukhovian", "Bashkirian", "Moscovian", "Kasimovian", "Gzhelian")
PPV.age <- as.numeric(as.character(PPV.age))
Age <- as.factor(as.character(Age))

DF_PPV.age <- data.frame(Age = Age, PPV = PPV.age)
DF_PPV.age # Create data frame Age x Proportion of variance

level_order <- factor(DF_PPV.age$Age, level = c("Eifelian", "Givetian", "Frasnian", "Famennian","Tournaisian", "Viséan", "Serpukhovian", "Bashkirian", "Moscovian", "Kasimovian", "Gzhelian"))

# Compute percentages
DF_PPV.age$fraction = DF_PPV.age$PPV / sum(DF_PPV.age$PPV)

# Compute the cumulative percentages (top of each rectangle)
DF_PPV.age$ymax = cumsum(DF_PPV.age$fraction)

# Compute the bottom of each rectangle
DF_PPV.age$ymin = c(0, head(DF_PPV.age$ymax, n=-1))

DF_PPV.age$labelPosition <- (DF_PPV.age$ymax + DF_PPV.age$ymin) / 2

# Compute a good label
DF_PPV.age$label <- paste0(DF_PPV.age$PPV)

# Make the plot
ggplot(DF_PPV.age, aes(ymax=ymax, ymin=ymin, xmax=4, xmin=3, fill=Age)) +
  geom_rect() + 
  coord_polar(theta="y") +
  scale_fill_manual(values = cols_age) +
  xlim(c(2, 4)) +
  geom_label( x=3.5, aes(y=labelPosition, label=label, size=6)) +
  theme_void() +
  theme(legend.position = "none") #donut chart

ggplot(DF_PPV.age, aes(x="", y=PPV, fill=Age)) +
  geom_bar(stat="identity", width=1) +
  coord_polar("y", start=0) +
  scale_fill_manual(values = cols_age) +
  theme_void() #Pie chart


###########################################################################################################
########################################### MODULARITY TESTS ##############################################
###########################################################################################################

########################################### Allometry #####################################################

# Regression shape variation (Procrustes coordinates) and size (centroides) #

gdf_reg_actino <- geomorph.data.frame(data.super_actino, size = data.super_actino$Csize)

Shape_size_reg_actino <- procD.lm(coords~Csize, data = gdf_reg_actino, iter = 999, turbo = TRUE)
summary(Shape_size_reg_actino)
plot(Shape_size_reg_actino, type = "regression", reg.type = "RegScore", predictor = gdf_reg_actino$Csize)


Shape_poly_reg <- procD.lm(coords ~ Csize + I(Csize^2), data = gdf_reg_actino) # test Allometry linear or not
summary(Shape_poly_reg) # Linear allometry


residuals_actino <- resid(Shape_size_reg_actino) #size-free data
species_names <- rownames(residuals_actino)
species_names <- gsub(" ", "_", species_names)

# Restructure the matrix to get 3d array
residuals_actino_3d <- Shape_size_reg_actino$residuals
n_specimens <- dim(residuals_actino_3d)[1]  # 56
n_coords <- dim(residuals_actino_3d)[2]     # 346
n_landmarks <- 173
n_dimensions <- 2

# Transform into 3D array (landmarks, dimensions, specimens)
residuals_array_actino <- array(NA, dim = c(n_landmarks, n_dimensions, n_specimens))

for(i in 1:n_specimens){
  # Extract row i
  vec <- residuals_actino_3d[i, ]
  
  # Reshape into matrix landmarks x dimensions (173 x 2)
  mat <- matrix(vec, ncol = n_dimensions, byrow = TRUE)
  
  # Store into 3d array
  residuals_array_actino[,,i] <- mat
}

# Check new dimensions
dim(residuals_array_actino) 


Data.2darray <- two.d.array(residuals_array_actino)
rownames(Data.2darray) <- species_names
Data.2darray

################################### Modularity test : CR coefficient ######################################

# Hypothesis 1 : 3 modules -> jaw (A), cheek (B), eye (C) #

partition1.gp_actino <- c("B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","C","C","C","C","C","C","C","C","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","C","C","C","C","C","C","C","C","C","C")
length(partition1.gp_actino)

Results.hyp1_actino <- modularity.test(residuals_array_actino, partition1.gp_actino, CI = TRUE, iter = 999)
Results.hyp1_actino

# Hypothesis 2 : 2 modules -> jaw + cheek (A), eye (B)#

partition2.gp_actino <- c("A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B")
length(partition2.gp_actino)

Results.hyp2_actino <- modularity.test(residuals_array_actino, partition2.gp_actino, CI = TRUE, iter = 999)
Results.hyp2_actino

# Hypothesis 3 : 2 modules -> jaw (A), cheek + eye (B)#

partition3.gp_actino <- c("B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B")
length(partition3.gp_actino)

Results.hyp3_actino <- modularity.test(residuals_array_actino, partition3.gp_actino, CI = TRUE, iter = 999)
Results.hyp3_actino

# Hypothesis 4 : 2 modules -> jaw + eye (A), cheek (B)#

partition4.gp_actino <- c(
  "B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A")
length(partition4.gp_actino)

Results.hyp4_actino <- modularity.test(residuals_array_actino, partition4.gp_actino, CI = TRUE, iter = 999)
Results.hyp4_actino


CR_comp <- compare.CR(Results.hyp1_actino, Results.hyp2_actino, Results.hyp3_actino, Results.hyp4_actino, CR.null = TRUE) 
CR_comp

############## Phylo modularity

tree_names <- tree$tip.label
intersect <- intersect(tree_names,species_names) #common species to tree and data

# filter data 

coords_subset <- actino[,,c(3,4,6,7,8,9,10,11,14,15,16,19,20,23,24,25,27,28,29,30,32,34,37,38,39,40,41,42,44,47,51,52,55)]
coords_subset
dim(coords_subset)

matrice_subset <- rbind(define.sliders(24:53), define.sliders(54:93), define.sliders(94:123), define.sliders(124:143), define.sliders(144:163), define.sliders(164:173))

########################################## GPA and PCA ####################################################

# Procrustes superimposition #
data.super_subset <- gpagen(coords_subset, curves = matrice_subset, ProcD = FALSE)
attributes(data.super_subset)

plot(data.super_subset) 

###################################### Allometry ######################################################

gdf_reg_subset <- geomorph.data.frame(data.super_subset, size = data.super_subset$Csize)

Shape_size_reg_subset <- procD.lm(coords~Csize, data = gdf_reg_subset, iter = 999, turbo = TRUE)
summary(Shape_size_reg_subset)
plot(Shape_size_reg_subset, type = "regression", reg.type = "RegScore", predictor = gdf_reg_subset$Csize)


Shape_poly_reg <- procD.lm(coords ~ Csize + I(Csize^2), data = gdf_reg_subset) # test Allometry linear or not
summary(Shape_poly_reg) # Linear allometry


residuals_subset <- resid(Shape_size_reg_subset) #size-free data
species_names_subset <- rownames(residuals_subset)
species_names_subset <- gsub(" ", "_", species_names_subset)

# Restructure the matrix to get 3d array
residuals_subset_3d <- Shape_size_reg_subset$residuals
n_specimens <- dim(residuals_subset_3d)[1]  # 33
n_coords <- dim(residuals_subset_3d)[2]     # 346
n_landmarks <- 173
n_dimensions <- 2

# Transform into 3D array (landmarks, dimensions, specimens)
residuals_array_subset <- array(NA, dim = c(n_landmarks, n_dimensions, n_specimens))

for(i in 1:n_specimens){
  # Extract row i
  vec <- residuals_subset_3d[i, ]
  
  # Reshape into matrix landmarks x dimensions (173 x 2)
  mat <- matrix(vec, ncol = n_dimensions, byrow = TRUE)
  
  # Store into 3d array
  residuals_array_subset[,,i] <- mat
}

# Check new dimensions
dim(residuals_array_subset) 


Data.2darray_subset <- two.d.array(residuals_array_subset)
rownames(Data.2darray_subset) <- species_names_subset
Data.2darray_subset

dimnames(residuals_array_subset)[[3]] <- species_names_subset # put names of species back
dimnames(residuals_array_subset)[[3]]
residuals_array_subset

# prune the tree

uniques <- setdiff(tree_names, species_names_subset) # species unique to the tree
sp_prune <- as.vector(uniques)
tree_mod <- drop.tip(tree, sp_prune) # tree with the same species than the data

plot(tree_mod)

tree_mod$edge.length <- rep(1, nrow(tree_mod$edge)) #every branch length = 1

###################### Modularity test

# Hypothesis 1 : 3 modules -> jaw (A), cheek (B), eye (C) #

partition1.gp_actino <- c("B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","C","C","C","C","C","C","C","C","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","C","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","C","C","C","C","C","C","C","C","C","C")
length(partition1.gp_actino)

hyp1_phylo <- phylo.modularity(residuals_array_subset, partition1.gp_actino, phy = tree_mod, CI = TRUE, iter = 999)
hyp1_phylo

hyp1_subset <- modularity.test(residuals_array_subset, partition1.gp_actino, CI = TRUE, iter = 999)
hyp1_subset

# Hypothesis 2 : 2 modules -> jaw + cheek (A), eye (B)#

partition2.gp_actino <- c("A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B")
length(partition2.gp_actino)

hyp2_phylo <- phylo.modularity(residuals_array_subset, partition2.gp_actino, phy= tree_mod, CI = TRUE, iter = 999)
hyp2_phylo

hyp2_subset <- modularity.test(residuals_array_subset, partition2.gp_actino, CI = TRUE, iter = 999)
hyp2_subset

# Hypothesis 3 : 2 modules -> jaw (A), cheek + eye (B)#

partition3.gp_actino <- c("B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B")
length(partition3.gp_actino)

hyp3_phylo <- phylo.modularity(residuals_array_subset, partition3.gp_actino, phy= tree_mod, CI = TRUE, iter = 999)
hyp3_phylo

hyp3_subset <- modularity.test(residuals_array_subset, partition3.gp_actino, CI = TRUE, iter = 999)
hyp3_subset

# Hypothesis 4 : 2 modules -> jaw + eye (A), cheek (B)#

partition4.gp_actino <- c(
  "B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","A","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","B","A","A","A","A","A","A","A","A","A","A")
length(partition4.gp_actino)

hyp4_phylo <- phylo.modularity(residuals_array_subset, partition4.gp_actino, phy= tree_mod, CI = TRUE, iter = 999)
hyp4_phylo

hyp4_subset <- modularity.test(residuals_array_subset, partition4.gp_actino, CI = TRUE, iter = 999)
hyp4_subset

# Comparison of the alternative CR hypotheses : (Zcr) Adams and Collyer 2019#

CR_comp_phylosubset <- compare.CR(hyp1_phylo, hyp2_phylo, hyp3_phylo, hyp4_phylo, CR.null = TRUE) # comparison of the CR with phylo signal
CR_comp_phylosubset

plot(CR_comp_phylosubset$sample.z)
summary(CR_comp_phylosubset)

d=data.frame(
  x = c("Hyp nulle","Hyp 1","Hyp 2","Hyp 3","Hyp 4"),
  y = c(0.000000,-14.51823,-12.44111,-12.92840,-12.18203)
)

qplot(d$x,d$y) +
  xlab("Alternative hypotheses") + 
  ylab(expression(paste("Z"[CR]))) 

CR_comp_subset <- compare.CR(hyp1_subset, hyp2_subset, hyp3_subset, hyp4_subset, CR.null = TRUE) # comparison of the CR with no phylo signal
CR_comp_subset

plot(CR_comp_subset$sample.z)
summary(CR_comp_subset)

d=data.frame(
  x = c("Hyp nulle","Hyp 1","Hyp 2","Hyp 3","Hyp 4"),
  y = c(0.000000,-18.46591,-16.60528,-14.49424,-12.98512)
)

qplot(d$x,d$y) +
  xlab("Alternative hypotheses") + 
  ylab(expression(paste("Z"[CR]))) 

# Morphological integration test ########################################

# Hypothesis 1 : 3 modules -> jaw (A), cheek (B), eye (C) #

integr_subset1 <- integration.test(residuals_array_subset, partition.gp = partition1.gp_actino, iter = 999)
integr_subset1

integr_phy1 <- phylo.integration(residuals_array_subset, partition.gp = partition1.gp_actino, phy=tree_mod, iter = 999)
integr_phy1

# Hypothesis 2 : 2 modules -> jaw + cheek (A), eye (B)#

integr_subset2 <- integration.test(residuals_array_subset, partition.gp = partition2.gp_actino, iter = 999)
integr_subset2

integr_phy2 <- phylo.integration(residuals_array_subset, partition.gp = partition2.gp_actino, phy=tree_mod, iter = 999)
integr_phy2

# Hypothesis 3 : 2 modules -> jaw (A), cheek + eye (B)#

integr_subset3 <- integration.test(residuals_array_subset, partition.gp = partition3.gp_actino, iter = 999)
integr_subset3

integr_phy3 <- phylo.integration(residuals_array_subset, partition.gp = partition3.gp_actino, phy=tree_mod, iter = 999)
integr_phy3

# Hypothesis 4 : 2 modules -> jaw + eye (A), cheek (B)#

integr_subset4 <- integration.test(residuals_array_subset, partition.gp = partition4.gp_actino, iter = 999)
integr_subset4

integr_phy4 <- phylo.integration(residuals_array_subset, partition.gp = partition4.gp_actino, phy=tree_mod, iter = 999)
integr_phy4



# 2B-PLS #

# landmarks index
A_idx <- which(partition1.gp_actino == "A")
B_idx <- which(partition1.gp_actino == "B")
C_idx <- which(partition1.gp_actino == "C")

# coordinates for each modules
A <- residuals_array_actino[A_idx, , ]
B <- residuals_array_actino[B_idx, , ]
C <- residuals_array_actino[C_idx, , ]

# for PLS test
modA <- partition1.gp_actino == "A" # jaw
modB <- partition1.gp_actino == "B" # cheek
modC <- partition1.gp_actino == "C" # eye

# pls2B function and integration.test function#

# jaw vs cheek
pls_AB <- integration.test(
  residuals_array_actino[modA, , ],
  residuals_array_actino[modB, , ],
  iter = 999
)
summary(pls_AB)
plot(pls_AB)

pls1 <- pls2B(A, B, same.config=TRUE,rounds=50,mc.cores=2)
pls1

# jaw vs eye
pls_AC <- integration.test(
  residuals_array_actino[modA, , ],
  residuals_array_actino[modC, , ],
  iter = 999
)
summary(pls_AC)
plot(pls_AC)

pls2 <- pls2B(A, C, same.config=TRUE,rounds=50,mc.cores=2)
pls2

# cheek vs eye

pls_BC <- integration.test(
  residuals_array_actino[modB, , ],
  residuals_array_actino[modC, , ],
  iter = 999
)
summary(pls_BC)
plot(pls_BC)

pls3 <- pls2B(B, C, same.config=TRUE,rounds=50,mc.cores=2)
pls3










# Graphical modelling ####

# Run doItAllForMantell function (end of script) - Olivier Larouche and Miriam Zelditch 

# Data preparation #

write.table(Data.2darray, file = "Actino_DIAFM", append = FALSE, quote = FALSE, sep = "\t", dec = ".", row.names = FALSE, col.names = FALSE)

Results <-doItAllForMantel(file.choose(), file.choose()) #open the DIAFM file first, then the partition-data.txt file
Results

# Correlation matrices ###
# Matrices construction based on Results #

require(ggm)
library(remotes)

install_version("graph", version = "1.30.0")
install_version("ggm", version = "2.5.2")

T_not = matrix(c(1.0000000, 0.6203294, 0.6112929,
                 0.6203294 , 1.0000000, 0.6379145,
                 0.6112929, 0.6379145 , 1.0000000),3, 3)

T_Mans = matrix(c(1.00000000, 0.18129893, -0.07996358,
                  0.18129893, 1.00000000, 0.09849398,
                  0.07996358, 0.09849398, 1.00000000), 3, 3)

nam = c("partA", "partB", "partC") #part A = Jaw; part B = cheek; part C = orbit

dimnames(T_not) = list(nam, nam)

dimnames(T_Mans) = list(nam, nam)

# Hypotheses: simultaneous-fit approach #

hyp1_not = fitConGraph(UG( ~ partA + partB + partC), T_not, n = 56)
devhyp1_not = hyp1_not$dev
dfhyp1_not = hyp1_not$df
AIChyp1_not = devhyp1_not - 2 * (dfhyp1_not)
AIChyp1_not # to group different partitions together separate with * ; to separate putative modules use +

# Hypotheses: separate-subsets approach #

hyp1_mans = fitConGraph(UG(~ partA + partB + partC), T_Mans, n = 56)
devhyp1_mans = hyp1_mans$dev
dfhyp1_mans = hyp1_mans$df
AIChyp1_mans = devhyp1_mans - 2 * (dfhyp1_mans)
AIChyp1_mans

# Hypotheses: simultaneous-fit approach #

hyp2_not = fitConGraph(UG( ~ partA * partB + partC), T_not, n = 56)
devhyp2_not = hyp2_not$dev
dfhyp2_not = hyp2_not$df
AIChyp2_not = devhyp2_not - 2 * (dfhyp2_not)
AIChyp2_not # to group different partitions together separate with * ; to separate putative modules use +

# Hypotheses: separate-subsets approach #

hyp2_mans = fitConGraph(UG(~ partA * partB + partC), T_Mans, n = 56)
devhyp2_mans = hyp2_mans$dev
dfhyp2_mans = hyp2_mans$df
AIChyp2_mans = devhyp2_mans - 2 * (dfhyp2_mans)
AIChyp2_mans

# Hypotheses: simultaneous-fit approach #

hyp3_not = fitConGraph(UG( ~ partA + partB * partC), T_not, n = 56)
devhyp3_not = hyp3_not$dev
dfhyp3_not = hyp3_not$df
AIChyp3_not = devhyp3_not - 2 * (dfhyp3_not)
AIChyp3_not # to group different partitions together separate with * ; to separate putative modules use +

# Hypotheses: separate-subsets approach #

hyp3_mans = fitConGraph(UG(~ partB + partA * partC), T_Mans, n = 56)
devhyp3_mans = hyp3_mans$dev
dfhyp3_mans = hyp3_mans$df
AIChyp3_mans = devhyp3_mans - 2 * (dfhyp3_mans)
AIChyp3_mans

# Hypotheses: simultaneous-fit approach #

hyp4_not = fitConGraph(UG( ~ partB + partA * partC), T_not, n = 56)
devhyp4_not = hyp4_not$dev
dfhyp4_not = hyp4_not$df
AIChyp4_not = devhyp4_not - 2 * (dfhyp4_not)
AIChyp4_not # to group different partitions together separate with * ; to separate putative modules use +

# Hypotheses: separate-subsets approach #

hyp4_mans = fitConGraph(UG(~ partA + partB * partC), T_Mans, n = 56)
devhyp4_mans = hyp4_mans$dev
dfhyp4_mans = hyp4_mans$df
AIChyp4_mans = devhyp4_mans - 2 * (dfhyp4_mans)
AIChyp4_mans


##################################################################################################
############################## "doItAllForMantell" FUCNTION ######################################
##################################################################################################

#################################################################################################
#Creates a series of functions for the distance-based analysis of modularity. The functions (1) 
#read IMP files into R in the format required for the shapes package, (2) partitions the coordinates 
#into subsets, (3) computes the pairwise Procrustes distances between specimens for each partition, 
#with and without superimposing the partitions after the are created, and (4) calculates the matrix 
#correlations between partitions as well as the P-value for each correlation using a Mantel test. 
#By Adam Rountrey.
#To run, you need a datafile in IMP format (centroid size is optional) and a comma-delimited
#file that lists the landmarks within each partition.  Each partition is in a single row. The first
#column gives the name of the partition (there is no header).   
#To run, enter:
#Results<-doItAllForMantel(file.choose(), file.choose())
#When the first window opens, select your IMP data file; when the second opens, select your
#partition file.
#################################################################################################
importToShapes = function(theFile){
  #read IMP format, sep = "" uses whitespace (a space or multiple spaces)as the delimiter
  imp = read.delim(theFile,header=FALSE, sep = "")
  
  #if the number of columns divided by 2 has a remainder not equal to zero(i.e., there is an odd number of columns) then hasCS equals TRUE
  hasCS = dim(imp)[2] %% 2 != 0
  
  #k = number of coordinates (integer quotient of # of columns divided by two times two)
  k = (dim(imp)[2] %/% 2)*2
  
  #m = number of dimensions
  m = 2
  
  #n = number of individuals
  n = dim(imp)[1]
  
  #cs = centroid sizes
  if(hasCS == TRUE) cs = imp[,dim(imp)[2]]
  if(hasCS == FALSE) cs = NULL
  
  #make a 3-dimensional array to hold the data (this is the format "shapes" takes)
  #the resulting array is arranged: theData[landmarkNumber,dimension(1=x,2=y), individualNumber]
  #centroid size is not included (but could be)
  theData = array(rep(-999,(k*n)), dim = c((k/m),m,n))
  
  #fill the array with data
  #step through individuals
  for(i in 1:n){
    #step through landmarks
    for(j in 1:(k/2)){
      #put in x and y data for landmark j of individual i
      theData[j,,i] = c(imp[i,((j*2)-1)], imp[i,(j*2)])
    }
  }
  
  #make a list to hold all of the data
  res = list()
  res$data = theData
  res$k = k
  res$m = m
  res$n = n
  res$cs = cs
  
  #return the list
  res
}


#############################################################
#Second part of doItAllforMantel. function to separate out partitions, with option to do Procrustes
#not do superimposition (procParts = FALSE) or do superimposition on
#each separate partition (procParts = TRUE)
#"theFile" can be file.choose() and is a comma separated value file
#with the first column as names of partitions.  Points to be included are
#listed in the row with their partition name.  "res" is the data and should
#be output from the "importToShapes function".  The toIMP function (below)
#needs to be loaded before running this.

partition = function(theFile, res,procParts = TRUE){
  
  #This will load the shapes and vegan packages if not already loaded
  require(shapes)
  require(vegan)
  
  #read the partition data from the csv file
  part = read.csv(theFile, head = FALSE)
  
  #make the first column into rownames
  row.names(part) = part[,1]
  part = part[,-1]
  
  #make this a matrix
  part = as.matrix(part)
  
  #create a list to hold the data for all of the partitions
  partRes = list()
  
  #create an array to hold all of the Euclidean distances and fill it with -999s
  distances = array(-999,c(res$n,res$n,(dim(part)[1])))
  
  #if not doing separate Proc superimposition on parts
  if(procParts == FALSE){
    #do Procrustes superimposition on all the points
    pp = procGPA(res$data)
    #put the superimposed data into a holder
    fullData = as.array(pp$rotated)
    fullData = as.array(res$data)
  }	
  
  #if doing separate Proc sup. on parts, take data as it is for now
  if(procParts == TRUE)fullData = as.array(res$data)
  
  #make a plot (blank) that fits the dimensions of the object
  plot(fullData[,,1], type = "n", asp = 1)
  
  #step through each partition
  for(i in 1:(dim(part)[1])){
    #how many points in this partition
    numPoints = length(na.omit(part[i,]))
    
    #make an array to hold the data for this part (in the "shapes" format)
    thePartData = array(rep(-999,((numPoints*2)*res$n)), dim = c(((numPoints*2)/res$m),res$m,res$n))
    
    #get the coordinate data for the points included in this part
    thePartData = fullData[na.omit(part[i,]),,]
    
    #if doing separate Proc sup.
    if(procParts == TRUE){
      #do Proc sup. for the current (i) part
      proPartDat = procGPA(thePartData)
      
      #put the superimposed data for this part in a holder
      partRes[[i]] = proPartDat$rotated
      
      #calculate the Euclidean distances among individuals (for this part) using "dist"
      distances[,,i] = as.matrix(dist(toIMP(partRes[[i]])))
    }
    
    #if not doing separate parts Proc. sup.
    if(procParts == FALSE){
      #put the data for this part back into IMP format (without centroid sizes)
      gg = toIMP(as.array(thePartData))
      
      #calculate the Euclidean distances among individuals (for this part) using "dist"
      distances[,,i] = as.matrix(dist(gg))
    }
    
    #if not doing separate parts Proc. sup., put the data for this part in a holder
    if(procParts == FALSE)partRes[[i]] = thePartData
    
    #plot the points included in this part (this just uses specimen 1)
    points(thePartData[,,1], col = rainbow(dim(part)[1])[i], pch = i)
  }
  
  theMantels = matrix(-999,(dim(distances)[3]),(dim(distances)[3]))
  theMantelp = matrix(-999,(dim(distances)[3]),(dim(distances)[3]))
  for(i in 1:(dim(distances)[3])){
    for(j in 1:(dim(distances)[3])){
      mm = mantel(distances[,,i],distances[,,j])
      theMantels[i,j] = mm$statistic
      theMantelp[i,j] = mm$signif
    }
  }
  
  #create a list for the output	
  outp = list()
  
  #the superimposed coordinate data for all parts.  To get the data for partition 1 you would type
  #"whatever"$parts[[1]]
  outp$parts =partRes
  
  #the pairwise Euclidean distances for all the parts.  To get the matrix for partition 1 you would
  #type "whatever"$distances[,,1]
  outp$distances = distances
  
  #the mantel statistic
  outp$mantels = theMantels
  rownames(outp$mantels) = rownames(part)
  colnames(outp$mantels) = rownames(part)
  
  #the mantel p
  outp$mantelp = theMantelp
  rownames(outp$mantelp) = rownames(part)
  colnames(outp$mantelp) = rownames(part)
  
  #just a variable so you remember whether you did separate part Proc. sup.
  outp$sepProcOnParts = procParts
  
  #return the list
  outp
}


#############################################################
#take data in the "shapes" format and convert it back to IMP (optionally with centroid sizes)
########################################################################

toIMP = function(arDat, cs = NULL){
  
  #make sure it is an array
  dat = as.array(arDat)
  
  #if no centroid sizes make matrix of these dimensions
  if(is.null(cs) == TRUE)mat = matrix(-999,dim(dat)[3],(dim(dat)[1]*2))
  
  #if centroid sizes are included, add an extra column
  if(is.null(cs) == FALSE)mat = matrix(-999,dim(dat)[3],((dim(dat)[1]*2)+1))
  
  #step through the individuals
  for(i in 1:(dim(dat)[3])){
    #step through the xy pairs of coordinates
    for(j in 1:(dim(dat)[1])){
      #put the xy coordinates into the matrix
      mat[i,((j*2)-1):(j*2)] = dat[j,,i]
    }
  }
  
  #if centroid sizes are included, put those in the last column	
  if(is.null(cs) == FALSE)mat[,dim(mat)[2]] = cs
  
  #return the matrix
  mat
}

doItAllForMantel = function(IMPFile, partFile){
  dd = importToShapes(IMPFile)
  ppart = partition(partFile, dd, procPart = TRUE)
  wholePart = partition(partFile, dd, procPart = FALSE)
  theResults = list()
  theResults$notSepManS = wholePart$mantels
  theResults$notSepManP = wholePart$mantelp
  theResults$sepManS = ppart$mantels
  theResults$sepManP = ppart$mantelp
  theResults
}

