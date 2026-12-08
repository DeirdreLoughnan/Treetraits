rm(list=ls())
options(stringsAsFactors = FALSE)

require(dplyr)
library(stringr)
library(plyr)
library(rstan)

# Set working directory:
# Anyone else working with this code should add their info/path here
setwd("~/Documents/github/Treetraits")

#Function for labels:
put.fig.letter <- function(label, location="topleft", x=NULL, y=NULL, 
                           offset=c(0, 0), ...) {
  if(length(label) > 1) {
    warning("length(label) > 1, using label[1]")
  }
  if(is.null(x) | is.null(y)) {
    coords <- switch(location,
                     topleft = c(0.05,0.98),
                     topcenter = c(0.5525,0.98),
                     topright = c(0.985, 0.98),
                     bottomleft = c(0.015, 0.02), 
                     bottomcenter = c(0.5525, 0.02), 
                     bottomright = c(0.985, 0.02),
                     c(0.015, 0.98) )
  } else {
    coords <- c(x,y)
  }
  this.x <- grconvertX(coords[1] + offset[1], from="nfc", to="user")
  this.y <- grconvertY(coords[2] + offset[2], from="nfc", to="user")
  text(labels=label[1], x=this.x, y=this.y, xpd=T, cex = 2, ...)
}

spInfo <- read.csv("analysis/input/species_ring.csv")
pheno <- read.csv("analysis/input/phenoDataWChill.csv")
# trtPheno <- read.csv("input/trtData.csv")
trtPheno <- read.csv("analysis/input/trtPhenoDummy.csv")

# Get the data
# dl <- read.csv("input/dl_allbb.csv")
# 
# temp <- str_split_fixed(dl$trt, "_", 3); head(temp)
# dl$chill<- temp[,1]
# dl$photo <- temp[,2]
# dl$force <- temp[,3]
# 
# dl.chill <- read.csv("input/chilling_values_Hope_Smithers.csv")
# 
# dl.wchill <- merge(dl, dl.chill, by = c("population","chill"))
# dl.wchill$lab3 <- dl.wchill$lab2
# dl.wchill$lab2 <- paste(dl.wchill$species, dl.wchill$population, dl.wchill$rep, sep = "_")
# 
# df <- read.csv("input/df_dxb_prepped_data.csv")
# df.chill <- read.csv("input/chilling_values_shrubern.csv")
# df.wchill <- merge(df, df.chill, by =c("population","chill"))
# df.wchill <- df.wchill[, c("population", "chill","force","photo","lab2", "bb","species", "treatment","Chill_portions","Utah_Model")]
# 
# # mergeing the my data with DF
# pheno <- rbind.fill(dl.wchill, df.wchill)
# pheno$force.n <- pheno$force
# pheno$force.n[pheno$force.n == "HF"] <- "1"
# pheno$force.n[pheno$force.n == "LF"] <- "0"
# pheno$force.n <- as.numeric(pheno$force.n)
# 
# pheno$photo.n <- pheno$photo
# pheno$photo.n[pheno$photo.n == "HP"] <- "1"
# pheno$photo.n[pheno$photo.n == "LP"] <- "0"
# pheno$photo.n <- as.numeric(pheno$photo.n)
# 
# pheno$site.n <- pheno$population
# pheno$site.n[pheno$site.n == "sm"] <- "1"
# pheno$site.n[pheno$site.n == "mp"] <- "2"
# pheno$site.n[pheno$site.n == "HF"] <- "3"
# pheno$site.n[pheno$site.n == "SH"] <- "4"
# pheno$site.n <- as.numeric(pheno$site.n)
# 
# head(pheno)
# #add dummy/ site level effects:
# pheno <- pheno %>%
#   mutate ( site2 = if_else(site.n == 2, 1, 0),
#            site3 = if_else(site.n == 3, 1, 0),
#            site4 = if_else(site.n == 4, 1, 0))
# 
# # standardize the 0/1 and standardize sites? 
# pheno$force.z2 <- (pheno$force.n-mean(pheno$force.n,na.rm=TRUE))/(sd(pheno$force.n,na.rm=TRUE)*2)
# pheno$photo.z2 <- (pheno$photo.n-mean(pheno$photo.n,na.rm=TRUE))/(sd(pheno$photo.n,na.rm=TRUE)*2)
# pheno$chillport.z2 <- (pheno$Chill_portions-mean(pheno$Chill_portions,na.rm=TRUE))/(sd(pheno$Chill_portions,na.rm=TRUE)*2)
# 
# pheno$site2.z2 <- (pheno$site2-mean(pheno$site2,na.rm=TRUE))/(sd(pheno$site2,na.rm=TRUE)*2)
# pheno$site3.z2 <- (pheno$site3-mean(pheno$site3,na.rm=TRUE))/(sd(pheno$site3,na.rm=TRUE)*2)
# pheno$site4.z2 <- (pheno$site4-mean(pheno$site4,na.rm=TRUE))/(sd(pheno$site4,na.rm=TRUE)*2)
# 
# #going to split it into analysis of terminal bb and lateral bb
# # Starting with the terminal buds:
# #pheno.term <- pheno[,c("tbb", "chill.n", "force.n", "photo.n", "site.n", "species", "lab2")]
# pheno.term <- pheno[,c("bb", "force.z2", "photo.z2", "population", "species", "lab2","Utah_Model","Chill_portions","chillport.z2", "site2.z2", "site3.z2","site4.z2")]
# pheno.t <- pheno.term[complete.cases(pheno.term$bb), ] # none,great!
# length(unique(pheno.t$species))
# #pheno.t <- pheno.term[complete.cases(pheno.term$bb), ] # 1780 rows data 
# pheno.t$species <- tolower(pheno.t$species)
# pheno.t$species.fact <- as.numeric(as.factor(pheno.t$species))
# sort(unique(pheno.t$species.fact)) # 47 bc two species occur in both transects
# 
# # Now get the trait data and subset to only include spp we have pheno data for:
# setwd("Treetraits")
# trtData <- read.csv("data/allTrt.csv", stringsAsFactors = FALSE)
# head(trtData)
# 
# phenoSp <- sort(unique(pheno.t$species))
# 
# trtPheno <- trtData[trtData$species %in% phenoSp, ]
# length(unique(trtPheno$species))
# 
# head(trtPheno)
# 
# trtPheno$transect <- trtPheno$site
# trtPheno$transect[trtPheno$transect == "GR"] <- "east"
# trtPheno$transect[trtPheno$transect == "WM"] <- "east"
# trtPheno$transect[trtPheno$transect == "SH"] <- "east"
# trtPheno$transect[trtPheno$transect == "HF"] <- "east"
# 
# trtPheno$transect[trtPheno$transect == "af"] <- "west"
# trtPheno$transect[trtPheno$transect == "kl"] <- "west"
# trtPheno$transect[trtPheno$transect == "sm"] <- "west"
# trtPheno$transect[trtPheno$transect == "mp"] <- "west"

# trtPheno$species.fact <- as.numeric(as.factor(trtPheno$species))
# trtE <- susbet(trtPheno, transect == 1)
# eSpFact <- unique(trtE$species.fact)
# 
# trtW <- susbet(trtPheno, transect == 1)
# wSpFact <- unique(trtW$species.fact)
#####################################################################
# # Comparisons of trees vs shrubs:
shrubs <- tolower( c("VIBLAN","RHAFRA","RHOPRI","SPIALB","VACMYR",
                     "VIBCAS", "AROMEL","ILEMUC", "KALANG", "LONCAN", 
                     "LYOLIG", "alninc","alnvir","amelan", "corsto","loninv", 
                     "menfer","rhoalb", "riblac","rubpar","samrac","shecan","sorsco",
                     "spibet","spipyr","symalb","vacmem","vibedu"))
trees <- tolower(c("ACEPEN", "ACERUB", "ACESAC", "ALNINC", "BETALL", "BETLEN", "BETPAP", "CORCOR", "FAGGRA", "FRANIG", "HAMVIR", "NYSSYL", "POPGRA", "PRUPEN", "QUEALB" , "QUERUB", "QUEVEL", "acegla","betpap", "poptre", "popbal"))

east <- subset(trtPheno, transect == 1)
eastSp <- unique(east$species)

west <- subset(trtPheno, transect == 0)
westSp <- unique(west$species)
#####################################################################

cnMean <- aggregate(trtPheno["C.N"], trtPheno[c("species")], FUN = mean)
htMean <- aggregate(trtPheno["ht"], trtPheno[c("species")], FUN = mean)
ssdMean <- aggregate(trtPheno["ssd"], trtPheno[c("species")], FUN = mean)
dbhMean <- aggregate(trtPheno["dbh"], trtPheno[c("species")], FUN = mean)
lmaMean <- aggregate(trtPheno["lma"], trtPheno[c("species")], FUN = mean)

# Sorted species and study list
specieslist <- sort(unique(trtPheno$species))

# Write a loop to run all the different traits plots:
################################

################################
# Height
load("analysis/output/htContLatHundoLat.Rdata")

ModelFit <- rstan::extract(mdlHt)

muSp <- data.frame(ModelFit$mu_grand_sp)
muSpMean <- colMeans(muSp)

betaForceSp <- data.frame(ModelFit$betaForceSp)
betaForceSpMean <- colMeans(betaForceSp)

quantile2575 <- function(x){
  returnQuanilte <- quantile(x, prob = c(0.25, 0.75))
  return(returnQuanilte)
}

bf_quan <- apply(betaForceSp, 2, quantile2575) 
muSp_quan <- apply(muSp, 2, quantile2575)

bfs <- rbind(betaForceSpMean, bf_quan)
bfs_t <- t(bfs)
bfs_df <- data.frame(bfs_t)
colnames(bfs_df)[colnames(bfs_df) == "X25."] <- "force25"
colnames(bfs_df)[colnames(bfs_df) == "X75."] <- "force75"
bfs_df$species <- specieslist

mg<- rbind(muSpMean, muSp_quan)
mg_t <- t(mg)
mg_df <- data.frame(mg_t)
colnames(mg_df)[colnames(mg_df) == "X25."] <- "trait25"
colnames(mg_df)[colnames(mg_df) == "X75."] <- "trait75"
mg_df$species <- specieslist

muForceSp <- data.frame(ModelFit$muForceSp)
muForceSpMean <- colMeans(muForceSp)
a5 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.25))
a95 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.75))
apoly <- subset(muForceSp, ModelFit.muForceSp > a5 & ModelFit.muForceSp < a95)

betaTraitxForce<- data.frame(ModelFit$betaTraitxForce)
b5 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.25))
b95 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.75))
bpolly <- subset(betaTraitxForce, ModelFit.betaTraitxForce > b5 & ModelFit.betaTraitxForce < b95)
betaTraitxForceMean <- colMeans(betaTraitxForce)

mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
mg_df_tree <- mg_df[mg_df$species %in% trees, ]

bfs_df_shrub <- bfs_df[bfs_df$species %in% shrubs, ]
bfs_df_tree <- bfs_df[bfs_df$species %in% trees, ]

# # Add coloured ones for the two species:"Corylus_avellana" = 11, "Acer_pseudoplatanus" = 2
#col.sp <- c( rgb(149 / 255, 216 / 255, 64 / 255, alpha = 0.9), rgb(72 / 255, 38 / 255, 119 / 255, alpha = 0.8))
# col1.sp <- c( rgb(149 / 255, 216 / 255, 64 / 255, alpha = 0.2), rgb(72 / 255, 38 / 255, 119 / 255, alpha = 0.14))
# col2.sp <- c( rgb(149 / 255, 216 / 255, 64 / 255, alpha = 0.5), rgb(72 / 255, 38 / 255, 119 / 255, alpha = 0.4))

col1.sp <-c( rgb(204 / 255, 105 / 255, 112 / 255, alpha = 0.05))
col2.sp <- c( rgb(212 / 255, 175 / 255,  55/ 255, alpha = 0.05))
col3.sp <-c( rgb(124 / 252, 166 / 255, 0 / 255, alpha = 0.05))
col4.sp <- c( rgb(34 / 255, 166 / 255, 167 / 255, alpha = 0.05))
col5.sp <- c( rgb(141 / 255, 34 / 255, 171 / 255, alpha = 0.05))

pdf("analysis/figures/cuetraitLat_treeShrub.pdf", height = 10, width = 15)
layout(matrix(c(1, 1, 2, 2, 3, 3,
               0, 4, 4, 5, 5, 0),
             nrow = 2, byrow = TRUE))

par(mar = c(5, 6, 4, 2), mgp = c(3.5, 1, 0))
# plot( x= mg_df$muSpMean, y = bfs_df$betaForceSpMean, 
#       type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bfs_df$force25), 10), 
#       ylab = "Species-level forcing slope", xlab = "Height (m)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# mtext(side = 3, text = "Forcing", adj = 0, cex = 2)
# # for(j in 1:length(apoly[,1])){
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# # }
# # # for(j in 1:length(muForceSp[,1])){
# # #   abline(a = muForceSp[j,], b = betaTraitxForceMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muForceSpMean, b=betaTraitxForceMean, col = "black")
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bfs_df_shrub[,"force25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bfs_df_shrub[,"force75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bfs_df_tree[,"force25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bfs_df_tree[,"force75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bfs_df_tree[,"betaForceSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bfs_df_tree[,"betaForceSpMean"],
#   length = 0, col ="#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# 
# text(0.3, 9, "a)", cex = 2)
# 
# # my.label <- paste("a", ".", sep="")
# # put.fig.letter(label=my.label, location= "topleft", font=2)
# #dev.off()
# #------------------------------------------------------------------------------#
# betaChillSp <- data.frame(ModelFit$betaChillSp)
# betaChillSpMean <- colMeans(betaChillSp)
# bc_quan <- apply(betaChillSp, 2, quantile2575)
# 
# bcs <- rbind(betaChillSpMean, bc_quan)
# bcs_t <- t(bcs)
# bcs_df <- data.frame(bcs_t)
# colnames(bcs_df)[colnames(bcs_df) == "X25."] <- "chill25"
# colnames(bcs_df)[colnames(bcs_df) == "X75."] <- "chill75"
# bcs_df$species <- specieslist
# 
# muChillSp <- data.frame(ModelFit$muChillSp)
# muChillSpMean <- colMeans(muChillSp)
# a5 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.25))
# a95 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.75))
# apoly <- subset(muChillSp, ModelFit.muChillSp > a5 & ModelFit.muChillSp < a95)
# 
# betaTraitxChill<- data.frame(ModelFit$betaTraitxChill)
# b5 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.25))
# b95 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.75))
# bpolly <- subset(betaTraitxChill, ModelFit.betaTraitxChill > b5 & ModelFit.betaTraitxChill < b95)
# betaTraitxChillMean <- colMeans(betaTraitxChill)
# 
# mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
# mg_df_tree <- mg_df[mg_df$species %in% trees, ]
# 
# bcs_df_shrub <- bcs_df[bcs_df$species %in% shrubs, ]
# bcs_df_tree <- bcs_df[bcs_df$species %in% trees, ]
# 
# #pdf(paste("figures/chill", files[i], ".pdf", sep = ""))
# #pdf(paste("figures/chill", "lnc", ".pdf", sep = ""), height = 5, width = 5)
# #pdf("figures/cuetraitHundob.pdf", height = 4, width = 5)
# #par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bcs_df$betaChillSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bcs_df$chill25), 10), 
#       ylab = "Species-level chilling slope", xlab = "Height (m)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# mtext(side = 3, text = "Chilling", adj = 0, cex = 2)
# # for(j in 1:length(apoly[,1])){
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# # }
# # # for(j in 1:length(muChillSp[,1])){
# # #   abline(a = muChillSp[j,], b = betaTraitxChillMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muChillSpMean, b=betaTraitxChillMean, col = "black")
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bcs_df_shrub[,"chill25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bcs_df_shrub[,"chill75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bcs_df_shrub$betaChillSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bcs_df_shrub$betaChillSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bcs_df_shrub$chill25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bcs_df_shrub$chill75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# # 
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bcs_df_tree[,"chill25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bcs_df_tree[,"chill75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bcs_df_tree[,"betaChillSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bcs_df_tree[,"betaChillSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bcs_df_tree$betaChillSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bcs_df_tree$chill25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bcs_df_tree$chill75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(0.3, 9, "b)", cex = 2)

#dev.off()
#------------------------------------------------------------------------------#
betaPhotoSp <- data.frame(ModelFit$betaPhotoSp)
betaPhotoSpMean <- colMeans(betaPhotoSp)
bp_quan <- apply(betaPhotoSp, 2, quantile2575)

bps <- rbind(betaPhotoSpMean, bp_quan)
bps_t <- t(bps)
bps_df <- data.frame(bps_t)
colnames(bps_df)[colnames(bps_df) == "X25."] <- "photo25"
colnames(bps_df)[colnames(bps_df) == "X75."] <- "photo75"
bps_df$species <- specieslist

muPhotoSp <- data.frame(ModelFit$muPhotoSp)
muPhotoSpMean <- colMeans(muPhotoSp)
a5 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.25))
a95 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.75))
apoly <- subset(muPhotoSp, ModelFit.muPhotoSp > a5 & ModelFit.muPhotoSp < a95)

betaTraitxPhoto<- data.frame(ModelFit$betaTraitxPhoto)
b5 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.25))
b95 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.75))
bpolly <- subset(betaTraitxPhoto, ModelFit.betaTraitxPhoto > b5 & ModelFit.betaTraitxPhoto < b95)
betaTraitxPhotoMean <- colMeans(betaTraitxPhoto)

bps_df_shrub <- bps_df[bps_df$species %in% shrubs, ]
bps_df_tree <- bps_df[bps_df$species %in% trees, ]

#pdf(paste("figures/photo", files[i], ".pdf", sep = ""))
#pdf(paste("figures/photo", "height", ".pdf", sep = ""), height = 5, width = 5)
#pdf("figures/cuetraitHundoc.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
plot( x= mg_df$muSpMean, y = bps_df$betaPhotoSpMean, type="n", 
      xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
      ylim = c(min(bps_df$photo25), 10),
      ylab = "Specieslevel photoperiod slope", xlab = "Height (m)", 
      cex.lab = 2.25, cex.axis = 2) 

text(0.6, 9, "a)", cex = 3)

# mtext(side = 3, text = "Photoperiod", adj = 0, cex = 2)
# for(j in 1:length(apoly[,1])){
#   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# }
# for(j in 1:length(muPhotoSp[,1])){
#   abline(a = muPhotoSp[j,], b = betaTraitxPhotoMean, col=alpha("#73d2de", 0.085))
# }
# abline(a=muPhotoSpMean, b=betaTraitxPhotoMean, col = "black")

arrows(
  mg_df_shrub[,"muSpMean"], # x mean
  bps_df_shrub[,"photo25"], # y 25
  mg_df_shrub[,"muSpMean"],
  bps_df_shrub[,"photo75"],
  length = 0, col= "#218380", lwd = 2
)

arrows(
  mg_df_shrub[,"trait25"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"], # y 25
  mg_df_shrub[,"trait75"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"],
  length = 0, col = "#218380", lwd = 2
)

abline(lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)

htFit <- lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean)
x_vals <- seq(0, max(mg_df$trait75), length.out = 200)

lowerFit <- lm(bps_df_shrub$photo25 ~ mg_df_shrub$trait25)
upperFit <- lm(bps_df_shrub$photo75 ~ mg_df_shrub$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
        border = NA)

arrows(
  mg_df_tree[,"muSpMean"], # x mean
  bps_df_tree[,"photo25"], # y 25
  mg_df_tree[,"muSpMean"],
  bps_df_tree[,"photo75"],
  length = 0, col= "#8f2d56", lwd = 2
)

arrows(
  mg_df_tree[,"trait25"], # x mean
  bps_df_tree[,"betaPhotoSpMean"], # y 25
  mg_df_tree[,"trait75"], # x mean
  bps_df_tree[,"betaPhotoSpMean"],
  length = 0, col = "#8f2d56", lwd = 2
)

abline(lm(bps_df_tree$betaPhotoSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)

lowerFit <- lm(bps_df_tree$photo25 ~ mg_df_tree$trait25)
upperFit <- lm(bps_df_tree$photo75 ~ mg_df_tree$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
        border = NA)

####################
# DBH
load("analysis/output/dbhContLatHundoLat.Rdata")

ModelFit <- rstan::extract(mdlDBH)

muSp <- data.frame(ModelFit$mu_grand_sp)
muSpMean <- colMeans(muSp)

betaForceSp <- data.frame(ModelFit$betaForceSp)
betaForceSpMean <- colMeans(betaForceSp)

quantile2575 <- function(x){
  returnQuanilte <- quantile(x, prob = c(0.25, 0.75))
  return(returnQuanilte)
}

bf_quan <- apply(betaForceSp, 2, quantile2575) 
mu_quan <- apply(muSp, 2, quantile2575)

bfs <- rbind(betaForceSpMean, bf_quan)
bfs_t <- t(bfs)
bfs_df <- data.frame(bfs_t)
colnames(bfs_df)[colnames(bfs_df) == "X25."] <- "force25"
colnames(bfs_df)[colnames(bfs_df) == "X75."] <- "force75"
bfs_df$species <- specieslist

mg<- rbind(muSpMean, mu_quan)
mg_t <- t(mg)
mg_df <- data.frame(mg_t)
colnames(mg_df)[colnames(mg_df) == "X25."] <- "trait25"
colnames(mg_df)[colnames(mg_df) == "X75."] <- "trait75"
mg_df$species <- specieslist


muForceSp <- data.frame(ModelFit$muForceSp)
muForceSpMean <- colMeans(muForceSp)
a5 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.25))
a95 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.75))
apoly <- subset(muForceSp, ModelFit.muForceSp > a5 & ModelFit.muForceSp < a95)

betaTraitxForce<- data.frame(ModelFit$betaTraitxForce)
b5 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.25))
b95 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.75))
bpolly <- subset(betaTraitxForce, ModelFit.betaTraitxForce > b5 & ModelFit.betaTraitxForce < b95)
betaTraitxForceMean <- colMeans(betaTraitxForce)

mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
mg_df_tree <- mg_df[mg_df$species %in% trees, ]

bfs_df_shrub <- bfs_df[bfs_df$species %in% shrubs, ]
bfs_df_tree <- bfs_df[bfs_df$species %in% trees, ]

#pdf("figures/cuetraitHundog.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bfs_df$betaForceSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bfs_df$force25), 10), ylab = "Species-level forcing slope", 
#       xlab = "Diameter at breast height (cm)",  cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Forcing", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# # }
# # # for(j in 1:length(muForceSp[,1])){
# # #   abline(a = muForceSp[j,], b = betaTraitxForceMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muForceSpMean, b=betaTraitxForceMean, col = "black")
# 
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bfs_df_shrub[,"force25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bfs_df_shrub[,"force75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bfs_df_tree[,"force25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bfs_df_tree[,"force75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bfs_df_tree[,"betaForceSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bfs_df_tree[,"betaForceSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(0, 9, "g)", cex = 2)
# 
# ###############################################################
# betaChillSp <- data.frame(ModelFit$betaChillSp) 
# betaChillSpMean <- colMeans(betaChillSp)
# bc_quan <- apply(betaChillSp, 2, quantile2575)
# 
# bcs <- rbind(betaChillSpMean, bc_quan)
# bcs_t <- t(bcs)
# bcs_df <- data.frame(bcs_t)
# colnames(bcs_df)[colnames(bcs_df) == "X25."] <- "chill25"
# colnames(bcs_df)[colnames(bcs_df) == "X75."] <- "chill75"
# bcs_df$species <- specieslist
# 
# muChillSp <- data.frame(ModelFit$muChillSp)
# muChillSpMean <- colMeans(muChillSp)
# a5 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.25))
# a95 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.75))
# apoly <- subset(muChillSp, ModelFit.muChillSp > a5 & ModelFit.muChillSp < a95)
# 
# betaTraitxChill<- data.frame(ModelFit$betaTraitxChill)
# b5 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.25))
# b95 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.75))
# bpolly <- subset(betaTraitxChill, ModelFit.betaTraitxChill > b5 & ModelFit.betaTraitxChill < b95)
# betaTraitxChillMean <- colMeans(betaTraitxChill)
# 
# mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
# mg_df_tree <- mg_df[mg_df$species %in% trees, ]
# 
# bcs_df_shrub <- bcs_df[bcs_df$species %in% shrubs, ]
# bcs_df_tree <- bcs_df[bcs_df$species %in% trees, ]
# 
# #pdf("figures/cuetraitHundoh.pdf", height = 4, width = 5)
# #par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bcs_df$betaChillSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bcs_df$chill25), 10), 
#       ylab = "Species-level chilling slope", xlab = "Diameter at breast height (cm)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Chilling", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# # }
# # # for(j in 1:length(muChillSp[,1])){
# # #   abline(a = muChillSp[j,], b = betaTraitxChillMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muChillSpMean, b=betaTraitxChillMean, col = "black")
# 
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bcs_df_shrub[,"chill25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bcs_df_shrub[,"chill75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# # 
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bcs_df_tree[,"chill25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bcs_df_tree[,"chill75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bcs_df_tree[,"betaChillSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bcs_df_tree[,"betaChillSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bps_df_tree$chill25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bps_df_tree$chill75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# 
# text(0, 9, "h)", cex = 2)

###############################################################
betaPhotoSp <- data.frame(ModelFit$betaPhotoSp)
betaPhotoSpMean <- colMeans(betaPhotoSp)
bp_quan <- apply(betaPhotoSp, 2, quantile2575)

bps <- rbind(betaPhotoSpMean, bp_quan)
bps_t <- t(bps)
bps_df <- data.frame(bps_t)
colnames(bps_df)[colnames(bps_df) == "X25."] <- "photo25"
colnames(bps_df)[colnames(bps_df) == "X75."] <- "photo75"
bps_df$species <- specieslist

muPhotoSp <- data.frame(ModelFit$muPhotoSp)
muPhotoSpMean <- colMeans(muPhotoSp)
a5 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.25))
a95 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.75))
apoly <- subset(muPhotoSp, ModelFit.muPhotoSp > a5 & ModelFit.muPhotoSp < a95)

betaTraitxPhoto<- data.frame(ModelFit$betaTraitxPhoto)
b5 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.25))
b95 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.75))
bpolly <- subset(betaTraitxPhoto, ModelFit.betaTraitxPhoto > b5 & ModelFit.betaTraitxPhoto < b95)
betaTraitxPhotoMean <- colMeans(betaTraitxPhoto)

bps_df_shrub <- bps_df[bps_df$species %in% shrubs, ]
bps_df_tree <- bps_df[bps_df$species %in% trees, ]

#pdf("figures/cuetraitHundoi.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
plot( x= mg_df$muSpMean, y = bps_df$betaPhotoSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
      ylim = c(min(bps_df$photo25), 10), ylab = "Species-level photoperiod slope", 
      xlab = "Diameter at breast height (cm)", cex.lab = 2.25, cex.axis = 2 ) # blank plot with x range 
# 3 columns, mean, quantile
# min and max defined by quantiles
#mtext(side = 3, text = "Photoperiod", adj = 0, cex = 1.5)  
# for(j in 1:length(apoly[,1])){abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# }

# for(j in 1:length(muPhotoSp[,1])){
#   abline(a = muPhotoSp[j,], b = betaTraitxPhotoMean, col=alpha("#73d2de", 0.085))
# }
# abline(a=muPhotoSpMean, b=betaTraitxPhotoMean, col = "black")


arrows(
  mg_df_shrub[,"muSpMean"], # x mean
  bps_df_shrub[,"photo25"], # y 25
  mg_df_shrub[,"muSpMean"],
  bps_df_shrub[,"photo75"],
  length = 0, col= "#218380", lwd = 2
)

arrows(
  mg_df_shrub[,"trait25"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"], # y 25
  mg_df_shrub[,"trait75"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"],
  length = 0, col = "#218380", lwd = 2
)

abline(lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)

htFit <- lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean)
x_vals <- seq(0, max(mg_df$trait75), length.out = 200)

lowerFit <- lm(bps_df_shrub$photo25 ~ mg_df_shrub$trait25)
upperFit <- lm(bps_df_shrub$photo75 ~ mg_df_shrub$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
        border = NA)

arrows(
  mg_df_tree[,"muSpMean"], # x mean
  bps_df_tree[,"photo25"], # y 25
  mg_df_tree[,"muSpMean"],
  bps_df_tree[,"photo75"],
  length = 0, col= "#8f2d56", lwd = 2
)

arrows(
  mg_df_tree[,"trait25"], # x mean
  bps_df_tree[,"betaPhotoSpMean"], # y 25
  mg_df_tree[,"trait75"], # x mean
  bps_df_tree[,"betaPhotoSpMean"],
  length = 0, col = "#8f2d56", lwd = 2
)

abline(lm(bps_df_tree$betaPhotoSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)

lowerFit <- lm(bps_df_tree$photo25 ~ mg_df_tree$trait25)
upperFit <- lm(bps_df_tree$photo75 ~ mg_df_tree$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
        border = NA)

text(0.55, 9, "b)", cex = 3)

###############################################################
####################
# SSD
load("analysis/output/ssdContLatHundowLat10.Rdata")

ModelFit <- rstan::extract(mdlSSD)

muSp <- data.frame(ModelFit$mu_grand_sp)/10
muSpMean <- colMeans(muSp)

betaForceSp <- data.frame(ModelFit$betaForceSp)
betaForceSpMean <- colMeans(betaForceSp)

quantile2575 <- function(x){
  returnQuanilte <- quantile(x, prob = c(0.25, 0.75))
  return(returnQuanilte)
}

bf_quan <- apply(betaForceSp, 2, quantile2575) 
mu_quan <- apply(muSp, 2, quantile2575)

bfs <- rbind(betaForceSpMean, bf_quan)
bfs_t <- t(bfs)
bfs_df <- data.frame(bfs_t)
colnames(bfs_df)[colnames(bfs_df) == "X25."] <- "force25"
colnames(bfs_df)[colnames(bfs_df) == "X75."] <- "force75"
bfs_df$species <- specieslist

mg<- rbind(muSpMean, mu_quan)
mg_t <- t(mg)
mg_df <- data.frame(mg_t)
colnames(mg_df)[colnames(mg_df) == "X25."] <- "trait25"
colnames(mg_df)[colnames(mg_df) == "X75."] <- "trait75"
mg_df$species <- specieslist

muForceSp <- data.frame(ModelFit$muForceSp)
muForceSpMean <- colMeans(muForceSp)
a5 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.25))
a95 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.75))
apoly <- subset(muForceSp, ModelFit.muForceSp > a5 & ModelFit.muForceSp < a95)

betaTraitxForce<- data.frame(ModelFit$betaTraitxForce)
b5 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.25))
b95 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.75))
bpolly <- subset(betaTraitxForce, ModelFit.betaTraitxForce > b5 & ModelFit.betaTraitxForce < b95)
betaTraitxForceMean <- colMeans(betaTraitxForce)

mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
mg_df_tree <- mg_df[mg_df$species %in% trees, ]

bfs_df_shrub <- bfs_df[bfs_df$species %in% shrubs, ]
bfs_df_tree <- bfs_df[bfs_df$species %in% trees, ]

#pdf("figures/cuetraitHundoj.pdf", height = 4, width = 5)
# par(mgp = c(3.5, 1,0))
# plot( x= mg_df$muSpMean, y = bfs_df$betaForceSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bfs_df$force25), 10), 
#       ylab = "Species-level forcing slope", 
#       xlab = bquote('Wood density'~(g/cm^3)), cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Forcing", adj = 0, cex = 1.5)
# 
# # for(j in 1:length(apoly[,1])){   
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# # }
# # 
# # # for(j in 1:length(muForceSp[,1])){
# # #   abline(a = muForceSp[j,], b = betaTraitxForceMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muForceSpMean, b=betaTraitxForceMean, col = "black")
# 
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bfs_df_shrub[,"force25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bfs_df_shrub[,"force75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bfs_df_tree[,"force25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bfs_df_tree[,"force75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bfs_df_tree[,"betaForceSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bfs_df_tree[,"betaForceSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(0.01, 9, "j)", cex = 2)
# 
# ###############################################################
# betaChillSp <- data.frame(ModelFit$betaChillSp)
# betaChillSpMean <- colMeans(betaChillSp)
# bc_quan <- apply(betaChillSp, 2, quantile2575)
# 
# bcs <- rbind(betaChillSpMean, bc_quan)
# bcs_t <- t(bcs)
# bcs_df <- data.frame(bcs_t)
# colnames(bcs_df)[colnames(bcs_df) == "X25."] <- "chill25"
# colnames(bcs_df)[colnames(bcs_df) == "X75."] <- "chill75"
# bcs_df$species <- specieslist
# 
# muChillSp <- data.frame(ModelFit$muChillSp)
# muChillSpMean <- colMeans(muChillSp)
# a5 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.25))
# a95 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.75))
# apoly <- subset(muChillSp, ModelFit.muChillSp > a5 & ModelFit.muChillSp < a95)
# 
# betaTraitxChill<- data.frame(ModelFit$betaTraitxChill)
# b5 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.25))
# b95 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.75))
# bpolly <- subset(betaTraitxChill, ModelFit.betaTraitxChill > b5 & ModelFit.betaTraitxChill < b95)
# betaTraitxChillMean <- colMeans(betaTraitxChill)
# 
# mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
# mg_df_tree <- mg_df[mg_df$species %in% trees, ]
# 
# bcs_df_shrub <- bcs_df[bcs_df$species %in% shrubs, ]
# bcs_df_tree <- bcs_df[bcs_df$species %in% trees, ]
# 
# #pdf("figures/cuetraitHundok.pdf", height = 4, width = 5)
# #par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bcs_df$betaChillSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
#       ylim = c(min(bcs_df$chill25), 10), 
#       ylab = "Species-level chilling slope", xlab = bquote('Wood density'~(g/cm^3)), cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Chilling", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){   
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# # }
# # 
# # # for(j in 1:length(muChillSp[,1])){
# # #   abline(a = muChillSp[j,], b = betaTraitxChillMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muChillSpMean, b=betaTraitxChillMean, col = "black")
# 
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bcs_df_shrub[,"chill25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bcs_df_shrub[,"chill75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bcs_df_tree[,"chill25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bcs_df_tree[,"chill75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bcs_df_tree[,"betaChillSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bcs_df_tree[,"betaChillSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bps_df_tree$chill25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bps_df_tree$chill75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# # 
# 
# text(0.01, 9, "k)", cex = 2)


###############################################################
betaPhotoSp <- data.frame(ModelFit$betaPhotoSp)
betaPhotoSpMean <- colMeans(betaPhotoSp)
bp_quan <- apply(betaPhotoSp, 2, quantile2575)

bps <- rbind(betaPhotoSpMean, bp_quan)
bps_t <- t(bps)
bps_df <- data.frame(bps_t)
colnames(bps_df)[colnames(bps_df) == "X25."] <- "photo25"
colnames(bps_df)[colnames(bps_df) == "X75."] <- "photo75"
bps_df$species <- specieslist

muPhotoSp <- data.frame(ModelFit$muPhotoSp)
muPhotoSpMean <- colMeans(muPhotoSp)
a5 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.25))
a95 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.75))
apoly <- subset(muPhotoSp, ModelFit.muPhotoSp > a5 & ModelFit.muPhotoSp < a95)

betaTraitxPhoto<- data.frame(ModelFit$betaTraitxPhoto)
b5 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.25))
b95 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.75))
bpolly <- subset(betaTraitxPhoto, ModelFit.betaTraitxPhoto > b5 & ModelFit.betaTraitxPhoto < b95)
betaTraitxPhotoMean <- colMeans(betaTraitxPhoto)

bps_df_shrub <- bps_df[bps_df$species %in% shrubs, ]
bps_df_tree <- bps_df[bps_df$species %in% trees, ]

#pdf("figures/cuetraitHundol.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
plot( x= mg_df$muSpMean, y = bps_df$betaPhotoSpMean, type="n", xlim = c(min(mg_df$trait25), max(mg_df$trait75)), 
      ylim = c(min(bps_df$photo25), 10), ylab = "Species-level photoperiod slope", 
      xlab = bquote('Wood density'~(g/cm^3)), cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# 3 columns, mean, quantile
# min and max defined by quantiles
#mtext(side = 3, text = "Photoperiod", adj = 0, cex = 1.5)
# for(j in 1:length(apoly[,1])){   
#   abline(a = apoly[j,], b = bpolly[j,], col = "#E0E0E0") 
# }
# 
# # for(j in 1:length(muPhotoSp[,1])){
# #   abline(a = muPhotoSp[j,], b = betaTraitxPhotoMean, col=alpha("#73d2de", 0.085))
# # }
# abline(a=muPhotoSpMean, b=betaTraitxPhotoMean, col = "black")
# 

arrows(
  mg_df_shrub[,"muSpMean"], # x mean
  bps_df_shrub[,"photo25"], # y 25
  mg_df_shrub[,"muSpMean"],
  bps_df_shrub[,"photo75"],
  length = 0, col= "#218380", lwd = 2
)

arrows(
  mg_df_shrub[,"trait25"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"], # y 25
  mg_df_shrub[,"trait75"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"],
  length = 0, col = "#218380", lwd = 2
)

abline(lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)

htFit <- lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean)
x_vals <- seq(0, 10, length.out = 200)

lowerFit <- lm(bps_df_shrub$photo25 ~ mg_df_shrub$trait25)
upperFit <- lm(bps_df_shrub$photo75 ~ mg_df_shrub$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
        border = NA)

arrows(
  mg_df_tree[,"muSpMean"], # x mean
  bps_df_tree[,"photo25"], # y 25
  mg_df_tree[,"muSpMean"],
  bps_df_tree[,"photo75"],
  length = 0, col= "#8f2d56", lwd = 2
)

arrows(
  mg_df_tree[,"trait25"], # x mean
  bps_df_tree[,"betaPhotoSpMean"], # y 25
  mg_df_tree[,"trait75"], # x mean
  bps_df_tree[,"betaPhotoSpMean"],
  length = 0, col = "#8f2d56", lwd = 2
)

abline(lm(bps_df_tree$betaPhotoSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)

lowerFit <- lm(bps_df_tree$photo25 ~ mg_df_tree$trait25)
upperFit <- lm(bps_df_tree$photo75 ~ mg_df_tree$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
        border = NA)

text(0.03, 9, "c)", cex = 3)
##########################################
# LMA
load("analysis/output/lmaContLatHundoLat.Rdata")

ModelFit <- rstan::extract(mdlLMA)

muSp <- (data.frame(ModelFit$mu_grand_sp)/100)
muSpMean <- colMeans(muSp)

betaForceSp <- data.frame(ModelFit$betaForceSp)
betaForceSpMean <- colMeans(betaForceSp)

quantile2575 <- function(x){
  returnQuanilte <- quantile(x, prob = c(0.25, 0.75))
  return(returnQuanilte)
}

bf_quan <- apply(betaForceSp, 2, quantile2575) 
mu_quan <- apply(muSp, 2, quantile2575)

bfs <- rbind(betaForceSpMean, bf_quan)
bfs_t <- t(bfs)
bfs_df <- data.frame(bfs_t)
colnames(bfs_df)[colnames(bfs_df) == "X25."] <- "force25"
colnames(bfs_df)[colnames(bfs_df) == "X75."] <- "force75"
bfs_df$species <- specieslist

mg<- rbind(muSpMean, mu_quan)
mg_t <- t(mg)
mg_df <- data.frame(mg_t)
colnames(mg_df)[colnames(mg_df) == "X25."] <- "trait25"
colnames(mg_df)[colnames(mg_df) == "X75."] <- "trait75"
mg_df$species <- specieslist

muForceSp <- data.frame(ModelFit$muForceSp)/100
muForceSpMean <- colMeans(muForceSp)
a5 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.25))
a95 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.75))
apoly <- subset(muForceSp, ModelFit.muForceSp > a5 & ModelFit.muForceSp < a95)

betaTraitxForce<- data.frame(ModelFit$betaTraitxForce)
b5 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.25))
b95 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.75))
bpolly <- subset(betaTraitxForce, ModelFit.betaTraitxForce > b5 & ModelFit.betaTraitxForce < b95)
betaTraitxForceMean <- colMeans(betaTraitxForce)

mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
mg_df_tree <- mg_df[mg_df$species %in% trees, ]

bfs_df_shrub <- bfs_df[bfs_df$species %in% shrubs, ]
bfs_df_tree <- bfs_df[bfs_df$species %in% trees, ]

#pdf("figures/cuetraitHundod.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, 
#       y = bfs_df$betaForceSpMean, type="n", 
#       xlim = c(0.02, max(mg_df$trait75)), 
#       ylim = c(min(bfs_df$force25), 10), 
#       ylab = "Species-level forcing slope", 
#       xlab = bquote('Leaf mass per area '~(g/cm^2)), cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Forcing", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# # }
# # abline(a=muForceSpMean, b=betaTraitxForceMean, col = "black")
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bfs_df_shrub[,"force25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bfs_df_shrub[,"force75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bfs_df_tree[,"force25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bfs_df_tree[,"force75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bfs_df_tree[,"betaForceSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bfs_df_tree[,"betaForceSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(0.02, 9, "d)", cex = 2)
# 
# #dev.off()
# ######################################################
# betaChillSp <- data.frame(ModelFit$betaChillSp)
# betaChillSpMean <- colMeans(betaChillSp)
# bc_quan <- apply(betaChillSp, 2, quantile2575)
# 
# bcs <- rbind(betaChillSpMean, bc_quan)
# bcs_t <- t(bcs)
# bcs_df <- data.frame(bcs_t)
# colnames(bcs_df)[colnames(bcs_df) == "X25."] <- "chill25"
# colnames(bcs_df)[colnames(bcs_df) == "X75."] <- "chill75"
# bcs_df$species <- specieslist
# 
# muChillSp <- data.frame(ModelFit$muChillSp)
# muChillSpMean <- colMeans(muChillSp)
# a5 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.25))
# a95 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.75))
# apoly <- subset(muChillSp, ModelFit.muChillSp > a5 & ModelFit.muChillSp < a95)
# 
# betaTraitxChill<- data.frame(ModelFit$betaTraitxChill)
# b5 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.25))
# b95 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.75))
# bpolly <- subset(betaTraitxChill, ModelFit.betaTraitxChill > b5 & ModelFit.betaTraitxChill < b95)
# betaTraitxChillMean <- colMeans(betaTraitxChill)
# 
# mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
# mg_df_tree <- mg_df[mg_df$species %in% trees, ]
# 
# bcs_df_shrub <- bcs_df[bcs_df$species %in% shrubs, ]
# bcs_df_tree <- bcs_df[bcs_df$species %in% trees, ]
# 
# #pdf("figures/cuetraitHundoe.pdf", height = 4, width = 5)
# #par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, 
#       y = bcs_df$betaChillSpMean, type="n", 
#       xlim = c(0.02, max(mg_df$trait75)), 
#       ylim = c(min(bcs_df$chill25), 10), 
#       ylab = "Species-level chilling slope", xlab = bquote('Leaf mass per area '~(g/cm^2)), cex.lab =2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Chilling", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){
# #   abline(a = apoly[j,], b = bpolly[j,], col = "#E0E0E0")
# # }# for(j in 1:length(muChillSp[,1])){
# # #   abline(a = muChillSp[j,], b = betaTraitxChillMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muChillSpMean, b=betaTraitxChillMean, col = "black")
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bcs_df_shrub[,"chill25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bcs_df_shrub[,"chill75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bcs_df_tree[,"chill25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bcs_df_tree[,"chill75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bcs_df_tree[,"betaChillSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bcs_df_tree[,"betaChillSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bps_df_tree$chill25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bps_df_tree$chill75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# # 
# 
# text(0.02, 9, "e)", cex = 2)

#######################################################################
betaPhotoSp <- data.frame(ModelFit$betaPhotoSp)
betaPhotoSpMean <- colMeans(betaPhotoSp)
bp_quan <- apply(betaPhotoSp, 2, quantile2575)

bps <- rbind(betaPhotoSpMean, bp_quan)
bps_t <- t(bps)
bps_df <- data.frame(bps_t)
colnames(bps_df)[colnames(bps_df) == "X25."] <- "photo25"
colnames(bps_df)[colnames(bps_df) == "X75."] <- "photo75"
bps_df$species <- specieslist

muPhotoSp <- data.frame(ModelFit$muPhotoSp)
muPhotoSpMean <- colMeans(muPhotoSp)
a5 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.25))
a95 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.75))
apoly <- subset(muPhotoSp, ModelFit.muPhotoSp > a5 & ModelFit.muPhotoSp < a95)

betaTraitxPhoto<- data.frame(ModelFit$betaTraitxPhoto)*100
b5 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.25))
b95 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.75))
bpolly <- subset(betaTraitxPhoto, ModelFit.betaTraitxPhoto > b5 & ModelFit.betaTraitxPhoto < b95)
betaTraitxPhotoMean <- colMeans(betaTraitxPhoto)

bps_df_shrub <- bps_df[bps_df$species %in% shrubs, ]
bps_df_tree <- bps_df[bps_df$species %in% trees, ]

#pdf("figures/cuetraitHundof.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
plot( x= mg_df$muSpMean, y = bps_df$betaPhotoSpMean, type="n", xlim = c(0.02, max(mg_df$trait75)), 
      ylim = c(min(bps_df$photo25), 10), ylab = "Species-level photoperiod slope",
      xlab = bquote('Leaf mass per area '~(g/cm^2)),cex.lab = 2.25, cex.axis = 2) # blank plot with x range 

#mtext(side = 3, text = "Photoperiod", adj = 0, cex = 1.5)
# for(j in 1:length(apoly[,1])){
#   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0")
# }
# # for(j in 1:length(muPhotoSp[,1])){
# #   abline(a = muPhotoSp[j,], b = betaTraitxPhotoMean, col=alpha("#73d2de", 0.085))
# # }
# abline(a=muPhotoSpMean, b=betaTraitxPhotoMean, col = "black")

# 3 columns, mean, quantile
# min and max defined by quantiles
arrows(
  mg_df_shrub[,"muSpMean"], # x mean
  bps_df_shrub[,"photo25"], # y 25
  mg_df_shrub[,"muSpMean"],
  bps_df_shrub[,"photo75"],
  length = 0, col= "#218380", lwd = 2
)

arrows(
  mg_df_shrub[,"trait25"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"], # y 25
  mg_df_shrub[,"trait75"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"],
  length = 0, col = "#218380", lwd = 2
)

abline(lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)

htFit <- lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean)
x_vals <- seq(0, 10, length.out = 200)

lowerFit <- lm(bps_df_shrub$photo25 ~ mg_df_shrub$trait25)
upperFit <- lm(bps_df_shrub$photo75 ~ mg_df_shrub$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
        border = NA)


arrows(
  mg_df_tree[,"muSpMean"], # x mean
  bps_df_tree[,"photo25"], # y 25
  mg_df_tree[,"muSpMean"],
  bps_df_tree[,"photo75"],
  length = 0, col= "#8f2d56", lwd = 2
)

arrows(
  mg_df_tree[,"trait25"], # x mean
  bps_df_tree[,"betaPhotoSpMean"], # y 25
  mg_df_tree[,"trait75"], # x mean
  bps_df_tree[,"betaPhotoSpMean"],
  length = 0, col = "#8f2d56", lwd = 2
)

abline(lm(bps_df_tree$betaPhotoSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)

lowerFit <- lm(bps_df_tree$photo25 ~ mg_df_tree$trait25)
upperFit <- lm(bps_df_tree$photo75 ~ mg_df_tree$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
        border = NA)


text(0.0215, 9, "d)", cex = 3)

#########################################################################################################################
# LNC
load("analysis/output/lncContLatHundoLat.Rdata")

ModelFit <- rstan::extract(mdlPerN)

muSp <- data.frame(ModelFit$mu_grand_sp)
muSpMean <- colMeans(muSp)

betaForceSp <- data.frame(ModelFit$betaForceSp)
betaForceSpMean <- colMeans(betaForceSp)

quantile2575 <- function(x){
  returnQuanilte <- quantile(x, prob = c(0.25, 0.75))
  return(returnQuanilte)
}

bf_quan <- apply(betaForceSp, 2, quantile2575) 
mu_quan <- apply(muSp, 2, quantile2575)

bfs <- rbind(betaForceSpMean, bf_quan)
bfs_t <- t(bfs)
bfs_df <- data.frame(bfs_t)
colnames(bfs_df)[colnames(bfs_df) == "X25."] <- "force25"
colnames(bfs_df)[colnames(bfs_df) == "X75."] <- "force75"
bfs_df$species <- specieslist

mg<- rbind(muSpMean, mu_quan)
mg_t <- t(mg)
mg_df <- data.frame(mg_t)
colnames(mg_df)[colnames(mg_df) == "X25."] <- "trait25"
colnames(mg_df)[colnames(mg_df) == "X75."] <- "trait75"
mg_df$species <- specieslist

muForceSp <- data.frame(ModelFit$muForceSp)
muForceSpMean <- colMeans(muForceSp)
a5 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.25))
a95 <- quantile(muForceSp$ModelFit.muForceSp, prob = c(0.75))
apoly <- subset(muForceSp, ModelFit.muForceSp > a5 & ModelFit.muForceSp < a95)

betaTraitxForce<- data.frame(ModelFit$betaTraitxForce)
b5 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.25))
b95 <- quantile(betaTraitxForce$ModelFit.betaTraitxForce, prob = c(0.75))
bpolly <- subset(betaTraitxForce, ModelFit.betaTraitxForce > b5 & ModelFit.betaTraitxForce < b95)
betaTraitxForceMean <- colMeans(betaTraitxForce)

mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
mg_df_tree <- mg_df[mg_df$species %in% trees, ]

bfs_df_shrub <- bfs_df[bfs_df$species %in% shrubs, ]
bfs_df_tree <- bfs_df[bfs_df$species %in% trees, ]

#pdf("figures/cuetraitHundom.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bfs_df$betaForceSpMean, type="n", xlim = c(2, max(mg_df$trait75)), ylim = c(min(bfs_df$force25), 10), 
#       ylab = "Species-level forcing slope", xlab = "Leaf nitrogen content (%)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Forcing", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){   
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# # }
# # 
# # # for(j in 1:length(muForceSp[,1])){
# # #   abline(a = muForceSp[j,], b = betaTraitxForceMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muForceSpMean, b=betaTraitxForceMean, col = "black")
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bfs_df_shrub[,"force25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bfs_df_shrub[,"force75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bfs_df_shrub[,"betaForceSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bfs_df_tree[,"force25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bfs_df_tree[,"force75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bfs_df_tree[,"betaForceSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bfs_df_tree[,"betaForceSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(2, 9, "m)", cex = 2)
# 
# ###############################################################
# betaChillSp <- data.frame(ModelFit$betaChillSp)
# betaChillSpMean <- colMeans(betaChillSp)
# bc_quan <- apply(betaChillSp, 2, quantile2575)
# 
# bcs <- rbind(betaChillSpMean, bc_quan)
# bcs_t <- t(bcs)
# bcs_df <- data.frame(bcs_t)
# colnames(bcs_df)[colnames(bcs_df) == "X25."] <- "chill25"
# colnames(bcs_df)[colnames(bcs_df) == "X75."] <- "chill75"
# bcs_df$species <- specieslist
# 
# muChillSp <- data.frame(ModelFit$muChillSp)
# muChillSpMean <- colMeans(muChillSp)
# a5 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.25))
# a95 <- quantile(muChillSp$ModelFit.muChillSp, prob = c(0.75))
# apoly <- subset(muChillSp, ModelFit.muChillSp > a5 & ModelFit.muChillSp < a95)
# 
# betaTraitxChill<- data.frame(ModelFit$betaTraitxChill)
# b5 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.25))
# b95 <- quantile(betaTraitxChill$ModelFit.betaTraitxChill, prob = c(0.75))
# bpolly <- subset(betaTraitxChill, ModelFit.betaTraitxChill > b5 & ModelFit.betaTraitxChill < b95)
# betaTraitxChillMean <- colMeans(betaTraitxChill)
# 
# mg_df_shrub <- mg_df[mg_df$species %in% shrubs, ]
# mg_df_tree <- mg_df[mg_df$species %in% trees, ]
# 
# bcs_df_shrub <- bcs_df[bcs_df$species %in% shrubs, ]
# bcs_df_tree <- bcs_df[bcs_df$species %in% trees, ]
# 
# #pdf("figures/cuetraitHundon.pdf", height = 4, width = 5)
# #par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
# plot( x= mg_df$muSpMean, y = bcs_df$betaChillSpMean, type="n", xlim = c(2, max(mg_df$trait75)), 
#       ylim = c(min(bcs_df$chill25), 10), ylab = "Species-level chilling slope", 
#       xlab = "Leaf nitrogen content (%)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# # 3 columns, mean, quantile
# # min and max defined by quantiles
# #mtext(side = 3, text = "Chilling", adj = 0, cex = 1.5)
# # for(j in 1:length(apoly[,1])){   
# #   abline(a = apoly[j,], b = bpolly[j,], col= "#E0E0E0") 
# # }
# # 
# # # for(j in 1:length(muChillSp[,1])){
# # #   abline(a = muChillSp[j,], b = betaTraitxChillMean, col=alpha("#73d2de", 0.085))
# # # }
# # abline(a=muChillSpMean, b=betaTraitxChillMean, col = "black")
# 
# 
# arrows(
#   mg_df_shrub[,"muSpMean"], # x mean
#   bcs_df_shrub[,"chill25"], # y 25
#   mg_df_shrub[,"muSpMean"],
#   bcs_df_shrub[,"chill75"],
#   length = 0, col= "#218380", lwd = 2
# )
# 
# arrows(
#   mg_df_shrub[,"trait25"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"], # y 25
#   mg_df_shrub[,"trait75"], # x mean
#   bcs_df_shrub[,"betaChillSpMean"],
#   length = 0, col = "#218380", lwd = 2
# )
# 
# # abline(lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)
# # 
# # htFit <- lm(bfs_df_shrub$betaForceSpMean ~ mg_df_shrub$muSpMean)
# # x_vals <- seq(0, 10, length.out = 200)
# # 
# # lowerFit <- lm(bfs_df_shrub$force25 ~ mg_df_shrub$trait25)
# # upperFit <- lm(bfs_df_shrub$force75 ~ mg_df_shrub$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
# #         border = NA)
# 
# arrows(
#   mg_df_tree[,"muSpMean"], # x mean
#   bcs_df_tree[,"chill25"], # y 25
#   mg_df_tree[,"muSpMean"],
#   bcs_df_tree[,"chill75"],
#   length = 0, col= "#8f2d56", lwd = 2
# )
# 
# arrows(
#   mg_df_tree[,"trait25"], # x mean
#   bcs_df_tree[,"betaChillSpMean"], # y 25
#   mg_df_tree[,"trait75"], # x mean
#   bcs_df_tree[,"betaChillSpMean"],
#   length = 0, col = "#8f2d56", lwd = 2
# )
# 
# # abline(lm(bfs_df_tree$betaForceSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)
# # 
# # lowerFit <- lm(bfs_df_tree$force25 ~ mg_df_tree$trait25)
# # upperFit <- lm(bfs_df_tree$force75 ~ mg_df_tree$trait75)
# # 
# # upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
# # lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals
# # 
# # # 4. Shade the area between the two lines using polygon()
# # # rgb(..., alpha = 0.2) makes the fill semi-transparent
# # polygon(c(x_vals, rev(x_vals)), 
# #         c(lowerLine, rev(upperLine)), 
# #         col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
# #         border = NA)
# 
# text(2, 9, "n)", cex = 2)

###############################################################
betaPhotoSp <- data.frame(ModelFit$betaPhotoSp)
betaPhotoSpMean <- colMeans(betaPhotoSp)
bp_quan <- apply(betaPhotoSp, 2, quantile2575)

bps <- rbind(betaPhotoSpMean, bp_quan)
bps_t <- t(bps)
bps_df <- data.frame(bps_t)
colnames(bps_df)[colnames(bps_df) == "X25."] <- "photo25"
colnames(bps_df)[colnames(bps_df) == "X75."] <- "photo75"
bps_df$species <- specieslist

muPhotoSp <- data.frame(ModelFit$muPhotoSp)
muPhotoSpMean <- colMeans(muPhotoSp)
a5 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.25))
a95 <- quantile(muPhotoSp$ModelFit.muPhotoSp, prob = c(0.75))
apoly <- subset(muPhotoSp, ModelFit.muPhotoSp > a5 & ModelFit.muPhotoSp < a95)

betaTraitxPhoto<- data.frame(ModelFit$betaTraitxPhoto)
b5 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.25))
b95 <- quantile(betaTraitxPhoto$ModelFit.betaTraitxPhoto, prob = c(0.75))
bpolly <- subset(betaTraitxPhoto, ModelFit.betaTraitxPhoto > b5 & ModelFit.betaTraitxPhoto < b95)
betaTraitxPhotoMean <- colMeans(betaTraitxPhoto)

bps_df_shrub <- bps_df[bps_df$species %in% shrubs, ]
bps_df_tree <- bps_df[bps_df$species %in% trees, ]

#pdf("figures/cuetraitHundoo.pdf", height = 4, width = 5)
#par(mar = c(5, 5, 2, 2), mfrow = c(1,1))
plot( x= mg_df$muSpMean, y = bps_df$betaPhotoSpMean, type="n", xlim = c(2, max(mg_df$trait75)), 
      ylim = c(min(bps_df$photo25), 10), 
      ylab = "Species-level photoperiod slope", 
      xlab = "Leaf nitrogen content (%)", cex.lab = 2.25, cex.axis = 2) # blank plot with x range 
# 3 columns, mean, quantile
# min and max defined by quantiles
#mtext(side = 3, text = "Photoperiod", adj = 0, cex = 1.25)
# for(j in 1:length(apoly[,1])){   
#   abline(a = apoly[j,], b = bpolly[j,], col = "#E0E0E0") 
# }
# 
# # for(j in 1:length(muPhotoSp[,1])){
# #   abline(a = muPhotoSp[j,], b = betaTraitxPhotoMean, col=alpha("#73d2de", 0.085))
# # }
# abline(a=muPhotoSpMean, b=betaTraitxPhotoMean, col = "black")
# 

arrows(
  mg_df_shrub[,"muSpMean"], # x mean
  bps_df_shrub[,"photo25"], # y 25
  mg_df_shrub[,"muSpMean"],
  bps_df_shrub[,"photo75"],
  length = 0, col= "#218380", lwd = 2
)

arrows(
  mg_df_shrub[,"trait25"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"], # y 25
  mg_df_shrub[,"trait75"], # x mean
  bps_df_shrub[,"betaPhotoSpMean"],
  length = 0, col = "#218380", lwd = 2
)

abline(lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean), col = "#218380", lwd = 2, lty = 2)

htFit <- lm(bps_df_shrub$betaPhotoSpMean ~ mg_df_shrub$muSpMean)
x_vals <- seq(0, 10, length.out = 200)

lowerFit <- lm(bps_df_shrub$photo25 ~ mg_df_shrub$trait25)
upperFit <- lm(bps_df_shrub$photo75 ~ mg_df_shrub$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.129, 0.514, 0.502, alpha = 0.25), 
        border = NA)


arrows(
  mg_df_tree[,"muSpMean"], # x mean
  bps_df_tree[,"photo25"], # y 25
  mg_df_tree[,"muSpMean"],
  bps_df_tree[,"photo75"],
  length = 0, col= "#8f2d56", lwd = 2
)

arrows(
  mg_df_tree[,"trait25"], # x mean
  bps_df_tree[,"betaPhotoSpMean"], # y 25
  mg_df_tree[,"trait75"], # x mean
  bps_df_tree[,"betaPhotoSpMean"],
  length = 0, col = "#8f2d56", lwd = 2
)

abline(lm(bps_df_tree$betaPhotoSpMean ~ mg_df_tree$muSpMean), col = "#8f2d56", lwd = 2, lty = 2)

lowerFit <- lm(bps_df_tree$photo25 ~ mg_df_tree$trait25)
upperFit <- lm(bps_df_tree$photo75 ~ mg_df_tree$trait75)

upperLine <- coef(upperFit)[1] + coef(upperFit)[2] * x_vals
lowerLine <- coef(lowerFit)[1] + coef(lowerFit)[2] * x_vals

# 4. Shade the area between the two lines using polygon()
# rgb(..., alpha = 0.2) makes the fill semi-transparent
polygon(c(x_vals, rev(x_vals)), 
        c(lowerLine, rev(upperLine)), 
        col = rgb(0.561, 0.176, 0.337, alpha = 0.25), 
        border = NA)

text(2.25,9, "e)", cex = 3)
# my.label <- paste("o", ".", sep="")
# put.fig.letter(label=my.label, location= "topleft", font=2)

legend(
  x = 8,
  y = 13,
  inset = c(-0.3, 0),
  legend = c("Tree", "Shrub"),
  col = c("#8f2d56", "#218380"),
  pch = 16,
  pt.cex = 5,
  cex = 3,
  bty = "n",
  xpd = NA
)

dev.off()

layout(1)