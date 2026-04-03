require(phyloseq)
require(sf)
require(tidyverse)
require(httr)
require(jsonlite)

# For this script, we will read in phyloseq data. In this case stored as an RData file. We then join the information to the microplot spatial and BGC data for analysis

# Get the function to process phyloseq objects
source("./R/phyloseq_objects_out.R")
source("./R/apiToDF.R")

# What's in the geopackage
st_layers("./data/MicroPlot_Features.gpkg")
# Get the plot boundary
plotArea<- st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroPlot_Boundary")

# Get a spatial table of only the Soil Core points
soilPts<- st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroScale_SoilPoints")

# Get a spatial table of only the community samples, append the soilPts that were also microbe
otuPts<- st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroScale_otuPoints") %>% 
  rbind(soilPts %>% 
          filter(!str_detect(Plate, "Core")))

# Get the BGC data
bgc<- read_delim("./data/Custer_MicroPlot_OTU_BGCdata.txt", delim = "\t")

# Get the field collected data using the API, filtering for Datasheet ID = 3 for MicroPlot
fldData<- POST(
  "https://datacorral.uwyo.edu/RemoteDb/querytable",
  body = list(Token = "SWLlwIQsvILtpJWlSd44ByktrvlR1z8taoJPaQ3q",
              Database = "LIM_Staging",
              Table = "LIMtblCompletedDataSheets", 
              Filters = list(list(Field = "ProjectSubName", In = list("2019 Micro Plot")))),
  encode = "json")

# Extract the response
con<- content(fldData, encoding = "json")

# Make a data.frame with proper data types, use custom function
allData<- apiToDF(data = con$data,
                  cols = sapply(con$columnInfo, FUN = function(x) x[[1]]),
                  datatypes = sapply(con$columnInfo, FUN = function(x) x[[2]]))

# now we have to extract the data.frames from the JSON that exist in the CompletedDataSheet column
overDF<- data.frame()
plateDF<- data.frame()
soilDF<- data.frame()
imageDF<- data.frame()
for(i in 1:nrow(allData)){
  jdat<- fromJSON(allData$CompletedDataSheet[i])
  overDF<- overDF %>% 
    bind_rows(jdat$Overiew)
  plateDF<- plateDF %>% 
    bind_rows(jdat$Plate)
  soilDF<- soilDF %>% 
    bind_rows(jdat$Soil)
  imageDF<- imageDF %>% 
    bind_rows(jdat$Images)
}

# Temp fix
plateDF$Barcode<- c("MP003", "MP002", "MP001", "MP004", "MP005", "MP006")

# Adjust the bgc data to have the plate barcode attached
bgc<- bgc %>% 
  mutate(SampDate = as.character(SampDate)) %>% 
  left_join(plateDF %>% 
              dplyr::select(SiteID, SampDate, Barcode), by = c("SiteID", "SampDate"))

# Get a phyloseq object
MP001_16S<- read_rds("./data/Phyloseq_Objects/MP003_ITS.rda") 

MP001_16S@sam_data
# MP1_16S<- transform_sample_counts(MP001_16S, fun = function(x){x / sum(x)})
MP1_16S<- rarefy_even_depth(MP001_16S, sample.size = 7000)

spRich<- estimate_richness(MP1_16S) %>% 
  mutate(Temp = rownames(.)) %>% 
  separate(Temp, into = c("Site", "Plate"), sep = "_") %>% 
  mutate(Plate = case_when(nchar(Plate) == 2 ~ paste0(str_sub(Plate, 1, 1), "0", str_sub(Plate, 2, 2)),
                           TRUE ~ Plate))

# Merge with the spatial locations
outRich<- otuPts %>% 
  left_join(spRich, by = "Plate")


ggplot() +
  geom_sf(data = plotArea) +
  geom_sf(data = outRich, aes(color = Simpson, size = Simpson))


#### Calculate Moran's I on some metric ####
spatialEco::morans.plot(outRich$Observed, coords = st_coordinates(outRich))

# Dist matrix
dist<- as.matrix(st_distance(outRich))
# Inverse distance
iDist<- 1/ dist
diag(iDist)<- 0
spdep::moran.test(outRich$Shannon, spdep::mat2listw(iDist))



MP001_16S_ps_out <- phyloseq_objects_out(MP001_16S)

MP001_16S_ps_out$transformedOTU[1:10, 1:10]

test<- MP001_16S_ps_out$transformedOTU %>% 
  t() %>% 
  data.frame() %>% 
  mutate(Temp = rownames(.)) %>% 
  separate(Temp, into = c("Site", "Plate"), sep = "_") %>% 
  dplyr::select(Site, Plate, 1:(ncol(.) - 2)) %>% 
  mutate(Plate = case_when(nchar(Plate) == 2 ~ paste0(str_sub(Plate, 1, 1), "0", str_sub(Plate, 2, 2)),
                           TRUE ~ Plate)) %>% 
  arrange(Plate) %>% 
  filter(Plate != "H12")

otuPts <- otuPts %>% 
  arrange(Plate)

# Dist matrix
dist<- as.matrix(st_distance(otuPts))
# Inverse distance
iDist<- 1/ dist
diag(iDist)<- 0


 #Loop through each taxa and calculate Moran's I
 outMoran<- data.frame()
 for(i in 3:ncol(test)){
   if(!all(test[,i] == 0)){
     moran<- spdep::moran.test(test[,i], spdep::mat2listw(iDist))
     if(moran$p.value <= 0.05){
       outMoran<- rbind(outMoran, data.frame(Taxa = names(test)[i],
                                             pVal = moran$p.value,
                                             MoranStatSD = moran$statistic,
                                             MoranStat = moran$estimate[1],
                                             Expectation = moran$estimate[2],
                                             Variance = moran$estimate[3]))
     }
   }
 }

#write_delim(outMoran, file = "./data/MP0003_ITS_GlobalMoransI.txt", delim = "\t")

#outMoran<-read.csv("./data/MP001_16S_GlobalMoransI.txt", sep = "\t")

MP1_reduce<- test[,names(test) %in% (outMoran$Taxa)]
S_P_MP1_reduce<-test[,c("Site", "Plate")]
MP1_reduce<-cbind(S_P_MP1_reduce, MP1_reduce)

MP1_reduce<- otuPts %>% 
  left_join(MP1_reduce, by = "Plate")


names(MP1_reduce)[which(outMoran$MoranStat == max(outMoran$MoranStat))]

tmp<- MP1_reduce %>% 
  st_drop_geometry() %>% 
  pivot_longer(cols = 3:ncol(.), names_to = "Taxa", values_to = "Prop") %>% 
  group_by(Taxa) %>% 
  summarise(Total = sum(Prop)) %>% 
  arrange(desc(Total))
# "centroid.otu19"  "centroid.otu253" "centroid.otu291" "centroid.otu353" "centroid.otu161"

ggplot() +
  geom_sf(data = plotArea) +
  geom_sf(data = MP1_reduce, aes(color = centroid.otu18, size = centroid.otu18))

#local G
xycoords <- MP1_reduce$geom
nb40 <- spdep::dnearneigh(xycoords, 0, 40)
g50<-spdep::localG_perm(test$centroid.otu19, listw = spdep::nb2listw(nb40, style="W"))

#local Moran
resI<-spdep::localmoran(test$centroid.otu19, spdep::mat2listw(iDist))
hist(resI[,1])
MP_Moran<-cbind(resI[,1], MP1_reduce)
#resI<-spdep::localmoran(test$centroid.otu19, listw = nb2listw(nb40, style="W"))
#hist(resI[,5])


ggplot() +
  geom_sf(data = plotArea) +
  geom_sf(data = MP_Moran, aes(size = resI...1.))



library(sf)
library(sp)
library(gstat)
library(fields)

MP1_reduce2<- MP1_reduce %>% 
  left_join(bgc %>% 
              rename(Site = Barcode), by = c("Plate", "Site"))

# Fit a variogram
v<- vgram(loc = st_coordinates(MP1_reduce2), y = MP1_reduce2$centroid.otu19, N= 30, type = "variogram")
plot(v$stats["mean",] ~ v$centers, main = "My Title")
plot(v$stats["mean", 1:25] ~ v$centers[1:25], main = "Candidatus_Nitrososphaera_SCA1145", xlab = "Distance (cm)", ylab = "Semi-variance of Proportional Abundance")

# Plot variogram of taxa
data.frame(stat = v$stats["mean", 1:25],
           centers = v$centers[1:25]) %>% 
  ggplot(aes(x = centers, y = stat)) +
  geom_point(size = 4) +
  theme_classic() +
  ggtitle("Candidatus_Nitrososphaera_SCA1145") +
  theme(plot.title = element_text(hjust = 0.5)) +
  ylab("Semi-variance of Proportional Abundance") +
  xlab("Distance (cm)") 

ggsave("./plots/MP0001_SemiVario_Centroid19.png", width = 6, height = 4, units = "in")

# Fit a variogram
v<- vgram(loc = st_coordinates(MP1_reduce2), y = MP1_reduce2$pH, N= 30, type = "variogram")  

# Plot variogram of pH
data.frame(stat = v$stats["mean", 1:25],
                    centers = v$centers[1:25]) %>% 
  ggplot(aes(x = centers, y = stat)) +
  geom_point(size = 4) +
  theme_classic() +
  ggtitle("pH") +
  theme(plot.title = element_text(hjust = 0.5)) +
  ylab("Semi-variance of pH") +
  xlab("Distance (cm)") 

ggsave("./plots/MP0001_SemiVario_pH.png", width = 6, height = 4, units = "in")

#Exponential plot
ls.exponential <- function(par){ # par = (rho,theta,sigma^2)
  theoretical.vgram <- par[1] * (1 - exp(-v$centers[1:20] / par[2])) + par[3]
  return(sum( (theoretical.vgram - v$stats["mean",1:20])^2 ))
  }
##providing initial guesses and bounds
( out.exponential <- optim(par=c(.00001, 50, 0.000015),fn = ls.exponential, method = "L-BFGS-B", lower = c(0,0,0), upper = c(0.1,200, 0.02)) )
rho.exponential <- out.exponential$par[1]
theta.exponential <- out.exponential$par[2]
sigma2.exponential <- out.exponential$par[3]
plot(v$stats["mean",1:20]~ v$centers[1:20], main="Exponential vs. Matern")
lines(c(sigma2.exponential + rho.exponential*(1-exp(-v$centers/theta.exponential)))~ v$centers, col= "red")


#Matern plot
ls.matern <- function(par){ # par = (rho,theta,nu,sigmasq)
  theoretical.vgram <- par[1] * (1 - Matern(v$centers[1:25], range= par[2], nu = par[3
  ])) + par[4]
  sum((theoretical.vgram - v$stats["mean",1:25])^2 ) }
##providing initial guesses and bounds
(out.matern <- optim(par=c(2,50,2.5,1),fn=ls.matern,method="L-BFGS-B", lower = c(0,0,1,0), upper =
                      c(25,100,6,3)) )
rho.matern <- out.matern$par[1]
theta.matern <- out.matern$par[2]
nu.matern <- out.matern$par[3]
sigma2.matern <- out.matern$par[4]
lines(c(sigma2.matern + rho.matern*(1-Matern(v$centers[1:25],range = theta.matern, nu =
                                               nu.matern ))) ~ v$centers[1:25],col=2)
legend(x=2, y=19 ,legend=c("Exponential","Matern"),col=c(1,2),pch=15, cex=1)




boxplotVGram(v)

# Get raster stacks
rfiles<- data.frame(Files = dir("./data/rasterPredictions", pattern = ".tif$", full.names = TRUE)) %>% 
  separate(Files, into = c("PK", "Param", NA), sep = "!", remove = FALSE) %>% 
  separate(PK, into = c("Tmp", "SampDate"), sep = "#") %>% 
  separate(Tmp, into = c(NA, NA, NA, "SiteID"), sep = "/") %>% 
  filter(SiteID == "IntramuralField_Plot1")
  #filter(SiteID == "Sage_31_Plot1" & SampDate == "2019-08-20T185050")

# Stack the rasters
rs<- stack(rfiles$Files)
plot(rs)


tmp<- as.data.frame(as(rs[[7]], "SpatialPixelsDataFrame"))
names(tmp)[1]<- "pH"

ggplot() +
  geom_raster(data = tmp, aes(x = x, y = y, fill = pH)) +
  scale_fill_gradientn(colours=c("#0000FFFF","#FFFFFFFF","#FF0000FF")) +
  geom_sf(data = MP1_reduce2, aes(size = centroid.otu19)) +
  theme_bw()

ggsave("./plots/MP0001_centroid19_pH.png", width = 6, height = 4, units = "in")

ggplot(MP1_reduce2, aes(x = pH, y = centroid.otu19)) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_classic() +
  ylab("Candidatus_Nitrososphaera_SCA1145 Prop. Abd.")

ggsave("./plots/MP0001_LR_centroid19_pH.png", width = 6, height = 4, units = "in")

cor.test(MP1_reduce2$pH, MP1_reduce2$centroid.otu19, method = "pearson")
# Spearman's rank correlation rho
# 
# data:  MP1_reduce2$pH and MP1_reduce2$centroid.otu19
# S = 196815, p-value = 0.0001626
# alternative hypothesis: true rho is not equal to 0
# sample estimates:
#        rho 
# -0.3774829 
# 


# Pearson's product-moment correlation
# 
# data:  MP1_reduce2$pH and MP1_reduce2$centroid.otu19
# t = -3.0242, df = 93, p-value = 0.003222
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#  -0.4722862 -0.1039512
# sample estimates:
#        cor 
# -0.2992253 

require(doParallel)
require(foreach)

# Set up the multithread
cl<- makeCluster(24)
registerDoParallel(cl)

outMoran2<- foreach::foreach(i = 3:ncol(test), .combine = rbind) %dopar% {
  if(!all(test[,i] == 0)){
    moran<- spdep::moran.test(test[,i], spdep::mat2listw(iDist))
    if(moran$p.value <= 0.05){
      df<- data.frame(Taxa = names(test)[i],
                      pVal = moran$p.value,
                      MoranStatSD = moran$statistic,
                      MoranStat = moran$estimate[1],
                      Expectation = moran$estimate[2],
                      Variance = moran$estimate[3])
    }
  }
}

