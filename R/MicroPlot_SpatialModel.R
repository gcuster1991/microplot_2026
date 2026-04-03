require(sf)
require(raster)
require(tidyverse)
require(gstat)
require(Metrics)
require(jsonlite)
require(lubridate)
require(httr)

#### Useful Functions ####
source("./R/apiToDF.R")

#### Use DataCorral RemoteDB to get Field Collector Data ####
#### RemoteDB API Database connections ####
# Get the table schema so we know what columns are available
req <- POST(
  "https://datacorral.uwyo.edu/RemoteDb/tableschema",
  body = list(Token="SWLlwIQsvILtpJWlSd44ByktrvlR1z8taoJPaQ3q",
              Database = "LIM_Staging",
              Table = "LIMtblCompletedDataSheets"),
  encode = "json"
)

# extract the JSON
cols<- content(req)
# View all metadata if you like
cols$metadata
# Store the column names and types for later use
dbNames<- sapply(cols$sqlSchema$columns, FUN = function(x) x$COLUMN_NAME)
dbType<- sapply(cols$sqlSchema$columns, FUN = function(x) x$DATA_TYPE)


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

#### Associate BGC Data with the sample locations ####
bgc<- read_delim("./data/Microplot_master_5_6_21.txt", delim = "\t") %>% 
  left_join(soilDF, by = c("Barcode_ID" = "Barcode_WhirlPak")) %>% 
  select(SiteID:TempUnit, Barcode_ID:EC) %>% 
  rename(Chloride = `Chloride (mg/g dry soil)`,
         Nitrate = `Nitrate (mg/g dry soil)`,
         Phosphate = `Phosphate (mg/g dry soil)`,
         Ammonium = `Ammonium (mg/g dry soil)`,
         Magnesium = `Magnesium (mg/g dry soil)`,
         Calcium = `Calcium (mg/g dry soil)`)



#### Get the MicroPlot Points Prepared ####
# Get the shapefiles of the points
# The circle
st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroPlot_Boundary")

# pts<- st_read(dsn = "./data", layer = "MicroSamplePts_Full")

# Get a spatial table of only the Soil Core points
soilPts<- st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroScale_SoilPoints")

# Get a spatial table of only the community samples
otuPts<- st_read(dsn = "./data/MicroPlot_Features.gpkg", layer = "MicroScale_otuPoints")

plot(soilPts$geom)
plot(plotArea$geometry, add = TRUE)
plot(otuPts$geom, col = "red", add = TRUE)


#### Prepare information for creating interpolated BGC Surfaces ####
# Using the soil core sampling, create a predictive surface of points/raster
r<- raster(xmn = -80, xmx = 80, ymn = -80, ymx = 80, res = c(1, 1), crs = NA)

# We must loop through each site and each parameter
site<- soilDF %>% 
  select(SiteID, SampDate) %>% 
  distinct()

param<- c("Chloride", "Nitrate", "Phosphate", "Ammonium", "Magnesium", "Calcium", "pH", "EC")

for(i in 1:nrow(site)){
  # Get the bgc data and associate with the spatial locations
  dat<- soilPts %>% 
    left_join(bgc %>% 
                filter(SiteID == site$SiteID[i] & SampDate == site$SampDate[i]), by = c("Plate" = "SampleID")) %>% 
    mutate(SampDate = str_replace(SampDate, " ", "T")) %>% 
    mutate(SampDate = str_replace_all(SampDate, ":", ""))
  for(j in 1:length(param)){
    # Remove any NA's for current column
    filterDat<- dat %>% 
      filter(!is.na(!!as.symbol(param[j])))
    # After looking at RMSE, let's go with n=8, idp = 1.5
    f<- as.formula(paste0(param[j], "~ 1"))
    gs <- gstat(formula = f, locations = as(filterDat, "Spatial"), nmax = 8, set = list(idp = 1.5))
    idw <- interpolate(r, gs)
    # Save the raster to disk
    writeRaster(idw, filename = paste0("./data/rasterPredictions/", dat$SiteID[1], "#", dat$SampDate[1], "!", param[j], "!", "IDW_n8_idp1$5.tif"), format = "GTiff", overwrite = TRUE)
    
  }
}


#### Stack the Rasters, Extract Abiotic to OTU locations ####
rfiles<- data.frame(Files = dir("./data/rasterPredictions", pattern = ".tif$", full.names = TRUE)) %>% 
  separate(Files, into = c("PK", "Param", NA), sep = "!", remove = FALSE) %>% 
  separate(PK, into = c("Tmp", "SampDate"), sep = "#") %>% 
  separate(Tmp, into = c(NA, NA, NA, "SiteID"), sep = "/")

# We must loop through each site and extract from the raster stack all of the covariates
site<- rfiles %>% 
  dplyr::select(SiteID, SampDate) %>% 
  distinct()

outOTUdata<- data.frame()
outRastCor<- data.frame()
for(i in 1:nrow(site)){
  # Filter for the current location
  dat<- rfiles %>% 
    filter(SiteID == site$SiteID[i] & SampDate == site$SampDate[i])
  # Stack the rasters
  rs<- stack(dat$Files)
  # Rename the layers, they will be in the same order give alphabetical
  names(rs)<- dat$Param
  # Extract the values to each sample location
  e<- data.frame(raster::extract(rs, as(otuPts, "Spatial")))
  # append to the well ids and save to output
  outOTUdata<- rbind(outOTUdata, otuPts %>% 
                       st_drop_geometry() %>% 
                       bind_cols(e) %>% 
                       mutate(SiteID = site$SiteID[i],
                              SampDate = site$SampDate[i]) %>% 
                       dplyr::select(SiteID, SampDate, Plate:Phosphate))
  
  # Get the correlation between layers
  rsCor<- data.frame(layerStats(rs, "pearson")$`pearson correlation coefficient`)
  outRastCor<- rbind(outRastCor, rsCor %>% 
    mutate(Param = rownames(.)) %>% 
    pivot_longer(cols = Ammonium:Phosphate, names_to = "Param2", values_to = "Meas") %>% 
    mutate(SiteID = site$SiteID[i],
           SampDate = site$SampDate[i]) %>% 
    dplyr::select(SiteID, SampDate, Param:Meas))
}

# save to disk
write_delim(outOTUdata, file = "./data/Custer_MicroPlot_OTU_BGCdata.txt", delim = "\t")
write_delim(outRastCor, file = "./data/Custer_MicroPlot_RasterCorrelations.txt", delim = "\t")

#### IDW Testing ####

fakeDat<- soilPts %>% 
  mutate(pH = runif(n(), min = 6.0, max = 8.0))

# Use IDW for the data. Need to think about the nmax and idp arguments. Not sure if we should run an RMSE to find the optimal value


# Let's try and optimize the IDW, just for giggles
# Sequence of nmax
nmax<- 4:18
# Sequence of power
idp<- seq(from = 0, to = 2, by = 0.1)

outRMSE<- data.frame()
for(i in 1:length(nmax)){
  for(j in 1:length(idp)){
    # Fit the model
    gs <- gstat(formula = pH ~ 1, locations = as(fakeDat, "Spatial"), nmax = nmax[i], set = list(idp = idp[j]))
    # Predict to raster
    idw <- interpolate(r, gs)
    # Get the predicted values
    pred<- data.frame(Pred = raster::extract(idw, as(fakeDat, "Spatial")))
    # Save the RMSE
    outRMSE<- rbind(outRMSE, data.frame(nmax = nmax[i],
                                        idp = idp[j],
                                        RMSE = rmse(actual = fakeDat$pH, predicted = pred$Pred)))
    
  }
}

outRMSE %>% 
  ggplot(aes(x = idp, y = RMSE, group = nmax, color = nmax)) +
  geom_point()

# After looking at RMSE, let's go with n=8, idp = 1.5
gs <- gstat(formula = pH ~ 1, locations = as(fakeDat, "Spatial"), nmax = 8, set = list(idp = 1.5))
idw <- interpolate(r, gs)
plot(idw)
plot(soilPts$geometry, add = TRUE)
plot(plotArea$geometry, add = TRUE)
plot(otuPts$geometry, col = "red", add = TRUE)


