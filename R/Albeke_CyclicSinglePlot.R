require(sf)
library(SDraw)
require(tidyverse)

#' @export
#' 
#' @title Cyclic sampling by the Halton sequence
#' 
#' @description Draws a cyclic sample using the Halton sequence
#' 
#' 
cyclicHal <- function(J, b=c(3,5), plot.it=TRUE){
  
  
  if(plot.it){
    plot.halGrid(J,b,label=F)
  }
  
  # Pick random start in the center box. To do this, 
  # both bases must be odd (and co-prime)
  n.boxes <- prod(b^J) 
  centerOffset <- floor(n.boxes/2)
  m <- floor( runif( 2, 0, maxU()) )*n.boxes + centerOffset
  
  
  J2 <- 1*J
  cycle <- expand.grid(0:J2[1], 0:J2[2])
  samp <- matrix(NA,1+nrow(cycle),2)
  
  samp[1,] <- halton(1, 2, start=m, bases=b)
  if(plot.it) points(samp[1,1], samp[1,2], pch=17, cex=1, col=1)
  
  for( i in 1:nrow(cycle)){
    add.cycle <- prod(b^cycle[i,])
    m2 <- floor( runif( 2, 0, maxU()) )*n.boxes
    m2 <- floor( runif( 1, 0, maxU()))
    samp[i+1,] <- halton(1, 2, m+add.cycle*m2, bases=b)
    if(plot.it) points(samp[i+1,1], samp[i+1,2], pch=16, cex=2, col=1)
    #print(unlist(c(cycle[i,], add.cycle)))
    #readline(">>")
  }
  
  return(samp)
}


# some constants
buff.width <- 50  # meters, added to bbox of each lake
J = c(3,1)  # prod(J+1) must equal 8 = samples per anchor
b <- c(3,5)  # Hal bases, must be odd and co-prime
nCycleSamps <- 8  # this draws nCycleSamps * prod(J+1) points.  Hopefully, 6 are out of the lake


set.seed(838383)

pts.coords <- NULL

# Create our anchor point from which to create circular plot
anchor<- data.frame(ID = 1, x = 0, y = 0) %>% 
  st_as_sf(coords = c("x", "y")) %>% 
  st_buffer(dist = buff.width)

rpts<- sdraw(x = as(st_buffer(anchor, dist = -3), "Spatial"), n = 9, type = "BAS")
outPts<- st_as_sf(rpts)
plot(anchor$geometry)
plot(rpts, add = T)

# look at our handy work
plot(anchor$geometry)
plot(outPts$geometry, add = TRUE)

# loop over anchors
pts.coords<- pts[0,]
for(anc in 1:nrow(outPts)){
  
  # The cyclic sample on unit square, centered on (0,0)
  samp <- NULL
  for(i in 1:nCycleSamps){ 
    samp <- rbind(samp, cyclicHal(J, b,plot.it = F) - 0.5)
  }
  # Rescale the coordinates
  dx <- 30
  dy <- 30
  # Scale and shift cyclic points
  pts <- t(t(samp)*c(dx,dy) + st_coordinates(outPts)[anc,])
  
  # Make spatial
  # Make a spatial object so can clip
  dimnames(pts)<- list(NULL, c("x","y"))
  pts<- st_as_sf(data.frame(pts), coords = c("x","y"))
  # Now test and remove points outside of the circle
  pts<- pts[st_within(pts, anchor, sparse = FALSE), ]
  # Now trim to be only the first 9
  pts<- pts %>% 
    mutate(AnchorID = anc,
           SubSample = 1:nrow(pts))
  pts <- pts[1:9,]
  
  # Store coordinates
  pts[, c("X", "Y")]<- st_coordinates(pts)
  
  #pts.coords<- pts[0,]
  pts.coords <- rbind( pts.coords, pts)
}  
  
# Create labels
lab<- paste(c(rep("A", 12), rep("B", 12), rep("C", 12), rep("D", 12), rep("E", 12), rep("F", 12),
              rep("G", 12), rep("H", 12)), rep(1:12, 8), sep = "") 
pts.coords$Plate <- lab[1:81]

plot(anchor$geometry)
plot(outPts$geometry, add = TRUE)
plot(pts.coords$geometry, add = T, color = "red", pch = 17)
st_write(pts.coords, dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleSamplePts", driver = "ESRI Shapefile", update = TRUE, delete_layer = TRUE)
st_write(anchor, dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleSamplePlot", driver = "ESRI Shapefile", update = TRUE, delete_layer = TRUE)



# Find equidistant points along circle boundary
# edge<- spsample(as(st_cast(anchor, "LINESTRING"), "Spatial"), n = 14, type = "regular")
# plot(edge, add = T)

pred<- data.frame(OutsidePoint = 1:14, 
                  Angle = seq(from = 0, to = 360, by = 360 / 14)[1:14], 
                  Distance = rep(c(60, 75), 7), 
                  Plate = lab[82:95])

calcPt<- function(x0, y0, dist, ang){
  x1<- x0 + dist * cos(pi * ang/180)
  y1<- y0 + dist * sin(pi * ang/180)
  return(data.frame(x = x1, y = y1))
}

pred[, c("X", "Y")]<- calcPt(x0 = 0, y0 = 0, dist = pred$Distance, ang = pred$Angle)

pred<- st_as_sf(pred, coords = c("X", "Y"), remove = FALSE)
plot(pred$geometry)
plot(anchor$geometry, add = TRUE)
st_write(pred, dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleOutsidePlot", driver = "ESRI Shapefile", update = TRUE, delete_layer = TRUE)

pred2<- data.frame(OutsidePoint = 1:14, 
                  Angle = seq(from = 0, to = 360, by = 360 / 14)[1:14],
                  Distance = 50,
                  Label = rep(c(10, 25), 7), 
                  Plate = lab[82:95])
pred2[, c("X", "Y")]<- calcPt(x0 = 0, y0 = 0, dist = pred2$Distance, ang = pred2$Angle)
pred2<- st_as_sf(pred2, coords = c("X", "Y"), remove = FALSE)
plot(anchor$geometry)
plot(pred2$geometry, add = TRUE)
st_write(pred2, dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleOutsidePlotMarkers", driver = "ESRI Shapefile", update = TRUE, delete_layer = TRUE)

# find the min distance to not intersect inner circle
sqrt((coordinates(edge)[1,1] - coordinates(edge)[2,1])^2 + (coordinates(edge)[1,2] - coordinates(edge)[2,2])^2)


# Get the points and create a histogram of distances

# Outside points
out<- st_read(dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleOutsidePlot")
inpts<- st_read(dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleSamplePts")
mrk<- st_read(dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroScaleOutsidePlotMarkers", stringsAsFactors = FALSE) 
mrk$Plate<- paste(mrk$Plate, mrk$Label, sep = "_")
full<- rbind(mrk[,c("Plate", "geometry")], inpts[,c("Plate", "geometry")])

# Create the centroid
cent<- data.frame(Plate = c("Center", "Core_01", "Core_02", "Core_03", "Core_04", "Core_05", "Core_06", "Core_07", "Core_08", "Core_09", "Core_10"), 
                  X = c(0, -27.7796, -34.2822, -29.1092, -5.9543, 12.7187, -12.5641, 28.9045, -9.7893, 40.9501, 8.3775), 
                  Y = c(0, -4.966, 26.7003, -31.3476, -20.7838, -33.8199, 16.2621, 29.2573, 35.9865, -3.8711, 6.9389))
cent<- st_as_sf(cent, coords = c("X", "Y"))
full<- rbind(full, cent)
st_write(full, dsn = "D:/Avdata/WyoBiome/StatewideSampling", layer = "MicroSamplePts_Full", driver = "ESRI Shapefile", update = TRUE, delete_layer = TRUE)

dist<- st_distance(full)
hist(dist[dist != 0])
